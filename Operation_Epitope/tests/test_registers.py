"""Register reconstruction and end-to-end v0.1 compatibility regression tests."""
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import epitope_scanner as scanner
import epic_registers as reg


def window(q, k, rank=1, mask=(1, 0, 0)):
    return q, k, mask, rank, None, None


def unpack(protein, offset, query, windows):
    summary, residues = reg.reconstruct(protein, 1, offset, query, windows, len(windows))
    return dict(zip(reg.SUMMARY_COLUMNS, summary)), [
        dict(zip(reg.RESIDUE_COLUMNS, row)) for row in residues]


def read_table(path):
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


class TestRegisterMath(unittest.TestCase):
    def test_overlap_and_metric_support(self):
        p = scanner.Protein("one", "AAARNDCAA")
        s, rows = unpack(p, 2, "ARNDC", [
            window(1, 4, 1, (1, 1, 0)), window(3, 3, 2, (0, 1, 1))])
        self.assertEqual(s["covered_positions"], 5)
        self.assertEqual(s["covered_identity_count"], 5)
        self.assertEqual(s["covered_blosum62_sum"], 30)  # A4 R5 N6 D6 C9
        self.assertEqual(s["covered_lcim"], 5)
        self.assertEqual(s["longest_covered_run"], 5)
        self.assertEqual([r["window_support"] for r in rows], [1,1,2,2,1])
        self.assertEqual([r["blosum62_retention_support"] for r in rows], [1,1,2,2,1])
        self.assertEqual([r["identity_retention_support"] for r in rows], [1,1,1,1,0])
        self.assertEqual(s["retained_windows"], 2)
        self.assertEqual(s["blosum62_retained_windows"], 2)

    def test_discontinuous_coverage(self):
        s, _ = unpack(scanner.Protein("one","AAAAAAA"), 0, "AAAAAAA",
                      [window(1,2), window(5,3,2)])
        self.assertEqual(s["covered_positions"], 5)
        self.assertEqual(s["covered_lcim"], 3)
        self.assertEqual(s["full_lcim"], 7)
        self.assertEqual(s["coverage_mask"], "1100111")
        self.assertEqual(s["covered_blosum62_sum"], 20)

    def test_n_terminal_truncation(self):
        s, rows = unpack(scanner.Protein("one","NDC"), -2, "ARNDC", [window(3,3)])
        self.assertEqual(s["register_target_sequence"], "--NDC")
        self.assertEqual(s["available_positions"], 3)
        self.assertEqual(s["out_of_bounds_positions"], 2)
        self.assertEqual(s["full_identity_pct_scorable"], 100)
        self.assertEqual(rows[0]["status"], "out_of_bounds")
        self.assertIsNone(rows[0]["blosum62"])
        self.assertEqual(rows[2]["target_position"], 1)

    def test_c_terminal_truncation_and_ambiguity(self):
        s, rows = unpack(scanner.Protein("one","ARNX"), 0, "ARNDC", [window(1,3)])
        self.assertEqual(s["register_target_sequence"], "ARNX-")
        self.assertEqual(s["register_pattern"], "|||?-")
        self.assertEqual(s["available_positions"], 4)
        self.assertEqual(s["scorable_positions"], 3)
        self.assertEqual(s["noncanonical_positions"], 1)
        self.assertEqual(s["out_of_bounds_positions"], 1)
        self.assertEqual(s["full_blosum62_sum"], 15)
        self.assertEqual(rows[3]["status"], "noncanonical")
        self.assertIsNone(rows[3]["exact_match"])

    def test_substitution_semantics(self):
        s, rows = unpack(scanner.Protein("one","AKWA"), 0, "ARAD", [window(1,4)])
        self.assertEqual(s["register_pattern"], "|+..")
        self.assertEqual(s["full_identity_count"], 1)
        self.assertEqual(s["full_positive_count"], 2)
        self.assertEqual(s["full_blosum62_sum"], 1)
        self.assertEqual([r["exact_match"] for r in rows], [1,0,0,0])

    def test_palythoa_known_register(self):
        q = "YKDQPYLWARLDRKPNKQAEKRFKNFLHS"
        target = "YNDQPWLWARFDKKFTKVAERRFREYQKT"
        s, _ = unpack(scanner.Protein("candidate", "A"*64+target+"A"*232),
                      64, q, [window(1,15),window(3,15,2),window(1,14,3)])
        self.assertEqual(s["covered_positions"], 17)
        self.assertEqual(s["full_identity_count"], 15)
        self.assertEqual(s["scorable_positions"], 29)
        self.assertEqual(s["register_target_start"], 65)
        self.assertEqual(s["register_target_end"], 93)


class TestRegisterIntegration(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.base = Path(cls.tmp.name)
        cls.fasta = cls.base/"fixture.faa"
        cls.fasta.write_text(">dup first\nARNDCARNDC*\n>dup second\nARNDCXARNDC\n>other\nAAAAAA\n")
        cls.source = cls.base/"scan"
        subprocess.run([sys.executable, str(ROOT/"epitope_scanner.py"), "scan",
                        "--fasta", str(cls.fasta), "--immunogen","ARNDC",
                        "--min-length","2","--max-length","4","--threads","1",
                        "--shuffles","3","--seed","42","--top-per-length","10000",
                        "--outdir",str(cls.source)], check=True, capture_output=True, text=True)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(dir=self.base)
        self.addCleanup(self.temp.cleanup)
        self.path = Path(self.temp.name)

    def modified_source(self, transform, update_hash=True):
        src = self.path/"modified"
        src.mkdir()
        hits = self.source/"epitope_hits.tsv"
        rows = read_table(hits)
        rows = transform(rows)
        with (src/hits.name).open("w",newline="",encoding="utf-8") as f:
            w = csv.DictWriter(f,fieldnames=scanner.HIT_COLUMNS,delimiter="\t",lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        m = json.loads((self.source/"run_metadata.json").read_text())
        if update_hash:
            m["scientific_output_sha256"][hits.name] = scanner.sha256(src/hits.name)
        (src/"run_metadata.json").write_text(json.dumps(m))
        return src

    def test_real_scan_and_registers(self):
        out = self.path/"out"
        result = reg.run(self.source, out)
        rows = read_table(out/"register_summary.tsv")
        bykey = {(int(r["protein_record"]),int(r["register_offset"])):r for r in rows}
        self.assertEqual(len(bykey), len(rows))
        self.assertEqual(sum(int(r["retained_windows"]) for r in rows), result["retained_windows"])
        for key in [(1,0),(1,5),(2,0),(2,6)]:
            self.assertEqual(bykey[key]["protein_id"], "dup")
            self.assertEqual(bykey[key]["full_identity_count"], "5")
        self.assertEqual(len(read_table(out/"register_residues.tsv")), len(rows)*5)
        for name, sha in result["scientific_output_sha256"].items():
            self.assertEqual(scanner.sha256(out/name), sha)
        self.assertEqual(result["source_scanner_sha256"],reg.SCANNER_SHA)

    def test_row_order_determinism(self):
        src = self.modified_source(lambda rows: list(reversed(rows)))
        old, new = self.path/"old",self.path/"new"
        reg.run(self.source, old)
        reg.run(src, new)
        for name in ("register_summary.tsv","register_residues.tsv"):
            self.assertEqual((old/name).read_bytes(), (new/name).read_bytes())

    def test_duplicate_window(self):
        src = self.modified_source(lambda rows: rows+[dict(rows[0])])
        with self.assertRaisesRegex(ValueError,"Duplicate window"):
            reg.run(src,self.path/"out")
        self.assertFalse((self.path/"out").exists())

    def test_incorrect_target_peptide(self):
        def corrupt(rows):
            rows[0]["target_peptide"] = "Z"*len(rows[0]["target_peptide"])
            return rows
        src = self.modified_source(corrupt)
        with self.assertRaisesRegex(ValueError,"Peptide sequence mismatch"):
            reg.run(src,self.path/"out")

    def test_invalid_coordinates(self):
        def corrupt(rows):
            rows[0]["target_start"] = "0"
            return rows
        with self.assertRaisesRegex(ValueError,"outside bounds"):
            reg.run(self.modified_source(corrupt),self.path/"out")

    def test_fasta_checksum_and_relocation(self):
        other = self.path/"copy.fa"
        other.write_bytes(self.fasta.read_bytes())
        reg.run(self.source,self.path/"correct",other)
        other.write_text(">wrong\nAAAA\n")
        with self.assertRaisesRegex(ValueError,"FASTA checksum mismatch"):
            reg.run(self.source,self.path/"wrong",other)

    def test_hit_checksum(self):
        src = self.modified_source(lambda rows: list(reversed(rows)),update_hash=False)
        with self.assertRaisesRegex(ValueError,"Hit table checksum mismatch"):
            reg.run(src,self.path/"out")

    def test_empty_scan(self):
        fasta = self.path/"empty.fa"
        fasta.write_text(">ambiguous\nXXXX\n")
        src, out = self.path/"empty_scan", self.path/"out"
        subprocess.run([sys.executable, str(ROOT/"epitope_scanner.py"),"scan",
                        "--fasta",str(fasta),"--outdir",str(src),"--threads","1",
                        "--shuffles","0"],check=True,capture_output=True,text=True)
        m = reg.run(src,out)
        self.assertEqual(m["register_count"],0)
        self.assertEqual(read_table(out/"register_summary.tsv"),[])
        self.assertEqual(read_table(out/"register_residues.tsv"),[])

    def test_cli_no_overwrite(self):
        out = self.path/"out"
        cmd = [sys.executable,str(ROOT/"epic_registers.py"),"--run-dir",str(self.source),
               "--outdir",str(out)]
        subprocess.run(cmd,check=True,capture_output=True,text=True)
        before = (out/"register_summary.tsv").read_bytes()
        p = subprocess.run(cmd,capture_output=True,text=True)
        self.assertNotEqual(p.returncode,0)
        self.assertIn("already exists",p.stderr)
        self.assertEqual(before,(out/"register_summary.tsv").read_bytes())


if __name__ == "__main__":
    unittest.main(verbosity=2)

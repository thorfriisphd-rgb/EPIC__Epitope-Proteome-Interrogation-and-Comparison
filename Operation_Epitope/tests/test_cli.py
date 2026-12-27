"""End-to-end CLI reproducibility and output-integrity tests."""
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "epitope_scanner.py"
FIXTURE = ROOT / "tests" / "synthetic_proteome.faa"
EXPECTED = ROOT / "tests" / "expected_hits.tsv"

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

class TestCLI(unittest.TestCase):
    def test_full_run(self):
        import numba
        with tempfile.TemporaryDirectory() as d:
            d = Path(d)
            outputs = []
            for i,threads in enumerate([1,min(4,numba.config.NUMBA_NUM_THREADS)]):
                out=d/f"run{i}"
                command=[sys.executable,str(SCRIPT),"scan","--fasta",str(FIXTURE),
                         "--threads",str(threads),"--shuffles","3","--seed","42",
                         "--top-per-length","10000","--outdir",str(out)]
                subprocess.run(command,check=True,capture_output=True,text=True)
                outputs.append(out)
                metadata=json.loads((out/"run_metadata.json").read_text())
                self.assertEqual(metadata["fasta_sha256"],digest(FIXTURE))
                self.assertEqual(metadata["script_sha256"],digest(SCRIPT))
                self.assertEqual(metadata["protein_count"],10)
                self.assertEqual(metadata["noncanonical_residue_count"],1)
                for fn,sha in metadata["scientific_output_sha256"].items():
                    self.assertEqual(digest(out/fn),sha)
                with (out/"epitope_hits.tsv").open() as fh:
                    hits=list(csv.DictReader(fh,delimiter="\t"))
                with EXPECTED.open() as fh:
                    expected=list(csv.DictReader(fh,delimiter="\t"))
                for exp in expected:
                    self.assertTrue(any(all(h[k]==v for k,v in exp.items()) for h in hits),exp)
                self.assertFalse(any(h["protein_id"] in ("short","boundary_left","boundary_right")
                                     for h in hits))
                self.assertTrue(all("X" not in h["target_peptide"] for h in hits))
                self.assertTrue(all(float(h["p_identity"])>=0.25 for h in hits))
                self.assertEqual([int(h["display_rank"]) for h in hits],list(range(1,len(hits)+1)))
                # Existing outputs are not silently overwritten.
                collision=subprocess.run(command,capture_output=True,text=True)
                self.assertNotEqual(collision.returncode,0)
                self.assertIn("already exists",collision.stderr)
            self.assertEqual(sorted(p.name for p in outputs[0].glob("*.tsv")),
                             sorted(p.name for p in outputs[1].glob("*.tsv")))
            for p in outputs[0].glob("*.tsv"):
                self.assertEqual(p.read_bytes(),(outputs[1]/p.name).read_bytes(),p.name)

    def test_no_valid_windows_zero_shuffles(self):
        with tempfile.TemporaryDirectory() as d:
            d=Path(d)
            fasta=d/"empty_windows.faa"
            fasta.write_text(">short\nAA\n>ambiguous\nXXXXXX\n")
            out=d/"results"
            subprocess.run([sys.executable,str(SCRIPT),"scan","--fasta",str(fasta),
                            "--outdir",str(out),"--threads","1","--shuffles","0"],
                            check=True,capture_output=True,text=True)
            metadata=json.loads((out/"run_metadata.json").read_text())
            self.assertEqual(metadata["valid_comparisons"],0)
            self.assertEqual(metadata["retained_alignments"],0)
            with (out/"epitope_hits.tsv").open() as f:
                self.assertEqual(len(list(csv.DictReader(f,delimiter="\t"))),0)

if __name__=="__main__":
    unittest.main(verbosity=2)

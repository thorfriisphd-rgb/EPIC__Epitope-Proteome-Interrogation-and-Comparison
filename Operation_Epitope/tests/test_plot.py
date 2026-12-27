"""Dependency-free tests for EPIC comparative plotting."""
import csv
import hashlib
import json
from pathlib import Path
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
import epic_plot as plot


def write_tsv(path, rows):
    with path.open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def make_run(directory, record=3, query="ARNDC", offset=2, label="synthetic", K=1000):
    """Explicit synthetic fixture: five positions, four covered, four exact."""
    directory.mkdir()
    if query not in ("ARNDC","ARNDA"):
        raise ValueError("Unexpected test fixture query")
    target=query[:3]+"E"+query[4]
    scores=[4,5,6,2,9 if query[-1]=="C" else 4]
    supports=[1,2,2,1,0]
    summary={"protein_record":str(record),"protein_id":"candidate","register_offset":str(offset),
             "protein_length":"10","immunogen_length":"5","immunogen_sequence":query,
             "register_target_sequence":target,"register_pattern":"|||+|","coverage_mask":"11110",
             "available_positions":"5","scorable_positions":"5","covered_positions":"4",
             "full_identity_count":"4","full_blosum62_sum":str(sum(scores)),"full_lcim":"3",
             "retained_windows":"2","window_support_fraction":"1.0"}
    residues=[]
    for i,(q,t,score,support) in enumerate(zip(query,target,scores,supports),1):
        residues.append({"protein_record":str(record),"protein_id":"candidate",
                         "register_offset":str(offset),"immunogen_position":str(i),
                         "target_position":str(i+offset),"immunogen_aa":q,"target_aa":t,
                         "status":"canonical","covered":str(int(support>0)),
                         "window_support":str(support),"identity_retention_support":str(support),
                         "blosum62_retention_support":str(support),"lcim_retention_support":"0",
                         "exact_match":str(int(q==t)),"blosum62":str(score),"positive":"1",
                         "pattern":"|" if q==t else "+"})
    write_tsv(directory/plot.TABLES[0],[summary])
    write_tsv(directory/plot.TABLES[1],residues)
    m={"register_version":"0.2.0","coordinate_system":"1-based inclusive; protein_record is FASTA order",
       "immunogen":query,"register_count":1,"residue_rows":5,"register_script_sha256":"fixture",
       "matrix_sha256":"matrix-fixture","source_window_lengths":[2,4],
       "source_top_per_length_per_metric":K,"dataset_label":label,
       "scientific_output_sha256":{n:hashlib.sha256((directory/n).read_bytes()).hexdigest() for n in plot.TABLES}}
    (directory/"register_metadata.json").write_text(json.dumps(m))
    return m


def panel_row(run, record=3, offset=2, label="Synthetic <A> & B"):
    return dict(zip(plot.PANEL_FIELDS,(run,record,"candidate",offset,label)))


class TestPlot(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name)
        self.run_dir=self.root/"run"
        self.meta=make_run(self.run_dir)
        self.panel=self.root/"panel.tsv"
        write_tsv(self.panel,[panel_row("run")])

    def test_plot_and_determinism(self):
        a,b=self.root/"one",self.root/"two"
        self.assertEqual(plot.run(self.panel,a),1)
        self.assertEqual(plot.run(self.panel,b),1)
        for fn in ("register_plot.svg","panel_summary.tsv","plot_metadata.json"):
            self.assertEqual((a/fn).read_bytes(),(b/fn).read_bytes())
        tree=ET.parse(a/"register_plot.svg")
        self.assertTrue(any("Synthetic <A> & B" in (x.text or "") for x in tree.iter()))
        meta=json.loads((a/"plot_metadata.json").read_text())
        self.assertEqual(meta["common_window_support_scale_max"],2)
        for fn,digest in meta["scientific_output_sha256"].items():
            self.assertEqual(hashlib.sha256((a/fn).read_bytes()).hexdigest(),digest)

    def test_output_collision(self):
        out=self.root/"out"
        plot.run(self.panel,out)
        with self.assertRaisesRegex(ValueError,"already exists"):
            plot.run(self.panel,out)

    def test_checksum(self):
        with (self.run_dir/plot.TABLES[1]).open("a") as f:
            f.write("tamper\n")
        with self.assertRaisesRegex(ValueError,"Checksum mismatch"):
            plot.run(self.panel,self.root/"out")
        self.assertFalse((self.root/"out").exists())

    def test_missing_register(self):
        write_tsv(self.panel,[panel_row("run",offset=99)])
        with self.assertRaisesRegex(ValueError,"not found"):
            plot.run(self.panel,self.root/"out")

    def test_duplicate_panel(self):
        write_tsv(self.panel,[panel_row("run"),panel_row("run",label="Second")])
        with self.assertRaisesRegex(ValueError,"Duplicate panel"):
            plot.run(self.panel,self.root/"out")

    def test_id_mismatch(self):
        row=panel_row("run")
        row["protein_id"]="other"
        write_tsv(self.panel,[row])
        with self.assertRaisesRegex(ValueError,"protein ID"):
            plot.run(self.panel,self.root/"out")

    def test_mixed_immunogens(self):
        make_run(self.root/"run2",query="ARNDA")
        write_tsv(self.panel,[panel_row("run"),panel_row("run2")])
        with self.assertRaisesRegex(ValueError,"identical immunogens"):
            plot.run(self.panel,self.root/"out")

    def test_mixed_retention(self):
        make_run(self.root/"run2",K=500)
        write_tsv(self.panel,[panel_row("run"),panel_row("run2")])
        with self.assertRaisesRegex(ValueError,"retention K"):
            plot.run(self.panel,self.root/"out")

    def test_residue_inconsistency(self):
        f=self.run_dir/plot.TABLES[1]
        rows=list(plot.rows(f.read_bytes()))
        rows[0]["target_position"]="9"
        write_tsv(f,rows)
        self.meta["scientific_output_sha256"][f.name]=plot.sha256(f.read_bytes())
        (self.run_dir/"register_metadata.json").write_text(json.dumps(self.meta))
        with self.assertRaisesRegex(ValueError,"Incorrect target coordinate"):
            plot.run(self.panel,self.root/"out")


if __name__=="__main__":
    unittest.main()

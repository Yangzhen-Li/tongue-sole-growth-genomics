"""Test IMP selection, allele keys, sample order, missing calls and dosage denominators."""
import csv
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

SCRIPT = Path(__file__).resolve().parents[1] / "genomic-prediction/imputation/accuracy.py"
HEADER = """##fileformat=VCFv4.2
##contig=<ID=1,length=500>
##INFO=<ID=IMP,Number=0,Type=Flag,Description="Imputed">
##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">
##INFO=<ID=DR2,Number=1,Type=Float,Description="Estimated dosage R2">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DS,Number=1,Type=Float,Description="Dosage">
#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT """
TRUTH = """a b c d
1 10 . A G . PASS AF=0.01 GT 0/0 0/1 1/1 ./.
1 20 . T G . PASS AF=0.90 GT 0/1 1/1 1/1 0/0
1 30 . G C . PASS AF=0.004 GT 0/0 0/0 0/0 0/0
1 40 . C A . PASS AF=0.20 GT 0/1 0/0 1/1 0/0"""
IMP = """d c b a
1 10 . A G . PASS AF=0.5;DR2=0.80;IMP GT:DS 0|1:1 1|1:2 1|0:1 0|0:0
1 20 . T G . PASS AF=0.6;DR2=1 GT:DS 0|0:0 1|1:2 1|1:2 0|1:1
1 30 . G C . PASS AF=0;DR2=0.2;IMP GT:DS 0|0:0 0|0:0 0|0:0 0|0:0
1 40 . C A . PASS AF=0.5;DR2=0.95;IMP GT:DS .|.:1 0|1:1 0|1:1 0|1:1"""


def vcf(path, records):
    head, columns = HEADER.rsplit("\n", 1)
    path.write_text(head + "\n" + (columns + records).replace(" ", "\t") + "\n")


class Validation(unittest.TestCase):
    def run_check(self, records, error=""):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            vcf(root/"truth.vcf", TRUTH)
            vcf(root/"imputed.vcf", records)
            proc = subprocess.run([sys.executable, SCRIPT, "imputed.vcf", "truth.vcf", "out"],
                                  text=True, capture_output=True, cwd=root)
            if error:
                self.assertNotEqual(proc.returncode, 0)
                self.assertIn(error, proc.stderr)
                self.assertFalse((root/"out/summary.tsv").exists())
                return
            self.assertEqual(proc.returncode, 0, proc.stderr)
            with (root/"out/summary.tsv").open() as f:
                return {x["stratum"]: x for x in csv.DictReader(f, delimiter="\t")}

    def test_metrics(self):
        rows = self.run_check(IMP)
        all_sites = rows["all"]
        for name, n in [("sites",3), ("pairs",10), ("matches",8), ("missing_truth",1),
                        ("dosage_pairs",11), ("estimable",1), ("monomorphic_truth",1),
                        ("constant_ds_variable_truth",1), ("dr2_ge_0.8",2), ("dr2_ge_0.95",1)]:
            self.assertEqual(int(all_sites[name]), n, name)
        self.assertAlmostEqual(float(all_sites["mean_site_r2"]), 1.)
        self.assertEqual(rows["maf_0.01"]["pairs"], "3")
        self.assertEqual(rows["dr2_0.95"]["pairs"], "3")

    def test_invalid_calls(self):
        self.run_check(IMP.replace("DR2=0.80", "DR2=1.1"), "invalid DR2")
        self.run_check(IMP.replace("0|1:1", "0|1:2.1", 1), "Bad dosage")
        self.run_check(IMP.replace("10 . A G", "10 . A A"), "unique, ordered")

    def test_identity(self):
        self.run_check(IMP.replace("d c b a", "d c b x"), "sample IDs")
        self.run_check(IMP.replace("10 . A G", "10 . G A"), "REF/ALT mismatch")
        self.run_check(IMP + "\n" + IMP.splitlines()[-1], "unique, ordered")


if __name__ == "__main__":
    unittest.main()

#!/usr/bin/env python3
"""Run a small two-platform example on invented genotypes."""
from pathlib import Path
import csv
import random
import subprocess
import sys

rng = random.Random(41)
base = Path(__file__).resolve().parents[1] / "genomic-prediction" / "imputation"
out = Path(sys.argv[1]).resolve()
out.mkdir(parents=True)
high = [f"fish{i}" for i in range(48)]
dual = high[:12]
target = [f"fish{i}" for i in range(48, 60)]
low = dual + target
for name, names in [("validation", dual), ("direct", high[:36]), ("targets", target), ("parents", high[36:])]:
    (out / name).write_text("\n".join(names) + "\n")
for name, names in [("wgs", high), ("capture", low)]:
    with (out / (name + ".vcf")).open("w") as stream:
        print('##fileformat=VCFv4.2', '##contig=<ID=1,length=1000000>',
              '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">', sep="\n", file=stream)
        print("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT", *names, sep="\t", file=stream)
        # Reuse the same alleles across assays, retaining every third position on the capture panel.
        rng.seed(41)
        for j in range(1, 601):
            gt = {i: rng.choice(["0/0", "1/0", "0/1", "1/1"]) for i in high + target}
            if name == "wgs" or j % 3 == 0:
                print("1", 1000*j, ".", "A", "G", ".", "PASS", ".", "GT",
                      *(gt[i] for i in names), sep="\t", file=stream)


def panels(step, *args, fail=False):
    cmd = [sys.executable, base / "panels.py", step, *args]
    if step != "split":
        cmd.extend(["--autosomes", "1", "--threads", "1"])
    result = subprocess.run(cmd, cwd=out, stderr=subprocess.PIPE if fail else None, text=True)
    if fail and result.returncode and "Overlap between reference and target" in result.stderr:
        return
    if fail or result.returncode:
        raise RuntimeError(f"Unexpected status {result.returncode} from {step}")


panels("qc", "--wgs", "wgs.vcf", "--capture", "capture.vcf", "--out", "qc")
panels("split", "--wgs", "qc/wgs.vcf.gz", "--capture", "qc/capture.vcf.gz",
       "--validation", "validation", "--targets", "targets", "--direct", "direct", "--out", "sets")
print("Testing rejection of overlapping reference and target", flush=True)
panels("impute", "--reference", "qc/wgs.vcf.gz", "--target", "sets/validation.vcf.gz", "--out", "overlap", fail=True)
panels("impute", "--reference", "sets/reference.vcf.gz", "--target", "sets/validation.vcf.gz", "--out", "val")
panels("impute", "--reference", "qc/wgs.vcf.gz", "--target", "sets/targets.vcf.gz", "--out", "prod")
panels("build", "--imputed", "prod/imputed.vcf.gz", "--targets", "sets/targets.vcf.gz",
       "--direct", "sets/direct.vcf.gz", "--out", "data", "--dr2", "0")
for prefix, count in [("full", 600), ("dr2", 600), ("scaffold", 200), ("gwas", 600)]:
    rows = (out / "data" / (prefix + ".bim")).read_text().splitlines()
    assert len(rows) == count and rows[0].split()[1].startswith("1:")
    assert len((out / "data" / (prefix + ".fam")).read_text().splitlines()) == 48
subprocess.run([sys.executable, base / "accuracy.py", "val/imputed.vcf.gz",
                "sets/truth.vcf.gz", "validation_stats"], cwd=out, check=True)
with (out / "validation_stats" / "summary.tsv").open() as src:
    overall = next(csv.DictReader(src, delimiter="\t"))
    assert int(overall["sites"]) == 400 and int(overall["pairs"]) == 4800
# Introduce missing WGS calls after QC to isolate the merged-panel filter.
import pysam
src = out / "sets/direct.vcf.gz"
changed = out / "incomplete.vcf.gz"
with pysam.VariantFile(str(src)) as f, pysam.VariantFile(str(changed), "wz", header=f.header) as w:
    for j, record in enumerate(f):
        if j == 0:
            for name in list(f.header.samples)[:4]:
                record.samples[name]["GT"] = (None, None)
        w.write(record)
pysam.tabix_index(str(changed), preset="vcf")
panels("build", "--imputed", "prod/imputed.vcf.gz", "--targets", "sets/targets.vcf.gz",
       "--direct", changed, "--out", "missingness", "--dr2", "0")
def marker_ids(label):
    return [v.split()[1] for v in (out / "missingness" / (label + ".bim")).read_text().splitlines()]
assert len(marker_ids("dr2")) == 600 and marker_ids("gwas") == marker_ids("dr2")[1:]
print("Panel, validation and merged-site missingness checks passed.")

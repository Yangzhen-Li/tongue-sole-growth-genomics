#!/usr/bin/env python3
"""Indirect GBLUP for a separate set of genotyped animals without phenotypes."""
import argparse
import csv
import math
from pathlib import Path
import os
import re
import subprocess


def run(*cmd):
    subprocess.run(list(map(str, cmd)), check=True)


def write(path, rows):
    with path.open("w") as f:
        for row in rows:
            print(*row, sep="\t", file=f)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("bfile", help="PLINK 1 prefix including training and target animals")
    p.add_argument("cohort", help="Tab-separated training FID, IID, Sex and BW")
    p.add_argument("targets", type=Path, help="One target IID per line")
    p.add_argument("out", type=Path)
    p.add_argument("--threads", type=int, default=2)
    a = p.parse_args()
    if a.threads < 1:
        p.error("Require a positive thread count")
    fam = [line.split() for line in Path(a.bfile + ".fam").read_text().splitlines()]
    if not fam or any(len(r) != 6 for r in fam):
        p.error("Expect a six-field PLINK FAM file")
    gt = [row[:2] for row in fam]
    fid = {iid: family for family, iid in gt}
    if len(fid) != len(gt):
        p.error("IID must be unique")
    with open(a.cohort) as f:
        records = csv.DictReader(f, delimiter="\t")
        fields = records.fieldnames or []
        if len(fields) != len(set(fields)) or not {"FID","IID","Sex","BW"}.issubset(fields):
            p.error("Expect unique columns including FID, IID, Sex and BW")
        train = list(records)
        if any(None in r or any(not r[k] for k in ("FID","IID","Sex","BW")) for r in train):
            p.error("Malformed row in training file")
    targets = a.targets.read_text().splitlines()
    train_ids = {x["IID"] for x in train}
    if (not targets or not train or len(train_ids) != len(train) or train_ids.intersection(targets)
            or not set(targets) <= set(fid) or len(set(targets)) != len(targets)):
        p.error("Require unique, nonoverlapping training and target IDs with genotypes")
    if any(fid.get(x["IID"]) != x["FID"] or not math.isfinite(float(x["BW"])) or
           float(x["BW"]) <= 0 or x["Sex"] not in ("1","2") for x in train):
        p.error("Check training FID, IID, BW and Sex")
    d = a.out
    d.mkdir(parents=True)
    for col in ["BW", "Sex"]:
        write(d / col, [(r["FID"], r["IID"], r[col]) for r in train])
    # Estimate structure in the combined panel. The phenotype file has training animals only.
    plink = [os.getenv("PLINK", "plink"), "--bfile", a.bfile, "--threads", a.threads,
             "--memory", os.getenv("PLINK_MEMORY_MB", "2048")]
    gcta = [os.getenv("GCTA", "gcta64"), "--thread-num", a.threads]
    run(*plink, "--indep-pairwise", 200, 50, .2, "--out", d / "ld")
    run(*plink, "--extract", d / "ld.prune.in", "--pca", 5, "--out", d / "pc")
    run(*gcta, "--bfile", a.bfile, "--make-grm-gz", "--out", d / "rel")
    run(*gcta, "--grm-gz", d / "rel", "--pheno", d / "BW", "--covar", d / "Sex",
        "--qcovar", d / "pc.eigenvec", "--reml", "--reml-pred-rand", "--out", d / "bw")
    blup = d / "bw.indi.blp"
    # Check the fitted model before exporting SNP effects.
    log = (d / "bw.log").read_text().split("Calculating the logLikelihood for the reduced model")[0]
    if "Log-likelihood ratio converged" not in log:
        raise ValueError("Check convergence of the full GCTA REML model")
    fit_ids = set()
    for line in blup.read_text().splitlines():
        row = line.split()
        if (len(row) < 3 or fid.get(row[1]) != row[0] or row[1] in fit_ids
                or not all(math.isfinite(float(x)) for x in row[2:])):
            raise ValueError("Invalid animal or prediction in REML output")
        fit_ids.add(row[1])
    if fit_ids != train_ids:
        raise ValueError("REML sample mismatch")
    run(*gcta, "--bfile", a.bfile, "--blup-snp", blup, "--out", d / "effects")
    run(*plink, "--score", d / "effects.snp.blp", 1, 2, 3, "sum", "--out", d / "pred")
    with open(a.bfile + ".bim") as f:
        n = sum(1 for _ in f)
    match = re.search(r"([0-9]+) valid predictors loaded", (d / "pred.log").read_text())
    if match is None or int(match[1]) != n:
        raise ValueError("Check number of SNP effects loaded by PLINK")
    with (d / "pred.profile").open() as f:
        header = next(f).split()
        scores = {}
        for line in f:
            fields = line.split()
            if len(fields) != len(header):
                raise ValueError("Malformed profile row")
            row = dict(zip(header, fields))
            iid = row["IID"]
            if iid in scores or fid.get(iid) != row["FID"]:
                raise ValueError("Inconsistent sample in PLINK profile")
            if iid in targets and int(row["CNT"]) == 0:
                raise ValueError("Target has no observed predictor genotypes")
            scores[iid] = float(row["SCORESUM"])
    if set(scores) != set(fid) or not all(map(math.isfinite, scores.values())):
        raise ValueError("Missing or non-finite prediction")
    write(d / "scores.tsv", [("IID","GEBV")] + [(i,scores[i]) for i in targets])


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Convert GFF3 gene coordinates into a fastBAT list and positional candidates."""
import argparse
import csv
import gzip
from pathlib import Path
from urllib.parse import unquote

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("gff", type=Path)
p.add_argument("chromosomes", help="Tab-separated GFF3 sequence ID and PLINK chromosome, no header")
p.add_argument("out", type=Path)
p.add_argument("--interval", nargs=3, type=int, metavar=("CHR", "START", "END"))
a = p.parse_args()
rename = {}
with open(a.chromosomes) as mapping:
    for src, dest in csv.reader(mapping,delimiter="\t"):
        if src in rename or int(dest) in rename.values() or int(dest)<=0:
            p.error("Use a one-to-one map to positive autosome numbers")
        rename[src] = int(dest)
rows, observed, seen = [], set(), set()
opener = gzip.open if a.gff.suffix == ".gz" else open
with opener(a.gff, "rt") as f:
    for line in f:
        if line.startswith("##FASTA"):
            break
        if line.startswith("#") or not line.strip():
            continue
        seq, _, feature, start, end, _, strand, _, attributes = line.rstrip("\n").split("\t")
        if feature != "gene" or seq not in rename:
            continue
        meta = dict(item.split("=",1) for item in attributes.split(";") if "=" in item)
        gene = unquote(meta.get("ID",""))
        if not gene or gene in seen or gene.split()!=[gene] or int(start)<1 or int(start)>int(end):
            p.error("Invalid interval or missing/duplicate gene ID: " + gene)
        seen.add(gene)
        observed.add(seq)
        rows.append((rename[seq], int(start), int(end), gene))
if not rows or set(rename)!=observed:
    p.error("No gene records for one or more mapped chromosomes")
if a.interval:
    chrom, start, end = a.interval
    if chrom not in rename.values() or not 1<=start<=end:
        p.error("Invalid 1-based interval")
a.out.mkdir(parents=True)
with (a.out / "genes.txt").open("w") as f:
    for row in sorted(rows):
        print(*row,sep="\t",file=f)
if a.interval:
    with (a.out / "candidates.txt").open("w") as f:
        for c, x, y, gene in sorted(rows):
            if c==chrom and x<=end and y>=start:
                print(gene,file=f)

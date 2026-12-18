#!/usr/bin/env python3
"""Select evenly spaced ranks from each chromosome after LD pruning."""
import argparse
from pathlib import Path


def choose(bim, count, autosomes):
    by_chr = {i: [] for i in range(1, autosomes + 1)}
    seen = set()
    last = (0, 0)
    with bim.open() as src:
        for i, line in enumerate(src, 1):
            chrom, snp, cm, pos, a1, a2 = line.split()
            chrom, pos = int(chrom), int(pos)
            if chrom not in by_chr or pos <= 0 or (chrom, pos) < last:
                raise ValueError(f"Invalid chromosome or unsorted marker at BIM line {i}")
            if snp == "." or snp in seen or a1 == a2:
                raise ValueError(f"Missing ID, repeated marker or identical alleles at BIM line {i}")
            seen.add(snp)
            last = (chrom, pos)
            by_chr[chrom].append(snp)
    result = []
    for chrom, ids in by_chr.items():
        if len(ids) < count:
            raise ValueError(f"Chromosome {chrom} has only {len(ids)} markers, need {count}")
        # Include both endpoints and take the lower rank at fractional indices.
        result.extend(ids[i * (len(ids) - 1) // (count - 1)] for i in range(count))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bim", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--per-chromosome", type=int, default=1000)
    parser.add_argument("--autosomes", type=int, default=20)
    args = parser.parse_args()
    if args.per_chromosome < 2 or args.autosomes < 1:
        parser.error("Request at least two markers per chromosome and at least one chromosome")
    selected = choose(args.bim, args.per_chromosome, args.autosomes)
    with args.output.open("x") as out:
        out.write("\n".join(selected) + "\n")
    print(f"Selected {len(selected)} markers in {args.autosomes} chromosomes")

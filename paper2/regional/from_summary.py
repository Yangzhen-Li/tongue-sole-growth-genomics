#!/usr/bin/env python3
"""Select pooled GWAS hits and extract genotypes from the shared growth dataset."""
import argparse
import csv
import gzip
from itertools import zip_longest
import math
from pathlib import Path
import subprocess
import tempfile


def select(ids, bw, bl, m):
    expected = b"Chr SNP bp A1 A2 Freq b se p".split()
    if m < 1 or any(next(f, b"").split() != expected for f in (bw, bl)):
        raise ValueError("Check the marker count and the two GCTA headers")
    best = [(math.inf, None), (math.inf, None)]
    hits = []
    seen = set()
    n = 0
    for n, group in enumerate(zip_longest(ids, bw, bl), 1):
        if None in group:
            raise ValueError("Unequal numbers of SNPs in lists and summaries")
        marker = group[0].strip()
        x, y = [line.split() for line in group[1:]]
        if len(x) != 9 or len(y) != 9 or x[:5] != y[:5] or x[1] != marker:
            raise ValueError(f"Marker, order or allele mismatch at data row {n}")
        p = float(x[-1]), float(y[-1])
        if not all(0 <= v <= 1 for v in p):
            raise ValueError(f"Invalid P value at data row {n}")
        for i, v in enumerate(p):
            if v < best[i][0]:
                best[i] = v, marker
        if min(p) < 1 / m:
            fields = marker.split(b":")
            if (marker in seen or len(fields) != 4 or fields[:2] != [x[0], x[2]]
                    or set(fields[2:]) != set(x[3:5]) or x[3] == x[4]):
                raise ValueError(f"Invalid selected SNP at data row {n}")
            seen.add(marker)
            hits.append((marker, x[0], x[2], x[3], x[4], x[-1], y[-1]))
    if n != m or not hits:
        raise ValueError("Check the variant count. At least one pooled P must be below 1/M.")
    for hit in hits:
        yield [v.decode() for v in hit] + [int(hit[0] == marker) for _, marker in best]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path, help="Directory containing 01_Genotype and 05_GWAS_summary")
    parser.add_argument("out", type=Path)
    parser.add_argument("--autosomes", type=int, default=20)
    args = parser.parse_args()
    if args.out.exists() or args.autosomes < 1:
        parser.error("Use a new output directory and a positive autosome count")
    geno = args.data / "01_Genotype"
    stats = args.data / "05_GWAS_summary"
    snps = geno / "GWAS_SNP_list.txt.gz"
    with gzip.open(snps) as ids:
        m = sum(1 for _ in ids)
    with gzip.open(snps) as ids, gzip.open(stats / "GWAS_BW.tsv.gz") as bw, gzip.open(stats / "GWAS_BL.tsv.gz") as bl:
        hits = list(select(ids, bw, bl, m))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.out.parent) as tmp:
        work = Path(tmp) / "selected"
        work.mkdir()
        with (work / "discovery.tsv").open("w", newline="") as f:
            writer = csv.writer(f, delimiter="\t", lineterminator="\n")
            writer.writerow("SNP Chr bp A1 A2 P_BW P_BL Lead_BW Lead_BL".split())
            writer.writerows(hits)
        ids = work / "selected.txt"
        ids.write_text("".join(h[0] + "\n" for h in hits))
        subprocess.run(["plink2", "--bfile", geno / "Sole_growth_1222", "--chr-set", str(args.autosomes),
                        "--extract", ids, "--export", "Av", "--threads", "1", "--out", work / "selected"], check=True)
        with (work / "selected.traw").open() as f:
            next(f)
            observed = [row.split()[1] for row in f]
        if sorted(observed) != sorted(h[0] for h in hits):
            raise ValueError("Selected genotypes do not match the pooled hits")
        work.rename(args.out)
    print(f"Selected {len(hits)} distinct markers across both traits from {m} SNPs")


if __name__ == "__main__":
    main()

"""Small end-to-end example with four simulated chromosomes and two lead SNPs."""
import argparse
import csv
import random
import subprocess
from pathlib import Path


def simulate(folder):
    rng = random.Random(7)
    n = 240
    samples = [f"{i+1:04d}" for i in range(n)]
    weight = [0.] * n
    length = [0.] * n
    with (folder / "panel.vcf").open("w") as vcf, (folder / "genes.txt").open("w") as genes:
        print("##fileformat=VCFv4.2", file=vcf)
        print('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">', file=vcf)
        print("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT",
              *samples, sep="\t", file=vcf)
        for chrom in range(1, 5):
            print(chrom, 1700000, 1850000, f"g{chrom}", sep="\t", file=genes)
            for j in range(1, 137):
                p = rng.uniform(.2, .4)
                x = [int(rng.random() < p) + int(rng.random() < p) for _ in samples]
                a, b = rng.gauss(0, .14), rng.gauss(0, .14)
                if chrom == 2 and j == 80:
                    a, b = 1.5, .15
                if chrom == 2 and j == 90:
                    a, b = .05, 1.5
                weight = [y + a * k for y, k in zip(weight, x)]
                length = [y + b * k for y, k in zip(length, x)]
                gt = [["0/0", "0/1", "1/1"][k] if rng.random() > .01 else "./." for k in x]
                pos = j * 20000
                print(chrom, pos, f"{chrom}:{pos}:A:G", "A", "G", ".", "PASS", ".", "GT",
                      *gt, sep="\t", file=vcf)
    with (folder / "cohort.tsv").open("w") as meta:
        print("FID", "IID", "Sex", "Platform", "BW", "BL", sep="\t", file=meta)
        # Reverse the phenotype order and leave five individuals out of the GWAS.
        for i in reversed(range(n - 5)):
            print(samples[i], samples[i], i % 2 + 1, int(i % 4 > 1) + 1,
                  50 + weight[i] + rng.gauss(0, 1.45), 30 + length[i] + rng.gauss(0, 1.45),
                  sep="\t", file=meta)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="new output directory")
    folder = parser.parse_args().folder
    folder.mkdir(parents=True)
    simulate(folder)
    panel = folder / "panel"
    out = folder / "pooled"
    subprocess.run(["plink", "--double-id", "--vcf", panel.with_suffix(".vcf"),
                    "--make-bed", "--out", panel, "--threads", "1"], check=True)
    for stage, *extra in [
        ("scan", folder / "cohort.tsv"), ("cojo",), ("genes", folder / "genes.txt"),
        ("meff",), ("region", "2", "1450000", "1950000", "2:1600000:A:G", "2:1800000:A:G")
    ]:
        subprocess.run(["bash", "run.sh", stage, panel, out, *extra], check=True)
    with (out / "hit_counts.tsv").open() as table:
        scan = list(csv.DictReader(table, delimiter="\t"))
    assert [r["Trait"] for r in scan] == ["BW", "BL"]
    assert all(r["Samples"] == "235" and r["Tested"] == "544" for r in scan)
    for trait in ("BW", "BL"):
        with (out / "chr2" / f"{trait}.pip.tsv").open() as table:
            assert len(list(csv.DictReader(table, delimiter="\t"))) == 25
    print(f"Completed two simulated scans. See {out / 'hit_counts.tsv'}")


if __name__ == "__main__":
    main()

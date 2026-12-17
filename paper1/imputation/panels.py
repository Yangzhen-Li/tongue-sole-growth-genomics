#!/usr/bin/env python3
"""Build autosomal panels, impute by chromosome and prepare analysis genotypes."""
import argparse
import os
from pathlib import Path
import subprocess as sp
from tempfile import TemporaryDirectory


def run(*args):
    sp.run(list(map(str, args)), check=True)


def pipe(left, right):
    with sp.Popen(left, stdout=sp.PIPE) as proc:
        try:
            sp.run(right, stdin=proc.stdout, check=True)
        finally:
            proc.stdout.close()
        if proc.wait():
            raise RuntimeError(f"Producer failed: {left}")


def ids(path):
    lines = Path(path).read_text().splitlines()
    if not lines or any(len(x.split()) != 1 for x in lines):
        raise ValueError(f"Expected one IID per line in {path}")
    result = [x.strip() for x in lines]
    if len(set(result)) != len(result):
        raise ValueError(f"Duplicate sample in {path}")
    return result


def samples(vcf):
    names = sp.check_output(["bcftools", "query", "-l", vcf], text=True).splitlines()
    if not names or len(names) != len(set(names)) or any(len(i.split()) != 1 for i in names):
        raise ValueError(f"Missing or duplicate sample names in {vcf}")
    return names


def write_ids(path, names):
    if not names:
        raise ValueError(f"No samples for {path}")
    path.write_text("".join(x + "\n" for x in names))
    return path


def index(vcf):
    run("bcftools", "index", "-t", vcf)


def plink(src, dest, *options):
    run("plink2", "--vcf", src, "--double-id", "--chr-set", cfg.autosomes, "no-x", "no-y", "no-xy", "no-mt",
        "--autosome", "--snps-only", "just-acgt", "--max-alleles", "2",
        "--set-all-var-ids", "@:#:$r:$a", "--threads", cfg.threads,
        "--memory", os.environ.get("PLINK_MEMORY_MB", "2048"), *options, "--out", dest)


def qc():
    for dataset, filters in [("wgs", ["--mind", "0.10", "--geno", "0.02"]),
                             ("capture", ["--geno", "0.05"])]:
        prefix = cfg.out / dataset
        plink(getattr(cfg, dataset), prefix, "--maf", "0.01", *filters,
              "--export", "vcf", "bgz", "id-paste=iid")
        index(str(prefix) + ".vcf.gz")


def subset(src, names, prefix):
    keep = write_ids(cfg.out / (prefix + ".ids"), names)
    dest = cfg.out / (prefix + ".vcf.gz")
    run("bcftools", "view", "-S", keep, "-Oz", "-o", dest, src)
    index(dest)
    if samples(dest) != names:
        raise ValueError(f"Unexpected samples in {prefix}")


def split():
    wgs, low = samples(cfg.wgs), samples(cfg.capture)
    set_wgs = set(wgs)
    dual = set(low) & set_wgs
    valid = set(ids(cfg.validation))
    direct = ids(cfg.direct)
    targets = ids(cfg.targets)
    if not valid <= dual or not valid <= set(direct):
        raise ValueError("All validation samples must have both assays and be in the WGS offspring list")
    if not set(direct) <= set_wgs or not set(targets) <= set(low) or set(targets) & set_wgs:
        raise ValueError("Production targets must be capture-only and direct offspring must have WGS")
    subset(cfg.wgs, [s for s in wgs if s not in valid], "reference")
    subset(cfg.wgs, direct, "direct")
    subset(cfg.capture, targets, "targets")
    subset(cfg.capture, sorted(valid), "validation")
    # Calculate AF before subsetting so the MAF strata refer to the full WGS panel.
    dest = cfg.out / "truth.vcf.gz"
    pipe(["bcftools", "+fill-tags", cfg.wgs, "-Ou", "--", "-t", "AF"],
         ["bcftools", "view", "-I", "-S", cfg.out / "validation.ids", "-Oz", "-o", dest])
    index(dest)
    if samples(dest) != samples(cfg.out / "validation.vcf.gz"):
        raise ValueError("Validation assays have different samples")


def impute():
    names = samples(cfg.reference)
    if cfg.keep:
        names = ids(cfg.keep)
        if not set(names) <= set(samples(cfg.reference)):
            raise ValueError("Reference subset contains an unknown sample")
    if set(names) & set(samples(cfg.target)):
        raise ValueError("Overlap between reference and target")
    keep = write_ids(cfg.out / "reference.ids", names)
    jar = os.getenv("BEAGLE_JAR")
    beagle = ["java", "-Xmx" + os.getenv("JAVA_HEAP", "4g"), "-jar", jar] if jar else ["beagle"]
    parts = []
    for chrom in range(1, cfg.autosomes + 1):
        with TemporaryDirectory(dir=cfg.out) as tmp:
            ref, gt, phased = [Path(tmp) / x for x in ("ref.vcf.gz", "gt.vcf.gz", "phased")]
            run("bcftools", "view", "-r", chrom, "-S", keep, "-Oz", "-o", ref, cfg.reference)
            run("bcftools", "view", "-r", chrom, "-Oz", "-o", gt, cfg.target)
            out = cfg.out / f"chr{chrom}"
            run(*beagle, f"gt={ref}", f"out={phased}", "impute=false", f"nthreads={cfg.threads}")
            run(*beagle, f"gt={gt}", f"ref={phased}.vcf.gz", f"out={out}",
                "gp=true", f"nthreads={cfg.threads}")
            part = Path(str(out) + ".vcf.gz")
            # Beagle does not always write contig declarations. Recover them from its index.
            index(part)
            parts.append(part)
    dest = cfg.out / "imputed.vcf.gz"
    run("bcftools", "concat", "-Oz", "-o", dest, *parts)
    index(dest)
    if set(samples(dest)) != set(samples(cfg.target)):
        raise ValueError("Target sample mismatch")


def same_variants(first, second, tmp):
    # Keep an exact comparison independent of marker IDs and the VCF header.
    for i, path in enumerate([first, second]):
        with (tmp / str(i)).open("w") as stream:
            sp.run(["bcftools", "query", "-f", r"%CHROM\t%POS\t%REF\t%ALT\n", path],
                   stdout=stream, check=True)
    run("cmp", tmp / "0", tmp / "1")
    previous = (0, 0)
    with (tmp / "0").open() as rows:
        for line in rows:
            chrom, pos, ref, alt = line.split()
            key = (int(chrom), int(pos))
            if (key <= previous or min(key) < 1 or key[0] > cfg.autosomes
                    or ref not in set("ACGT") or alt not in set("ACGT") or ref == alt):
                raise ValueError(f"Expected sorted biallelic SNPs at unique positions: {line}")
            previous = key
    if previous == (0, 0):
        raise ValueError("No shared biallelic SNPs")


def intersect(src, other, dest):
    run("bcftools", "isec", "-n=2", "-w1", "-c", "none", "-Oz", "-o", dest, src, other)
    index(dest)


def merge(first, second, dest, tmp):
    if set(samples(first)) & set(samples(second)):
        raise ValueError("Cannot combine overlapping panels")
    same_variants(first, second, tmp)
    run("bcftools", "merge", "-m", "none", "-Oz", "-o", dest, first, second)
    index(dest)


def build():
    if set(samples(cfg.targets)) != set(samples(cfg.imputed)):
        raise ValueError("Direct target genotypes must match the imputed individuals")
    with TemporaryDirectory(dir=cfg.out) as folder:
        tmp = Path(folder)
        full = cfg.out / "full.vcf.gz"
        merge(cfg.imputed, cfg.direct, full, tmp)
        plink(full, cfg.out / "full", "--make-bed")
        # Evaluate Beagle quality on the target assay before adding WGS calls.
        passing = tmp / "passing.vcf.gz"
        observed = tmp / "observed.vcf.gz"
        filtered = tmp / "filtered.vcf.gz"
        run("bcftools", "view", "-i", f'INFO/DR2!="." && INFO/DR2>={cfg.dr2} && INFO/DR2<=1',
            "-Oz", "-o", passing, cfg.imputed)
        index(passing)
        intersect(cfg.direct, passing, observed)
        merge(passing, observed, filtered, tmp)
        plink(filtered, cfg.out / "dr2", "--make-bed")
        plink(filtered, cfg.out / "gwas", "--maf", cfg.maf, "--geno", cfg.geno, "--make-bed",
              "--export", "vcf", "bgz", "id-paste=iid")
        index(cfg.out / "gwas.vcf.gz")
        a, b, both = [tmp / (x + ".vcf.gz") for x in ("a", "b", "both")]
        intersect(cfg.targets, cfg.direct, a)
        intersect(cfg.direct, cfg.targets, b)
        merge(a, b, both, tmp)
        plink(both, cfg.out / "scaffold", "--maf", "0.01", "--geno", "0.05", "--make-bed")


def combine():
    with TemporaryDirectory(dir=cfg.out) as folder:
        tmp = Path(folder)
        target, merged = tmp / "targets.vcf.gz", tmp / "combined.vcf.gz"
        intersect(cfg.target, cfg.training, target)
        merge(cfg.training, target, merged, tmp)
        plink(merged, cfg.out / "combined", "--make-bed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="step", required=True)
    for action, inputs in [(qc, "wgs capture"), (split, "wgs capture validation direct targets"),
                           (impute, "reference target"), (build, "imputed direct targets"),
                           (combine, "training target")]:
        p = sub.add_parser(action.__name__, description=action.__doc__)
        p.set_defaults(run=action)
        for key in inputs.split():
            p.add_argument("--" + key, type=Path, required=True)
        p.add_argument("--out", type=Path, required=True)
        if action != split:
            p.add_argument("--autosomes", type=int, default=20)
            p.add_argument("--threads", type=int, default=2)
        if action == impute:
            p.add_argument("--keep", type=Path, help="Reference subset, one ID per line")
        if action == build:
            p.add_argument("--dr2", type=float, default=.8)
            p.add_argument("--maf", type=float, default=.01)
            p.add_argument("--geno", type=float, default=.05,
                           help="Maximum fraction of missing genotypes at a GWAS SNP")
    cfg = parser.parse_args()
    if min(getattr(cfg, "threads", 1), getattr(cfg, "autosomes", 1)) < 1:
        parser.error("Use a positive chromosome count and thread count")
    if cfg.step == "build" and not (0 <= cfg.dr2 <= 1 and 0 <= cfg.maf <= .5 and 0 <= cfg.geno <= 1):
        parser.error("DR2 and missingness must be in [0,1] and MAF in [0,0.5]")
    # Publish a complete directory only after every validation and processing step succeeds.
    destination = cfg.out
    if destination.exists() or destination.is_symlink():
        parser.error(f"Choose a new output directory: {destination}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".panels-", dir=destination.parent) as work:
        cfg.out = Path(work) / destination.name
        cfg.out.mkdir()
        cfg.run()
        cfg.out.rename(destination)

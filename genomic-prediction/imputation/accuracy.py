#!/usr/bin/env python3
"""Compare Beagle IMP sites with held-out WGS calls on the same allele scale."""
import argparse
from bisect import bisect_right
from collections import Counter
import csv
from math import ceil, isfinite
from pathlib import Path
import pysam

MAF = [0, .005, .01, .02, .05, .10, .20, .30]
DR2 = [0, .3, .5, .7, .8, .9, .95]


def scalar(value):
    if isinstance(value, tuple):
        if len(value) != 1:
            raise ValueError("Expected one value per biallelic site")
        return value[0]
    return value


def frac(a, b):
    return a/b if b else "NA"


def r2(stats):
    n, x, y, xx, yy, xy = (stats[k] for k in ("n", "x", "y", "xx", "yy", "xy"))
    vx, vy = n*xx - x*x, n*yy - y*y
    if n < 3 or vx <= 1e-9 or vy <= 1e-9:
        return None
    return min(1., (n*xy - x*y)**2/(vx*vy))


def gt(sample):
    pair = sample["GT"]
    if len(pair) != 2 or any(a not in (0, 1, None) for a in pair):
        raise ValueError("Expected diploid biallelic hard calls")
    return None if None in pair else sum(pair)


def sorted_snps(vcf):
    previous = (-1, -1)
    for rec in vcf:
        key = (int(rec.chrom), rec.pos)
        if (min(key) < 1 or key <= previous or len(set(rec.alleles)) != 2 or len(rec.alleles) != 2 or
                any(a not in {"A", "C", "G", "T"} for a in rec.alleles)):
            raise ValueError(f"Not a unique, ordered biallelic SNP at {key}")
        previous = key
        yield key, rec


def observe(record, truth, names, per_sample):
    z = Counter(sites=1)
    dr = scalar(record.info["DR2"])
    if dr is None or not 0 <= dr <= 1:
        raise ValueError(f"Missing or invalid DR2 at {record.chrom}:{record.pos}")
    dr = round(dr, 6)
    z["dr"] = dr
    for cutoff in (.8, .9, .95):
        z[cutoff] = int(dr >= cutoff)
    af = scalar(truth.info["AF"])
    if af is None or not 0 <= af <= 1:
        raise ValueError("Expected full WGS panel AF in truth file")
    target_af = scalar(record.info["AF"])
    if target_af is None or not 0 <= target_af <= 1:
        raise ValueError("Expected target INFO/AF from Beagle")
    z["af_boundary"] = int(target_af in (0, 1))
    z[("maf", round(10000*min(target_af,1-target_af)))] = 1
    for iid in names:
        ref_gt = gt(truth.samples[iid])
        im = record.samples[iid]
        call, ds = gt(im), scalar(im["DS"])
        if ds is not None and (not isfinite(ds) or not 0 <= ds <= 2):
            raise ValueError(f"Bad dosage for {iid}")
        if ref_gt is None:
            z["missing_truth"] += 1
            per_sample[iid]["missing_truth"] += 1
            continue
        z["truth_n"] += 1
        z["truth_alt"] += ref_gt
        if call is not None:
            for c in (z, per_sample[iid]):
                c["pairs"] += 1
                c["matches"] += int(call == ref_gt)
            z[("class", ref_gt)] += 1
            z[("match", ref_gt)] += int(call == ref_gt)
        if ds is None:
            continue
        z["n"] += 1
        z["x"] += ds
        z["y"] += ref_gt
        z["xx"] += ds*ds
        z["yy"] += ref_gt*ref_gt
        z["xy"] += ds*ref_gt
    site_r2 = r2(z)
    z["mono_truth"] = int(z["truth_n"]>=2 and z["truth_alt"] in (0, 2*z["truth_n"]))
    z["constant_ds"] = int(z["n"]*z["yy"] > z["y"]**2 and z["n"]*z["xx"] - z["x"]**2 <= 1e-9)
    if site_r2 is not None:
        z["estimable"] = 1
        z["sum_r2"] = site_r2
        z[int(site_r2*1000) + 1000] = 1
    z["sites_missing_truth"] = int(z["missing_truth"] > 0)
    return z, min(af, 1-af), dr


def scores(c):
    return dict(pairs=c["pairs"], matches=c["matches"], missing_truth=c["missing_truth"],
                concordance=frac(c["matches"], c["pairs"]))


def summarize(label, c):
    def quantile(q):
        if not c["estimable"]:
            return "NA"
        rank = ceil(q*c["estimable"])
        for i in range(1001):
            rank -= c[i + 1000]
            if rank <= 0:
                return i/1000
        raise RuntimeError("Incomplete dosage histogram")
    def maf_at(rank):
        for i in range(5001):
            rank -= c[("maf", i)]
            if rank <= 0:
                return i / 10000
        raise RuntimeError("Incomplete target MAF distribution")
    n = c["sites"]
    median_maf = (maf_at((n+1)//2)+maf_at(n//2+1))/2 if n else "NA"
    pooled = r2(c)
    stats = dict(stratum=label, sites=c["sites"], mean_dr2=frac(c["dr"], c["sites"]),
                 **scores(c), dosage_pairs=c["n"], pooled_r2=pooled if pooled is not None else "NA",
                 estimable=c["estimable"], nonestimable=c["sites"]-c["estimable"],
                 mean_site_r2=frac(c["sum_r2"], c["estimable"]), sites_missing_truth=c["sites_missing_truth"],
                 q25=quantile(.25), median=quantile(.5), q75=quantile(.75))
    stats.update(monomorphic_truth=c["mono_truth"],constant_ds_variable_truth=c["constant_ds"],
                 undefined_other=n-c["estimable"]-c["mono_truth"]-c["constant_ds"],
                 target_maf_median=median_maf, target_af_boundary_fraction=frac(c["af_boundary"],n),
                 discordant_per_site=frac(c["pairs"]-c["matches"],n))
    for cutoff in (.8, .9, .95):
        stats[f"dr2_ge_{cutoff}"] = c[cutoff]
    for g in range(3):
        stats[f"wgs{g}_pairs"] = c[("class", g)]
        stats[f"wgs{g}_matches"] = c[("match", g)]
    return stats


def write(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, rows[0].keys(), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def compare(args):
    with pysam.VariantFile(str(args.imputed)) as imp, pysam.VariantFile(str(args.truth)) as truth:
        names = list(imp.header.samples)
        if not names or len(set(names)) != len(names) or set(names) != set(truth.header.samples):
            raise ValueError("Expected identical sample IDs across assays")
        tally = {name: Counter() for name in names}
        bins = {label: Counter() for label in ["all"] + [f"maf_{x}" for x in MAF] + [f"dr2_{x}" for x in DR2]}
        source = sorted_snps(truth)
        k, t = next(source, (None, None))
        selected = []
        requested = Path(args.sites).read_text().splitlines() if args.sites else []
        keep = {line.strip() for line in requested}
        if args.sites and (not keep or len(keep) != len(requested) or any(len(x.split()) != 1 for x in keep)):
            raise ValueError("Expected a nonempty list of unique SNP IDs, one per line")
        for key, rec in sorted_snps(imp):
            if not rec.info.get("IMP", False):
                continue
            while k is not None and k < key:
                k, t = next(source, (None, None))
            if k != key or rec.alleles != t.alleles:
                raise ValueError(f"Missing WGS site or REF/ALT mismatch at {key}")
            name = f"{key[0]}:{key[1]}:{rec.ref}:{rec.alts[0]}"
            z, maf, dr = observe(rec, t, names, tally)
            # INFO fields are single precision. Use the decimal precision in Beagle VCFs.
            for label in ("all", f"maf_{MAF[bisect_right(MAF, round(maf, 7))-1]}",
                          f"dr2_{DR2[bisect_right(DR2, round(dr, 6))-1]}"):
                bins[label].update(z)
            if name in keep:
                selected.append(summarize(name, z))
        for _ in source:
            pass
    if not bins["all"]["pairs"] or len(keep) != len(selected):
        raise ValueError("No comparable calls or requested IMP sites absent")
    args.out.mkdir(parents=True)
    write(args.out / "summary.tsv", [summarize(label, c) for label, c in bins.items()])
    write(args.out / "samples.tsv", [dict(IID=i, **scores(c)) for i, c in tally.items()])
    if selected:
        write(args.out / "sites.tsv", selected)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("imputed")
    p.add_argument("truth", help="WGS subset retaining INFO/AF from the complete WGS panel")
    p.add_argument("out", type=Path)
    p.add_argument("--sites", help="Optional list of individual IMP variants as CHROM:POS:REF:ALT")
    compare(p.parse_args())

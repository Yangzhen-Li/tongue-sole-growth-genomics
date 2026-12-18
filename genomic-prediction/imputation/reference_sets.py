#!/usr/bin/env python3
"""Draw random or parent-retaining reference panels for validation experiments."""
import argparse
import random
from pathlib import Path
from panels import ids, write_ids

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("reference", help="One reference ID per line, excluding all validation animals")
p.add_argument("parents", help="One parent ID per line")
p.add_argument("out", type=Path)
p.add_argument("--random", nargs="+", type=int, default=[25, 50, 100, 200, 400])
p.add_argument("--offspring", nargs="+", type=int, default=[50, 100, 200, 389])
p.add_argument("--reps", type=int, default=3)
p.add_argument("--seed", type=int, default=20261013)
a = p.parse_args()
ref, parents = ids(a.reference), ids(a.parents)
if not set(parents) <= set(ref) or a.reps < 1:
    p.error("Check parent membership and replicate count")
offspring = [x for x in ref if x not in set(parents)]
designs = [("random", ref, a.random, [], 1000), ("parents", offspring, a.offspring, parents, 77)]
for design, pool, sizes, fixed, step in designs:
    if len(set(sizes)) != len(sizes) or min(sizes) < 0 or max(sizes) > len(pool) or min(sizes)+len(fixed) < 2:
        p.error(f"Invalid or repeated size for {design} design")
a.out.mkdir(parents=True)
with (a.out / "panels.tsv").open("w") as f:
    print("design", "size", "rep", "seed", "file", sep="\t", file=f)
    for design, pool, sizes, fixed, step in designs:
        for size in sizes:
            for rep in range(1, a.reps+1):
                seed = a.seed + step*size + rep
                keep = sorted(fixed + random.Random(seed).sample(pool, size))
                path = write_ids(a.out / f"{design}_{len(keep)}_{rep}.ids", keep)
                print(design, len(keep), rep, seed, path.name, sep="\t", file=f)

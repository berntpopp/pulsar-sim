#!/usr/bin/env python3
"""split.py <one_pass pe_diff.tsv> <two_pass pe_diff.tsv>: one-pass misses fixed by two-pass vs still missed."""
import sys
from collections import Counter


def load(p):
    rows = {}
    with open(p) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            rows[(f[0], f[1], f[3])] = f
    return rows


a, b = load(sys.argv[1]), load(sys.argv[2])
fixed, still, new_miss = Counter(), Counter(), Counter()
for k, f in a.items():
    g = b.get(k)
    if f[5] != "HIT":
        (fixed if g and g[5] == "HIT" else still)[f[5] if not g or g[5] == "HIT" else g[5]] += 1
        if g and g[5] != "HIT":
            print("STILL", *g[:6], "star=" + g[6], "hisat2=" + g[7], sep="\t")
    elif g and g[5] != "HIT":
        new_miss[g[5]] += 1
        print("LOST", *g[:6], sep="\t")
print("# one-pass HIT", sum(f[5] == "HIT" for f in a.values()), "two-pass HIT", sum(g[5] == "HIT" for g in b.values()), "of", len(a))
print("# fixed by fixed table (arrival order):", sum(fixed.values()), dict(fixed))
print("# still missed (bucket in two-pass):", sum(still.values()), dict(still))
print("# newly lost in two-pass:", sum(new_miss.values()), dict(new_miss))

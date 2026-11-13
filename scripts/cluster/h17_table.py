#!/usr/bin/env python3
"""H17 tables from `pulsar-sim score-fusions` JSONs and Arriba realism (stdlib only, run with -I).

  python3 -I h17_table.py scores <label=score.json>...      # markdown recall / precision table
  python3 -I h17_table.py ratio <arriba fusions.tsv> <gene1> <gene2>   # split, discordant, ratio
"""

import json
import sys

STRONG = ("3-9", "10-29", "30+")


def recall(bins, keys):
    t = sum(bins[k]["truth"] for k in keys if k in bins)
    f = sum(bins[k]["found"] for k in keys if k in bins)
    return f"{f}/{t}" + (f" ({f / t:.2f})" if t else "")


def scores(args):
    classes = ["translocation", "inversion", "deletion/read-through", "duplication"]
    print("| run | calls | precision | recall | recall (>= 3 reads) | " + " | ".join(classes) + " |")
    print("|---|---|---|---|---|" + "---|" * len(classes))
    for arg in args:
        label, path = arg.split("=", 1)
        s = json.load(open(path))
        by_class = [recall(s["by_class"], [c]) for c in classes]
        print(
            f"| {label} | {s['n_calls']} | {s['precision']:.2f} | {s['recall']:.2f} | "
            f"{recall(s['by_support'], STRONG)} | " + " | ".join(by_class) + " |"
        )


def ratio(path, g1, g2):
    with open(path) as fh:
        head = fh.readline().lstrip("#").rstrip("\n").split("\t")
        col = {c: i for i, c in enumerate(head)}
        for line in fh:
            c = line.rstrip("\n").split("\t")
            if c[col["gene1"]] == g1 and c[col["gene2"]] == g2:
                split = int(c[col["split_reads1"]]) + int(c[col["split_reads2"]])
                disc = int(c[col["discordant_mates"]])
                print(f"{g1}::{g2}\t{c[col['breakpoint1']]}\t{c[col['breakpoint2']]}\tsplit={split}\t"
                      f"discordant={disc}\tratio={split / max(disc, 1):.3f}")
                return
    print(f"{g1}::{g2}\tnot called")


if __name__ == "__main__":
    if sys.argv[1] == "scores":
        scores(sys.argv[2:])
    else:
        ratio(*sys.argv[2:5])

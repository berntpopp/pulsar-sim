#!/usr/bin/env python3
"""H17 tables from `pulsar-sim score-fusions` JSONs and Arriba realism (stdlib only, run with -I).

  python3 -I h17_table.py scores <label=score.json>...      # markdown recall / precision table
  python3 -I h17_table.py ratio <arriba fusions.tsv> <gene1> <gene2>   # split, discordant, ratio
  python3 -I h17_table.py annot <gencode.gtf> <truth_fusions.tsv> <calls> [tol]  # false calls on annotated junctions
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


def pairs(path):
    """Breakpoint pairs (chrom, pos_1b) x 2 of Arriba / STAR-Fusion / headed BEDPE calls."""
    with open(path) as fh:
        head = fh.readline().lstrip("#").rstrip("\n").split("\t")
        col = {c: i for i, c in enumerate(head)}
        rows = [l.rstrip("\n").split("\t") for l in fh if l.strip()]
    for a, b in (("breakpoint1", "breakpoint2"), ("LeftBreakpoint", "RightBreakpoint")):
        if a in col and b in col:
            bp = lambda s: (s.split(":")[0], int(s.split(":")[1]))
            return {(bp(r[col[a]]), bp(r[col[b]])) for r in rows}
    return {((r[col["chrom1"]], int(r[col["end1"]])), (r[col["chrom2"]], int(r[col["end2"]]))) for r in rows}


def annot(gtf, truth, calls, tol=10):
    """Classify calls: truth match, annotated multi-exon junction (incl. GENCODE readthrough), other."""
    exons = {}
    with open(gtf) as fh:
        for line in fh:
            c = line.split("\t")
            if len(c) > 8 and c[2] == "exon":
                tx = c[8].split('transcript_id "')[1].split('"')[0]
                exons.setdefault(tx, []).append((c[0], int(c[3]), int(c[4])))
    junctions = set()
    for ex in exons.values():
        ex.sort()
        for (ch, _, e), (_, s, _) in zip(ex, ex[1:]):
            junctions.add((ch, e, s))
    near = lambda a, b: a[0] == b[0] and abs(a[1] - b[1]) <= tol
    t = pairs(truth)
    out = {"truth": 0, "annotated_junction": 0, "other": 0, "annotated": []}
    for p in sorted(pairs(calls)):
        if any((near(p[0], q[0]) and near(p[1], q[1])) or (near(p[0], q[1]) and near(p[1], q[0])) for q in t):
            out["truth"] += 1
            continue
        (c1, x), (c2, y) = p
        lo, hi = min(x, y), max(x, y)
        hit = c1 == c2 and any((c1, lo + d, hi + e) in junctions for d in (-1, 0, 1) for e in (-1, 0, 1))
        out["annotated_junction" if hit else "other"] += 1
        if hit:
            out["annotated"].append(f"{c1}:{x}-{c2}:{y}")
    print(json.dumps(out))


if __name__ == "__main__":
    if sys.argv[1] == "scores":
        scores(sys.argv[2:])
    elif sys.argv[1] == "annot":
        annot(sys.argv[2], sys.argv[3], sys.argv[4], *map(int, sys.argv[5:6]))
    else:
        ratio(*sys.argv[2:5])

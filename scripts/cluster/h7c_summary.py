#!/usr/bin/env python3
"""Markdown summary of one scored setup (`<setup>/scores_<tag>/`) for results/H7c_*.md.

    python3 -I h7c_summary.py <setup_dir> <tag>
"""
import csv
import json
import statistics as st
import sys
from pathlib import Path

ALN = ("mapping_f1", "junction_f1_0bp", "junction_f1_10bp", "read_junction_recall_0bp",
       "read_junction_precision_0bp", "cigar_indel_recall")


def load(p):
    return json.loads(p.read_text()) if p.exists() else None


def med_min(vals):
    return f"{st.median(vals):.4f} / {min(vals):.4f} (n={len(vals)})" if vals else "-"


def main():
    setup, tag = Path(sys.argv[1]), sys.argv[2]
    s = setup / f"scores_{tag}"
    jx = [load(p) for p in sorted(s.glob("*.junctions.json"))]
    cn = [load(p) for p in sorted(s.glob("*.counts.json"))]
    print(f"## {setup.name} / {tag}\n")
    if jx:
        print("| per-sample metric | median / min |\n|---|---|")
        print(f"| annotated junction recall | {med_min([j['annotated']['recall'] for j in jx])} |")
        print(f"| annotated split-count Pearson log1p | {med_min([j['annotated']['split']['pearson_log1p'] for j in jx])} |")
        print(f"| junction precision | {med_min([j['precision'] for j in jx])} |")
        print(f"| gene-count Pearson log1p | {med_min([c['genes']['pearson_log1p'] for c in cn])} |\n")
    alns = sorted(s.glob("*.alignment.json"))
    if alns:
        print("| alignment | " + " | ".join(ALN) + " |\n" + "|---" * (len(ALN) + 1) + "|")
        for p in alns:
            a = load(p)
            print(f"| {p.name.replace('.alignment.json', '')} | " + " | ".join(f"{a.get(k, float('nan')):.4f}" for k in ALN) + " |")
        print()
    ev = load(s / "events.json")
    if ev:
        print("| event kind | n | recall |\n|---|---|---|")
        for k, v in ev["recall_by_kind"].items():
            print(f"| {k} | {v['n']} | {v['recall']:.2f} |")
        print("\n| truth support | n | recall |\n|---|---|---|")
        for k, v in ev["recall_by_support"].items():
            r = "-" if v["recall"] is None else f"{v['recall']:.2f}"
            print(f"| {k} | {v['n']} | {r} |")
        print("\n```json")
        print(json.dumps({k: v for k, v in ev.items() if not k.startswith("recall_by")}, indent=1))
        print("```\n")
    cnt = s / "event_junction_reads.tsv"
    if cnt.exists():
        with open(cnt) as fh:
            r = list(csv.reader(fh, delimiter="\t"))
        tools = r[0][5:]
        print("| kind (pooled novel-junction fragments) | truth | " + " | ".join(tools) + " |\n" + "|---" * (len(tools) + 2) + "|")
        for x in r[1:]:
            if x[0] == "TOTAL":
                t = int(x[4])
                cells = [v.split("/") for v in x[5:]]
                print(f"| {x[1]} | {t} | " + " | ".join(f"{a}/{b} ({int(a) / max(int(b), 1):.2f})" for a, b in cells) + " |")


if __name__ == "__main__":
    main()

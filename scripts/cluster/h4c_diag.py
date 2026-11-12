#!/usr/bin/env python3
"""H4c RNA004 structure diagnostics from primary alignments (stdlib only).

    samtools view -F 0x904 x.bam | head -n 20000 | python3 -I h4c_diag.py > x.diag.json

Per read, in FASTQ (sequencing-file) orientation: length, 3'/5' soft clip, mean Phred, mismatch
and indel-event rates per aligned base (as `realism`). Reports quantiles, Spearman correlations
between read-level quality and error rates, and mean Phred by absolute distance from the read end.
"""
import json
import math
import re
import statistics
import sys

CIG = re.compile(r"(\d+)([MIDNSHP=X])")
QS = (0.01, 0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99)


def quant(xs):
    xs = sorted(xs)
    return [round(xs[int(q * (len(xs) - 1))], 6) for q in QS]


def ranks(xs):
    order = sorted(range(len(xs)), key=xs.__getitem__)
    r = [0.0] * len(xs)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and xs[order[j + 1]] == xs[order[i]]:
            j += 1
        for k in range(i, j + 1):
            r[order[k]] = (i + j) / 2
        i = j + 1
    return r


def spearman(a, b):
    return round(statistics.correlation(ranks(a), ranks(b)), 4)


def main():
    rows, end_q, start_q, clip_q = [], [[] for _ in range(100)], [[] for _ in range(100)], []
    for line in sys.stdin:
        f = line.rstrip("\n").split("\t")
        flag, cigar, qual = int(f[1]), f[5], f[10]
        if flag & 0x904 or qual == "*":
            continue
        ops = [(int(n), op) for n, op in CIG.findall(cigar)]
        m = sum(n for n, op in ops if op in "M=X")
        ins_b = sum(n for n, op in ops if op == "I")
        del_b = sum(n for n, op in ops if op == "D")
        ev = sum(1 for _, op in ops if op in "ID")
        nm = int(next((t[5:] for t in f[11:] if t.startswith("NM:i:")), "0"))
        q = [ord(c) - 33 for c in qual]
        lead = ops[0][0] if ops[0][1] == "S" else 0
        trail = ops[-1][0] if ops[-1][1] == "S" else 0
        if flag & 0x10:
            q, lead, trail = q[::-1], trail, lead
        for i in range(min(100, len(q))):
            end_q[i].append(q[-1 - i])
            start_q[i].append(q[i])
        clip_q.extend(q[len(q) - trail:] if trail else [])
        rows.append({"len": len(q), "clip3": trail, "clip5": lead, "mq": statistics.fmean(q),
                     "mm": max(nm - ins_b - del_b, 0) / max(m, 1), "ir": ev / max(m, 1)})
    col = {k: [r[k] for r in rows] for k in rows[0]}
    lmm = [math.log(r["mm"] + 1e-4) for r in rows]
    out = {
        "reads": len(rows),
        "quantiles_at": QS,
        "q": {k: quant(v) for k, v in col.items()},
        "log_mm_sd": round(statistics.pstdev(lmm), 3),
        "spearman": {
            "mq_vs_mm": spearman(col["mq"], col["mm"]),
            "mq_vs_ir": spearman(col["mq"], col["ir"]),
            "mm_vs_ir": spearman(col["mm"], col["ir"]),
            "len_vs_mq": spearman(col["len"], col["mq"]),
            "len_vs_mm": spearman(col["len"], col["mm"]),
        },
        "mean_q_from_3p_end": [round(statistics.fmean(v), 2) for v in end_q if v],
        "mean_q_from_5p_start": [round(statistics.fmean(v), 2) for v in start_q if v],
        "clip3_q_mean": round(statistics.fmean(clip_q), 2) if clip_q else None,
    }
    json.dump(out, sys.stdout, indent=1)


if __name__ == "__main__":
    main()

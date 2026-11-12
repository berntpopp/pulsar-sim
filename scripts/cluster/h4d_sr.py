#!/usr/bin/env python3
"""H4d `sr` fits from REAL Illumina runs (stdlib + samtools only) and the scratch-source patcher.

    python3 -I h4d_sr.py quality <mate1|mate2> a_1.fq.gz b_1.fq.gz ...   > qual_r1.json
    python3 -I h4d_sr.py slip X.fa a.bam b.bam ...                        > slip.json
    python3 -I h4d_sr.py expr genes.gtf a.bam b.bam ...                   > expression.tsv
    python3 -I h4d_sr.py qerr X.fa a.bam b.bam ...                        > qerr.json
    python3 -I h4d_sr.py patch <srcdir> qual_r1.json qual_r2.json slip.json [qerr.json]

`quality`: per-cycle-anchor marginal quantiles (21 anchors at k/20 x QUANTILE_GRID) plus the copula
read variance share and lag-1 autocorrelation of the probability-integral-transformed track
(the `quality.rs` per-cycle model). The first 4000 reads of each run, equal weight.
`slip`: logistic per-crossing indel probability vs homopolymer length 3..12 (reads spanning the run)
and the insertion share of those events (the `read_gen.rs` `sr` slippage model).
`expr`: gene TPM (`gene_id TPM`) from read-1 counts per gene (first exonic gene hit), divided by the
mean isoform effective length (`spliced length - 185 + 1`), mean CPM over runs (equal weight).
`qerr`: per-base mismatch rate of aligned (M) bases with Q2 and with Q3-Q10, pooled over runs
(equal weight). Germline sites (>= 2 mismatching reads and >= 20% of covering reads) are excluded.
`patch`: experiment builds only, never run on the committed tree.
"""
import bisect
import gzip
import json
import math
import re
import statistics
import subprocess
import sys
from collections import Counter, defaultdict

GRID = [0.0, 0.001, 0.0025, 0.005, 0.01, 0.02, 0.035, 0.05, 0.075, 0.1, 0.15, 0.2, 0.3, 0.4,
        0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 1.0]
ND = statistics.NormalDist()
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
READS_PER_RUN = 4000


def sam(bam, *flags):
    out = subprocess.run(["samtools", "view", "-F", "0x904", *flags, bam], capture_output=True,
                         text=True, check=True).stdout
    return [line.split("\t") for line in out.splitlines()]


def anchor(i, n):
    return round(20 * i / max(n - 1, 1))


def quality(paths):
    tracks = []
    for p in paths:
        with gzip.open(p, "rt") as f:
            run = [[ord(c) - 33 for c in line.strip()] for i, line in enumerate(f) if i % 4 == 3]
        tracks += run[:READS_PER_RUN]
    cols = [[] for _ in range(21)]
    for t in tracks:
        for i, q in enumerate(t):
            cols[anchor(i, len(t))].append(q)
    tabs, pit = [], []
    for c in cols:
        c.sort()
        n, cnt, acc, cdf = len(c), Counter(c), 0, {}
        tabs.append([c[min(n - 1, int(g * (n - 1) + 0.5))] for g in GRID])
        for q in sorted(cnt):  # mid-rank probability integral transform of a discrete marginal
            cdf[q] = ND.inv_cdf(min(max((acc + cnt[q] / 2) / n, 1e-6), 1 - 1e-6))
            acc += cnt[q]
        pit.append(cdf)
    zs = [[pit[anchor(i, len(t))][q] for i, q in enumerate(t)] for t in tracks]
    means = [statistics.fmean(z) for z in zs]
    tot = statistics.fmean(statistics.pvariance(z) for z in zs) + statistics.pvariance(means)
    num = sum(sum((z[i] - m) * (z[i + 1] - m) for i in range(len(z) - 1)) for z, m in zip(zs, means))
    den = sum(sum((x - m) ** 2 for x in z) for z, m in zip(zs, means))
    return {"quantiles": tabs, "read_var": round(statistics.pvariance(means) / tot, 3),
            "lag1": round(num / den, 3)}


def homopolymer_runs(fasta):
    seq = "".join(l.strip() for l in open(fasta) if not l.startswith(">")).upper()
    runs, i = [], 0
    while i < len(seq):
        j = i
        while j + 1 < len(seq) and seq[j + 1] == seq[i]:
            j += 1
        if j - i + 1 >= 3:
            runs.append((i, j + 1))
        i = j + 1
    return runs


def read_events(f):
    """Ungapped-by-intron segments and (pos, is_insertion) indel events of one alignment."""
    p, s0, ev, segs = int(f[3]) - 1, int(f[3]) - 1, [], []
    for n, op in ((int(n), op) for n, op in CIG.findall(f[5])):
        if op == "M":
            p += n
        elif op == "D":
            ev.append((p, False))
            p += n
        elif op == "I":
            ev.append((p, True))
        elif op == "N":
            segs.append((s0, p))
            p += n
            s0 = p
    segs.append((s0, p))
    return segs, ev


def logistic_fit(cross, hit):
    a, b = -10.0, 0.8
    for _ in range(50):  # Newton-Raphson on the binomial log-likelihood
        g, h = [0.0, 0.0], [[0.0, 0.0], [0.0, 0.0]]
        for L in cross:
            p = 1 / (1 + math.exp(-(a + b * L)))
            x, w = (1.0, L), cross[L] * p * (1 - p)
            for i in range(2):
                g[i] += (hit[L] - cross[L] * p) * x[i]
                for j in range(2):
                    h[i][j] += w * x[i] * x[j]
        det = h[0][0] * h[1][1] - h[0][1] ** 2
        a += (h[1][1] * g[0] - h[0][1] * g[1]) / det
        b += (h[0][0] * g[1] - h[0][1] * g[0]) / det
    return a, b


def slip(fasta, bams):
    runs = homopolymer_runs(fasta)
    starts = [r[0] for r in runs]
    cross, hit, ins = Counter(), Counter(), 0
    for bam in bams:
        for f in sam(bam):
            segs, ev = read_events(f)
            used = set()
            for s, e in segs:
                k = bisect.bisect_left(starts, s + 1)
                while k < len(runs) and runs[k][1] < e - 1:
                    a, z = runs[k]
                    L = min(z - a, 12)
                    cross[L] += 1
                    for idx, (pos, is_ins) in enumerate(ev):
                        if a - 1 <= pos <= z + 1 and idx not in used:
                            hit[L] += 1
                            ins += is_ins and L >= 6
                            used.add(idx)
                            break
                    k += 1
    a, b = logistic_fit(cross, hit)
    long_hits = sum(hit[L] for L in hit if L >= 6)
    return {"logit_a": round(a, 3), "logit_b": round(b, 3), "ins_share": round(ins / long_hits, 2),
            "cross": dict(sorted(cross.items())), "hit": dict(sorted(hit.items()))}


def gene_models(gtf):
    tx_ex, tx_gene = defaultdict(list), {}
    for line in open(gtf):
        t = line.split("\t")
        if len(t) > 8 and t[2] == "exon":
            g = re.search(r'gene_id "([^"]+)"', t[8]).group(1)
            tx = re.search(r'transcript_id "([^"]+)"', t[8]).group(1)
            tx_ex[tx].append((int(t[3]) - 1, int(t[4])))
            tx_gene[tx] = g
    exons, efflen = [], defaultdict(list)
    for tx, ex in tx_ex.items():
        exons += [(s, e, tx_gene[tx]) for s, e in ex]
        efflen[tx_gene[tx]].append(max(sum(e - s for s, e in ex) - 185 + 1, 1))
    exons.sort()
    return exons, {g: statistics.fmean(v) for g, v in efflen.items()}


def expr(gtf, bams):
    exons, efflen = gene_models(gtf)
    starts = [e[0] for e in exons]
    span = max(e - s for s, e, _ in exons)
    cpm = defaultdict(float)
    for bam in bams:
        counts = Counter()
        for f in sam(bam, "-f", "0x40"):
            p = int(f[3]) - 1 + 20
            k = bisect.bisect_right(starts, p)
            hit = next((g for s, e, g in reversed(exons[bisect.bisect_left(starts, p - span):k])
                        if s <= p < e), None)
            if hit:
                counts[hit] += 1
        tot = sum(counts.values())
        for g, c in counts.items():
            cpm[g] += c / tot / len(bams)
    tpm = {g: v / efflen[g] for g, v in cpm.items()}
    norm = sum(tpm.values())
    lines = ["gene_id\tTPM"] + [f"{g}\t{1e6 * v / norm:.3f}" for g, v in sorted(tpm.items())]
    return "\n".join(lines)


def qerr(fasta, bams):
    seq = "".join(l.strip() for l in open(fasta) if not l.startswith(">")).upper()
    rates = []
    for bam in bams:
        obs, cov, mm = [], Counter(), Counter()
        for f in sam(bam):
            p, q = int(f[3]) - 1, 0
            for n, op in ((int(n), op) for n, op in CIG.findall(f[5])):
                if op == "M":
                    for k in range(n):
                        x = f[9][q + k] != seq[p + k] and seq[p + k] != "N"
                        cov[p + k] += 1
                        mm[p + k] += x
                        obs.append((ord(f[10][q + k]) - 33, x, p + k))
                    p, q = p + n, q + n
                elif op in "DN":
                    p += n
                elif op in "IS":
                    q += n
        germ = {i for i in mm if mm[i] >= 2 and mm[i] / cov[i] >= 0.2}
        err, tot = Counter(), Counter()
        for qv, x, i in obs:
            if i not in germ and qv <= 10:
                err[qv > 2] += x
                tot[qv > 2] += 1
        rates.append([err[b] / tot[b] for b in (False, True)])
    return {"q2": round(statistics.fmean(r[0] for r in rates), 4),
            "q3_10": round(statistics.fmean(r[1] for r in rates), 4), "per_run": rates}


def sub(text, pattern, repl):
    new, n = re.subn(pattern, lambda _m: repl, text, count=1, flags=re.S)
    if n != 1:
        sys.exit(f"patch target not found: {pattern}")
    return new


def patch(src, q1, q2, sl, qe=None):
    ql, rg = f"{src}/crates/sim-core/src/quality.rs", f"{src}/crates/sim-core/src/read_gen.rs"
    text = open(ql).read()
    for name, path in (("ILLUMINA_R1", q1), ("ILLUMINA_R2", q2)):
        q = json.load(open(path))
        rows = "\n".join(f"        {row}," for row in q["quantiles"])
        body = (f"const {name}: CycleProfile = CycleProfile {{\n    quantiles: [\n{rows}\n    ],\n"
                f"    read_var: {q['read_var']},\n    lag1: {q['lag1']},\n}};")
        text = sub(text, rf"const {name}: CycleProfile = CycleProfile \{{.*?\n\}};", body)
    open(ql, "w").write(text)
    s = json.load(open(sl))
    text = sub(open(rg).read(), r"const SR_SLIP: \[f64; 3\] = \[[^\]]*\];",
               f"const SR_SLIP: [f64; 3] = [{s['logit_a']}, {s['logit_b']}, {s['ins_share']}];")
    if qe:
        e = json.load(open(qe))
        text = sub(text, r"const SR_LOW_Q_ERR: \[f64; 2\] = \[[^\]]*\];",
                   f"const SR_LOW_Q_ERR: [f64; 2] = [{e['q2']}, {e['q3_10']}];")
    open(rg, "w").write(text)


def main():
    cmd, args = sys.argv[1], sys.argv[2:]
    if cmd == "quality":
        print(json.dumps(quality(args[1:])))
    elif cmd == "slip":
        print(json.dumps(slip(args[0], args[1:])))
    elif cmd == "expr":
        print(expr(args[0], args[1:]))
    elif cmd == "qerr":
        print(json.dumps(qerr(args[0], args[1:])))
    elif cmd == "patch":
        patch(*args)
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Fit pulsar-sim platform constants from a minimap2-aligned REAL long-read BAM (stdlib only).

    samtools view -F 0x900 fit.bam | python3 -I fit_platform.py GRCh38.fa [max_reads [qual_reads [edge]]] > fit.json
    (pipe ALL records, i.e. without -F, to also get supplementary / chimera rates)

Outputs the `quality.rs` copula profile (21 marginal quantiles on QUANTILE_GRID, 21 latent cycle
offsets, read_var, lag1), per-aligned-base sub/ins/del event rates, the deletion-vs-homopolymer
curve, per-read log-SD of the mismatch rate, read-length quantiles, supplementary/primary ratio,
soft-clip lengths and internal poly(A) frequency. Clean-room: written from the model in quality.rs.
"""
import json
import math
import mmap
import re
import statistics
import sys

GRID = [0.0, 0.001, 0.0025, 0.005, 0.01, 0.02, 0.035, 0.05, 0.075, 0.1, 0.15, 0.2, 0.3, 0.4,
        0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 1.0]
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
POLYA = re.compile(r"A{15,}|T{15,}")
ND = statistics.NormalDist()


class Fasta:
    def __init__(self, path):
        self.idx = {}
        for line in open(path + ".fai"):
            name, length, off, lb, lbytes = line.split("\t")[:5]
            self.idx[name] = (int(length), int(off), int(lb), int(lbytes))
        self.fh = open(path, "rb")  # must outlive the mmap
        self.mm = mmap.mmap(self.fh.fileno(), 0, access=mmap.ACCESS_READ)

    def fetch(self, chrom, start, end):
        length, off, lb, lbytes = self.idx[chrom]
        end = min(end, length)
        a = off + (start // lb) * lbytes + start % lb
        b = off + (end // lb) * lbytes + end % lb
        return self.mm[a:b].replace(b"\n", b"").upper()


def hp_len(ref, i):
    b, lo, hi = ref[i], i, i
    while lo > 0 and ref[lo - 1] == b and i - lo < 7:
        lo -= 1
    while hi + 1 < len(ref) and ref[hi + 1] == b and hi - i < 7:
        hi += 1
    return min(hi - lo + 1, 6)


def walk(fa, chrom, pos, cigar, seq, st):
    """Count events on one primary alignment; returns (aligned M bases, mismatches)."""
    ops = [(int(n), op) for n, op in CIG.findall(cigar)]
    span = sum(n for n, op in ops if op in "MDN=X")
    ref = fa.fetch(chrom, pos, pos + span + 8)
    r, q, m, mism = 0, 0, 0, 0
    for n, op in ops:
        if op in "M=X":
            for k in range(n):
                if r + k < len(ref):
                    h = hp_len(ref, r + k)
                    st["hp_bases"][h - 1] += 1
                    mism += seq[q + k] != ref[r + k] and ref[r + k] != 78  # 'N'
            r, q, m = r + n, q + n, m + n
        elif op == "I":
            st["ins"] += 1
            st["ilen"][min(n, 4) - 1] += 1
            q += n
        elif op == "D":
            st["del"] += 1
            st["ilen"][min(n, 4) - 1] += 1
            if r < len(ref):
                st["hp_del"][hp_len(ref, r) - 1] += 1
            r += n
        elif op == "N":
            r += n
        elif op == "S":
            q += n
    st["m"] += m
    st["sub"] += mism
    return m, mism


def quality_fit(quals, log_mm, edge=0):
    """`edge > 0`: relative offsets from interior cycles only, plus `edge` absolute head/tail offsets
    (reads >= 2*edge long), and the per-read error coupling `err_couple` = cov(log mismatch rate,
    read-mean latent residual) / sd(read-mean residual)."""
    allq = sorted(q for t in quals for q in t)
    n = len(allq)
    quantiles = [allq[min(n - 1, int(g * (n - 1) + 0.5))] for g in GRID]
    cnt = {}
    for q in allq:
        cnt[q] = cnt.get(q, 0) + 1
    cdf, acc = {}, 0
    for q in sorted(cnt):  # mid-rank probability integral transform of a discrete marginal
        cdf[q] = ND.inv_cdf(min(max((acc + cnt[q] / 2) / n, 1e-6), 1 - 1e-6))
        acc += cnt[q]
    zs = [[cdf[q] for q in t] for t in quals]
    sums, ns = [0.0] * 21, [0] * 21
    for z in zs:
        d = max(len(z) - 1, 1)
        for i, v in enumerate(z):
            if edge <= i < len(z) - edge or not edge:
                k = round(20 * i / d)
                sums[k] += v
                ns[k] += 1
    off = [sums[k] / max(ns[k], 1) for k in range(21)]
    head, tail = edge_offsets(zs, off, edge)
    res = []
    for z in zs:
        d, n = max(len(z) - 1, 1), len(z)
        res.append([v - off[round(20 * i / d)] - (head[i] if i < edge else 0.0)
                    - (tail[n - 1 - i] if n - 1 - i < edge else 0.0) for i, v in enumerate(z)])
    means = [statistics.fmean(r) for r in res if len(r) > 1]
    within = [statistics.pvariance(r) for r in res if len(r) > 1]
    tot = statistics.fmean(within) + statistics.pvariance(means)
    num = sum(sum((r[i] - mu) * (r[i + 1] - mu) for i in range(len(r) - 1))
              for r, mu in zip(res, means))
    den = sum(sum((x - mu) ** 2 for x in r) for r, mu in zip(res, means))
    out = {"quantiles": quantiles, "offset": [round(x, 3) for x in off],
           "read_var": round(statistics.pvariance(means) / tot, 3), "lag1": round(num / den, 3)}
    if edge:
        mm = [m for r, m in zip(res, log_mm) if len(r) > 1]
        out["head"] = [round(x, 3) for x in head]
        out["tail"] = [round(x, 3) for x in tail]
        out["err_couple"] = round(statistics.covariance(mm, means) / statistics.pstdev(means), 3)
    return out


def edge_offsets(zs, off, edge):
    """Mean latent residual (after the relative offset) at absolute distance i from each read end."""
    long = [z for z in zs if len(z) >= 2 * edge]
    head, tail = [0.0] * edge, [0.0] * edge
    for z in long:
        d, n = len(z) - 1, len(z)
        for i in range(edge):
            head[i] += (z[i] - off[round(20 * i / d)]) / len(long)
            tail[i] += (z[n - 1 - i] - off[round(20 * (n - 1 - i) / d)]) / len(long)
    return head, tail


def main():
    fa = Fasta(sys.argv[1])
    max_reads = int(sys.argv[2]) if len(sys.argv) > 2 else 20000
    qual_reads = int(sys.argv[3]) if len(sys.argv) > 3 else 5000  # quality copula fit
    edge = int(sys.argv[4]) if len(sys.argv) > 4 else 0  # absolute head/tail cycles (RNA004: 40)
    st = {"m": 0, "sub": 0, "ins": 0, "del": 0, "ilen": [0] * 4, "hp_bases": [0] * 6,
          "hp_del": [0] * 6}
    quals, lens, log_mm, clip5, clip3 = [], [], [], [], []
    prim = prim_all = supp = polya = 0
    for line in sys.stdin:
        f = line.rstrip("\n").split("\t")
        flag = int(f[1])
        if flag & 0x800:
            supp += 1
        if flag & 0x904:
            continue
        prim_all += 1
        if prim >= max_reads:
            continue
        prim += 1
        seq, qual, rev = f[9].encode(), f[10], flag & 0x10
        m, mism = walk(fa, f[2], int(f[3]) - 1, f[5], seq, st)
        q = [ord(c) - 33 for c in qual]
        quals.append(q[::-1] if rev else q)
        lens.append(len(seq))
        log_mm.append(math.log((mism + 0.5) / max(m, 1)))
        lead = int(f[5].split("S")[0]) if re.match(r"^\d+S", f[5]) else 0
        trail = int(re.search(r"(\d+)S$", f[5]).group(1)) if f[5].endswith("S") else 0
        (clip3 if rev else clip5).append(lead)
        (clip5 if rev else clip3).append(trail)
        polya += bool(POLYA.search(f[9][60:-60])) if len(f[9]) > 160 else 0
    hp = [d / max(b, 1) for d, b in zip(st["hp_del"], st["hp_bases"])]
    m = max(st["m"], 1)
    lens.sort()
    out = {
        "primary_reads": prim,
        "sub_rate": round(st["sub"] / m, 5), "ins_rate": round(st["ins"] / m, 5),
        "del_rate": round(st["del"] / m, 5),
        "indel_len_probs": [round(x / max(sum(st["ilen"]), 1), 4) for x in st["ilen"]],
        "p_del_by_hp_1_to_6plus": [round(x, 5) for x in hp],
        "hp_del_multiplier_6plus_vs_1": round(hp[5] / max(hp[0], 1e-9), 3),
        "per_read_log_mismatch_sd": round(statistics.pstdev(log_mm), 3),
        "read_len_q05_q25_q50_q75_q95": [lens[int(p * (len(lens) - 1))] for p in
                                         (0.05, 0.25, 0.5, 0.75, 0.95)],
        "log_read_len_mu_sd": [round(statistics.fmean(map(math.log, lens)), 3),
                               round(statistics.pstdev(map(math.log, lens)), 3)],
        "supplementary_per_primary": round(supp / max(prim_all, 1), 4),
        "internal_polya_fraction": round(polya / max(prim, 1), 4),
        "softclip5_median_mean": [statistics.median(clip5), round(statistics.fmean(clip5), 1)],
        "softclip3_median_mean": [statistics.median(clip3), round(statistics.fmean(clip3), 1)],
        "quality": quality_fit(quals[:qual_reads], log_mm[:qual_reads], edge),
    }
    json.dump(out, sys.stdout, indent=1)


if __name__ == "__main__":
    main()

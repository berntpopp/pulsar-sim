#!/usr/bin/env python3
"""H4c: assign direct-RNA reads to annotated transcripts and report 3'-anchored coverage (stdlib).

    samtools view -F 0x904 x.bam chr1 chr22 | python3 -I h4c_cov.py ref.gtf > x.cov.tsv

A read is assigned to the SHORTEST same-strand transcript whose 3' end lies within 100 nt of the
read 3' end, whose intron set contains every read junction, and whose 5' end reaches the read 5'
end (20 nt slack). Prints `tx_len  read_ref_bases  read_len` per assigned read (ref bases = M+D).

    python3 -I h4c_cov.py --km a.cov.tsv b.cov.tsv ...

Kaplan-Meier estimate (equal weight per file) of the 3'-anchored survival length X, read length =
min(tx_len, X): a read ending within 50 nt of its transcript 5' end is censored at tx_len. Prints
the X quantiles at CDF levels 0, 0.05, ..., 0.95 and the log-normal matched to the median and the
10%/90% quantiles (`mu = ln q50`, `sigma = (ln q90 - ln q10) / (2 * 1.2816)`).
"""
import json
import math
import re
import sys
from collections import defaultdict

CIG = re.compile(r"(\d+)([MIDNSHP=X])")
TID = re.compile(r'transcript_id "([^"]+)"')
TOL, SLACK, BIN = 100, 20, 1000


def load_gtf(path):
    ex = defaultdict(list)
    meta = {}
    for line in open(path):
        f = line.split("\t")
        if len(f) < 9 or f[2] != "exon":
            continue
        t = TID.search(f[8]).group(1)
        ex[t].append((int(f[3]) - 1, int(f[4])))
        meta[t] = (f[0], f[6])
    idx = defaultdict(list)
    for t, es in ex.items():
        es.sort()
        chrom, strand = meta[t]
        introns = frozenset((es[i][1], es[i + 1][0]) for i in range(len(es) - 1))
        length = sum(e - s for s, e in es)
        lo, hi = es[0][0], es[-1][1]
        end3 = hi if strand == "+" else lo
        rec = (length, lo, hi, introns)
        idx[(chrom, strand, end3 // BIN)].append((end3, rec))
    return idx


def km_cdf(path):
    """[(x, F(x))] at each event of one run's Kaplan-Meier estimate."""
    obs = sorted((k, k < length - 50) for length, k, _ in
                 (map(int, line.split()) for line in open(path)))
    at_risk, surv, out, i = len(obs), 1.0, [], 0
    while i < len(obs):
        x, events, j = obs[i][0], 0, i
        while j < len(obs) and obs[j][0] == x:
            events += obs[j][1]
            j += 1
        if events:
            surv *= 1 - events / at_risk
            out.append((x, 1 - surv))
        at_risk -= j - i
        i = j
    return out


def km(paths):
    cdfs = [km_cdf(p) for p in paths]
    xs = sorted({x for c in cdfs for x, _ in c})

    def at(c, x):  # step CDF of one run at x
        lo = [f for cx, f in c if cx <= x]
        return lo[-1] if lo else 0.0

    table = []
    for x in xs:  # one pass would be faster; runs are small
        f = sum(at(c, x) for c in cdfs) / len(cdfs)
        while len(table) * 0.05 <= f + 1e-12 and len(table) < 20:
            table.append(x)
    sigma = (math.log(table[18]) - math.log(table[2])) / (2 * 1.2816)
    json.dump({"km_quantiles": table, "mu": round(math.log(table[10]), 3),
               "sigma": round(sigma, 3)}, sys.stdout)


def main():
    if sys.argv[1] == "--km":
        km(sys.argv[2:])
        return
    idx = load_gtf(sys.argv[1])
    for line in sys.stdin:
        f = line.split("\t")
        flag = int(f[1])
        if flag & 0x904:
            continue
        strand = "-" if flag & 0x10 else "+"
        r = lo = int(f[3]) - 1
        introns, ref_b = set(), 0
        for n, op in CIG.findall(f[5]):
            n = int(n)
            if op in "MD=X":
                r += n
                ref_b += n
            elif op == "N":
                introns.add((r, r + n))
                r += n
        hi = r
        end3 = hi if strand == "+" else lo
        best = None
        for b in (end3 // BIN - 1, end3 // BIN, end3 // BIN + 1):
            for e3, (length, tlo, thi, tin) in idx.get((f[2], strand, b), ()):
                if abs(e3 - end3) > TOL or not introns <= tin:
                    continue
                if (strand == "+" and tlo > lo + SLACK) or (strand == "-" and thi < hi - SLACK):
                    continue
                if best is None or length < best:
                    best = length
        if best is not None:
            print(f"{best}\t{ref_b}\t{len(f[9])}")


if __name__ == "__main__":
    main()

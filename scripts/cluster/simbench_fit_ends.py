#!/usr/bin/env python3
"""Fit long-read 5'/3' end loss per transcript-length bin from a TRAINING run (NanoSim-style), stdlib only.

    minimap2 -ax map-ont --secondary=no txome.fa train.fq.gz | samtools view -F 0x904 - \\
        | simbench_fit_ends.py <txome.fa.fai> <NAME> > ends_<name>.rs.txt

For every primary transcriptome alignment: L = transcript length, 5' loss = start / L, 3' loss =
(L - end) / L (end = start + reference bases consumed). Reads are binned by L (edges below) and
256 (5' loss, 3' loss) pairs per bin are drawn with Random(42) (with replacement when a bin is
small), so the simulator samples the empirical JOINT end distribution of its transcript's length bin.
Prints a Rust `const NAME: EndTable` block (permille) and a summary on stderr.
"""
import random
import re
import sys

EDGES = (500, 1000, 1500, 2000, 3000, 4000, 6000)  # 8 bins: < 500, ..., >= 6000
PAIRS = 256
CIG = re.compile(r"(\d+)([MIDNSHP=X])")


def bin_of(length):
    return sum(length >= e for e in EDGES)


def fit(lines, lens):
    per_bin = [[] for _ in range(len(EDGES) + 1)]
    for line in lines:
        f = line.split("\t", 6)
        if int(f[1]) & 0x904 or f[2] == "*":
            continue
        L = lens.get(f[2])
        if not L:
            continue
        start = int(f[3]) - 1
        span = sum(int(n) for n, op in CIG.findall(f[5]) if op in "MD=XN")
        end = min(L, start + span)
        per_bin[bin_of(L)].append((round(1000 * start / L), round(1000 * (L - end) / L)))
    return per_bin


def draw(per_bin):
    rng = random.Random(42)
    out = []
    for pairs in per_bin:
        if not pairs:
            out.append([(0, 0)] * PAIRS)
            continue
        out.append(rng.sample(pairs, PAIRS) if len(pairs) >= PAIRS else [rng.choice(pairs) for _ in range(PAIRS)])
    return out


def main():
    lens = {}
    with open(sys.argv[1]) as fh:
        for line in fh:
            n, ln = line.split("\t")[:2]
            lens[n] = int(ln)
    per_bin = fit(sys.stdin, lens)
    table = draw(per_bin)
    name = sys.argv[2]
    for i, pairs in enumerate(per_bin):
        if pairs:
            m5 = sorted(p[0] for p in pairs)[len(pairs) // 2]
            m3 = sorted(p[1] for p in pairs)[len(pairs) // 2]
            sys.stderr.write(f"bin {i}: n={len(pairs)} median 5' loss {m5}, 3' loss {m3} permille\n")
    print(f"pub(crate) const {name}: EndTable = [")
    for pairs in table:
        print("    [" + ", ".join(f"({a}, {b})" for a, b in pairs) + "],")
    print("];")


if __name__ == "__main__":
    if sys.argv[1:] == ["selftest"]:
        pb = fit(["r\t0\tt\t101\t60\t800M\n", "r\t0\tt\t1\t60\t1000M\n", "u\t4\t*\t0\t0\t*\n"], {"t": 1000})
        assert pb[2] == [(100, 100), (0, 0)], pb
        assert len(draw(pb)[2]) == PAIRS and draw(pb)[0][0] == (0, 0)
        print("selftest ok")
    else:
        main()

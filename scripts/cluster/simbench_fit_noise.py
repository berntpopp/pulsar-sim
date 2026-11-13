#!/usr/bin/env python3
"""Fit a splicing-noise model from a TRAINING run (Varabyou et al. 2020, PMID 33361112), stdlib only.

    samtools view -F 0x904 train.bam | simbench_fit_noise.py <gtf> <genome.fa> [max_reads] > noise.json

Every junction (CIGAR N) of a primary alignment is classified against the GTF introns:
  annotated            the exact intron is annotated;
  shift                one end is an annotated intron end, the other is not (alternative / cryptic site);
  other                anything else (novel exon pairs, both ends novel), counted but not modelled.
For shifts: which end moved in transcript sense (donor / acceptor), |shift| in bp, whether the intron got
shorter (site moved into the intron) and whether the new site keeps the canonical dinucleotide (GT donor /
AG acceptor, transcript sense). The noise rate is reported per annotated junction occurrence and per
parent-junction coverage bin (expression dependence: Varabyou's noise is relatively more frequent at
low expression). Output: JSON with `rate`, `rate_by_cov`, `p_donor`, `p_shorter`, `p_canonical`, and
200 |shift| quantiles.
"""
import bisect
import json
import re
import sys
from collections import defaultdict

CIG = re.compile(r"(\d+)([MIDNSHP=X])")
COV_EDGES = (10, 100, 1000)


def load_introns(gtf):
    ex, meta = defaultdict(list), {}
    for line in open(gtf):
        f = line.split("\t")
        if len(f) < 9 or f[2] != "exon":
            continue
        t = f[8].split('transcript_id "', 1)[1].split('"', 1)[0]
        ex[t].append((int(f[3]) - 1, int(f[4])))
        meta[t] = (f[0], f[6])
    introns = {}
    for t, es in ex.items():
        es.sort()
        c, s = meta[t]
        for i in range(len(es) - 1):
            introns[(c, es[i][1], es[i + 1][0])] = s
    left, right = defaultdict(set), defaultdict(set)  # chrom -> annotated starts / ends
    for (c, a, b), s in introns.items():
        left[c].add(a)
        right[c].add(b)
        END_STRAND[(c, "L", a)] = END_STRAND[(c, "R", b)] = s
    return introns, {c: sorted(v) for c, v in left.items()}, {c: sorted(v) for c, v in right.items()}


def nearest(sorted_vals, x):
    i = bisect.bisect_left(sorted_vals, x)
    cands = [sorted_vals[j] for j in (i - 1, i) if 0 <= j < len(sorted_vals)]
    return min(cands, key=lambda v: abs(v - x)) if cands else None


class Genome:
    def __init__(self, fa):
        self.fh, self.idx = open(fa, "rb"), {}
        for line in open(fa + ".fai"):
            n, ln, off, lb, lbytes = line.split("\t")[:5]
            self.idx[n] = (int(ln), int(off), int(lb), int(lbytes))

    def get(self, c, s, e):
        ln, off, lb, lbytes = self.idx[c]
        out = []
        for p in range(max(0, s), min(e, ln)):
            row, col = divmod(p, lb)
            self.fh.seek(off + row * lbytes + col)
            out.append(self.fh.read(1).decode())
        return "".join(out).upper()


def junctions(pos1, cigar):
    r, out = pos1 - 1, []
    for n, op in CIG.findall(cigar):
        n = int(n)
        if op == "N":
            out.append((r, r + n))
        if op in "MDN=X":
            r += n
    return out


def fit(lines, introns, left, right, genome, max_reads):
    occ = defaultdict(int)  # annotated junction -> read count
    shifts = []  # (chrom, parent junction, side, |d|, shorter, canonical)
    n_other = n_reads = 0
    for line in lines:
        f = line.split("\t", 6)
        if int(f[1]) & 0x904 or "N" not in f[5]:
            continue
        n_reads += 1
        if n_reads > max_reads:
            break
        c = f[2]
        for a, b in junctions(int(f[3]), f[5]):
            if (c, a, b) in introns:
                occ[(c, a, b)] += 1
                continue
            la, rb = a in set_of(left, c), b in set_of(right, c)
            if la == rb:
                n_other += 1
                continue
            if la:  # left end annotated, right end moved
                ref = nearest(right.get(c, []), b)
                parent, moved, d, shorter = (c, a, ref), "right", abs(b - ref), b < ref
            else:
                ref = nearest(left.get(c, []), a)
                parent, moved, d, shorter = (c, ref, b), "left", abs(a - ref), a > ref
            strand = END_STRAND.get((c, "L", a) if la else (c, "R", b), "+")
            side = "donor" if (moved == "left") == (strand == "+") else "acceptor"
            motif = genome.get(c, a, a + 2) if moved == "left" else genome.get(c, b - 2, b)
            canon = {("+", "left"): "GT", ("+", "right"): "AG", ("-", "left"): "CT", ("-", "right"): "AC"}
            shifts.append((parent, side, d, shorter, motif == canon[(strand, moved)]))
    return occ, shifts, n_other


_SETS = {}
END_STRAND = {}  # (chrom, "L"|"R", annotated intron end) -> strand


def set_of(d, c):
    if (id(d), c) not in _SETS:
        _SETS[(id(d), c)] = set(d.get(c, []))
    return _SETS[(id(d), c)]


def summarize(occ, shifts, n_other):
    total_annot = sum(occ.values())
    cov_bin = lambda n: sum(n >= e for e in COV_EDGES)
    annot_by = defaultdict(int)
    for j, n in occ.items():
        annot_by[cov_bin(n)] += n
    noise_by = defaultdict(int)
    for parent, *_ in shifts:
        noise_by[cov_bin(occ.get(parent, 0))] += 1
    ds = sorted(s[2] for s in shifts)
    n = max(1, len(shifts))
    return {
        "annotated_occurrences": total_annot, "shift_occurrences": len(shifts), "other_occurrences": n_other,
        "rate": len(shifts) / max(1, total_annot),
        "rate_other": n_other / max(1, total_annot),
        "rate_by_cov": {f">={([0] + list(COV_EDGES))[i]}": noise_by[i] / max(1, annot_by[i]) for i in range(len(COV_EDGES) + 1)},
        "p_donor": sum(s[1] == "donor" for s in shifts) / n,
        "p_shorter": sum(s[3] for s in shifts) / n,
        "p_canonical": sum(s[4] for s in shifts) / n,
        "shift_quantiles": [ds[min(len(ds) - 1, i * len(ds) // 200)] for i in range(200)] if ds else [],
    }


def main():
    introns, left, right = load_introns(sys.argv[1])
    genome = Genome(sys.argv[2])
    mx = int(sys.argv[3]) if len(sys.argv) > 3 else 2_000_000
    print(json.dumps(summarize(*fit(sys.stdin, introns, left, right, genome, mx)), indent=1))


if __name__ == "__main__":
    if sys.argv[1:] == ["selftest"]:
        occ = {("c", 100, 200): 50}
        shifts = [(("c", 100, 200), "acceptor", 4, True, True), (("c", 100, 200), "donor", 30, False, False)]
        s = summarize(occ, shifts, 1)
        assert s["rate"] == 2 / 50 and s["p_donor"] == 0.5 and s["rate_by_cov"][">=10"] == 2 / 50, s
        assert junctions(101, "10M50N10M") == [(110, 160)]
        print("selftest ok")
    else:
        main()

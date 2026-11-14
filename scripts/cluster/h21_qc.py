#!/usr/bin/env python3
"""H21 per-library QC metrics on a PULSAR BAM (primary mapped read 1 / single reads only).

    python3 -I h21_qc.py <bam> <annot dir from h21_prep.py> <samtools> <out.json>

n = primary mapped R1; mt = share on chrM; rrna = share with an aligned block on a nuclear rRNA exon; intronic =
share whose aligned blocks touch no GENCODE exon but lie inside a gene span; bias3 = median over the bias.bed genes
of (depth over the last 20 % of the transcript + 1) / (depth over the first 20 % + 1) (`samtools bedcov`).
"""
import json
import subprocess
import sys
from bisect import bisect_right
from collections import defaultdict
from pathlib import Path

import numpy as np
import pysam


def load(path):
    d = defaultdict(lambda: ([], []))
    for line in open(path):
        c, s, e = line.split("\t")[:3]
        d[c][0].append(int(s))
        d[c][1].append(int(e))
    return dict(d)


def hits(iv, chrom, s, e):
    """Some merged interval of `iv` overlaps [s, e)."""
    v = iv.get(chrom)
    if v is None:
        return False
    i = bisect_right(v[0], e - 1) - 1
    return i >= 0 and v[1][i] > s


def inside(iv, chrom, s, e):
    """[s, e) lies inside one merged interval of `iv`."""
    v = iv.get(chrom)
    if v is None:
        return False
    i = bisect_right(v[0], s) - 1
    return i >= 0 and v[1][i] >= e


def counts(bam, annot):
    exons, genes, rrna = (load(annot / f) for f in ("exons.tsv", "genes.tsv", "rrna.tsv"))
    n = mt = rr = intron = 0
    for r in pysam.AlignmentFile(bam).fetch(until_eof=True):
        f = r.flag
        if f & 0x904 or (f & 0x1 and not f & 0x40):
            continue
        n += 1
        c = r.reference_name
        if c == "chrM":
            mt += 1
            continue
        blocks = r.get_blocks()
        if any(hits(rrna, c, s, e) for s, e in blocks):
            rr += 1
        if not any(hits(exons, c, s, e) for s, e in blocks) and inside(genes, c, blocks[0][0], blocks[-1][1]):
            intron += 1
    return n, mt, rr, intron


def bias3(bam, annot, samtools):
    out = subprocess.run([samtools, "bedcov", str(annot / "bias.bed"), bam], check=True, capture_output=True,
                         text=True).stdout
    cov = defaultdict(lambda: [0, 0])
    for line in out.splitlines():
        f = line.split("\t")
        gene, end = f[3].split("|")
        cov[gene][end == "3"] += int(f[4])
    return float(np.median([(c3 + 1) / (c5 + 1) for c5, c3 in cov.values()]))


def main(a):
    bam, annot, samtools, out = a[0], Path(a[1]), a[2], Path(a[3])
    n, mt, rr, intron = counts(bam, annot)
    res = {"n": n, "mt": mt / n, "rrna": rr / n, "intronic": intron / n, "bias3": bias3(bam, annot, samtools)}
    out.write_text(json.dumps(res))
    print(json.dumps(res))


if __name__ == "__main__":
    main(sys.argv[1:])

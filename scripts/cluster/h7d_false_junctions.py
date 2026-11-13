#!/usr/bin/env python3
"""fjx.py <truth_junctions.tsv> <junctions.tsv> <ref.fa.fai-indexed fasta>: false junctions (>=3 fragments, not in truth), all / non-canonical.

Motif from the reference (samtools faidx): GT-AG, GC-AG, AT-AC on either strand are canonical.
"""
import subprocess
import sys

truth = set()
with open(sys.argv[1]) as fh:
    next(fh)
    for line in fh:
        f = line.split("\t")
        truth.add((f[3], int(f[4]), int(f[5])))
false = []
with open(sys.argv[2]) as fh:
    next(fh)
    for line in fh:
        f = line.split("\t")
        k = (f[1], int(f[2]), int(f[3]))
        if int(f[5]) >= 3 and k not in truth:
            false.append(k)
regs = [f"{c}:{s + 1}-{s + 2}" for c, s, _ in false] + [f"{c}:{e - 1}-{e}" for c, _, e in false]
seqs = []
if regs:
    out = subprocess.run(["samtools", "faidx", sys.argv[3], *regs], capture_output=True, text=True, check=True).stdout
    seqs = [x.split("\n", 1)[1].replace("\n", "").upper() for x in out.split(">")[1:]]
n = len(false)
canon = {"GTAG", "CTAC", "GCAG", "CTGC", "ATAC", "GTAT"}
nc = sum(seqs[i] + seqs[n + i] not in canon for i in range(n))
print(f"{n}\t{nc}")

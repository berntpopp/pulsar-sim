#!/usr/bin/env python3
"""Count fragments per injected pseudoexon junction in each tool's BAM (primary, mapped, non-supplementary).

    python3 -I h7b_count.py <h7b_out>

Truth = `read_count` of the `cryptic_pseudoexon` rows in `<out>/sim/<CASE>/truth_junctions.tsv`.
A fragment counts once per junction if any primary mate has an `N` gap with exactly that intron.
"""
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

TOOLS = ("pulsar", "star", "hisat2")
CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


def truth_junctions(case_dir):
    rows = []
    with open(case_dir / "truth_junctions.tsv") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            r = dict(zip(hdr, line.rstrip("\n").split("\t")))
            if r["event_kind"] == "cryptic_pseudoexon":
                rows.append((r["chrom"], int(r["intron_start_0b"]), int(r["intron_end_0b"]), r["motif"], int(r["read_count"])))
    return rows


def count(bam, junctions):
    want = {(c, s, e) for c, s, e, _, _ in junctions}
    frags = defaultdict(set)
    chroms = {c for c, *_ in junctions}  # unsorted BAMs: stream and filter, no region index
    cmd = ["samtools", "view", "-F", "0x904", str(bam)]
    with subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True) as p:
        for line in p.stdout:
            f = line.split("\t", 6)
            if f[2] not in chroms:
                continue
            pos = int(f[3]) - 1
            for n, op in CIGAR.findall(f[5]):
                n = int(n)
                if op == "N" and (f[2], pos, pos + n) in want:
                    frags[(f[2], pos, pos + n)].add(f[0])
                if op in "MDN=X":
                    pos += n
    return {k: len(v) for k, v in frags.items()}


def main():
    out = Path(sys.argv[1])
    print("case\tjunction\tmotif\ttruth\t" + "\t".join(TOOLS))
    tot = defaultdict(int)
    for case in ("CASE_01", "CASE_02", "CASE_03", "CASE_04"):
        js = truth_junctions(out / "sim" / case)
        counts = {t: count(out / "cmp" / f"{case}.{t}.bam", js) for t in TOOLS}
        for c, s, e, motif, n in js:
            vals = [counts[t].get((c, s, e), 0) for t in TOOLS]
            tot["truth"] += n
            for t, v in zip(TOOLS, vals):
                tot[t] += v
            print(f"{case}\t{c}:{s}-{e}\t{motif}\t{n}\t" + "\t".join(map(str, vals)))
    print("TOTAL\t-\t-\t" + str(tot["truth"]) + "\t" + "\t".join(str(tot[t]) for t in TOOLS))


if __name__ == "__main__":
    main()

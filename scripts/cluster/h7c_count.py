#!/usr/bin/env python3
"""Count fragments on every private event's novel junction in each tool's BAM (H7b counter, all events).

    python3 -I h7c_count.py <setup_dir> <pulsar_align_dir>

Novel junctions = truth junctions of the event transcripts (`truth_events.tsv` event_tx_ids) with
`event_kind != annotated` in `<sample>/truth_junctions.tsv`. A fragment counts once per junction if
any primary mapped mate has an `N` gap with exactly that intron. BAMs: `<align>/<CASE>.bam` (PULSAR),
`<setup>/cmp/<CASE>.{star,hisat2,minimap2}.bam`. Prints a TSV with a pooled TOTAL row per kind.
"""
import csv
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


def rows(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def count(bam, want):
    frags = defaultdict(set)
    chroms = {c for c, _, _ in want}
    p = subprocess.Popen(["samtools", "view", "-F", "0x904", str(bam)], stdout=subprocess.PIPE, text=True)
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
    p.wait()
    return {k: len(v) for k, v in frags.items()}


def main():
    setup, align = Path(sys.argv[1]), Path(sys.argv[2])
    events = rows(setup / "sim/cohort/truth_sample_events.tsv")
    cases = sorted({e["sample_id"] for e in events})
    tools = {"pulsar": lambda c: align / f"{c}.bam"}
    for t in ("star", "star1", "hisat2", "hisat2_2p", "minimap2"):
        tools[t] = (lambda t: lambda c: setup / "cmp" / f"{c}.{t}.bam")(t)
    # a tool with a missing BAM (e.g. an aligner crash) reports NA for that case and is pooled
    # over the cases it has, as `found/truth`
    tools = {t: f for t, f in tools.items() if any(f(c).exists() for c in cases)}
    print("sample\tevent_id\tjunction\tmotif\ttruth\t" + "\t".join(tools))
    tot = defaultdict(lambda: defaultdict(int))
    for c in cases:
        txs = {r["event_id"]: set(r["event_tx_ids"].split(",")) for r in rows(setup / "sim" / c / "truth_events.tsv")}
        js = []
        for r in rows(setup / "sim" / c / "truth_junctions.tsv"):
            if r["event_kind"] == "annotated":
                continue
            for e in (e for e in events if e["sample_id"] == c and r["tx_id"] in txs.get(e["event_id"], ())):
                js.append((e["event_id"], (r["chrom"], int(r["intron_start_0b"]), int(r["intron_end_0b"])),
                           r["motif"], int(r["read_count"])))
        want = {k for _, k, _, _ in js}
        counts = {t: count(f(c), want) if f(c).exists() else None for t, f in tools.items()}
        for eid, k, motif, n in js:
            kind = eid.rsplit("_", 1)[0]
            tot[kind]["truth"] += n
            vals = []
            for t in tools:
                if counts[t] is None:
                    vals.append("NA")
                    continue
                vals.append(str(counts[t].get(k, 0)))
                tot[kind][t] += counts[t].get(k, 0)
                tot[kind][t + "_truth"] += n
            print(f"{c}\t{eid}\t{k[0]}:{k[1]}-{k[2]}\t{motif}\t{n}\t" + "\t".join(vals))
    for kind, t in sorted(tot.items()):
        print(f"TOTAL\t{kind}\t-\t-\t{t['truth']}\t" + "\t".join(f"{t[x]}/{t[x + '_truth']}" for x in tools))


if __name__ == "__main__":
    main()

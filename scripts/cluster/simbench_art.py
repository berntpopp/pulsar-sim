#!/usr/bin/env python3
"""H13: ART (art_illumina, a genomic simulator) on transcript sequences with the shared abundance table.

    simbench_art.py <counts.tsv> <txome.fa> <out_dir> <seed> <threads>   -> art1.fq art2.fq art.sam

ART simulates a fixed number of read pairs per input sequence (-c), so transcripts are grouped by their
fragment count and ART runs once per group (groups in parallel, `threads` at a time). HiSeq 2000 profile
(HS20), 2x75, fragments 185 +- 90 as for every other short-read simulator.
"""
import os
import subprocess
import sys
from collections import defaultdict
from multiprocessing import Pool


def run(job):
    i, n, fa, out, seed = job
    subprocess.run(["art_illumina", "-ss", "HS20", "-i", fa, "-p", "-l", "75", "-c", str(n), "-m", "185",
                    "-s", "90", "-rs", str(seed + i), "-sam", "-na", "-q", "-o", f"{out}/g{i}_"], check=True,
                   stdout=subprocess.DEVNULL)
    return i


def main():
    counts_f, txfa, out, seed, threads = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
    want = {}
    for line in open(counts_f):
        t, n = line.split()
        want[t] = int(n)
    seqs, name = {}, None
    for line in open(txfa):
        if line[0] == ">":
            name = line[1:].split()[0]
            seqs[name] = [] if name in want else None
        elif seqs.get(name) is not None:
            seqs[name].append(line.strip())
    groups = defaultdict(list)
    for t, n in want.items():
        groups[n].append(t)
    os.makedirs(f"{out}/tmp", exist_ok=True)
    jobs = []
    for i, n in enumerate(sorted(groups)):
        fa = f"{out}/tmp/g{i}.fa"
        with open(fa, "w") as fh:
            for t in sorted(groups[n]):
                fh.write(f">{t}\n{''.join(seqs[t])}\n")
        jobs.append((i, n, fa, f"{out}/tmp", seed))
    with Pool(threads) as pool:
        done = pool.map(run, jobs)
    with open(f"{out}/art1.fq", "w") as r1, open(f"{out}/art2.fq", "w") as r2, open(f"{out}/art.sam", "w") as sam:
        for i in sorted(done):
            for src, dst in ((f"{out}/tmp/g{i}_1.fq", r1), (f"{out}/tmp/g{i}_2.fq", r2)):
                with open(src) as fh:
                    dst.write(fh.read())
            for p in (f"{out}/tmp/g{i}_1.sam", f"{out}/tmp/g{i}_2.sam", f"{out}/tmp/g{i}_.sam"):
                if os.path.exists(p):
                    with open(p) as fh:
                        sam.writelines(l for l in fh if l[0] != "@")
    subprocess.run(["rm", "-rf", f"{out}/tmp"], check=True)
    print(f"art groups {len(jobs)} transcripts {len(want)}")


if __name__ == "__main__":
    main()

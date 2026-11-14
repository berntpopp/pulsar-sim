#!/usr/bin/env python3
"""cand.py: which fragments a selective re-align would buffer (from `samtools calmd -e` SAM on stdin).

Rules per primary mate (a fragment is a candidate if any mate hits one):
  clip     soft clip in CIGAR
  term     mismatch or indel within W bp of a read end (aligned part)
  pair     unmapped, mate unmapped, or not a proper pair
Prints counts per rule (fragments) and, with a names file, how many named fragments are candidates.
    samtools calmd -e x.bam ref.fa | cand.py [W] [names.txt]
"""
import re
import sys
from collections import Counter

CIG = re.compile(r"(\d+)([MIDNSHP=X])")
W = int(sys.argv[1]) if len(sys.argv) > 1 else 12
names = set(open(sys.argv[2]).read().split()) if len(sys.argv) > 2 else set()


def rules(f):
    flag = int(f[1])
    out = set()
    if flag & 4 or flag & 8 or (flag & 1 and not flag & 2):
        out.add("pair")
    if flag & 4:
        return out
    ops = [(int(n), op) for n, op in CIG.findall(f[5])]
    if any(op == "S" for _, op in ops):
        out.add("clip")
    seq, q, events = f[9], 0, []
    lo = ops[0][0] if ops and ops[0][1] == "S" else 0
    hi = len(seq) - (ops[-1][0] if ops and ops[-1][1] == "S" else 0)
    for n, op in ops:
        if op in "M=X":
            events += [q + i for i in range(n) if seq[q + i] != "="]
            q += n
        elif op == "I":
            events.append(q)
            q += n
        elif op == "D":
            events.append(q)
        elif op == "S":
            q += n
    if any(p - lo < W or hi - 1 - p < W for p in events):
        out.add("term")
    return out


frag = {}
for line in sys.stdin:
    if line[0] == "@":
        continue
    f = line.split("\t", 10)
    if int(f[1]) & 0x900:
        continue
    frag.setdefault(f[0], set()).update(rules(f))
tot = Counter()
for n, r in frag.items():
    for x in r:
        tot[x] += 1
    tot["any"] += bool(r)
print(f"fragments {len(frag)}; W={W}")
for k in ("clip", "term", "pair", "any"):
    print(f"{k}\t{tot[k]}\t{tot[k] / max(len(frag), 1):.4f}")
if names:
    hit = [n for n in names if frag.get(n)]
    print(f"named {len(names)} found {sum(n in frag for n in names)} candidates {len(hit)}")
    for n in sorted(names - set(hit)):
        print("not_candidate", n, sep="\t")

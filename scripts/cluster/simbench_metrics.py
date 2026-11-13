#!/usr/bin/env python3
"""H13 realism extras not covered by `pulsar-sim realism` (stdlib only).

    samtools view -F 0x904 aln.bam | simbench_metrics.py extract <gtf> [max_reads] > m.json
    simbench_metrics.py compare <sim.json> <real.json>                                > d.json
    simbench_metrics.py selftest

Per primary mapped alignment (first max_reads, default 200000; inputs are in shuffled order):
- `region`: exonic (>= 50% of aligned bases in annotated exons) / intronic (else inside a gene span) /
  intergenic;
- `jx_annot`: junctions annotated in the GTF vs unannotated;
- `overhang`: per junction, the shorter of the two flanking aligned segments (bp, capped at 100);
- `gc`: read GC fraction (50 bins);
- `genebody`: 20-bin 5'->3' coverage over reads whose aligned blocks fall inside the exons of one
  `Ensembl_canonical` transcript (relative transcript position of every aligned base, sampled);
- `txcov`: fraction of that transcript covered by the read (10 bins; long-read full-length-ness).
compare: Jensen-Shannon divergence (bits) per histogram plus the summary fractions of both sides.
"""
import bisect
import json
import math
import re
import sys
from collections import defaultdict

CIG = re.compile(r"(\d+)([MIDNSHP=X])")
BIN = 100_000


def load_gtf(path):
    exons, genes, introns, canon = defaultdict(list), defaultdict(list), set(), {}
    tx_ex, tx_meta = defaultdict(list), {}
    with open(path) as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            s, e = int(f[3]) - 1, int(f[4])
            if f[2] == "gene":
                genes[f[0]].append((s, e))
            elif f[2] == "exon":
                exons[f[0]].append((s, e))
                t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1)
                tx_ex[t].append((s, e))
                if t not in tx_meta:
                    tx_meta[t] = (f[0], f[6], 'tag "Ensembl_canonical"' in f[8])
    for t, es in tx_ex.items():
        es.sort()
        c, strand, is_canon = tx_meta[t]
        for i in range(len(es) - 1):
            introns.add((c, es[i][1], es[i + 1][0]))
        if is_canon:
            canon[t] = (c, strand, es)
    return merge_all(exons), merge_all(genes), introns, canon


def merge_all(d):
    out = {}
    for c, iv in d.items():
        iv.sort()
        m = []
        for s, e in iv:
            if m and s <= m[-1][1]:
                m[-1] = (m[-1][0], max(m[-1][1], e))
            else:
                m.append((s, e))
        out[c] = ([s for s, _ in m], m)
    return out


def covered(idx, chrom, s, e):
    """Bases of [s, e) inside merged intervals idx[chrom]."""
    if chrom not in idx:
        return 0
    starts, iv = idx[chrom]
    i, tot = max(0, bisect.bisect_right(starts, s) - 1), 0
    while i < len(iv) and iv[i][0] < e:
        tot += max(0, min(e, iv[i][1]) - max(s, iv[i][0]))
        i += 1
    return tot


def canon_index(canon):
    idx = defaultdict(list)
    for t, (c, strand, es) in canon.items():
        for b in range(es[0][0] // BIN, es[-1][1] // BIN + 1):
            idx[(c, b)].append(t)
    return idx


def tx_pos(es, strand, g):
    """Genomic base g -> 5'->3' transcript offset, or None if not exonic."""
    off = 0
    for s, e in es:
        if s <= g < e:
            off += g - s
            break
        off += e - s
    else:
        return None
    return off if strand == "+" else sum(e - s for s, e in es) - 1 - off


def inside(es, blocks):
    return all(any(s - 5 <= a and b <= e + 5 for s, e in es) for a, b in blocks)


def extract(gtf, lines, max_reads=200_000):
    exons, genes, introns, canon = load_gtf(gtf)
    cidx = canon_index(canon)
    h = {"region": defaultdict(int), "jx_annot": defaultdict(int), "overhang": [0] * 101,
         "gc": [0] * 50, "genebody": [0] * 20, "txcov": [0] * 10}
    n = 0
    for line in lines:
        f = line.split("\t", 10)
        flag = int(f[1])
        if flag & 0x904:
            continue
        n += 1
        if n > max_reads:
            break
        chrom, r, segs, blocks, juncs = f[2], int(f[3]) - 1, [0], [], []
        for k, op in CIG.findall(f[5]):
            k = int(k)
            if op in "M=X":
                blocks.append((r, r + k))
                segs[-1] += k
                r += k
            elif op == "D":
                r += k
            elif op == "N":
                juncs.append((r, r + k))
                segs.append(0)
                r += k
        alen = sum(e - s for s, e in blocks)
        if not alen:
            continue
        ex = sum(covered(exons, chrom, s, e) for s, e in blocks)
        if 2 * ex >= alen:
            h["region"]["exonic"] += 1
        elif covered(genes, chrom, blocks[0][0], blocks[-1][1]):
            h["region"]["intronic"] += 1
        else:
            h["region"]["intergenic"] += 1
        for i, (s, e) in enumerate(juncs):
            h["jx_annot"]["annotated" if (chrom, s, e) in introns else "unannotated"] += 1
            h["overhang"][min(100, segs[i], segs[i + 1])] += 1
        seq = f[9].upper()
        if seq != "*":
            gc = (seq.count("G") + seq.count("C")) / max(1, len(seq))
            h["gc"][min(49, int(gc * 50))] += 1
        cands = [t for t in cidx.get((chrom, blocks[0][0] // BIN), []) if inside(canon[t][2], blocks)]
        if cands:
            c, strand, es = canon[min(cands)]
            tl = sum(e - s for s, e in es)
            ps = [tx_pos(es, strand, g) for s, e in blocks for g in range(s, e, 10)]
            ps = [p for p in ps if p is not None]
            for p in ps:
                h["genebody"][min(19, p * 20 // tl)] += 1
            if ps:
                h["txcov"][min(9, int(10 * (max(ps) - min(ps) + 10) / tl))] += 1
    h["n_reads"] = min(n, max_reads)
    return {k: (dict(v) if isinstance(v, defaultdict) else v) for k, v in h.items()}


def norm(v):
    if isinstance(v, dict):
        keys = sorted(v)
        v = [v[k] for k in keys]
    t = sum(v)
    return [x / t for x in v] if t else v


def jsd(p, q):
    def kl(a, b):
        return sum(x * math.log2(x / y) for x, y in zip(a, b) if x > 0)
    m = [(a + b) / 2 for a, b in zip(p, q)]
    return (kl(p, m) + kl(q, m)) / 2


def frac(d, k):
    t = sum(d.values())
    return d.get(k, 0) / t if t else None


def median_hist(v):
    t, acc = sum(v), 0
    for i, x in enumerate(v):
        acc += x
        if t and acc >= t / 2:
            return i
    return None


def compare(sim, real):
    out = {}
    for k in ("region", "jx_annot"):
        keys = sorted(set(sim[k]) | set(real[k]))
        p = norm([sim[k].get(x, 0) for x in keys])
        q = norm([real[k].get(x, 0) for x in keys])
        out[f"{k}_jsd"] = jsd(p, q) if sum(p) and sum(q) else None
    for k in ("overhang", "gc", "genebody", "txcov"):
        p, q = norm(sim[k]), norm(real[k])
        out[f"{k}_jsd"] = jsd(p, q) if sum(p) and sum(q) else None
    for side, d in (("sim", sim), ("real", real)):
        out[f"{side}_intronic"] = frac(d["region"], "intronic")
        out[f"{side}_intergenic"] = frac(d["region"], "intergenic")
        out[f"{side}_unannot_jx"] = frac(d["jx_annot"], "unannotated")
        out[f"{side}_gc_median"] = (median_hist(d["gc"]) or 0) / 50
        out[f"{side}_genebody_3p_5p"] = (sum(d["genebody"][15:]) / max(1, sum(d["genebody"][:5])))
    return out


def selftest():
    import os
    import tempfile
    gtf = ('chr1\tx\tgene\t101\t400\t.\t+\t.\tgene_id "g";\n'
           'chr1\tx\texon\t101\t200\t.\t+\t.\tgene_id "g"; transcript_id "t"; tag "Ensembl_canonical";\n'
           'chr1\tx\texon\t301\t400\t.\t+\t.\tgene_id "g"; transcript_id "t"; tag "Ensembl_canonical";\n')
    with tempfile.NamedTemporaryFile("w", suffix=".gtf", delete=False) as fh:
        fh.write(gtf)
    sam = ["a\t0\tchr1\t151\t60\t50M100N50M\t*\t0\t0\t" + "G" * 100 + "\t*\n",
           "b\t0\tchr1\t221\t60\t50M\t*\t0\t0\t" + "A" * 50 + "\t*\n",
           "c\t0\tchr1\t1001\t60\t50M\t*\t0\t0\t" + "A" * 50 + "\t*\n"]
    h = extract(fh.name, sam)
    os.unlink(fh.name)
    assert h["region"] == {"exonic": 1, "intronic": 1, "intergenic": 1}, h["region"]
    assert h["jx_annot"] == {"annotated": 1} and h["overhang"][50] == 1, h
    assert h["gc"][49] == 1 and sum(h["genebody"]) == 10, h
    d = compare(h, h)
    assert d["gc_jsd"] == 0 and d["region_jsd"] == 0
    print("selftest ok")


if __name__ == "__main__":
    a = sys.argv[1:]
    if a == ["selftest"]:
        selftest()
    elif a[0] == "extract":
        print(json.dumps(extract(a[1], sys.stdin, int(a[2]) if len(a) > 2 else 200_000)))
    elif a[0] == "compare":
        print(json.dumps(compare(json.load(open(a[1])), json.load(open(a[2]))), indent=1))

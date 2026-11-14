#!/usr/bin/env python3
"""H13: score one aligner BAM against a normalised simulator truth (simbench_truth.py), stdlib only.

    samtools view -F 0x904 aln.bam | simbench_score.py <truth.tsv> > score.json
    simbench_score.py selftest

The same rules for every simulator and aligner:
- a primary alignment is correct if it is on the truth chromosome and its aligned reference bases
  overlap the truth blocks by >= 50% of the smaller of the two (soft clips and partial alignments
  of the right locus count; a paralog or wrong locus does not);
- mapping precision = correct / primary-mapped truth reads, recall = correct / truth reads;
- read junction recall = truth junctions found exactly in the read's primary alignment / truth
  junctions (exact truth only); read junction precision = alignment junctions that are truth
  junctions of that read (or of its transcript when exact = 0) / alignment junctions;
- junction-set F1 over unique (chrom, start, end) junctions with >= 1 truth read vs >= 1 aligned read.
"""
import json
import re
import sys

CIG = re.compile(r"(\d+)([MIDNSHP=X])")


def parse_iv(s):
    return [] if s == "." else [tuple(map(int, x.split("-"))) for x in s.split(";")]


def aln_blocks(pos1, cigar):
    r, blocks, introns = pos1 - 1, [], []
    for n, op in CIG.findall(cigar):
        n = int(n)
        if op in "M=X":
            blocks.append((r, r + n))
            r += n
        elif op == "D":
            r += n
        elif op == "N":
            introns.append((r, r + n))
            r += n
    return blocks, introns


def overlap(a, b):
    i = j = tot = 0
    while i < len(a) and j < len(b):
        lo, hi = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        tot += max(0, hi - lo)
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return tot


def gtf_introns(path):
    """(chrom, start, end) introns of an annotation (0-based half-open), for the novel-junction split."""
    ex = {}
    for line in open(path):
        f = line.split("\t")
        if len(f) < 9 or f[2] != "exon":
            continue
        t = f[8].split('transcript_id "', 1)[1].split('"', 1)[0]
        ex.setdefault(t, (f[0], []))[1].append((int(f[3]) - 1, int(f[4])))
    out = set()
    for c, es in ex.values():
        es.sort()
        out.update((c, es[i][1], es[i + 1][0]) for i in range(len(es) - 1))
    return out


def novelty(j, known, starts, ends):
    """pulsar-sim truth_junction_novelty classes: annotated / nic (both sites known) / nnc (strand-agnostic)."""
    if j in known:
        return "annotated"
    return "nic" if (j[0], j[1]) in starts and (j[0], j[2]) in ends else "nnc"


OH_BINS = (5, 10, 20, 10**9)  # junction overhang bins: 1-5, 6-10, 11-20, > 20 bp


def overhangs(blocks):
    """Truth junction -> min(aligned bases of the flanking blocks)."""
    return {(blocks[i][1], blocks[i + 1][0]): min(blocks[i][1] - blocks[i][0], blocks[i + 1][1] - blocks[i + 1][0])
            for i in range(len(blocks) - 1)}


def score(truth_lines, sam_lines, known=None):
    truth = {}
    for line in truth_lines:
        f = line.rstrip("\n").split("\t")
        if f[0] == "qname":
            continue
        truth[(f[0], int(f[1]))] = (f[2], f[4], f[5], f[6] == "1")
    n_truth = len(truth)
    spliced = sum(1 for t in truth.values() if t[2] != ".")
    mapped = correct = corr_spliced = 0
    jx_found = jx_c = jx_c_ok = nov_t = nov_found = 0
    oh_t, oh_f = [0] * len(OH_BINS), [0] * len(OH_BINS)
    tset, cset, seen = set(), set(), set()
    if known is not None:
        starts, ends = {(c, a) for c, a, _ in known}, {(c, b) for c, _, b in known}
        cls = lambda c, j: novelty((c, j[0], j[1]), known, starts, ends)
        by_t, by_f = {"nic": 0, "nnc": 0}, {"nic": 0, "nnc": 0}
    for (_, _), (chrom, _, intr, exact) in truth.items():
        if exact:
            for s, e in parse_iv(intr):
                tset.add((chrom, s, e))
    for line in sam_lines:
        f = line.split("\t", 6)
        flag = int(f[1])
        if flag & 0x904:
            continue
        mate = 1 if flag & 0x40 else 2 if flag & 0x80 else 0
        key = (f[0], mate)
        t = truth.get(key)
        if t is None or key in seen:
            continue
        seen.add(key)
        mapped += 1
        chrom, tb, ti, exact = t
        cb, ci = aln_blocks(int(f[3]), f[5])
        tb = parse_iv(tb)
        tl = sum(e - s for s, e in tb)
        cl = sum(e - s for s, e in cb)
        ok = f[2] == chrom and 2 * overlap(tb, cb) >= min(tl, cl) > 0
        correct += ok
        tj = set(parse_iv(ti))
        corr_spliced += ok and bool(tj)
        if exact:
            jx_found += sum(1 for j in ci if j in tj and f[2] == chrom)
            for j, oh in overhangs(tb).items():
                k = next(i for i, hi in enumerate(OH_BINS) if oh <= hi)
                oh_t[k] += 1
                oh_f[k] += j in ci and f[2] == chrom
            if known is not None:
                nov = {j for j in tj if (chrom, j[0], j[1]) not in known}
                nov_t += len(nov)
                nov_found += sum(1 for j in ci if j in nov and f[2] == chrom)
                for j in nov:
                    by_f[cls(chrom, j)] += j in ci and f[2] == chrom
        jx_c += len(ci)
        jx_c_ok += sum(1 for j in ci if j in tj and f[2] == chrom)
        for s, e in ci:
            cset.add((f[2], s, e))
    # unmapped truth reads still owe their junctions to the recall denominator
    jx_total = sum(len(parse_iv(t[2])) for t in truth.values() if t[3])
    exact_any = any(t[3] for t in truth.values())
    prec = correct / max(1, mapped)
    rec = correct / max(1, n_truth)
    f1 = 2 * prec * rec / max(1e-12, prec + rec)
    tp = len(tset & cset)
    sp, sr = tp / max(1, len(cset)), tp / max(1, len(tset))
    out = {
        "n_truth": n_truth, "n_mapped": mapped, "n_correct": correct,
        "map_precision": prec, "map_recall": rec, "map_f1": f1,
        "spliced_truth": spliced, "spliced_recall": corr_spliced / max(1, spliced),
        "read_jx_recall": jx_found / max(1, jx_total) if exact_any else None,
        "read_jx_precision": jx_c_ok / max(1, jx_c),
        "jxset_precision": sp if exact_any else None,
        "jxset_recall": sr if exact_any else None,
        "jxset_f1": 2 * sp * sr / max(1e-12, sp + sr) if exact_any else None,
        "n_truth_junctions": len(tset), "n_aln_junctions": len(cset),
        "read_jx_recall_by_overhang": {f"<={hi}" if hi < 10**9 else ">20": (oh_f[i] / oh_t[i] if oh_t[i] else None, oh_t[i])
                                       for i, hi in enumerate(OH_BINS)},
    }
    if known is not None:  # novel = truth junctions absent from the annotation the aligner was given
        tn = {j for j in tset if j not in known}
        nov_reads_total = sum(1 for t in truth.values() if t[3] for s, e in parse_iv(t[2]) if (t[0], s, e) not in known)
        out.update({"novel_truth_junctions": len(tn), "novel_jxset_recall": len(tn & cset) / max(1, len(tn)),
                    "novel_read_jx_recall": nov_found / max(1, nov_reads_total),
                    "novel_aln_junctions_false": len({j for j in cset if j not in known} - tset)})
        false = {j for j in cset if j not in known} - tset
        for t in truth.values():  # denominators over all truth reads, mapped or not, as for novel_read_jx_recall
            if t[3]:
                for s_, e_ in parse_iv(t[2]):
                    if (t[0], s_, e_) not in known:
                        by_t[cls(t[0], (s_, e_))] += 1
        for k in ("nic", "nnc"):
            tk = {j for j in tn if novelty(j, known, starts, ends) == k}
            out[f"{k}_truth_junctions"] = len(tk)
            out[f"{k}_jxset_recall"] = len(tk & cset) / max(1, len(tk))
            out[f"{k}_read_jx_recall"] = by_f[k] / max(1, by_t[k])
            out[f"{k}_truth_read_jx"] = by_t[k]
            out[f"{k}_false_junctions"] = sum(1 for j in false if novelty(j, known, starts, ends) == k)
    return out


def selftest():
    truth = ["qname\tmate\tchrom\tstrand\tblocks\tintrons\texact\n",
             "a\t1\tchr1\t+\t100-110;200-220\t110-200\t1\n",
             "b\t0\tchr1\t+\t500-600\t.\t1\n",
             "c\t0\tchr2\t+\t500-600\t.\t1\n"]
    sam = ["a\t65\tchr1\t101\t60\t10M90N20M\n",
           "b\t0\tchr1\t5001\t60\t100M\n",
           "c\t0\tchr2\t481\t60\t20S80M\n"]  # c: 80 bases at 480-560 overlap 60 of truth: >= 40 ok
    s = score(truth, sam)
    assert s["n_correct"] == 2 and s["n_mapped"] == 3, s
    assert s["read_jx_recall"] == 1.0 and s["jxset_f1"] == 1.0, s
    # known: introns 10-50 and 60-200 -> truth 110-200 is nnc (start unknown); a false 10-200 is nic
    known = {("chr1", 10, 50), ("chr1", 60, 200)}
    s = score(truth + ["d\t0\tchr1\t+\t0-10\t.\t1\n", "e\t0\tchr1\t+\t100-110;200-220\t110-200\t1\n"],
              sam + ["d\t0\tchr1\t1\t60\t10M190N20M\n"], known)
    assert s["nnc_truth_read_jx"] == 2 and s["nnc_read_jx_recall"] == 0.5 == s["novel_read_jx_recall"], s
    assert s["nnc_truth_junctions"] == 1 and s["nic_truth_junctions"] == 0, s
    assert s["nic_false_junctions"] == 1 and s["nnc_false_junctions"] == 0, s
    print("selftest ok")


if __name__ == "__main__":
    if sys.argv[1:] == ["selftest"]:
        selftest()
    else:
        known = gtf_introns(sys.argv[2]) if len(sys.argv) > 2 else None
        with open(sys.argv[1]) as fh:
            print(json.dumps(score(fh, sys.stdin, known), indent=1, sort_keys=True))

#!/usr/bin/env python3
"""H8: classify truth CIGAR indels not recovered by a candidate alignment (stdlib only).

usage: h8_indel_diag.py truth.sam cand.sam ref.fa truth_variants.vcf out.json
(SAM bodies from `samtools view`, no header.)
"""
import bisect
import json
import re
import sys
from collections import Counter, defaultdict

CIG = re.compile(r"(\d+)([MIDNSHP=X])")
WIN = 10


class Fasta:
    def __init__(self, path):
        self.fh = open(path, "rb")
        self.idx = {}
        for line in open(path + ".fai"):
            name, ln, off, lb, lw = line.split("\t")[:5]
            self.idx[name] = (int(ln), int(off), int(lb), int(lw))

    def fetch(self, chrom, start, end):
        ln, off, lb, lw = self.idx[chrom]
        start, end = max(0, start), min(ln, end)
        if end <= start:
            return ""
        a = off + (start // lb) * lw + start % lb
        b = off + (end // lb) * lw + end % lb
        self.fh.seek(a)
        return self.fh.read(b - a).decode().replace("\n", "").replace("\r", "").upper()


def parse(line):
    f = line.split("\t", 11)
    return {"q": f[0], "flag": int(f[1]), "chrom": f[2], "pos": int(f[3]) - 1,
            "cig": [(int(n), op) for n, op in CIG.findall(f[5])], "seq": f[9]}


def indels(a):
    """(is_ins, ref_pos, len, read_off, ins_seq)."""
    r, q, out = a["pos"], 0, []
    for n, op in a["cig"]:
        if op in "M=X":
            r += n; q += n
        elif op == "I":
            out.append((True, r, n, q, a["seq"][q:q + n])); q += n
        elif op == "D":
            out.append((False, r, n, q, "")); r += n
        elif op == "N":
            r += n
        elif op == "S":
            q += n
    return out


def ref_end(a):
    return a["pos"] + sum(n for n, op in a["cig"] if op in "M=XDN")


def normalise(ref, base, ind):
    """Left/right-most equivalent ref position of an indel; ref covers [base, base+len)."""
    is_ins, p, n, _, s = ind
    if is_ins:
        lp, ls = p, s
        while lp - 1 >= base and ls and ref[lp - 1 - base] == ls[-1]:
            ls = ls[-1] + ls[:-1]; lp -= 1
        rp, rs = p, s
        while rp - base < len(ref) and rs and ref[rp - base] == rs[0]:
            rs = rs[1:] + rs[0]; rp += 1
        return lp, rp
    lp = p
    while lp - 1 >= base and lp + n - 1 - base < len(ref) and ref[lp - 1 - base] == ref[lp + n - 1 - base]:
        lp -= 1
    rp = p
    while rp + n - base < len(ref) and ref[rp - base] == ref[rp + n - base]:
        rp += 1
    return lp, rp


def score(a, seq, ref, base):
    """BWA-like affine score: +1 match, -4 mismatch, -(6+len) gap; clips and N cost 0."""
    r, q, s = a["pos"], 0, 0
    for n, op in a["cig"]:
        if op in "M=X":
            for i in range(n):
                rb = ref[r + i - base] if 0 <= r + i - base < len(ref) else "N"
                s += 1 if seq[q + i] == rb else -4
            r += n; q += n
        elif op in "ID":
            s -= 6 + n
            if op == "I": q += n
            else: r += n
        elif op == "N":
            r += n
        elif op == "S":
            q += n
    return s


def clip_ranges(a, qlen):
    lead = a["cig"][0][0] if a["cig"] and a["cig"][0][1] == "S" else 0
    tail = a["cig"][-1][0] if a["cig"] and a["cig"][-1][1] == "S" else 0
    return lead, qlen - tail


def introns(a):
    r, out = a["pos"], []
    for n, op in a["cig"]:
        if op == "N":
            out.append((r, r + n))
        if op in "M=XDN":
            r += n
    return out


def load_vcf(path):
    v = defaultdict(list)
    for line in open(path):
        if line[0] == "#":
            continue
        f = line.split("\t", 6)
        ref, alts = f[3], f[4].split(",")
        for alt in alts:
            if len(ref) != len(alt) and alt[0] != "<":
                v[f[0]].append(int(f[1]))  # 1-based anchor => 0-based indel start
    for k in v:
        v[k].sort()
    return v


def germline(vcf, chrom, lp, rp):
    lst = vcf.get(chrom, [])
    i = bisect.bisect_left(lst, lp - 2)
    return i < len(lst) and lst[i] <= rp + 2


def len_bin(n):
    return "1" if n == 1 else "2-5" if n <= 5 else "6-15" if n <= 15 else ">15"


def classify(t, c, ind, fa, tn):
    """Return category for an indel NOT recovered by the +-10bp scorer."""
    if c is None:
        return "a_unmapped"
    if c["chrom"] != t["chrom"] or (c["flag"] & 16) != (t["flag"] & 16) \
            or c["pos"] > ref_end(t) or ref_end(c) < t["pos"]:
        return "a_elsewhere"
    base = min(t["pos"], c["pos"]) - 200
    ref = fa.fetch(t["chrom"], max(0, base), max(ref_end(t), ref_end(c)) + 200)
    base = max(0, base)
    for ci in indels(c):
        if ci[0] == ind[0] and normalise(ref, base, ci) == tn:
            return "c_repeat_shift"
    p = ind[1]
    if any(abs(p - s) <= WIN or abs(p - e) <= WIN for s, e in introns(c) + introns(t)):
        return "d_near_junction"
    lo, hi = clip_ranges(c, len(t["seq"]))
    if ind[3] < lo or ind[3] >= hi:
        return "b_softclip"
    if score(c, t["seq"], ref, base) >= score(t, t["seq"], ref, base):
        return "c_equiv_or_better_score"
    return "e_missed"


def main(truth_sam, cand_sam, fasta, vcf_path, out):
    fa, vcf = Fasta(fasta), load_vcf(vcf_path)
    cand = {}
    for line in open(cand_sam):
        a = parse(line)
        if a["flag"] & 0x904 == 0:
            cand[(a["q"], a["flag"] & 0xC0)] = a
    tot, hit, miss = Counter(), Counter(), Counter()
    shift_range = Counter()
    for line in open(truth_sam):
        t = parse(line)
        tinds = indels(t)
        if not tinds:
            continue
        c = cand.get((t["q"], t["flag"] & 0xC0))
        tref_base = max(0, t["pos"] - 200)
        tref = fa.fetch(t["chrom"], tref_base, ref_end(t) + 200)
        cinds = indels(c) if c and c["chrom"] == t["chrom"] else []
        for ind in tinds:
            tn = normalise(tref, tref_base, ind)
            kind = "germline" if germline(vcf, t["chrom"], *tn) else "seq_error"
            key = (len_bin(ind[2]), kind)
            tot[key] += 1
            shift_range["gt10" if tn[1] - tn[0] > WIN else "le10"] += 1
            if any(ci[0] == ind[0] and abs(ci[1] - ind[1]) <= WIN for ci in cinds):
                hit[key] += 1
                continue
            miss[(classify(t, c, ind, fa, tn),) + key] += 1
    res = {"total": sum(tot.values()), "recovered": sum(hit.values()),
           "by_stratum": {f"{k[0]}|{k[1]}": [tot[k], hit[k]] for k in sorted(tot)},
           "misses": {"|".join(k): v for k, v in sorted(miss.items())},
           "repeat_shift_range": dict(shift_range)}
    json.dump(res, open(out, "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:6])

#!/usr/bin/env python3
"""H17 fusion panel -> pulsar-sim `[[event]] kind = "fusion"` TOML (stdlib only, run with -I).

  python3 -I h17_panel.py bed > seraseq_hg19.bed              # hg19 breakpoint bases to lift
  CrossMap bed hg19ToHg38.over.chain.gz seraseq_hg19.bed seraseq_hg38.bed
  python3 -I h17_panel.py events <gencode.v46.gtf> seraseq_hg38.bed > events.toml   # gate-2 table on stderr

Panel A: the 16 two-gene fusions of the Seraseq Fusion RNA Mix v4 technical spreadsheet
(SeraCare MKT-00482 Rev 1, "5' Partner Last Base" / "3' Partner First Base", GRCh37.p13; EGFRvIII
and MET exon 14 skipping are single-gene and excluded), placed on the GENCODE v46 transcript
(MANE Select first) whose exon boundaries coincide with the lifted bases; plus BCR-ABL1 e14a2
(K562). Panel B: 7 further known partner pairs with synthetic intra-exonic / intronic breakpoints.
"""

import re
import sys
from collections import defaultdict

# (name, 5' gene, hg19 chrom, 5' last base, 3' gene, hg19 chrom, 3' first base), MKT-00482 Rev 1.
SERASEQ = [
    ("CCDC6-RET", "CCDC6", "chr10", 61665880, "RET", "chr10", 43612032),
    ("CD74-ROS1", "CD74", "chr5", 149784243, "ROS1", "chr6", 117645578),
    ("EGFR-SEPTIN14", "EGFR", "chr7", 55268106, "SEPTIN14", "chr7", 55863785),
    ("EML4-ALK", "EML4", "chr2", 42522656, "ALK", "chr2", 29446394),
    ("ETV6-NTRK3", "ETV6", "chr12", 12022903, "NTRK3", "chr15", 88483984),
    ("FGFR3-BAIAP2L1", "FGFR3", "chr4", 1808661, "BAIAP2L1", "chr7", 97991744),
    ("FGFR3-TACC3", "FGFR3", "chr4", 1808661, "TACC3", "chr4", 1741429),
    ("KIF5B-RET", "KIF5B", "chr10", 32306071, "RET", "chr10", 43609928),
    ("LMNA-NTRK1", "LMNA", "chr1", 156100564, "NTRK1", "chr1", 156844698),
    ("NCOA4-RET", "NCOA4", "chr10", 51582939, "RET", "chr10", 43612032),
    ("PAX8-PPARG", "PAX8", "chr2", 113992971, "PPARG", "chr3", 12421203),
    ("SLC34A2-ROS1", "SLC34A2", "chr4", 25665952, "ROS1", "chr6", 117645578),
    ("SLC45A3-BRAF", "SLC45A3", "chr1", 205649522, "BRAF", "chr7", 140494267),
    ("TFG-NTRK1", "TFG", "chr3", 100451516, "NTRK1", "chr1", 156844363),
    ("TMPRSS2-ERG", "TMPRSS2", "chr21", 42870117, "ERG", "chr21", 39956869),
    ("TPM3-NTRK1", "TPM3", "chr1", 154142876, "NTRK1", "chr1", 156844363),
]

# (name, 5' gene, 5' exon, 3' gene, 3' exon, breakpoint style); exon numbers on the MANE transcript;
# 'intra' = mid-exon on both sides, 'intron' = 60 bp of retained intron on both sides.
EXTRA = [
    ("BCR-ABL1", "BCR", 14, "ABL1", 2, "exon"),  # e14a2 (b3a2), K562
    ("PML-RARA", "PML", 6, "RARA", 3, "intra"),
    ("RUNX1-RUNX1T1", "RUNX1", 6, "RUNX1T1", 2, "intron"),
    ("EWSR1-FLI1", "EWSR1", 7, "FLI1", 6, "intra"),
    ("KMT2A-AFF1", "KMT2A", 9, "AFF1", 4, "intron"),
    ("NPM1-ALK", "NPM1", 4, "ALK", 20, "intra"),
    ("SS18-SSX1", "SS18", 10, "SSX1", 6, "intron"),
    ("CBFB-MYH11", "CBFB", 5, "MYH11", 33, "intra"),
    ("GOPC-ROS1", "GOPC", 8, "ROS1", 35, "intra"),  # 6q22 deletion
    ("STIL-TAL1", "STIL", 1, "TAL1", 3, "intron"),  # 1p33 deletion
    ("KIAA1549-BRAF", "KIAA1549", 16, "BRAF", 9, "exon"),  # 7q34 tandem duplication
]


def attr(attrs, key):
    m = re.search(key + r' "([^"]+)"', attrs)
    return m.group(1) if m else None


def load_gtf(path, genes):
    """gene_name -> {tx_id: dict(strand, chrom, exons (tx order), rank)} for `genes`."""
    txs = defaultdict(dict)
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 9 or c[2] != "exon":
                continue
            name = attr(c[8], "gene_name")
            if name not in genes:
                continue
            tx = attr(c[8], "transcript_id")
            rec = txs[name].setdefault(tx, {"chrom": c[0], "strand": c[6], "exons": [], "rank": 3})
            rec["exons"].append((int(c[3]), int(c[4])))
            if 'tag "MANE_Select"' in c[8]:
                rec["rank"] = 0
            elif 'tag "Ensembl_canonical"' in c[8]:
                rec["rank"] = min(rec["rank"], 1)
    for recs in txs.values():
        for r in recs.values():
            r["exons"].sort(reverse=r["strand"] == "-")
    return txs


def tx_start(e, strand):
    return e[0] if strand == "+" else e[1]


def tx_end(e, strand):
    return e[1] if strand == "+" else e[0]


def ordered(recs):
    return sorted(recs.items(), key=lambda kv: (kv[1]["rank"], -sum(b - a for a, b in kv[1]["exons"]), kv[0]))


def find_exon(recs, chrom, pos, five):
    """First transcript (MANE first) with an exon boundary at `pos`: (tx, 1-based exon) or None."""
    for tx, r in ordered(recs):
        if r["chrom"] != chrom:
            continue
        n = len(r["exons"])
        for k, e in enumerate(r["exons"], start=1):
            if five and k < n and tx_end(e, r["strand"]) == pos:
                return tx, k, r["rank"]
            if not five and k >= 2 and tx_start(e, r["strand"]) == pos:
                return tx, k, r["rank"]
    return None


def mane(recs):
    return ordered(recs)[0]


def event(name, hap, five, three):
    lines = ["[[event]]", f'id = "{name}"', 'kind = "fusion"', "fraction = 0.5", f"haplotype = {hap}"]
    lines += [f"{k} = {v}" if isinstance(v, int) else f'{k} = "{v}"' for k, v in five + three]
    return "\n".join(lines) + "\n"


def extra_events(txs, start):
    out = []
    for i, (name, g5, x5, g3, x3, style) in enumerate(EXTRA):
        (t5, r5), (t3, r3) = mane(txs[g5]), mane(txs[g3])
        e5, e3 = r5["exons"][x5 - 1], r3["exons"][x3 - 1]
        s5, s3 = r5["strand"], r3["strand"]
        step5, step3 = (1 if s5 == "+" else -1), (1 if s3 == "+" else -1)
        if style == "exon":
            five, three = [("tx", t5), ("exon", x5)], [("partner_tx", t3), ("partner_exon", x3)]
        elif style == "intra":
            five = [("tx", t5), ("pos", (e5[0] + e5[1]) // 2)]
            three = [("partner_tx", t3), ("partner_pos", (e3[0] + e3[1]) // 2)]
        else:  # 60 bp of retained intron after the 5' exon and before the 3' exon
            five = [("tx", t5), ("pos", tx_end(e5, s5) + 60 * step5)]
            three = [("partner_tx", t3), ("partner_pos", tx_start(e3, s3) - 60 * step3)]
        print(f"{name}\t{t5}:{x5}\t{t3}:{x3}\t{style}", file=sys.stderr)
        out.append(event(name, 1 + (start + i) % 2, five, three))
    return out


def main():
    if sys.argv[1] == "bed":
        for name, _, c5, p5, _, c3, p3 in SERASEQ:
            print(f"{c5}\t{p5 - 1}\t{p5}\t{name}:5")
            print(f"{c3}\t{p3 - 1}\t{p3}\t{name}:3")
        return
    lifted = {}
    with open(sys.argv[3]) as fh:
        for line in fh:
            c = line.split("\t")
            lifted[c[3].strip()] = (c[0], int(c[2]))
    genes = {g for row in SERASEQ for g in (row[1], row[4])} | {g for row in EXTRA for g in (row[1], row[3])}
    txs = load_gtf(sys.argv[2], genes)
    out, matched = [], 0
    for i, (name, g5, _, _, g3, _, _) in enumerate(SERASEQ):
        a, b = lifted.get(f"{name}:5"), lifted.get(f"{name}:3")
        f5 = a and find_exon(txs[g5], a[0], a[1], True)
        f3 = b and find_exon(txs[g3], b[0], b[1], False)
        ok = bool(f5 and f3)
        matched += ok
        print(f"{name}\t{a}\t{b}\t{f5}\t{f3}\t{'exact' if ok else 'NO MATCH'}", file=sys.stderr)
        if ok:
            out.append(event(name, 1 + i % 2, [("tx", f5[0]), ("exon", f5[1])], [("partner_tx", f3[0]), ("partner_exon", f3[1])]))
    print(f"gate2: {matched}/{len(SERASEQ)} Seraseq breakpoint pairs on GENCODE exon boundaries", file=sys.stderr)
    out += extra_events(txs, len(SERASEQ))
    sys.stdout.write("\n".join(out))


if __name__ == "__main__":
    main()

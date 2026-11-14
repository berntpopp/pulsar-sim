#!/usr/bin/env python3
"""Pick real GRCh38 genes for H7c/H11 private case events and emit `[[sample_event]]` TOML.

    python3 -I h7c_pick_events.py <gencode.gtf> <truth_de.tsv> <GRCh38.fa> <n_cases> <seed> <bins> [kinds]

`bins` is a comma list of baseline-TPM ranges (`3-10,10-30,...,1000-inf`); every kind gets one
event per bin, each in a distinct protein-coding gene (Ensembl canonical transcript), and the
events are dealt round-robin to CASE_01..CASE_<n>. `kinds` (comma list) defaults to all of KINDS.
Splice sites are checked on the reference (`<fasta>.fai` seek, no full load) so that acceptor-gain
pseudoexons need exactly one SNV and alternative splice sites move to a canonical motif.
"""
import random
import sys
from collections import defaultdict

KINDS = ["pe_donor", "pe_acceptor", "pe_hom", "exon_skip", "intron_retention", "a5ss", "a3ss",
         "ptc_nmd", "monoallelic", "allelic_imbalance", "readthrough_dog", "readthrough_chimera"]
TXS = {}  # gene -> canonical transcript, for chimera partners
TX_LEN = {}  # transcript -> (gene, exons, spliced length), any biotype
LONGEST = {}  # gene -> (spliced length, exons) of its longest isoform


def longest_multi_exon(gene):
    """The simulator targets a gene's longest spliced isoform: it must have >= 2 exons."""
    if not LONGEST:
        for g, n, ln in TX_LEN.values():
            LONGEST[g] = max(LONGEST.get(g, (0, 0)), (ln, n))
    return LONGEST.get(gene, (0, 0))[1] >= 2


class Fasta:
    def __init__(self, path):
        self.fh = open(path, "rb")
        self.idx = {}
        with open(path + ".fai") as fai:
            for line in fai:
                name, length, off, nb, nl = line.split("\t")[:5]
                self.idx[name] = (int(length), int(off), int(nb), int(nl))

    def seq(self, chrom, start, end):  # 0-based half-open
        _, off, nb, nl = self.idx[chrom]
        a = off + start // nb * nl + start % nb
        b = off + end // nb * nl + end % nb
        self.fh.seek(a)
        return self.fh.read(b - a).replace(b"\n", b"").decode().upper()


def attr(field, key):
    tag = f'{key} "'
    i = field.find(tag)
    return field[i + len(tag):field.index('"', i + len(tag))] if i >= 0 else None


def load_gtf(path):
    """Canonical protein-coding transcripts plus every gene span (for neighbour checks)."""
    exons, meta, spans = defaultdict(list), {}, defaultdict(list)
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            if f[2] == "gene":
                spans[f[0]].append((int(f[3]) - 1, int(f[4]), f[6], attr(f[8], "gene_id")))
            elif f[2] == "exon":
                t = attr(f[8], "transcript_id")
                n, ln = TX_LEN.get(t, (attr(f[8], "gene_id"), 0, 0))[1:]
                TX_LEN[t] = (attr(f[8], "gene_id"), n + 1, ln + int(f[4]) - int(f[3]) + 1)
            if f[2] == "exon" and attr(f[8], "gene_type") == "protein_coding" and "Ensembl_canonical" in f[8]:
                tx = attr(f[8], "transcript_id")
                exons[tx].append((int(f[3]) - 1, int(f[4])))
                meta[tx] = (attr(f[8], "gene_id"), attr(f[8], "gene_name"), f[0], f[6])
    txs = {meta[t][0]: (t, sorted(e), meta[t]) for t, e in exons.items() if len(e) >= 4}
    return txs, {c: sorted(v) for c, v in spans.items()}


def tx_order(ex, strand):
    return ex if strand == "+" else ex[::-1]


def acc_ok(fa, chrom, strand, b):  # exon starts (transcript orientation) at boundary b
    return fa.seq(chrom, b - 2, b) == "AG" if strand == "+" else fa.seq(chrom, b, b + 2) == "CT"


def don_ok(fa, chrom, strand, b):  # exon ends (transcript orientation) at boundary b
    return fa.seq(chrom, b, b + 2) == "GT" if strand == "+" else fa.seq(chrom, b - 2, b) == "AC"


def intron_len(order, k, strand):  # intron k (1-based) between exons k and k+1, transcript order
    a, b = order[k - 1], order[k]
    return b[0] - a[1] if strand == "+" else a[0] - b[1]


def mism(s, want):
    return sum(x != y for x, y in zip(s, want))


def longest_intron(ex, min_len=3000):
    s, e = max(((a[1], b[0]) for a, b in zip(ex, ex[1:])), key=lambda iv: iv[1] - iv[0])
    return (s, e) if e - s >= min_len else None


def pe_acceptor(fa, chrom, strand, ex):
    """Interval inside the longest intron whose donor is canonical and acceptor 1 SNV away."""
    iv = longest_intron(ex)
    if not iv:
        return None
    mid = (iv[0] + iv[1]) // 2
    for d in range(0, min(1500, (iv[1] - iv[0]) // 2 - 400), 7):
        s = mid + d
        for length in range(70, 140):
            e = s + length
            if strand == "+":
                acc, don = fa.seq(chrom, s - 2, s), fa.seq(chrom, e, e + 2)
                ok = don == "GT" and mism(acc, "AG") == 1
            else:
                acc, don = fa.seq(chrom, e, e + 2), fa.seq(chrom, s - 2, s)
                ok = don == "AC" and mism(acc, "CT") == 1
            if ok:
                return s + 1, e  # 1-based inclusive
    return None


def alt_site(fa, chrom, strand, ex, site):
    """(intron number, shift) moving an internal donor (a5ss) / acceptor (a3ss) 4-40 bp into
    the intron onto a canonical motif."""
    order = tx_order(ex, strand)
    for k in range(2, len(order) - 1):  # intron k between exons k and k+1 (transcript order)
        up, dn = order[k - 1], order[k]
        if intron_len(order, k, strand) < 300:
            continue
        for shift in range(4, 41):
            if site == "a5ss":
                b = up[1] + shift if strand == "+" else up[0] - shift
                ok = don_ok(fa, chrom, strand, b)
            else:
                b = dn[0] - shift if strand == "+" else dn[1] + shift
                ok = acc_ok(fa, chrom, strand, b)
            if ok:
                return k, shift
    return None


def clear_downstream(spans, chrom, strand, gene_end, gene_start, gid, dist=30000):
    lo, hi = (gene_end, gene_end + dist) if strand == "+" else (gene_start - dist, gene_start)
    return not any(s < hi and e > lo and g != gid for s, e, _, g in spans.get(chrom, []))


def downstream_partner(txs, chrom, strand, gene_start, gene_end, dist=100000):
    """Nearest same-strand multi-exon protein-coding gene starting within `dist` downstream."""
    best = None
    for g, (_, ex, (_, _, c, st)) in txs.items():
        gap = ex[0][0] - gene_end if strand == "+" else gene_start - ex[-1][1]
        if c == chrom and st == strand and 0 < gap < dist and (best is None or gap < best[0]) \
                and longest_multi_exon(g):
            best = (gap, g)
    return best and best[1]


def body(kind, gid, tx, ex, chrom, strand, fa, spans):
    """TOML body (without sample/id/kind) or None when the gene cannot host the event."""
    head = f'gene = "{gid}"\ntx = "{tx}"\n'
    if kind in ("pe_donor", "pe_hom"):
        iv = longest_intron(ex)
        if not iv:
            return None
        mid = (iv[0] + iv[1]) // 2
        psi = "psi_h1 = 0.5\npsi_h2 = 0.5" if kind == "pe_hom" else "psi = 0.5"
        return head + f"start = {mid - 44}\nend = {mid + 45}\nhaplotype = 1\n{psi}\nnmd_escape = 0.3\n"
    if kind == "pe_acceptor":
        iv = pe_acceptor(fa, chrom, strand, ex)
        return iv and head + f"start = {iv[0]}\nend = {iv[1]}\nhaplotype = 1\npsi = 0.5\nnmd_escape = 0.3\n"
    if kind == "exon_skip":
        return head + f"exon = {len(ex) // 2 + 1}\npsi_h1 = 0.6\npsi_h2 = 0.0\n"
    if kind == "intron_retention":
        order = tx_order(ex, strand)
        ks = [k for k in range(2, len(order) - 1) if 300 <= intron_len(order, k, strand) <= 3000]
        return ks and head + f"intron = {ks[len(ks) // 2]}\npsi_h1 = 0.5\npsi_h2 = 0.0\n"
    if kind in ("a5ss", "a3ss"):
        r = alt_site(fa, chrom, strand, ex, kind)
        return r and head + f'intron = {r[0]}\nsite = "{kind}"\nshift = {r[1]}\npsi_h1 = 0.6\npsi_h2 = 0.0\n'
    gs, ge = ex[0][0], ex[-1][1]
    if kind == "ptc_nmd":
        return head + "haplotype = 2\nnmd_escape = 0.3\n"
    if kind == "monoallelic":
        return f'gene = "{gid}"\nhaplotype = 2\n'
    if kind == "allelic_imbalance":
        return f'gene = "{gid}"\nhaplotype = 1\naaf = 0.8\n'
    if kind == "readthrough_dog":
        ok = clear_downstream(spans, chrom, strand, ge, gs, gid)
        return ok and f'gene = "{gid}"\nfraction = 0.2\ndecay_len = 10000\n'
    if kind == "readthrough_chimera":
        dn = longest_multi_exon(gid) and downstream_partner(TXS, chrom, strand, gs, ge)
        return dn and f'gene = "{gid}"\ndownstream_gene = "{dn}"\nfraction = 0.1\n'
    raise ValueError(kind)


def main():
    gtf, de_path, fasta, n_cases, seed, bins = sys.argv[1:7]
    kinds = sys.argv[7].split(",") if len(sys.argv) > 7 else KINDS
    rng = random.Random(int(seed))
    bins = [(float(a), float(b)) for a, b in (x.split("-") for x in bins.split(","))]
    with open(de_path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        col = hdr.index("baseline_tpm" if "baseline_tpm" in hdr else "control_tpm")
        tpm = {r[0]: float(r[col]) for r in (l.rstrip("\n").split("\t") for l in fh)}
    txs, spans = load_gtf(gtf)
    TXS.update(txs)
    fa = Fasta(fasta)
    pool = sorted(txs)
    rng.shuffle(pool)
    used, events = set(), []
    for lo, hi in bins:
        for kind in kinds:
            for gid in pool:
                if gid in used or not lo <= tpm.get(gid, 0) < hi or txs[gid][2][2] in ("chrM", "chrX", "chrY"):  # HG002 is male
                    continue
                tx, ex, (_, name, chrom, strand) = txs[gid]
                b = body(kind, gid, tx, ex, chrom, strand, fa, spans)
                if b:
                    used.add(gid)
                    events.append((kind, name, chrom, strand, tpm[gid], b))
                    break
            else:
                print(f"no gene for {kind} in TPM {lo}-{hi}", file=sys.stderr)
    rng.shuffle(events)
    for i, (kind, name, chrom, strand, t, b) in enumerate(events):
        sample = f"CASE_{i % int(n_cases) + 1:02d}"
        sim_kind = "pseudoexon" if kind.startswith("pe_") else "alt_ss" if kind in ("a5ss", "a3ss") else kind
        print(f"# {sample}: {kind} in {name} ({chrom} {strand}, TPM {t:.1f})")
        print(f'[[sample_event]]\nsample = "{sample}"\nid = "{kind.upper()}_{i + 1:03d}"\nkind = "{sim_kind}"\n{b}')


if __name__ == "__main__":
    main()

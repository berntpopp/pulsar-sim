#!/usr/bin/env python3
"""Pick expressed protein-coding genes for benchmark events and emit `[[sample_event]]` TOML.

    python3 -I pick_event_genes.py <gencode.gtf> <truth_de.tsv> <n_cases> [min_tpm=30] [seed=42]

Each case sample gets one private deep-intronic pseudoexon (90 bp in the middle of the longest
intron >= 3 kb of the gene's longest transcript, heterozygous on H1, NMD escape 0.3) and one
private PTC (H2, NMD escape 0.2) in a second gene. Genes come from the simulator's own baseline
expression (`truth_de.tsv`, control_tpm) so every event is observable at benchmark depth.
"""
import random
import sys
from collections import defaultdict


def attr(field, key):
    tag = f'{key} "'
    i = field.find(tag)
    return field[i + len(tag):field.index('"', i + len(tag))] if i >= 0 else None


def longest_transcripts(gtf_path):
    exons = defaultdict(list)
    meta = {}
    with open(gtf_path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "exon" or attr(f[8], "gene_type") != "protein_coding":
                continue
            tx = attr(f[8], "transcript_id")
            exons[tx].append((int(f[3]), int(f[4])))
            meta[tx] = (attr(f[8], "gene_id"), attr(f[8], "gene_name"), f[0], f[6])
    best = {}
    for tx, ex in exons.items():
        gene = meta[tx][0]
        length = sum(e - s + 1 for s, e in ex)
        if gene not in best or length > best[gene][0]:
            best[gene] = (length, tx, sorted(ex))
    return {g: (tx, ex, meta[tx]) for g, (_, tx, ex) in best.items()}


def pseudoexon(ex):
    introns = [(ex[i][1] + 1, ex[i + 1][0] - 1) for i in range(len(ex) - 1)]
    s, e = max(introns, key=lambda iv: iv[1] - iv[0])
    if e - s < 3000:
        return None
    mid = (s + e) // 2
    return mid - 45, mid + 44


def main():
    gtf, de_path, n_cases = sys.argv[1], sys.argv[2], int(sys.argv[3])
    min_tpm = float(sys.argv[4]) if len(sys.argv) > 4 else 30.0
    rng = random.Random(int(sys.argv[5]) if len(sys.argv) > 5 else 42)
    with open(de_path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        # single-sample runs write `control_tpm`, cohort runs `baseline_tpm`
        col = header.index("control_tpm" if "control_tpm" in header else "baseline_tpm")
        tpm = {r[0]: float(r[col]) for r in (l.rstrip("\n").split("\t") for l in fh)}
    txs = longest_transcripts(gtf)
    pool = sorted(g for g, (_, ex, _) in txs.items() if tpm.get(g, 0) >= min_tpm and len(ex) >= 6)
    rng.shuffle(pool)
    picks = [g for g in pool if pseudoexon(txs[g][1])]
    if len(picks) < 2 * n_cases:
        sys.exit(f"only {len(picks)} eligible genes for {n_cases} cases")
    for i in range(n_cases):
        sample = f"CASE_{i + 1:02d}"
        pe_gene, ptc_gene = picks[2 * i], picks[2 * i + 1]
        tx, ex, (gid, name, chrom, strand) = txs[pe_gene]
        start, end = pseudoexon(ex)
        print(f"# {sample}: pseudoexon in {name} ({chrom}:{start}-{end} {strand}, TPM {tpm[pe_gene]:.1f})")
        print(f'[[sample_event]]\nsample = "{sample}"\nid = "PE_{sample}"\nkind = "pseudoexon"')
        print(f'gene = "{gid}"\ntx = "{tx}"\nstart = {start}\nend = {end}\nhaplotype = 1\npsi = 0.5\nnmd_escape = 0.3\n')
        name2 = txs[ptc_gene][2][1]
        print(f"# {sample}: PTC in {name2} (TPM {tpm[ptc_gene]:.1f})")
        print(f'[[sample_event]]\nsample = "{sample}"\nid = "PTC_{sample}"\nkind = "ptc_nmd"')
        print(f'gene = "{ptc_gene}"\nhaplotype = 2\nnmd_escape = 0.2\n')


if __name__ == "__main__":
    main()

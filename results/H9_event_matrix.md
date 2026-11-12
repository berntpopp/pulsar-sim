# H9 — Event × Platform Coverage on Real Genes

**Verdict: PASS (50/50 cells).** Run on commit `39274e3` + the H9 scripts, seed 42, GRCh38 chr1 + chr22 with GENCODE v46.

## Setup
- **Genes:** `scripts/cluster/h9_event_matrix.py pick` takes one distinct protein-coding gene per event kind. Each has at least 3 isoforms, and its canonical isoform has at least 6 exons, 1.2–3 kb of spliced length, and an intron of at least 3 kb.
- **Event targets:** the 6 structural kinds target the canonical transcript; allelic imbalance, monoallelic expression and both read-through kinds target the gene.
- **Expression:** `--expression-tsv` sets the 10 target genes to TPM 1000 and gives every other gene TPM 0, so each cell has 5k–150k gene molecules.
- **Depth:** 400k short-read fragments and 100k long reads per platform.
- **Events:**

| Kind | Parameters |
|---|---|
| exon skip | exon 3, ψ 0.5 |
| intron retention | intron 2, ψ 0.3 |
| alternative splice site | A5SS +12 bp, ψ 0.4 |
| pseudoexon | H1, ψ 0.6, NMD escape 0.3 |
| sQTL | ψ_H1 0.9, ψ_H2 0.1 |
| PTC with NMD | H2, NMD escape 0.2 |
| allelic imbalance | H1, AAF 0.8 |
| monoallelic | H2 silenced |
| read-through (DoG) | fraction 0.2, decay 8 kb |
| read-through chimera | fraction 0.1 |

## Results
Per-cell values are in `results/raw/H9_event_matrix.tsv`. The largest deviations were 0.008 for event share (HiFi exon skip) and 0.015 for alt-allele fraction (HiFi A5SS).

| Platform | Cells passing |
|---|---|
| short-read paired-end | 10/10 |
| short-read single-end | 10/10 |
| ONT dRNA (RNA004) | 10/10 |
| ONT cDNA | 10/10 |
| HiFi (Kinnex) | 10/10 |

## Caveats
- **Self-consistency only:** this tests that what the simulator intends to inject actually reaches the reads, across every platform. It says nothing about whether those reads look like real data; that is H4.
- **HiFi drops two events:** on HiFi, the expected share of intron retention (a 3 kb+ intron) and of the read-through (8 kb decay) is 0. Kinnex size selection (log2-normal around 1.85 kb) removes such long molecules, as it does in real Kinnex libraries. So HiFi cannot benchmark long intron-retention or read-through events; use ONT for those.
- **Paired-end and single-end match exactly:** both short-read setups share the same molecule draws, so their rows are identical.

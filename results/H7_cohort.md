# H7 — Real-genome rare-disease cohort: PULSAR + pulsar-analyses vs simulated truth

- **Job:** slurm-hpc `31091729` (3:07 wall, 32 cores). pulsar-sim `3d64ab1`; PULSAR `0.17.0` (`5707f5d`) with a `--primary-only --low-mem` GRCh38 + GENCODE v46 index, aligned exactly as `pulsar-analyses` does (no `--vcf`); `discover_deep_intronic.py` at `pulsar-analyses` `444a694`. Seed 42.
- **Cohort:** 24 samples (20 controls, 4 cases) x 10M fragments, stranded 2x150; GIAB HG002 v4.2.1 genotype; NB counts with 3 latent factors, 2 batches, Student-t5 residuals; 1e-3 expression outliers (|z| = 3) and 1e-3 splicing outliers per gene x sample. Each case carries a private heterozygous deep-intronic pseudoexon (donor-gain model: pre-existing cryptic acceptor, donor created by the causal SNV on H1; psi 0.5, NMD escape 0.3) and a private PTC (H2, NMD escape 0.2). Event genes: `scripts/cluster/pick_event_genes.py` (expressed, TPM >= 30).
- **Cost:** simulation 1:18:45 for 240M pairs (whole genome, 24 samples) at 7.8 GB peak; PULSAR 1:18–3:14 per sample; scoring ~2 min per sample; 197 GB on group scratch.

## Results

| Metric (24 samples) | Median | Min |
|---|---|---|
| annotated junction recall (`score-junction-counts`) | 0.985 | 0.980 |
| junction precision | 0.997 | — |
| split-count Pearson log1p | 0.976 | — |
| non-split-count Pearson log1p | 0.968 | — |
| injected splicing-outlier junction recall | 1.000 | — |
| gene-count Pearson log1p (63,140 genes, `--out-counts`) | 0.953 | 0.952 |

Alignment (CTRL_01 / CASE_01): mapping F1 0.984 / 0.985, exact junction F1 0.991 / 0.990, per-read junction recall 0.973, ASE Spearman 0.985, ASJ F1 0.980, **CIGAR indel recall 0.725 / 0.716**.

**Private pseudoexon junctions (truth split reads -> PULSAR `n_split`):**

| Case | Gene | Junction | Reference motif | Truth | PULSAR |
|---|---|---|---|---|---|
| CASE_02 | TLDC2 (+) | into pseudoexon (cryptic acceptor) | GT-AG | 99 | 55 |
| CASE_02 | TLDC2 (+) | out of pseudoexon (**variant-created donor**) | AT-AG | 105 | **0** |
| CASE_01 | KLHL3 (−) | cryptic acceptor side | GT-AG | 3 | 2 |
| CASE_01 | KLHL3 (−) | variant-created donor | TT-AG | 4 | **0** |
| CASE_03 | STARD3NL (+) | cryptic acceptor side | GT-AG | 2 | 2 |
| CASE_03 | STARD3NL (+) | variant-created donor | GC-AG | 1 | **0** |
| CASE_04 | CDH17 (−) | cryptic acceptor side | GT-AG | 2 | 1 |
| CASE_04 | CDH17 (−) | variant-created donor | GG-AG | 1 | **0** |

`discover_deep_intronic.py`: **0 / 4 pseudoexons, 0 calls** (1 one-sided cryptic reported, not scored).

## Gate verdicts

| Gate | Threshold | Observed | Verdict |
|---|---|---|---|
| annotated junction recall | >= 0.95 | 0.985 | PASS |
| split-count Pearson log1p | >= 0.95 | 0.976 | PASS |
| novel pseudoexon junction recall | >= 0.8 | 0.50 (4/8; every variant-created donor missed) | **FAIL** |
| `discover_deep_intronic.py` pseudoexon recall | >= 0.75 | 0.00 | **FAIL** |

## Interpretation

PULSAR judges splice motifs on the reference sequence. A donor created by a deep-intronic variant is non-canonical on the reference (`AT`, `TT`, `GG`; also the minor-canonical `GC`), so its reads are not reported even with 105 supporting reads, and the canonical partner junction is under-counted (55/99). Because `discover_deep_intronic.py` requires both pseudoexon junctions with >= 3 split reads, donor-gain pseudoexons — a common deep-intronic mechanism (e.g. CFTR c.3718-2477C>T; TIMMDC1 c.596+2146A>G instead strengthens a cryptic exon with reference motifs) — are structurally undetectable in the `pulsar-analyses` configuration used on the 1,243-sample cohort (no per-sample VCF). Options: accept non-canonical novel junctions above a read-support threshold (STAR-style), pass the sample VCF so motifs are evaluated on the haplotype, or let the discovery script report one-sided pseudoexons with partner-junction rescue.

Depth caveat: three of the four pseudoexons had only 1–4 junction reads at 10M fragments (pseudoexon isoform at psi 0.5 x NMD escape 0.3 in modestly expressed genes); CASE_02 alone is decisive.

## Re-run with fixed PULSAR and pulsar-analyses (2026-11-12, job 31117586)

Inputs: the same simulated cohort (`h7_cohort/sim`, identical reads and truth) and the same index. Software:
- PULSAR `integration/h5-h7`, which merges `fix/long-short-reads` f5ab8a7 and `fix/variant-created-junctions` 8302536.
- pulsar-analyses `fix/deep-intronic-stats` 67b4076, which adds per-sample PSI, a robust z-score, one-sided evidence, and accepts one variant-created (reference-non-canonical) site per pseudoexon.

Command:

```bash
H7_OUT=<scratch>/h7_fixed H7_PIDX=<old pidx> H7_PULSAR=<integration build> H7_ANALYSES=<analyses fix> H7_NO_BUILD=1 sbatch scripts/cluster/h7_cohort_benchmark.sh events_cases.toml 24 4 10000000
```

Run time was 1 h 48 min.

| Gate | Threshold | Before | After | Verdict |
|---|---|---|---|---|
| annotated junction recall (median of 24) | >= 0.95 | 0.985 | 0.985 (min 0.980) | PASS |
| split-count Pearson log1p (median) | >= 0.95 | 0.976 | 0.976 | PASS |
| novel pseudoexon junction recall | >= 0.8 | 0.50 (4/8) | **0.75 (6/8)** | FAIL (just under) |
| `discover_deep_intronic.py` pseudoexon recall | >= 0.75 | 0.00 (0/4) | **0.50 (2/4)** | FAIL |
| `discover_deep_intronic.py` precision | >= 0.5 | — (0 calls) | **0.67 (2/3)** | PASS |

Calls:
- **CASE_02, TLDC2:** both junctions found, with 55 + 45 split reads; z = 7.0; flagged `two_sided;ref_noncanonical`.
- **CASE_01, KLHL3:** found as `one_sided;ref_noncanonical` with 4 + 2 reads; z = 19.5.
- **False positive:** ASAH2 in CTRL_11, `one_sided` with 3 + 1 reads.

What blocks the remaining gates:
- **CASE_03 and CASE_04 cannot be recovered at this depth.** Their variant-created junctions have just one truth read each. No aligner found them in H10 (STAR, HISAT2, subjunc, PULSAR), and the discovery script needs at least 3 reads. The cases were designed with TPM 34–187 genes, but the pseudoexon's NMD-reduced share leaves only 1–2 reads at 10M fragments. So a recall of 0.75 is not reachable without more depth or more highly expressed targets. The gate is left as pre-declared.
- **PULSAR still under-counts pseudoexon junctions,** both the created donor and its canonical partner, compared with STAR and HISAT2 (H10). Closing that gap is the next PULSAR improvement for this screen.

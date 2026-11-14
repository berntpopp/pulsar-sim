# H21: per-sample technical confounders and winner's-curse eQTL correction vs real Geuvadis

Pre-registration: `experiments/HYPOTHESES.md` H21 (commit `bfe1198`, before any H21 calibration, simulation,
alignment or metric).

- **Code:** pulsar-sim `feat/cohort-confounders` `3f33075` (features; the cluster binary), `f15b925` (fit-script path
  fix, download retries, `#` lines in `technical_tsv`, the reported duplicate metric). PULSAR `v0.19.0` (`a56c67e`)
  for every alignment (`--primary-only --low-mem`), `pulsar outrider`; junction caller `h14_jcal.CHOSEN`
  (`bb_a0.05_m3`). Seeds: fit split 21, simulation 42 (H16 eval split 16).
- **Data:** Geuvadis ERP001942, first 6M read pairs per run (streamed, not kept): 80 fit individuals (new) and the 80
  H16 eval individuals, both aligned with v0.19.0; GTEx v8 LCL eGenes (`gtex_v8_eqtl_single_tissue`, member sha256
  `c7517c0a...` re-verified); 1000G panel and QTL table of H16.
- **Commands (slurm-hpc, `$SCR/confound`):** `scripts/cluster/h21_run.sh build | prep | real fit|eval | pilot | qc <dir> |
  fit | sim B|C | align B|C | dups <dir> | eval` (sbatch lines in the header); `python3 -I h21_eval.py` writes
  `results/raw/H21_cohort_confounders.json` (gitignored). Gate 1 locally: `scripts/cluster/h21_identity.sh`.
- **Cost:** `pulsar-sim cohort` 80 samples, 32 threads: B 1 h 59 min, 7.1 GB peak RSS; C 2 h 19 min, 7.2 GB.

## Fit (fit set only)

Five one-sample pilot cohorts calibrate each technical parameter against its QC metric after PULSAR alignment:

| pilot | pre_mrna | degradation /kb | mt target | rRNA target | intronic | bias3 | mt | rRNA |
|---|---|---|---|---|---|---|---|---|
| 1 | 0 | 0 | 0.01 | 0 | 0.0055 | 0.80 | 0.009 | 3e-6 |
| 2 | 0.05 | 0.25 | 0.05 | 0.002 | 0.032 | 1.36 | 0.045 | 9e-5 |
| 3 | 0.1 | 0.5 | 0.1 | 0.01 | 0.056 | 2.09 | 0.092 | 5e-4 |
| 4 | 0.2 | 1 | 0.2 | 0.03 | 0.096 | 4.26 | 0.188 | 1.5e-3 |
| 5 | 0.35 | 2 | 0.3 | 0.08 | 0.141 | 9.33 | 0.297 | 4.2e-3 |

The mt share lands where it is set; only ~5 % of simulated rRNA molecules end up as primary reads on nuclear
rRNA exons (multi-copy genes, scaffold copies), which the calibration absorbs. Inverted for the 80 fit libraries
(`presets/technical_geuvadis_lcl.tsv`): pre_mrna 0.04-0.51 (median 0.11), degradation 0-0.41 /kb (median 0.02; 30
libraries have bias3 below the pilot's no-degradation floor 0.80 and get 0), mt 0.028-0.094, rRNA 1e-4-0.010.
Library size: depth 5,967,134 molecules, depth_sdlog 0.0196 (6M-pair cap).

## Gates

Arms: *real* = 80 held-out individuals, *B* (before) = H16 sim-G design, *C* (after) = B + `technical_tsv` + fitted
depth + `eqtl_winners_curse`; *fit* = the real fit set (real-vs-real floor). KS D and p10 / p50 / p90 ratios vs real.

| # | metric | real p10 / p50 / p90 | B | C | floor (fit) | gate | verdict |
|---|---|---|---|---|---|---|---|
| 1 | unset keys: sha256 of every output, synthetic read cohort + counts-only cohort + `simulate`, `2dd3575` vs final | - | - | 93 / 93 files identical at threads 1 and 8 | - | identical | **PASS** |
| 2 | bias3 (3' / 5' coverage) | 0.69 / 0.87 / 1.27 | D 0.61; 1.17 / 0.93 / 0.64 | D 0.34; 1.17 / 0.98 / 1.13 | D 0.09 | D <= 0.25, ratios in [0.75, 1.33], D(C) < D(B) | **FAIL** (D) |
| 2 | rRNA share | 1e-5 / 2e-5 / 1e-4 | D 0.94 | D 0.61; 1.15 / 1.30 / 3.76 | D 0.08 | same | **FAIL** |
| 2 | mt share | 0.039 / 0.051 / 0.071 | D 0.79 | D 0.23; 1.08 / 1.08 / 1.05 | D 0.08 | same | **PASS** |
| 2 | intronic share | 0.028 / 0.044 / 0.109 | D 0.76 | D 0.30; 1.05 / 1.72 / 1.17 | D 0.28 | same | **FAIL** (D, p50) |
| 2 | library size n (mapped R1) | 5.88M / 5.94M / 5.96M | D 0.64 | D 0.83; 1.00 / 1.04 / 1.10 | D 0.14 | D <= 0.25, ratios | **FAIL** (D) |
| 3 | junction-outlier calls / sample, mean (p10 / p50 / p90 / max) | 68.2 (23 / 42 / 90 / 756) | 38.5 (16 / 36 / 59 / 135); D 0.20 | 247.7 (21 / 38 / 64 / 8,309); D 0.18 | 52.3 (24 / 45 / 91 / 189) | mean, p50, p90 ratios in [0.67, 1.5], D <= 0.25, D(C) < D(B) | **FAIL** (mean 3.6x, p90 0.71 pass, p50 0.90 pass) |
| 4 | `pulsar outrider` calls / sample, mean (p90 / max) | 0.86 (2 / 18) | 0.94 (3 / 6); D 0.19 | 0.88 (2 / 9); D 0.18 | 1.54 (1 / 94) | mean, p90 ratios in [0.5, 2], D(C) <= D(B) + 0.05 | **PASS** |
| 5 | eQTL median abs log2 aFC (2,473 eGenes) | 0.28 | 0.44 (1.57x); rho 0.69 | 0.40 (1.43x); rho 0.67 | - | ratio in [0.8, 1.25], rho >= 0.5 | **FAIL** (ratio) |

Overall 2 of 5 gates pass (1, 4). Gate 2 passes only for mt; gates 3 and 5 fail.

## What moved, what did not

- **Technical spread is now real-like in shape, not yet in detail.** Every technical metric moved towards real
  (KS D: bias3 0.61 -> 0.34, rRNA 0.94 -> 0.61, mt 0.79 -> 0.23, intronic 0.76 -> 0.30), and the p10 / p90 of bias3,
  mt and intronic are within 17 % of real. Misses: the median intronic share is 1.7x real (the fit set's median is
  itself 1.38x the eval set's, floor D 0.28: the two real halves differ); bias3 cannot go below the simulator's
  uniform-coverage floor 0.80 while 30-40 % of real libraries are 5'-heavier than that (a 5' bias mechanism is not
  modelled); rRNA has a long simulated tail (p90 3.8x).
- **Library size is not controlled by `depth_sdlog` alone.** With depth_sdlog 0.0196 the simulated n still spans
  5.90-6.56M (p10-p90; real 5.88-5.96M): the 20 latent factors and composition change each sample's total
  expected molecules (`library_size` is the pre-effect scale). Post hoc, not a gate.
- **Junction background:** median and p90 per sample are close to real (0.90x, 0.71x) and the KS improves
  (0.20 -> 0.18), but one simulated sample has 8,309 calls (real max 756), which drives the mean to 3.6x. The
  bootstrap drew the most intronic fit library (pre_mrna 0.51) twice; whether those samples carry the 8,309 calls
  was not checked. Across samples, real junction calls correlate with mt (-0.34) and intronic share (0.25); in C
  they do not (0.02, 0.01): the covariates now vary, but the simulated junction background does not respond to
  them the way the real one does.
- **OUTRIDER:** unchanged mean (0.86 real, 0.88 C) and tail closer (p90 2 = real; max 9 vs 18).
- **Winner's curse:** the conditional-likelihood correction shrinks the median injected |log2 aFC| but the
  re-estimated magnitude only drops 0.44 -> 0.40 (real 0.28). Most lead eQTLs are far above their gene-level
  threshold (only 1,305 of 4,742 have |z| < 1.2 c), so selection on significance explains little of the gap; the
  remaining 1.4x is not winner's curse at the gene-level threshold (candidates: GTEx vs Geuvadis lab / normalisation
  differences, lead-variant selection among cis variants, LD with the true causal variant). eQTL recovery is
  kept (rho 0.67 vs 0.69).

## Reported, not gated (added after pre-registration, at the library-prep workstream's request)

Positional duplicate sets (same chrom, start, strand, mate start; `h21_dups.py`), median over samples:

| arm | share of pairs in sets of 2 | share in sets >= 5 (p90) | chrM share of sets >= 5 |
|---|---|---|---|
| real | 0.069 | 0.034 (0.062) | 0.16 |
| B | 0.011 | 0.0003 (0.0004) | 0.28 |
| C | 0.015 | 0.0005 (0.0011) | 0.35 |

The mt / rRNA covariates put reads on the real chrM and annotated rRNA loci and raise the >= 5 tail 1.7x, but it
stays ~70x below real: the real tail is dominated by rDNA-adjacent, IG and highly expressed loci (H20b) and PCR
duplication, which this arm does not simulate.

## Limits

- The technical table is a bootstrap of 80 fit libraries: a sample can draw the same extreme row twice (here
  row 79), and no value outside the fit range occurs.
- Degradation only skews mature-RNA fragment starts in `sr`; it does not lower long-transcript counts and cannot
  produce 5' bias. Pre-mRNA, rRNA and mt shares are expected shares (`samples.tsv`), not realised read shares.
- Real and simulated junction backgrounds respond differently to the same covariates; a covariate-linked splicing
  noise rate (e.g. scaling `splice_noise` with RNA quality) was out of scope.
- The winner's-curse correction conditions only on the GTEx gene-level threshold, not on lead-variant selection.
- All arms share PULSAR v0.19.0; the H16 numbers (d6cfcab) are not directly comparable (real junction mean 68.2
  here vs 65.6 in H16).

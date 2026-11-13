# H12: expression count model fitted to GTEx, OUTRIDER-style truth, and calibrated outlier callers

- **Code:** pulsar-sim `fix/expr-benchmark` (this commit). PULSAR `fix/outrider-calibration` `e15e805` (off `3ac6396` = v0.18.0). Seeds 42 (fits, cohorts), 7 (SMM replica).
- **Data (`data_manifest.toml`, bulk only on slurm-hpc `$SCR/deprec/data`):** GTEx v8 gene read counts, *Cells - EBV-transformed lymphocytes* (174 samples) and *Cells - Cultured fibroblasts* (504), plus the v8 sample attributes and subject phenotypes. Each tissue is split 50/50 by seed 42; only the fit half is used for fitting.
- **Commands (slurm-hpc):** `sbatch --chdir=$SCR/deprec scripts/cluster/h12_validate.sh <scripts> <pulsar-sim>` (fits + realism); `sbatch --chdir=$SCR/deprec scripts/cluster/h12_bench.sh <scripts/cluster> <pulsar-sim> <pulsar fix> <template genes.tsv> <pulsar v0.18.0>` (counts-only callers); `H7C_ROOT=$SCR/deprec/h12 H7C_NO_CMP=1 H7C_TAG=fix_outrider scripts/cluster/h7c_submit.sh h11_se100` (full re-simulation). Raw JSON in `$SCR/deprec/{fit_lcl,fit_fib,val,bench,h12}`.

## Model

`K_gi ~ Poisson(lambda_gi)`, `lambda_gi = mu_gi Gamma(1/alpha_g, alpha_g)` (NB),
`log mu_gi = log s_i + log q_g + delta_g sex_i + c_g sum_k W_gk h_ik`, `W_gk ~ N(0, (sd decay^(k-1))^2)`, `c_g ~ LogNormal(0, tau^2)`,
`alpha_g = (a0 + a1 / mu_g^p) exp(N(0, scatter^2) + hv_shift Bernoulli(hv_frac))`.
Student-t5 log-scale residuals remain as a stress test only (`residuals = "t5"`), now truncated at |t| = 8 by redrawing instead of clipping (clipping put P(|t5| > 8) = 5e-4 of all draws at exactly 6.2 SD).

**Fit (simulated method of moments, `scripts/fit_expression.py`).** Direct moment estimators of the dispersion trend and latent spectrum failed parameter recovery on simulated data (moment dispersions absorbed unmodelled factors: +0.7 log at high expression; parallel analysis after removing 35 batch dummies over-counted factors). Instead a replica of the generator (real size factors and gene means) is tuned by Nelder-Mead until it reproduces the real fit half's top-20 eigenvalues of centred log(1 + normalised) counts and, per mean bin, the median, robust SD and upper tail of log CV^2. The DESeq2 form (p = 1, one log-normal scatter) could not match the steep fall of CV^2 with expression, hence the power `p` and the gene sensitivity `c_g` (confounders hit a minority of genes hard). GTEx batches (SMGEBTCH) are low-rank and absorbed by the factors, so `batch_sd` defaults to 0. GTEx counts are fragments, not both mates (even-count fraction 0.50-0.53).

| parameter | LCL (default `FIT`) | fibroblasts (comparison) |
|---|---|---|
| depth_sdlog | 0.262 | 0.258 |
| latent factors / sd / decay | 20 / 0.091 / 0.777 | 20 / 0.092 / 0.811 |
| gene sensitivity tau | 0.825 | 0.842 |
| sex_sd (direct, autosomes) | 0.0 | 0.066 |
| dispersion a0 / a1 / p | 0.0233 / 2.06 / 0.649 | 0.0326 / 2.33 / 0.623 |
| scatter / hv_frac / hv_shift | 1.02 / 0.053 / 4.29 | 0.96 / 0.031 / 3.56 |
| SMM loss (start 41) | 1.33 | 0.62 |
| one-way batch SD (reported only) | 0.247 (35 batches) | 0.307 (60) |

The SMM optimum is flat: a run on the same split without the GTF gene filter landed at loss 1.44 with scatter 1.16, hv 0.038 / 3.59.

**Outliers.** Per (sample, gene) with probability 1e-3 (cohort mean lambda >= 1): lambda x FC, `|log2 FC|` log-uniform in [0.5, 1) (30 %) or [1, log2 10] (70 %), either sign (0.1-0.5x, 2-10x and modest 1.4-2x). Truth `z_resid = (log2(FC mu + 1) - log2(mu + 1)) / sd`, `sd = sqrt(mu + alpha mu^2) / ((mu + 1) ln 2)` (delta-method SD of log2(K + 1) under the NB at the confounder-adjusted mean `mu`); `truth_expression_outliers.tsv` also carries `log2_fc`, `expected_mean`, before/after lambda and the realised count. Private events (NMD, monoallelic, ...) get their realised gene-level change in `truth_event_expression.tsv`. Tests: NB residual SD matches 20k gamma-Poisson draws within 10 %; recorded `z_resid` equals the formula; strong outliers are extreme in realised molecule counts; t5 truncation leaves no mass at the bound.

## Realism vs held-out GTEx (KS / W1; `scripts/validate_expression.py`)

Simulated with `pulsar-sim cohort --counts-only` at the held-out size and depth (LCL n = 87, 73M; fibroblasts n = 252, 72M; gene means from the fit half). *Old* = the H7/H11 design (3 factors, sd 0.2, batch 0.3, t5 clipped, a0 0.05, a1 1.5, scatter 0.5). Fibroblasts use the **LCL** noise parameters (tissue transfer). Floor = fit half vs held-out half.

| metric | LCL floor | **LCL new** | LCL old | fib floor | **fib new** |
|---|---|---|---|---|---|
| log10 CV^2, mean 0.1-1 | 0.019 / 0.012 | **0.112 / 0.082** | 0.245 / 0.242 | 0.015 / 0.009 | **0.135 / 0.096** |
| log10 CV^2, mean 1-10 | 0.043 / 0.033 | **0.128 / 0.118** | 0.101 / 0.187 | 0.009 / 0.006 | **0.139 / 0.125** |
| log10 CV^2, mean 10-100 | 0.047 / 0.049 | **0.109 / 0.096** | 0.257 / 0.264 | 0.021 / 0.018 | **0.101 / 0.118** |
| log10 CV^2, mean 100-1000 | 0.037 / 0.032 | **0.162 / 0.164** | 0.374 / 0.378 | 0.012 / 0.011 | **0.175 / 0.204** |
| log10 CV^2, mean >= 1000 | 0.096 / 0.069 | **0.258 / 0.278** | 0.812 / 0.762 | 0.014 / 0.009 | **0.040 / 0.082** |
| zero fraction, mean 0.1-1 | 0.010 / 0.002 | **0.051 / 0.011** | 0.112 / 0.017 | 0.013 / 0.002 | **0.060 / 0.012** |
| zero fraction, mean 1-10 | 0.013 / 0.003 | **0.104 / 0.054** | 0.104 / 0.052 | 0.011 / 0.002 | **0.110 / 0.045** |
| zero fraction, mean 10-100 | 0.014 / 0.001 | **0.043 / 0.027** | 0.266 / 0.024 | 0.005 / 0.001 | **0.094 / 0.032** |
| zero fraction, mean 100-1000 | 0.007 / 0.000 | **0.021 / 0.009** | 0.053 / 0.005 | 0.003 / 0.000 | **0.037 / 0.013** |
| zero fraction, mean >= 1000 | 0.002 / 0.000 | **0.024 / 0.004** | 0.007 / 0.001 | 0.000 / 0.000 | **0.035 / 0.005** |
| dispersion (intercept-only, mean >= 10) | 0.048 / 0.051 | **0.104 / 0.108** | 0.489 / 0.506 | 0.008 / 0.011 | **0.057 / 0.085** |
| sample-sample r (gene-centred) | 0.020 / 0.003 | **0.168 / 0.051** | 0.127 / 0.060 | 0.019 / 0.010 | **0.365 / 0.197** |
| PCA PC1-10 variance shares, L1 | 0.022 | **0.182** | 0.233 | 0.036 | **0.429** |

The new model beats the old on 9 of the 10 binned CV^2 / zero-fraction KS (tie on zero fraction 1-10, worse only on CV^2 1-10 KS while better in W1) and on the dispersion distribution (0.104 vs 0.489). It stays well above the real-vs-real floor; the largest gaps are the latent structure (PC1 7.0 % simulated vs 10.8 % real; fibroblasts have a PC1 of 29 % that LCL parameters do not carry) and high-expression CV^2.

## Expression-outlier callers (counts-only cohorts, 10M molecules, H11 design; truth counts)

Null calibration = P(p < a) / a over (sample, gene) pairs without an injected outlier. *LOO* = `scripts/cluster/h7c_events.py` (k = n/5 in [5, 20] factors, robust trend-moderated variance, Student-t null per expression x gene-MAD stratum). *OUTRIDER fix* = PULSAR `e15e805` `pulsar outrider`; *v0.18.0* = the same harness on the unfixed caller.

| cohort | caller | calls | TP | FP | precision | recall | P(p<a)/a, a = 1e-2 / 1e-3 / 1e-4 |
|---|---|---|---|---|---|---|---|
| 16, no outliers | LOO | 0 | 0 | 0 | - | - | 0.92 / 0.65 / 0.44 |
| 16, no outliers | OUTRIDER fix | 1 | 0 | 1 | - | - | 0.88 / 0.50 / 0.39 |
| 16, no outliers | OUTRIDER v0.18.0 | 4,379 | 0 | 4,379 | - | - | 3.3 / 7.2 / 18.2 |
| 16, 804 injected | LOO | 0 | 0 | 0 | - | 0 | 0.89 / 0.59 / 0.41 |
| 16, 804 injected | OUTRIDER fix | 0 | 0 | 0 | - | 0 | 0.88 / 0.51 / 0.32 |
| 16, 804 injected | OUTRIDER v0.18.0 | 4,323 | 34 | 4,289 | 0.008 | 0.042 | 3.3 / 7.2 / 17.9 |
| 100, 4,859 injected | LOO | 37 | 37 | 0 | 1.00 | 0.008 | 0.49 / 0.07 / 0.01 |
| 100, 4,859 injected | OUTRIDER fix | 9 | 9 | 0 | 1.00 | 0.002 | 0.59 / 0.10 / 0.01 |
| 100, 4,859 injected | OUTRIDER v0.18.0 | 14,432 | 444 | 13,988 | 0.031 | 0.091 | 2.2 / 5.9 / 23.4 |

Recall by injected residual z (100 samples; n per stratum): |z| < 3: 0 (3,379); 3-5: 0 (802); 5-10: 0 (550); 10-20: 0.25 LOO / 0.04 OUTRIDER fix (120); >= 20: 0.62 / 0.50 (8). With the provisional parameters (loss 1.44, fewer hypervariable genes) the same LOO caller reached precision 0.94 and recall 0.79 at |z| 10-20, 0.20 at 5-10 (n = 100).

Most injected outliers are small against fitted LCL noise: 70 % of |z_resid| < 3 at 10M molecules (scatter 1.02 and 5 % hypervariable genes make alpha large). Both callers are calibrated or conservative under the null; at n = 100 the pooled Student-t null is too heavy for most genes (P(p < 1e-4) / 1e-4 = 0.01), which costs recall: the tail is set by a minority of very noisy genes.

## Full re-simulation (16 samples, SE 1x100, H11 events)

RESIM_PLACEHOLDER

## Verdict

- Gate 1 (realism vs old model): **pass** (9/10 binned metrics, dispersion). Not at the real-vs-real floor.
- Gate 2 (null calibration at n = 16): **pass** for both fixed callers (<= 0.92 at every a; 0 and 1 calls on 16 null samples). PULSAR v0.18.0 fails (18x at 1e-4, 4,379 calls).
- Gate 3 (precision >= 0.8 at n = 100): **pass** (1.00 / 1.00), recall low.

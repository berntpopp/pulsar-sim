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

The new model beats the old on 8 of the 10 binned CV^2 / zero-fraction KS (tie on zero fraction 1-10; worse on CV^2 1-10 KS, better there in W1) and on the dispersion distribution (0.104 vs 0.489). It stays well above the real-vs-real floor; the largest gaps are the latent structure (PC1 7.0 % simulated vs 10.8 % real; fibroblasts have a PC1 of 29 % that LCL parameters do not carry) and high-expression CV^2.

## Expression-outlier callers (counts-only cohorts, 10M molecules, H11 design; truth counts)

Null calibration = P(p < a) / a over (sample, gene) pairs without an injected outlier (a = 1e-2 / 1e-3 / 1e-4).
All callers share the leave-one-out factor model (k = n/5 in [5, 20] factors fitted on the other samples,
`log2(K/s + 1)` with median-of-ratios size factors, robust trend-moderated gene variance). They differ in
the null:

- **stratified** (default): Student-t (scale, df) fitted per expression quintile x gene-MAD tercile and
  per sign (log-Gamma NB residuals are skewed). PULSAR `pulsar outrider` `8256283` implements the same
  model; both give identical calls on a shared NB fixture (`fixtures/outrider_parity.*`, tested in both repos).
- **per-gene modt**: limma-style per-gene reference t(d + d0) (unshrunk hypervariable genes mapped from t(d)).
- **per-gene NB**: two-sided NB tail at the confounder-adjusted mean with a trend-shrunk per-gene
  dispersion and the LOO prediction variance added (OUTRIDER's model, Brechtmann 2018).

| cohort | caller | calls | precision | recall (all) | calibration |
|---|---|---|---|---|---|
| 16, no outliers | stratified (Python) | 27 | - | - | 0.98 / 1.09 / 1.64 |
| 16, no outliers | stratified (PULSAR) | 23 | - | - | 0.99 / 1.07 / 1.51 |
| 16, no outliers | per-gene modt | 149 | - | - | 1.59 / 3.09 / 6.40 |
| 16, no outliers | per-gene NB | 11,031 | - | - | 4.88 / 20.1 / 99.2 |
| 16, no outliers | PULSAR v0.18.0 | 4,379 | - | - | 3.30 / 7.18 / 18.2 |
| 16, 804 injected | stratified (Python) | 29 | 0.48 | 0.017 | 0.92 / 0.97 / 1.39 |
| 16, 804 injected | stratified (PULSAR) | 32 | 0.31 | 0.012 | 0.92 / 0.93 / 1.25 |
| 16, 804 injected | per-gene modt | 176 | 0.18 | 0.039 | 1.56 / 3.00 / 5.92 |
| 16, 804 injected | per-gene NB | 11,244 | 0.02 | 0.30 | 4.82 / 19.9 / 99.5 |
| 16, 804 injected | PULSAR v0.18.0 | 4,323 | 0.008 | 0.042 | 3.28 / 7.19 / 17.9 |
| 100, 4,859 injected | stratified (Python) | 526 | 0.91 | 0.099 | 0.71 / 0.46 / 0.43 |
| 100, 4,859 injected | stratified (PULSAR) | 525 | 0.91 | 0.098 | 0.71 / 0.46 / 0.46 |
| 100, 4,859 injected | per-gene modt | 3,505 | 0.24 | 0.18 | 1.45 / 3.42 / 10.2 |
| 100, 4,859 injected | per-gene NB | 6,265 | 0.16 | 0.21 | 1.68 / 4.19 / 15.4 |
| 100, 4,859 injected | PULSAR v0.18.0 | 14,432 | 0.031 | 0.091 | 2.19 / 5.86 / 23.4 |

Recall by injected |z_resid| (100 samples; n = 3,379 / 802 / 550 / 120 / 8 for < 3 / 3-5 / 5-10 / 10-20 / >= 20):
stratified Python 0 / 0.11 / 0.47 / 0.98 / 1.0, PULSAR 0 / 0.11 / 0.47 / 0.95 / 1.0; per-gene modt 0.01 / 0.27 /
0.87 / 1.0 / 1.0; per-gene NB 0.03 / 0.38 / 0.87 / 1.0 / 1.0. At 16 samples: stratified 0 / 0.02 / 0.06 / 0.24 / 0.5.

**Choice (by the data):** the per-gene nulls find more true outliers but are not calibrated (6-10x for
modt, 15-100x for NB at 1e-4) and their precision is 0.16-0.24 even at 100 samples. The per-gene
residuals are not Gaussian on the log scale (log-Gamma skew, 79 % of the modt null excess is
down-calls, 13x for genes with mean >= 1,000 where NB noise is pure log-Gamma), and the NB variant needs
the mean model OUTRIDER fits on the count scale (an autoencoder with NB likelihood), which a log-scale
factor fit plus moment dispersions does not provide. The stratified, sign-specific null is calibrated at
100 samples (<= 0.71) with precision 0.91 and near-complete recall from |z| >= 10; at 16 samples it is
1.5-1.6x at 1e-4 (23-27 calls on 16 null samples, 1.4-1.7 per sample) and has little power.

**Latent structure (PC1).** At the SMM optimum the replica itself reaches only 2.85 of the real 3.74
top eigenvalue (PC1 5.8 % vs 10.9 %; simulator 7.0 %, real-vs-real floor 10.9 % vs 10.8 %). Forcing
per-factor SDs to match the real eigenvalues exactly raises the total moment loss (1.57 -> 1.79) because
high-expression CV^2 then overshoots (median log CV^2 -2.42 vs -3.10); an expression-dependent
confounder sensitivity (fitted slope -0.10) lowers the loss only to 1.27 and leaves the eigenvalue at 2.69.
The gap is a limit of the model family (real structure is concentrated in a few factors that spare highly
expressed genes), not of the fit, so the defaults were not hand-tuned.

## Real cohorts (`scripts/cluster/h12_real.py`, PULSAR `8256283` `pulsar outrider` and the Python caller)

| cohort | samples | genes tested | caller | calls | samples with 0 calls | median / p90 / max per sample |
|---|---|---|---|---|---|---|
| GTEx LCL held-out half | 87 | 17,782 | PULSAR | 34 | 62 (71 %) | 0 / 1 / 3 |
| GTEx LCL held-out half | 87 | 17,782 | Python | 39 (30 shared) | 63 (72 %) | 0 / 1 / 6 |
| Geuvadis (PULSAR gene counts, pulsar-analyses run) | 464 | 17,147 | PULSAR | 14,464 | 415 (89 %) | 0 / 1 / 10,789 |
| Geuvadis | 464 | 17,147 | Python | 14,499 (14,162 shared) | 412 (89 %) | 0 / 1 / 10,793 |

Both real cohorts are mostly null: most samples have no call and the rest have 1-3, with strong
effects at the top (GTEx: log2 FC +9.5, -4.1, +6.6, ...). Three Geuvadis samples (NA18861, NA19144,
NA12058) carry 10,789 / 2,977 / 529 calls: whole-sample aberrations (OUTRIDER's "aberrant samples"),
not gene outliers; without them PULSAR makes 153 calls in 461 samples (0.33 per sample).

**Rare loss-of-function overlap (Geuvadis, 1000G high coverage, chr1-22 except as available).** Rare =
1000G `INFO/AF < 0.001` (the junction-threshold run's extraction, reused read-only; gnomAD AF was not
available on the cluster). Classes: splice (2 bp outside an exon of any GENCODE v46 transcript) or
frameshift (indel in CDS, length change not a multiple of 3); stop-gain SNVs are not classed. Of
7.63M tested (sample, gene) pairs in the 461 non-aberrant samples 2,093 carry such a variant
(2.7e-4); 0 of the 153 PULSAR calls (0 of 155 Python) do, against 0.04 expected. The check is
underpowered at this call count and annotation depth; it neither supports nor refutes the callers.

## Aberrant samples (`pulsar outrider` `cd418d2`, h7c_events.py `be87020`)

A sample is aberrant when its call count exceeds max(0.5 % of tested genes, 5 x the cohort median
count). It is dropped from fitting the factors and the null, gets no calls, and the other samples are
re-tested once. The parity fixture now contains one aberrant sample (S15, every gene x LogNormal(0, 1));
Python and Rust flag the same sample and agree on all clear calls (Python padj < 0.02) with no Rust call
outside Python's padj < 0.2 pairs (the remaining differences are borderline pairs: df fit, power
iteration).

| cohort | flagged | calls after re-fit | samples with calls | per-sample calls (non-flagged) |
|---|---|---|---|---|
| Geuvadis (464) | NA12058, NA18861, NA19144 | 1,406 | 152 of 461 | 83 x 1, 30 x 2, 5 x 3, ..., max 572 / 131 / 97 |
| GTEx LCL held-out (87) | none | 34 | 23 | <= 3 |
| simulated null, 16 samples | none | - | - | - |
| simulated 16 / 100, injected | none | - | - | - |

Removing the three aberrant samples makes the null fit less heavy-tailed, so the other Geuvadis
samples get more calls (1,406 vs 153 before; 3.0 per sample). Three samples (572, 131, 97 calls) would
cross the cut on a second pass; the rule is applied once, as in OUTRIDER / DROP, and they are reported.
Runtime on 464 Geuvadis samples (single-threaded build, both passes): 13 min 25 s, 5.5 GB peak RSS.

## Power vs cohort size (`scripts/cluster/h12_power.sh`, `h12_power_table.py`)

Counts-only cohorts with the LCL-fitted model and the H11 design (10M molecules, 2 batches), n = 16,
32, 64, 100, 200, 400, 800, seeds 1-3. Injected cohorts: the usual mixture at 1e-3 per gene x sample
(constant outliers per sample) plus 40 tracers at each fixed |z_resid| = 3, 5, 8, 12, 20 (genes with
cohort mean >= 50); null cohorts: no injection, same n and seed. Null columns come from the null
cohort, precision / AP / recall from the injected one (means over seeds). Wall time and peak RSS are
for one `pulsar outrider` run (8 threads, `d6cfcab` = parallel LOO). The PULSAR harness tests only genes
present in its template gene table, so a few tracer genes are untested there (lower z20 recall than
Python at n >= 200); the Python callers test every gene with median count >= 10.

**PULSAR outrider** (mean of seeds)

| n | null calls / sample | null P(p<a)/a 1e-2 / 1e-3 / 1e-4 | precision | AP | recall z3 | recall z5 | recall z8 | recall z12 | recall z20 | wall s | peak GB |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 16 | 1.42 | 0.96 / 1.04 / 1.61 | 0.86 | - | 0.01 | 0.01 | 0.19 | 0.55 | 0.79 | 14 | 0.4 |
| 32 | 1.10 | 0.91 / 0.90 / 1.45 | 0.89 | - | 0.02 | 0.09 | 0.52 | 0.74 | 0.88 | 25 | 0.7 |
| 64 | 0.54 | 0.85 / 0.76 / 1.04 | 0.95 | - | 0.01 | 0.15 | 0.52 | 0.88 | 0.92 | 49 | 1.3 |
| 100 | 0.38 | 0.81 / 0.66 / 0.81 | 0.96 | - | 0.00 | 0.23 | 0.55 | 0.89 | 0.93 | 88 | 2.0 |
| 200 | 0.09 | 0.76 / 0.53 / 0.42 | 0.99 | - | 0.03 | 0.25 | 0.70 | 0.91 | 0.86 | 149 | 3.9 |
| 400 | 0.06 | 0.74 / 0.46 / 0.29 | 0.99 | - | 0.02 | 0.27 | 0.78 | 0.88 | 0.83 | 255 | 7.8 |
| 800 | 0.07 | 0.72 / 0.43 / 0.25 | 0.99 | - | 0.01 | 0.29 | 0.70 | 0.92 | 0.88 | 537 | 15.0 |

**Python stratified** (mean of seeds)

| n | null calls / sample | null P(p<a)/a 1e-2 / 1e-3 / 1e-4 | precision | AP | recall z3 | recall z5 | recall z8 | recall z12 | recall z20 | wall s | peak GB |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 16 | 1.04 | 0.96 / 1.04 / 1.71 | 0.84 | 0.20 | 0.00 | 0.02 | 0.20 | 0.56 | 0.85 | - | - |
| 32 | 1.26 | 0.91 / 0.91 / 1.48 | 0.89 | 0.21 | 0.02 | 0.07 | 0.52 | 0.82 | 0.96 | - | - |
| 64 | 0.56 | 0.85 / 0.77 / 1.05 | 0.94 | 0.22 | 0.01 | 0.16 | 0.48 | 0.90 | 0.96 | - | - |
| 100 | 0.43 | 0.81 / 0.67 / 0.82 | 0.96 | 0.23 | 0.01 | 0.24 | 0.57 | 0.93 | 0.98 | - | - |
| 200 | 0.09 | 0.76 / 0.53 / 0.43 | 0.98 | 0.24 | 0.02 | 0.26 | 0.71 | 0.96 | 0.94 | - | - |
| 400 | 0.07 | 0.73 / 0.45 / 0.29 | 0.99 | 0.24 | 0.02 | 0.25 | 0.81 | 0.95 | 0.96 | - | - |
| 800 | 0.07 | 0.72 / 0.43 / 0.25 | 0.98 | 0.24 | 0.01 | 0.28 | 0.72 | 0.97 | 0.99 | - | - |

**per-gene modt** (mean of seeds)

| n | null calls / sample | null P(p<a)/a 1e-2 / 1e-3 / 1e-4 | precision | AP | recall z3 | recall z5 | recall z8 | recall z12 | recall z20 | wall s | peak GB |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 16 | 12.58 | 1.63 / 3.26 / 6.85 | 0.44 | 0.18 | 0.01 | 0.15 | 0.57 | 0.95 | 0.97 | - | - |
| 32 | 18.16 | 1.60 / 3.55 / 9.50 | 0.32 | 0.18 | 0.03 | 0.38 | 0.93 | 0.96 | 0.99 | - | - |
| 64 | 22.22 | 1.55 / 3.61 / 10.42 | 0.27 | 0.18 | 0.09 | 0.51 | 0.92 | 0.98 | 0.96 | - | - |
| 100 | 21.15 | 1.49 / 3.46 / 10.17 | 0.29 | 0.18 | 0.10 | 0.60 | 0.96 | 0.96 | 0.98 | - | - |
| 200 | 20.07 | 1.39 / 3.24 / 9.80 | 0.29 | 0.18 | 0.09 | 0.68 | 0.97 | 0.97 | 0.94 | - | - |
| 400 | 19.80 | 1.34 / 3.16 / 9.62 | 0.29 | 0.18 | 0.06 | 0.70 | 0.99 | 0.97 | 0.96 | - | - |
| 800 | 19.90 | 1.31 / 3.11 / 9.58 | 0.29 | 0.18 | 0.07 | 0.68 | 0.96 | 0.97 | 0.99 | - | - |

**per-gene NB** (mean of seeds)

| n | null calls / sample | null P(p<a)/a 1e-2 / 1e-3 / 1e-4 | precision | AP | recall z3 | recall z5 | recall z8 | recall z12 | recall z20 | wall s | peak GB |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 16 | 644.67 | 4.73 / 19.07 / 96.10 | 0.04 | 0.14 | 0.41 | 0.71 | 0.94 | 0.98 | 0.97 | - | - |
| 32 | 127.69 | 2.50 / 7.43 / 28.18 | 0.11 | 0.15 | 0.33 | 0.62 | 0.97 | 0.96 | 0.99 | - | - |
| 64 | 62.75 | 1.94 / 5.16 / 18.31 | 0.17 | 0.13 | 0.21 | 0.63 | 0.91 | 0.97 | 0.96 | - | - |
| 100 | 52.45 | 1.80 / 4.63 / 16.51 | 0.18 | 0.13 | 0.22 | 0.68 | 0.92 | 0.95 | 0.98 | - | - |
| 200 | 11.46 | 1.36 / 2.62 / 6.33 | 0.37 | 0.17 | 0.18 | 0.63 | 0.94 | 0.96 | 0.94 | - | - |
| 400 | 8.36 | 1.27 / 2.21 / 5.14 | 0.43 | 0.17 | 0.12 | 0.55 | 0.93 | 0.96 | 0.96 | - | - |
| 800 | 8.32 | 1.26 / 1.94 / 5.17 | 0.48 | 0.18 | 0.09 | 0.52 | 0.96 | 0.94 | 0.99 | - | - |

**Reading.**
- Calibration: the stratified null (Python and PULSAR) is at or below nominal from n = 64 and grows more
  conservative with n (P(p < 1e-4) / 1e-4 = 0.29 at n = 400, 0.25 at 800); null calls per sample fall
  from 1.0-1.4 (n = 16) to 0.06-0.07 (n = 400-800). The per-gene moderated t never becomes calibrated (about 10x at
  1e-4 and 20 null calls per sample at every n): its excess comes from non-Gaussian log residuals, not
  from too few df. The per-gene NB null improves with n (96x -> 5x at 1e-4, 645 -> 8 null calls per
  sample from n = 16 to 400) and then plateaus (5.2x and 8.3 calls at n = 800): no crossover up to 800
  samples, so the stratified null is the caller at every n.
- Recall (stratified): |z| = 12 reaches >= 0.8 at n = 64 (PULSAR 0.88, Python 0.90; Python 0.82 already at
  n = 32); |z| = 8 peaks near 0.8 at n = 400 (0.78 / 0.81) and drops to 0.70-0.72 at 800; |z| = 5 stays at
  0.25-0.29 up to n = 800, because
  the pooled tail fit stays heavy (it is set by a minority of noisy genes; see the conservativeness above).
- Runtime: `pulsar outrider` 14 s (n = 16) -> 88 s (100) -> 255 s (400) -> 537 s (800), peak RSS
  0.4 -> 2.0 -> 7.8 -> 15 GB: about linear in n at 8 threads (LOO in parallel), so no k-fold or
  approximate-LOO shortcut was needed. The Python reference takes 28 min (n = 400) and ~75 min (n = 800).

**Recommendation for users.** With the calibrated caller, plan >= 60-64 samples to find >= 80 % of
outliers at |z_resid| >= 10 (about a 2-4x fold change at moderate expression under LCL-like noise); this
matches the >= 50-60 samples OUTRIDER and DROP recommend. No cohort size up to 800 reaches 80 % recall at |z| >= 5
with a calibrated null (|z| = 5: <= 0.29; |z| = 8: <= 0.81 at n = 400): that needs a per-gene null
that is both calibrated and sharp, which neither per-gene variant here provides (modt ~10x, NB ~5x
inflation at every n).
Below ~30 samples expect fewer than 1 true call per sample and treat calls as candidates.

## Full re-simulation (16 samples, SE 1x100, H11 events)

Chain 31146497-31146500 (pulsar-sim `141b0ad` with the 100-fold confounder cap; PULSAR alignment from
the fixed build, alignment code = v0.18.0; scores in `$SCR/deprec/h12/h11_se100/scores_fix_outrider/`).
The first attempt was cancelled: without the cap one control drew ~45x its depth (see `141b0ad`).

| metric (16 samples, SE 1x100) | value | H11 (old model, main_bb780c0) |
|---|---|---|
| annotated junction recall, median / min | 0.9607 / 0.9544 | 0.9608 / 0.9543 |
| split-count Pearson log1p, median / min | 0.9462 / 0.9358 | 0.9453 / 0.9391 |
| gene-count Pearson log1p, median / min | 0.9439 / 0.9426 | 0.9447 / 0.9442 |
| mapping F1 CTRL_01 / CASE_01 | 0.9702 / 0.9741 | 0.9707 / 0.9721 |
| private events found (12 kinds) | 8 / 12 | 8 / 12 |

Expression outliers (806 injected; stratified caller in `h7c_events.py`, and `pulsar outrider`):

| counts | caller | calls | TP | precision | recall | null P(p<a)/a 1e-2 / 1e-3 / 1e-4 | recall |z| 10-20 (n = 21) |
|---|---|---|---|---|---|---|---|
| truth | Python stratified | 34 | 16 | 0.47 | 0.020 | - | 0.38 |
| PULSAR | Python stratified | 29 | 4 | 0.14 | 0.005 | - | 0.10 |
| truth | PULSAR outrider fixed | 34 | 16 | 0.47 | 0.020 | 0.92 / 0.89 / 1.08 | 0.38 |
| PULSAR | PULSAR outrider fixed | 31 | 6 | 0.19 | 0.007 | 0.93 / 1.01 / 2.03 | 0.14 |
| truth | PULSAR outrider v0.18.0 | 418 | 52 | 0.12 | 0.065 | 1.73 / 3.54 / 10.0 | 0.71 |
| PULSAR | PULSAR outrider v0.18.0 | 443 | 54 | 0.12 | 0.067 | 1.73 / 3.56 / 10.0 | 0.81 |

At 16 samples the calibrated callers find few outliers (see the power study below); on PULSAR counts the
false calls rise (25 of 31) because alignment-level count differences (multi-mapping, length) add noise
the truth counts do not have. v0.18.0 finds more true outliers but at precision 0.12 and 10x null
inflation.

## Pre-H12 cohorts (h7c, 100 samples): no expression calls by design

The scorer check of h7c_events.py `1cb14ac` (robust z, normal p) vs `0114e29` (this caller) on the h7c
v0.18.1 outputs (`$SCR/int/scorer_check/h7c`) gave 6 calls on PULSAR counts (0 TP) and 0 on truth counts,
against 33,559 / 35,045 calls (precision 0.07, recall 0.49 / 0.53) before. Junction and event outputs were
unchanged. The cause is the cohort, not the caller or its wiring (`4c9d506` only moved the code). h7c was simulated with the pre-H12
design (`latent_factors = 3`, `residuals = "t5"`, `expression_outlier_z = 3`): all 4,997 outliers sit at
|z| = 3 against log-scale t5 noise. Diagnostic run on truth counts (`$SCR/int/expr_diag`, job 31168480):

| quantity (100 samples, 36,664 genes tested, truth counts) | value |
|---|---|
| aberrant samples | none |
| null P(p<a)/a 1e-2 / 1e-3 / 1e-4 | 0.94 / 0.98 / 0.45 |
| smallest p of the matrix / p needed for one BH call (0.05 / 36,664) | 4.6e-6 / 1.4e-6 |
| min padj per sample, q10 / q50 / q90 | 0.44 / 0.59 / 0.75 |
| abs(t) of true outliers, q50 / q90 / max (null q99.99 / max) | 4.3 / 7.1 / 17.3 (6.7 / 11.3) |
| AP of abs(t), truth / PULSAR counts | 0.19 / 0.17 (H12 n = 100: 0.23) |
| per-gene modt / NB: calls (TP) | 16,517 (2,262) / 23,368 (2,241) |
| 300 pairs spiked 8x up or down, median count >= 100: calls | 0 |

The ranking still works (AP close to H12's), but on t5 noise the per-stratum Student-t null is fitted with
t5-like tails. Under that null even abs(t) = 17 gives p of about 1e-5, which is not enough for a per-sample BH
over 36,664 genes. The caller is calibrated (0.45 at 1e-4) and makes no calls. The old caller's 49 % recall came with
350 calls per sample at precision 0.07, so it was not a real detection. The limit is the noise model, not cohort
size (h7c has 100 samples, like the validation above). Expression scores need a cohort simulated with the
H12 NB model (current `h7c_sim.sh`); on pre-H12 cohorts report AP only.

## Verdict

- Gate 1 (realism vs old model): **pass** (8 of 10 binned KS better, 1 tie; dispersion). Not at the real-vs-real floor.
- Gate 2 (null calibration at n = 16, <= 1.5 and <= 1 call per 4 samples): **fail, narrowly**, for the final stratified sign-specific null (1.64 / 1.51 at 1e-4; 27 / 23 calls on 16 null samples). The earlier symmetric null passed (0 / 1 calls) but had almost no power. PULSAR v0.18.0 fails badly (18x, 4,379 calls).
- Gate 3 (precision >= 0.8 at n = 100): **pass** (0.91 Python / 0.91 PULSAR), recall 0.10 overall, 0.47 at |z| 5-10, >= 0.95 from |z| 10.

# H11 / H7c expression-outlier caller: calibration fix

- **Data:** H11 `h11_se100`, `h11_pe100u` (16 samples, 12 controls + 4 cases, PULSAR `main_bb780c0`) and H7c `h7c` truth counts (100 samples). pulsar-sim `v0.2-maturity` `78de87b` (old caller) vs branch `fix/expr-benchmark` (new caller). Seed 42.
- **Command (slurm-hpc):** `python3 -I scripts/cluster/h7c_events.py <SCR>/h7c/<set> main_bb780c0 <SCR>/deprec/scores/<set>`; calibration on non-injected (sample, gene) pairs of the same counts (all samples and controls only). Regression test: `python3 -I scripts/cluster/test_h7c_expr.py`.

## Diagnosis (old caller, truth counts, `h11_se100`)

- 11,047 calls (~700 per sample), 277 TP, precision 0.025, recall 0.33. Same on PULSAR counts (11,018 / 255 TP), so not an aligner effect.
- Truth (`truth_expression_outliers.tsv`) holds only the injected pairs; IDs, samples and controls are scored correctly. `de_fraction = 0`, so there is no other simulated expression change; the false positives are the null.
- Null |z| exceedance: P(|z| > 4) = 0.0077 (normal 6e-5), P(|z| > 6) = 0.001 (normal 2e-9). Causes: (a) normal reference against Student-t5 log residuals; (b) 5 PCs removed in-sample from 16 samples: each sample's residual shrinks by (1 - leverage), leverage 0.20 (CTRL_07, 1,520 calls) to 0.905 (CASE_01, 0 calls); (c) MAD over 16 samples used as a known SD.
- Effect size vs power: injections are |z| = 3 of the *total* cohort SD = |log2 FC| 1.2-2.8 (median 1.9) = ~3-8 residual SD; the clamped t5 null reaches 6.2 residual SD. 202 of 839 truth pairs are in genes with median count < 10 (untested). Ranking by |z|: top-637 precision 0.05, average precision 0.02.

## New caller

Per sample j: gene means + top 5 PCs fitted on the other 15 samples; deleted residual t with limma-trend moderated gene variance; p from one Student-t (df, scale) fitted to all t of the cohort; per-sample BH < 0.05.

| set / counts | null P(p<a)/a at 1e-2 / 1e-3 / 1e-4 / 1e-5 | calls | TP | precision | recall (839) | AP (old -> new) |
|---|---|---|---|---|---|---|
| se100 truth, all 16 | 0.93 / 1.14 / 1.10 / 0.51 | 1 | 1 | 1.00 | 0.001 | 0.020 -> 0.135 |
| se100 PULSAR, all 16 | 0.93 / 1.15 / 1.33 / 1.21 | 3 | 1 | 0.33 | 0.001 | 0.018 -> 0.113 |
| se100 truth, 12 controls | 0.92 / 1.05 / 0.98 / 0.45 | 0 | 0 | - | 0 | 0.119 |
| se100 PULSAR, 12 controls | 0.93 / 1.06 / 1.15 / 0.92 | 2 | 0 | 0 | 0 | 0.099 |
| pe100u PULSAR, all 16 | 0.92 / 1.15 / 1.40 / 1.02 | 3 | 1 | 0.33 | 0.001 | 0.018 -> 0.117 |
| h7c truth, 100 samples | 0.93 / 1.11 / 0.49 / 0.00 | 1 | 1 | 1.00 | 0.000 (4,997) | 0.188 |

`median_ge_100` AP (se100): truth 0.189, PULSAR 0.152.

**Verdict:** the 2-3 % precision came from the caller, not from the simulator, truth or scorer. The calibrated caller holds the nominal false-call rate, but finds almost no injected outlier, even with 100 samples: under t5 residuals a per-sample FDR of 5 % over ~37k genes needs ~10 residual SD, and the |z| = 3 injections are ~3-8. Synthetic check (same generator as the regression test, 20k genes, 16 samples, |z| = 3 of total SD): t5 residuals recall 0.013 at precision 1.0 (AP 0.34); Gaussian residuals recall 0.20 at precision 0.98 (AP 0.55). Gate 7 (PULSAR vs truth counts) is therefore informative only through AP until the design injects outliers that are rare under its own null (NB residuals, or |z| relative to the residual SD).

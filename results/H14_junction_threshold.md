# H14 — Junction-Outlier Caller Threshold Calibration (simulated + Geuvadis/MAGE)

## 1. Pre-registration (written 2026-11-13, before any H14 number was computed)

### Question
The H7c/H11 FRASER-style junction caller (`scripts/cluster/h7c_events.py::junction_calls`) calls a
(sample, junction) when `|ΔJ| >= 0.1`, `|z| >= 3` with `SD = max(1.4826 MAD, 0.05)`, up-calls need
`n_split >= 3`, down-calls a denominator `>= 10`. For a junction absent in (nearly) all controls
`MAD = 0`, so the floor binds and the effective minimum is `ΔJ >= 3 x 0.05 = 0.15`, not the
documented 0.10 (HYPOTHESES.md H7c). Missed exon-skip / read-through-chimera events have truth
J 0.12-0.17. Does a lower floor (or a beta-binomial test with no floor) recover them without
unacceptable false calls on simulated controls and on a real cohort?

Where the threshold lives (searched 2026-11-13): only `h7c_events.py::junction_calls` (pulsar-sim).
pulsar-analyses `discover_deep_intronic.py` uses a separate PSI robust z (`MAD_FLOOR = 0.01`) for the
deep-intronic / exon-skip screen; PULSAR `splicing.rs::call_fraser2_cohort_outliers` (beta-binomial,
`min_delta_jaccard = 0.10`, BH FDR 0.10) is library code not exposed by the CLI. Neither is changed here.

### Settings compared
- **Floor grid (24 points):** SD floor `f ∈ {0.01, 0.02, 0.033, 0.05}` x `z ∈ {2.5, 3, 4}` x
  minimum carrier split reads for up-calls `m ∈ {3, 5}`. Everything else as the current caller
  (`|ΔJ| >= 0.1`, junction kept if `n_split >= 3` in some sample, absent = J 0, down-calls
  denominator `>= 10`). **Current setting = (0.05, 3, 3).**
- **Beta-binomial (BB, 4 points), no floor:** per junction `k = n_split`, `N = total_denom`
  (absent row: `k = 0`, `N` = the sample's split reads at the junction's donor + acceptor, from
  its other rows). Per junction, μ and ρ by method of moments over all samples except the
  highest-J one (robust to the outlier itself), `μ = (Σk + 0.5) / (ΣN + 1)`, ρ clipped to
  `[1e-4, 0.5]`; ρ shrunk on the logit scale toward a trend (median logit ρ in 20 quantile bins
  of log mean N) with weight `S / (S + 10)` (S = samples with `N >= 1`), FRASER 2.0-style
  (Ingelfinger et al. 2024). Two-sided p = `2 min(P(K <= k), P(K >= k))`, BH per sample over the
  sample's tests with `N >= 10`. Call `padj < α`, `α ∈ {0.05, 0.1}`, x `m ∈ {3, 5}`, plus the
  same `|ΔJ| >= 0.1` (ΔJ = J − cohort median J) and direction-specific read filters.
- **Ranking scores for PR curves / AP:** floor caller `|z|` (per `f`, `m`, among cells passing
  the ΔJ and read filters); BB `−log10 p`.

### Simulated data (known truth)
- **jcal (new, the powered set):** pulsar-sim `fix/sr-event-truth` 0048e6b (own build), 30
  controls + 10 cases, GRCh38 + GENCODE v46 + HG002, H7c design (seed 42), `--single --read-len 100`,
  10M reads. Events: 4 junction kinds (exon_skip, a5ss, a3ss, readthrough_chimera) x 8 effect
  levels x 3 baseline-TPM tiers (10-30, 30-100, 100-400) = 96 events, genes by
  `h7c_pick_events.py` (seed 14). Effect levels target truth J ≈ {0.05, 0.075, 0.1, 0.125, 0.15,
  0.2, 0.3, 0.5}: exon_skip `psi_h1 = psi_h2 = 2J / (1 + J)`; alt_ss `psi_h1 = psi_h2 = J`;
  chimera `fraction = J`. Binning uses the measured truth J, not the target. Aligned with PULSAR
  v0.18.0 (3ac6396) as H7c (`h7c_align.sh sr-se`).
- **Existing (read-only):** H11 focused sets `srscreen/{f_se100, f_pe100u, f2_se100}` at
  `base_3ac6396` and `fix_a8c6fc5`; H7c `h7c/h7c` (`align_v0180`); H7b `h7b` and `learnjx/h7b`.
- **Metrics per setting:** event recall (event found = one of its novel junctions called in the
  carrier, as `h7c_events.py`) by kind, by truth-J bin [0.05, 0.1), [0.1, 0.15), [0.15, 0.3),
  >= 0.3, and by novel-junction read support bin [0, 5), [5, 10), [10, 30), [30, 100), >= 100;
  junction-level precision (call in a gene with a truth private event or truth cohort splicing
  outlier); **false calls per control** (calls in CTRL_* samples outside truth-associated genes;
  mean and max); AP over (sample, junction) cells with positives = event novel junctions in their
  carrier and truth-associated non-event cells excluded.

### Real data (no truth): Geuvadis (464 runs) + MAGE (779 runs), PULSAR `fraser.tsv` from the pulsar-analyses run
- Caller run **within each study separately** (study = batch: 2x75 vs 2x150, different labs).
- **Null behaviour:** calls per sample (median, 90th, 99th percentile, max) per setting; samples
  with calls > Q3 + 3 IQR flagged as quality outliers (reported, not removed for the gate).
- **Rare-variant enrichment (accuracy proxy):** 1000 Genomes 30x NYGC phased panel (3,202
  individuals, chr1-22, pinned in `data_manifest.toml`); SNVs + indels, `AF < 0.001` over the
  3,202 (rare). Unit = (sample, tested junction). A pair "has a rare variant" if the individual
  carries one within ±20 bp of either splice site (primary); secondary classes: ±2 bp, and
  dbscSNV `ada_score >= 0.6 or rf_score >= 0.6` within ±20 bp (local precomputed splice
  predictor; SpliceAI precomputed scores are not openly redistributable, so SpliceAI is a
  GeneFoundry spot check of <= 25 variants: gained calls vs kept calls). RR =
  P(rare | outlier) / P(rare | tested, not outlier), 95% CI log-normal (Katz), counts pooled over
  both studies; per-study values also reported.
- **Replication:** (a) 93 individuals sequenced in both studies: fraction of a Geuvadis call that is
  also called (same junction, same direction) in the individual's MAGE run(s), and vice versa;
  (b) 24 individuals with 3 MAGE runs: replication across their MAGE runs; (c) calls per sample by
  population (and by Geuvadis lab if the E-GEUV-1 SDRF is retrievable).

### Decision rule (pre-registered)
Choose the setting with the highest jcal event recall for truth J >= 0.1 (junction kinds pooled),
subject to:
1. false calls per control (mean) <= 1.25 x the current setting's, on jcal **and** on H7c
   (`align_v0180`);
2. real-data rare-variant RR (primary class, pooled) not clearly worse: rejected if its 95% CI
   upper bound is below the current setting's point estimate;
3. H7b deep-intronic screen 4/4 with precision 1.0 (separate code path; re-checked on the outputs).

Ties (recall within 1 event) go to fewer false calls per control, then to the setting closest to the
current one. If no setting beats the current one on recall J >= 0.1 under 1-3, the current setting
is kept and its real detection limit (ΔJ 0.15 for junctions absent in controls) is documented.
AP, recall by bin, replication and the null distribution are reported, not gated.

### Amendment 1 (2026-11-13, after Gemini 4 Carbon design review, before any H14 number)
Gemini's verdict was "disagree overall"; accepted points change the plan as follows (the rest is kept):
- **Grid degeneracy is expected and kept:** with `|ΔJ| >= 0.1`, all points with `z·f <= 0.1` call the
  same MAD = 0 junctions and differ only on MAD > 0 junctions. Effective minimum ΔJ for a junction
  absent in controls, `max(0.1, z·f)`, is reported per point.
- **BB estimator:** μ, ρ from a trimmed set (drop the 10% of samples with the largest |J − median|,
  at least 1); if fewer than 3 kept samples have `k > 0`, ρ_j = trend (no per-junction information).
  Trend fitted on junctions with >= 3 kept samples with `k > 0`. BH per sample over cells with
  `N >= 3` (not 10), so low-depth up-calls are testable as in the floor caller.
- **Holdout:** the pooled H11 + H7c events with truth J >= 0.1 are a validation set: the chosen
  setting must not have lower recall there than the current one.
- **MAGE replicates:** MAGE is called on one run per individual (first run by sample id); the extra
  runs of the 24 triplicated individuals are scored against that cohort's statistics (median/MAD,
  μ/ρ), not included in them.
- **Enrichment:** Mantel-Haenszel RR stratified by study x 1000G super-population; 95% CI by
  bootstrap over individuals (200 resamples, seed 14), which handles shared subjects and
  multi-junction events. RR of the **gained** calls (called by the candidate, not by the current
  setting) is reported separately.
- **Gates (replace 1-2 above):**
  1. simulated false calls per control (mean) <= max(1.25 x current, current + 1), on jcal and H7c;
  2. real data, per study: median calls per sample <= 1.5 x current;
  3. real data RR (primary class, MH): point estimate >= 0.8 x current, **and** the gained calls'
     RR 95% CI lower bound > 1 (the extra calls must themselves be enriched for rare variants);
  4. H7b deep-intronic screen 4/4, precision 1.0 (separate code path, satisfied by construction
     unless pulsar-analyses changes; re-checked).
- **Tie-break order defined:** floor family before BB; then the larger effective minimum ΔJ; then the
  larger `m`.
- Known limits accepted, not fixed: no latent-factor (autoencoder) correction as in FRASER 2.0;
  simulated controls lack real biological overdispersion; Python BB, not `splicing.rs`.

## 2. Results

(pending)

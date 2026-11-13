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

### Amendment 2 (2026-11-13, after §2 results, before any MLE number) — MLE overdispersion follow-up
Requested by the coordinator: the moment ρ looks under-estimated (MAGE ~1,000 calls per sample, low replicate
concordance). Added arm, everything else unchanged (same cells, μ, trimming, ΔJ / read filters, BH, gates):
- **MLE BB (`mle_a{α}_m{m}`, α ∈ {0.05, 0.1} x m ∈ {3, 5}):** per junction, ρ maximises the beta-binomial
  log-likelihood Σ_i [lnB(k_i + a, N_i − k_i + b) − lnB(a, b)], a = μ(1−ρ)/ρ, b = (1−μ)(1−ρ)/ρ, over the same
  trimmed reference cells with N >= 1 and μ fixed at the pooled estimate (FRASER 2.0 fits ρ by ML given μ;
  Ingelfinger et al. 2024, clean-room from the paper). Search: 48 log-spaced ρ in [1e-4, 0.5], then a parabolic
  refinement in log ρ. Junctions with < 3 kept samples with k > 0 take the trend (as for moments). Shrinkage as
  before: logit scale toward the median-logit-ρ trend over 20 log-mean-N bins, weight S / (S + 10).
- **Adoption rule:** the best MLE setting replaces `bb_a0.05_m3` if it passes gates 1-4 of Amendment 1, its jcal
  recall J >= 0.1 is within 1 event and its holdout recall within 2 events of `bb_a0.05_m3`, and on real data it
  has a higher pooled RR (±20 bp) and a lower MAGE median calls per sample. Among MLE settings: highest jcal recall
  J >= 0.1, then fewer false calls per control, then lower α, then m = 3. Otherwise `bb_a0.05_m3` stays.
- **Reported:** a three-way table (moment BB, MLE BB, PULSAR Rust screen) on all sets and both real cohorts.
- **Tie-break wording, resolved:** the governing order is §1's: ties go (1) to fewer false calls per control, then
  (2) to the setting closest to the current one, where Amendment 1 defines (2) as "floor family before BB, then
  larger effective ΔJ, then larger m". This is how §2.3 applied it; the "floor family first" reading is not the
  rule. Recorded decision under it: `bb_a0.05_m3`, confirmed by the comparison in §2.7.

### Amendment 3 (2026-11-13, synthetic check only, before any MLE number on a simulated or real cohort)
A synthetic check of the estimator (beta-binomial draws, μ 0.1, N 40, 20 junctions; `h14_jcal.bb_mle_rho`) shows the
**10% trimming** is what biases ρ low, for both estimators and at any cohort size: ML ρ at true ρ 0.02 / 0.1 / 0.3
= 0.004 / 0.051 / 0.150 with 10% trimming vs 0.019 / 0.099 / 0.298 when only the single most extreme sample is
dropped (731 samples; 40 samples: 0.017 / 0.091 / 0.239). Moments at 10% trimming: 0.003 / 0.039 / 0.107.
Added arm `mle1_a{α}_m{m}`: identical to `mle` but μ and ρ from all reference samples except the one with the
largest |J − median| (leave-one-out for the strongest candidate). The Amendment 2 adoption rule is applied to the
best of the `mle` and `mle1` settings. The moment arm is left as run.

### Amendment 4 (2026-11-13, before any matched-budget, ablation or subsample number) — caller choice for the PULSAR CLI
Question: which caller should PULSAR's CLI splice screen use? §2.1-2.7 compared callers at very different call
volumes, and real-data RR / replication rise mechanically with strictness, so the comparison is redone at matched
operating points, the Rust screen's simulated sensitivity loss is located by ablation, and cohort-size dependence is
measured. Outputs under `$SCR/jcal/out3/`; code `scripts/cluster/h14_matched.py` + `scripts/cluster/h14_rust_ablate/`.

**Callers (scores).** `bb` = moment BB p (`bb_a0.05_m3`), `mle1` = `p_mle1` (`mle1_a0.05_m3`), `rust` = PULSAR screen
(`pulsar_core::splicing_cohort`, integration/v0.19 e9d5372, byte-identical to the 4ce17be arm) two-sided p. The Rust
code is vendored into `h14_rust_ablate` with switches; with all switches at default it must reproduce `h14-rust-arm`'s
calls exactly (checked on jcal and Geuvadis before any other number is read).

**Common tested-cell universe U** (per cohort): the Python candidate cells — junction with `n_split >= 3` in some sample,
`|J − median J| >= 0.1` (median over the reference samples), up-cells `n_split >= 3`, down-cells denominator `>= 10`.
Every caller ranks U by its own p; a U cell a caller does not test or does not emit (Rust: denominator < 10, or
p above the emission cut 0.1 simulated / 0.01 real) gets p = 1 and ranks last (ties broken by |ΔJ|, then input
order). Rust cells are matched to U by (sample, chrom, min/max of the two sites); strands collapse to the smaller p.
Rust is run on exactly the samples Python uses as its reference: simulated cohorts all samples; Geuvadis the 464
primary runs; MAGE the 731 primary runs, plus two "swap" cohorts in which each of the 24 triplicated individuals'
primary run is replaced by its 2nd (3rd) run, so every MAGE run has a Rust p from a cohort that contains it once
(Python scores extra runs against the primary reference; the difference is one of 731 samples).

**Simulated metrics** (jcal; holdout = H11 fix sets f_se100, f_pe100u, f2_se100 + H7c `align_v0180`; H7b): rank U
globally per cohort; at matched **false calls per control F ∈ {1, 2, 5, 10, 20}** (largest p cut with mean false
calls per control <= F; false = not truth-associated, as §1) report event recall (junction kinds, truth J >= 0.1, and J
[0.10, 0.15)); holdout recall is summed over its cohorts, each at its own cut. AP over U (positives as §1). Primary
simulated number: **pooled recall J >= 0.1 at F = 5** (jcal + holdout).

**Real metrics** (Geuvadis 464 + MAGE 779, rare-variant tables of §2.2): budgets **top K per run, K ∈ {5, 10, 20, 50}**,
and **matched total calls**: global top-T per study with T = the Rust default's and T = mle1's default call count in
that study. Per budget: MH RR ±20 bp / ±2 bp / dbscSNV-high with 200-resample bootstrap CIs over individuals (seed
14), plus the paired-bootstrap ratio RR(caller)/RR(mle1) on the same resamples; cross-study (93 individuals) and
MAGE-replicate (24 individuals) replication vs the other-individual null; for global top-T, calls per run (median,
p99) and flagged runs (> Q3 + 3 IQR). Primary real number: **RR ±20 bp at top 10 per run** and the cross-study
replication excess (observed − null) at top 10.

**Ablation (one switch at a time from the Rust default; all on U, same metrics):** `q0` / `q2` (confounder rank cap 0,
2; default 4); `noloo` (μ and ρ from all cells except the junction's single most extreme cell, as mle1, instead of
per-cell leave-target-out); `rhoM` (mle1's ρ: μ-fixed ML on a 48-point grid + parabola, no prior, ρ = coverage trend
when < 3 kept cells have k > 0, logit shrinkage to the trend with weight S/(S+10), one ρ per junction; default:
12-point grid with a log-normal prior at 0.01, estimated even when (nearly) all cells have k = 0); `cov3` (minimum
denominator 3 instead of 10); `muP` (pooled μ = (Σk + 0.5)/(ΣN + 1) instead of the mean of per-sample J; only
without a confounder basis); BH scope (global vs per sample; changes only default calls, not rankings). Reverse
direction: `mle1R` = q0 + noloo + rhoM + cov3 + muP (the mle1 recipe inside the Rust code; must track Python mle1 —
reported as a check) and `mle1R+basis` = the same with rank 4. **Verdict rule:** a single switch "explains the gap"
if alone it recovers >= 50% of the mle1 − Rust difference in pooled simulated recall at F = 5, and its real top-10
RR ±20 bp point estimate is >= 0.8x the Rust default's. If none does, the two best switches are combined and
reported. Leading hypothesis from reading the code (not from data): the default ρ estimator fits ρ by ML on
junctions where nearly every reference cell has k = 0; there the beta-binomial likelihood rises with ρ (more mass
at zero) and only the prior holds it, so novel-junction outliers get an inflated ρ and weak p. Alternatives named
in advance: confounder basis absorbing the outlier in small cohorts, per-cell LOO, min denominator 10, global BH.

**Cohort size:** draws of n ∈ {24, 40, 100} primary runs per study (5 draws per n, seeds 14-18). Individuals are
drawn from the 93 sequenced in both studies, the same set in both (n = 100: those 93 + 7 others per study), so
cross-study replication is measurable. Each draw is called from scratch (all draw samples are the reference) by bb,
mle1, Rust default and any candidate fix, at each caller's default operating point and at top 10 per run. Reported
per n: calls per run (median, p99), flagged runs, pooled MH RR ±20 bp (bootstrap over individuals), cross-study
replication vs null. Plus jcal with controls subsampled to 14 and 6 (all 10 cases kept; 24 / 16 samples) for
recall at F = 5. **Calibration holds at n** if default calls per run (median) <= 2x the full-cohort value and RR ±20
bp at top 10 per run has a CI lower bound > 1 with point estimate >= 0.5x the full-cohort value. Minimum cohort
size = the smallest n at which it holds in both studies.

**Recommendation rule:** candidates are Rust default, Rust + the switch(es) the verdict names, mle1, mle1R+basis.
Choose the highest pooled simulated recall J >= 0.1 at F = 5 among candidates whose real top-10 RR ±20 bp is >= 0.8x
the best candidate's and whose cross-study replication excess at top 10 is >= 0.8x the best; ties (within 2 events)
go to the smaller change to the Rust code. The default threshold (BH scope and α) is then the one whose real
default calls per run are closest to top 10 per run without exceeding the simulated F = 5 cut. Not re-tuned per
dataset: one setting for all cohorts.

**Amendment 4b (same day, after the coordinator relayed an adversarial design review, still before any number).**
Folded in; where it conflicts with the text above, 4b governs.
1. *Cohort-wide budgets:* besides top K per run, global top-T per study at T = r x (runs) for r ∈ {5, 10, 20} calls
   per run, and T = Rust-default / mle1-default totals. Calls per run p99 and flagged runs are reported for every
   cohort-wide budget and every default operating point. MAGE-replicate concordance is reported for Rust (swap cohorts).
2. *Semi-synthetic injection (main sensitivity test):* real subsamples, N ∈ {24, 40, 100}: Geuvadis multi-lab, Geuvadis
   single-lab (the largest lab; N ∈ {24, 40}), MAGE (random runs); 3 draws each (seeds 21-23). Into each draw, outliers
   are injected by rewriting carriers' `fraser.tsv` rows (n_split; total_denom and jaccard recomputed for every row
   sharing a modified site, `J = (n + 0.1) / (denom + 0.2)`): kinds **novel** (exon-skip junction joining the donor
   of one observed intron to the acceptor of the next, absent in every sample of the draw; reads added), **up** and
   **down** (reads moved between two observed junctions sharing a donor); target ΔJ ∈ {0.10, 0.15, 0.20, 0.30} measured
   in the carrier against its own pre-injection J (novel: k >= 3); depth bins by the carrier's site denominator
   [20, 60), [60, 200), [200, 2000); sites never reused within a draw. Per draw 72 single-carrier events, 24 with k = 2
   and 24 with k = 3 carriers (same junction and reads in each carrier). Metrics: per-carrier recall (and all-carriers
   recall for shared events) at matched cohort-wide call rates r ∈ {5, 10, 20} calls per run (global top-T over U of
   the injected draw), by kind, ΔJ, depth, k; plus each caller's default-operating-point calls per run (median, p99).
3. *Shared outliers / masking:* the k = 2-3 events test masking. Switch `mask` (for the mle1-style estimator in the Rust
   code): drop the most extreme cell; then up to 2 more, one at a time, while the next most extreme cell has a
   two-sided BB p < 1e-3 under μ, ρ (ML) fitted without the cells already dropped; μ and ρ exclude the masked cells
   (and, with LOO, the target).
4. *Confounder rank:* switch `qN` = N-adaptive cap `clamp(floor(N / 20) − 1, 0, 4)` (N 24 → 0, 40 → 1, 100+ → 4). Leakage
   check: on the injected draws, Rust p with the basis fitted on the same draw before injection (`--basis-paths`) vs
   after injection; leakage = injected cells whose p worsens > 10x with the post-injection basis.
5. *Enrichment confounding:* RR ±20 bp additionally Mantel-Haenszel stratified by study x super-population x junction
   depth decile (junction median denominator over the study). SpliceAI >= 0.5 as a proxy is not feasible at scale
   (precomputed scores not openly redistributable; GeneFoundry lookups are single-variant) — not done. The 1000G
   panel drops singletons (MAC >= 2); stated as a limitation.
6. *Governing decision rule (pre-registered as relayed):* hybrid **H** = Rust default + `rhoM` + `mask` + `qN` (all else as
   the Rust default). The PULSAR CLI switches from the Rust default to H if, on the injected real draws with N ∈ {24,
   40} (pooled over studies, designs and draws, single and k = 2 events), the Rust default's per-carrier recall at the
   matched cohort-wide rate r = 10 calls per run is more than 25% below mle1's (recall_Rust < 0.75 x recall_mle1),
   **and** H keeps MAGE-draw p99 calls per run < 60 at its default operating point (BH FDR 0.1 global, |ΔJ| >= 0.1).
   Otherwise the Rust default stays. The recommendation rule above is then only used to set H's or Rust's
   threshold and to report; the minimum cohort size uses the calibration criterion above on the chosen caller.

**Amendment 4c (exploratory, added after reading the confounder-basis diagnostics and one injected draw's
summary, before any simulated-pooled, real matched-budget or calibration number).** The vendored screen logs every
candidate basis eigenvalue: on jcal, Geuvadis-464 and MAGE-731 the confounder basis has **rank 0**, so the shipped
Rust screen never adjusts for confounders. Top candidate: λ / Marchenko-Pastur edge 1.27 (jcal), 8.7 (Geuvadis),
8.9 (MAGE), i.e. real data have structure far above noise, but λ / trace = 0.047 / 0.045 / 0.033 < the 0.15 gate.
Added, labelled exploratory and outside every decision rule: switch `gate` (λ / trace acceptance; MP-edge and
loading gates unchanged); variants `Hg` = H with gate 0 and `g0nl` = Rust default + gate 0 + noloo (no-LOO keeps
the per-cell ρ refit affordable at 731 samples). Run on the full real cohorts and on the 24 injected draws (same
seeds, so same draws and injections).

## 2. Results

Run 2026-11-13 on slurm-hpc. Code: pulsar-sim `bench/junction-calibration` (pre-registration 01862b5, harness
e9fcc16, this commit for the caller change). Simulator `fix/sr-event-truth` 0048e6b (own build); PULSAR v0.18.0
3ac6396 (jcal, H7c `align_v0180`), H11 `base_3ac6396` / `fix_a8c6fc5` alignments as found; PULSAR Rust screen
`fix/gh-vcf-splice-333-345` 4ce17be via `scripts/cluster/h14_rust_arm` (arm added at the coordinator's request,
after the pre-registration; reported, not part of the decision grid). Seeds: simulation 42, event picker 14,
bootstrap 14. The re-implemented floor caller reproduces `h7c_events.py::junction_calls` exactly (f_se100 fix:
33,628 calls, precision 0.0099, both implementations).

### 2.1 Simulated data

**jcal** (40 samples, 96 events; 63/96 events ended with < 5 novel-junction reads and 25 with truth J < 0.05,
i.e. realised effects were smaller than the targets, so ~33 events are observable; recall is out of all events
in the bin):

| setting | min ΔJ (absent) | calls | false / control mean (max) | precision | AP | recall J >= 0.1 | J [0.05,0.1) | [0.1,0.15) | [0.15,0.3) | >= 0.3 |
|---|---|---|---|---|---|---|---|---|---|---|
| **floor_f0.05_z3_m3 (current)** | 0.150 | 68,980 | 1708 (3214) | 0.0098 | 0.0001 | 18/55 | 0/16 | 0/8 | 6/30 | 12/17 |
| floor_f0.033_z3_m3 | 0.100 | 79,554 | 1973 (3628) | 0.0091 | 0.0001 | 25/55 | 1/16 | 2/8 | 11/30 | 12/17 |
| floor_f0.01_z4_m3 | 0.100 | 68,589 | 1699 (3327) | 0.0093 | 0.0001 | 25/55 | 1/16 | 2/8 | 11/30 | 12/17 |
| floor_f0.033_z3_m5 | 0.100 | 25,922 | 638 (1214) | 0.0219 | 0.0003 | 21/55 | 0/16 | 2/8 | 8/30 | 11/17 |
| **bb_a0.05_m3 (chosen)** | – | 1,674 | 32.6 (190) | 0.2258 | 0.0390 | 25/55 | 1/16 | 2/8 | 11/30 | 12/17 |
| bb_a0.1_m3 | – | 2,104 | 42.7 (247) | 0.1915 | 0.0390 | 25/55 | 1/16 | 2/8 | 11/30 | 12/17 |
| rust_d0.1_q0.1 (PULSAR default) | – | 501 | 5.6 (28) | 0.5788 | 0.0162 | 14/55 | 0/16 | 0/8 | 3/30 | 11/17 |

By support (novel-junction reads), current -> chosen: [5,10) 5 -> 8 of 13, [10,30) 5 -> 7 of 11, [30,100) 3 -> 4 of
6, >= 100 3 -> 3 of 3, < 5 2 -> 4 of 63. By kind (of 24 each), current -> chosen: A3SS 5 -> 6, A5SS 4 -> 6,
EXON_SKIP 4 -> 8, READTHROUGH_CHIMERA 5 -> 6. Full 31-setting tables: `h14_table.py` on
`$SCR/jcal/out/*.json` (raw JSON/TSV in `results/raw/`, gitignored).

**False calls per control on the other cohorts** (mean; gate 1 limit = 1.25 x current):

| set | current | floor_f0.033_z3_m3 | floor_f0.01_z4_m3 | bb_a0.05_m3 | rust default |
|---|---|---|---|---|---|
| H7c `align_v0180` (100) | 1974 | **2574 (1.30x, fails)** | 1966 | 72 | 10 |
| f_se100 fix | 1672 | 1977 | – | 50 | 8 |
| f_pe100u fix | 2064 | 2669 (1.29x) | – | 159 | – |
| H7b (24) | 2066 | 2733 | – | 261 | 19 |

**Holdout (pooled H11 fix sets + H7c, 90 junction-kind events):** recall J >= 0.1: current 34/68,
floor_f0.033_z3_m3 55/68, bb_a0.05_m3 55/68, z4 floors with f 0.033 42/68; J [0.1, 0.15): current 0/21, chosen
16/21. Base 3ac6396 alignments show the same ordering (f_se100 base: 4/17 -> 10/17).

**H7b** (4 pseudoexons, truth J 0.10-0.19): junction caller current 0/4, chosen 1/4, Rust default 0/4, Rust
ΔJ >= 0.05 2/4. Gate 4 concerns the pulsar-analyses deep-intronic screen (separate code, unchanged): `scores/deep_intronic.json`
of `h7b` and `learnjx/h7b` both 4/4 recovered, 4 calls, precision 1.0.

### 2.2 Real data (Geuvadis 464 + MAGE 779 runs; 301,882 / 1,221,638 tested junctions)

| setting | calls/sample median (p99) Geuvadis | MAGE | flagged G / M | RR ±20 bp [95% CI] | RR gained calls | RR ±2 bp | RR dbscSNV-high | cross-study replication (null) | MAGE replicate replication (null) |
|---|---|---|---|---|---|---|---|---|---|
| **current** | 1836 (4830) | 4735 (9684) | 4 / 1 | 1.61 [1.57-1.66] | – | 3.58 | 9.55 | 0.080 (0.055) | 0.227 (0.119) |
| floor_f0.033_z3_m3 | 2417 (6669) | 6042 (11542) | 5 / 1 | 1.60 [1.55-1.64] | 1.53 [1.45-1.61] | 3.32 | 8.70 | 0.072 (0.053) | 0.217 (0.118) |
| floor_f0.01_z4_m3 | 2008 (5364) | 5006 (10888) | 4 / 5 | 1.58 [1.54-1.63] | 1.55 [1.45-1.65] | 3.48 | 8.73 | 0.076 (0.057) | 0.227 (0.126) |
| floor_f0.05_z4_m5 | 450 (1630) | 1094 (3507) | 6 / 8 | 2.45 [2.33-2.56] | – | 7.88 | 24.9 | 0.114 (0.051) | 0.282 (0.094) |
| **bb_a0.05_m3** | 92 (1886) | 1053 (5145) | 27 / 25 | **3.53 [3.36-3.70]** | **2.98 [2.72-3.23]** | 11.3 | 34.3 | 0.039 (0.011) | 0.086 (0.028) |
| bb_a0.05_m5 | 62 (1746) | 444 (4228) | 28 / 31 | 5.31 [4.95-5.74] | 3.53 [3.10-4.00] | 18.9 | 62.8 | 0.062 (0.014) | 0.154 (0.025) |
| bb_a0.1_m3 | 118 (2381) | 1239 (6243) | 27 / 26 | 3.26 [3.10-3.41] | 2.70 [2.48-2.92] | 9.9 | 30.4 | 0.037 (0.012) | 0.089 (0.028) |

RR = Mantel-Haenszel relative risk of a rare (1000G AF < 0.001) variant within ±20 bp of a splice site, outlier vs
tested non-outlier (sample, junction) pairs, strata study x super-population, CI from 200 bootstraps over
individuals. Replication = share of a run's calls (same junction, same direction) also called in another run of
the same individual; null = the same with a different individual. Lowering the floor adds calls whose enrichment
(gained RR 1.5) is below the current calls' and leaves the overall RR flat; the beta-binomial test both removes
~95% (Geuvadis) / ~78% (MAGE) of the calls and doubles the enrichment. Its absolute replication is lower, but its
excess over the null is larger (3.5x vs 1.45x cross-study; 3.0x vs 1.9x MAGE replicates).

Calls per sample, chosen setting (median): Geuvadis labs 66 (MPIMG) to 136 (LUMC); populations EUR 83, YRI 143;
MAGE populations 852 (CHB) to 1356 (GWD). The current setting shows the same lab ordering (LUMC highest). The
chosen setting has a heavier tail (25-27 flagged samples per study at Q3 + 3 IQR, vs 1-4). MAGE / Geuvadis median
calls are ~2.5x for the floor settings but ~11x for the beta-binomial (92 -> 1053); at a matched MAGE median
(floor_f0.05_z4_m5, 1094) the beta-binomial flags 3x more samples and replicates less across MAGE runs (0.086 vs
0.282). Likely cause: ρ from trimmed moments without a consistency factor is biased low, which matters more at
MAGE depth (2x150 bp); see caveats.

SpliceAI spot check (GeneFoundry, pre-registered <= 25; 8 of 12 attempted lookups returned, 4 upstream timeouts):
rare SNVs at chosen-only (gained) calls had SpliceAI Δ >= 0.2 in 3/6 (0.46 and 0.39 predicted pseudoexons in SPG11
and STIL, 0.34 GPCPD1); at calls shared with the current caller 1/3 (0.95, exon skipping, NTMT1). Descriptive only.

**PULSAR Rust screen arm** (4ce17be, run on the primary runs only; not in the pre-registered grid; `real_all.json`):

| setting | calls/sample median (p99) Geuvadis | MAGE | RR ±20 bp [95% CI] | RR ±2 bp | RR dbscSNV-high | cross-study replication (null) |
|---|---|---|---|---|---|---|
| rust_d0.1_q0.1 (default) | 6 (46) | 8 (56) | 66.6 [57.2-76.3] | 339 | 1155 | 0.223 (0.020) |
| rust_d0.05_q0.1 | 6 (49) | 10 (60) | 65.7 [57.0-75.0] | 319 | 1062 | 0.228 (0.022) |
| rust_d0.1_q0.05 | 5 (41) | 7 (45) | 71.7 [61.1-83.1] | 365 | 1268 | 0.243 (0.021) |

The Rust screen (per-junction ML ρ, leave-one-out, rank-4 confounder basis) is by far the best calibrated caller on
real data: ~15x (Geuvadis) to ~130x (MAGE) fewer calls than the Python beta-binomial, ~20x higher enrichment, 5x better cross-study
replication. On simulated data it is the least sensitive (jcal J >= 0.1 14/55, H7c 2/18, H7b 0/4), so it trades the
0.10-0.15 events for specificity. Lowering its ΔJ cutoff to 0.05 barely changes its calls: its limit is the test
(confounder-adjusted ρ, LOO), not the ΔJ cutoff.

### 2.3 Decision (pre-registered rule)
1. Highest jcal recall J >= 0.1 = 25/55, shared by every floor point with an effective minimum ΔJ of 0.10 at m = 3
   and by bb m = 3 (current: 18/55).
2. Gate 1 (false/control <= 1.25 x current on jcal and H7c): floor z <= 3 points fail on H7c (1.30x);
   floor_f{0.01,0.02}_z4_m3 pass (H7c 0.996x); bb_a{0.05,0.1}_m3 pass (0.04-0.05x).
3. Gate 2 (real median calls <= 1.5 x current): all survivors pass (bb 0.05x / 0.22x).
4. Gate 3 (RR >= 0.8 x 1.61 and gained-call RR lower bound > 1): floor_f0.01_z4_m3 1.58, gained [1.45-1.65] pass;
   bb_a0.05_m3 3.53, gained [2.72-3.23] pass.
5. Gate 4: pulsar-analyses screen unchanged, 4/4 at precision 1.0 (h7b, learnjx/h7b).
6. Tie-break: the rule in §1 breaks ties first by fewer false calls per control, then by closeness to the current
   setting; Amendment 1 defines that closeness order ("floor family before BB, ..."). Read that way:
   **bb_a0.05_m3** (32.6 vs 1699 false calls per control on jcal). The amendment's wording can also be read as
   putting "floor family before BB" first, which would pick floor_f0.01_z4_m3 (or the identical f0.02_z4_m3). That
   reading was not the intent, but the ambiguity is mine; under it the floor change would be 0.01 at z 4, which
   reaches the same effective ΔJ 0.10 but keeps the current caller's real-data enrichment (RR 1.58) and ~2,000
   calls per Geuvadis sample.
7. Holdout: 55/68 vs current 34/68 (no worse: pass).

**Chosen: beta-binomial, BH padj < 0.05 per sample, |ΔJ| >= 0.1, up-calls >= 3 split reads, down-calls denominator
>= 10** (`h14_jcal.CHOSEN`), now the junction caller of `h7c_events.py`. Check: `h7c_events.py` on f_se100 fix gives
1,225 calls, precision 0.163, as `h14_sim.py`. The SD-floor alternative the request proposed (0.033) recovers the
same simulated events but fails gate 1 on H7c and adds calls that are less enriched for rare variants. The
effective detection limit is now ΔJ 0.10 for junctions absent in controls (was 0.15).

Trade-off: gene-level recall of the simulator's background cohort splicing outliers falls (f_se100 fix 0.31 ->
0.17), because the old caller's ~1,700 calls per sample hit many outlier genes by volume (precision 0.01).

### 2.4 Caveats
- jcal realised much smaller effects than targeted (most events < 5 reads); power at J 0.1-0.15 rests on 8 jcal +
  21 holdout events. The simulated controls lack biological overdispersion; real-data RR is the stronger evidence.
- RR uses AF < 0.001 from the 1000G phased panel, which drops singletons (MAC >= 2); gnomAD was not used. Variant
  windows ±20 bp; pairs with N >= 3 are "tested". The BB BH treats cells outside the ΔJ/read candidate set as
  p = 1 (conservative). Absent-row denominators are the sample's split reads at the two sites (no unsplit reads).
- No latent-factor (autoencoder) correction as in FRASER 2.0; MAGE still has ~1,000 calls per sample, and the
  beta-binomial's MAGE tail and low MAGE-replicate concordance point to under-estimated ρ (trimmed moments, no
  consistency factor) and per-sample BH on batch-shifted runs. Follow-up: consistency-corrected or ML ρ (e.g.
  PULSAR `estimate_mle_rho`) and a per-sample cap / sample QC exclusion.
- RR confounders not adjusted: junction depth and gene class (the BB tests concentrate on deeper junctions),
  carrier-specific split-read misalignment next to exonic SNVs/indels (can create outliers at ±20 bp), fine-scale
  ancestry within super-populations, and one variant counted across several junctions. The larger jumps at ±2 bp
  (3.6 -> 11.3) and dbscSNV-high (9.6 -> 34) argue for genuine cis-splicing signal.
- Replication is low for every setting (< 12% cross-study), so most outlier calls in these LCL cohorts are not
  reproducible individual effects; the gain is relative, not absolute.
- The PULSAR Rust screen (4ce17be) is far more conservative than either Python caller and misses 0.10-0.15 events
  (recall J >= 0.1 jcal 14/55, H7c 2/18); its 0/4 H7b at defaults confirms the coordinator's finding.

### 2.5 Second opinion (Gemini 4 Carbon, `agy --model gemini-4-carbon-high`)
- Design (before any run): "disagree overall" — grid degeneracy, BB estimator robustness, no holdout, pooled RR /
  pseudoreplication, an inverted enrichment gate. Accepted points became Amendment 1.
- Results: **agrees with adopting bb_a0.05_m3** (holdout 0.10-0.15 events 16/21 vs 0/21, 5-20x fewer calls, 3x
  canonical / dbscSNV enrichment), but flagged (a) the tie-break ambiguity (§2.3 step 6), (b) my misreading that MAGE
  has ~10x more calls for every setting (it is ~2.5x for floors, ~11x for BB), (c) BB's MAGE tail and low replicate
  concordance as a sign of under-estimated ρ / per-sample BH runaway, (d) RR confounders (depth, split-read mapping
  bias near SNVs, fine ancestry, multi-junction weighting). (b)-(d) are corrected or listed in the caveats.

### 2.7 MLE follow-up (Amendments 2-3): three-way comparison

Same cells, filters and gates; outputs `$SCR/jcal/out2/` (raw in `results/raw/h14/out2/`). `mle` = ML ρ on the 10%-trimmed
reference (as pre-registered in Amendment 2); `mle1` = ML ρ with only the most extreme sample dropped (Amendment 3).
The moment and Rust rows reproduce §2.1-2.2 exactly.

**Simulated** (recall J >= 0.1, junction kinds; false calls per control, mean; AP):

| caller | jcal recall | jcal false/ctrl | jcal AP | H7c recall | H7c false/ctrl | holdout recall (H11 fix + H7c) | holdout J 0.10-0.15 | H7b PE (junction caller) | H11 f_se100 / f_pe100u / f2_se100 false/ctrl |
|---|---|---|---|---|---|---|---|---|---|
| current floor | 18/55 | 1708 | 0.0001 | 7/18 | 1974 | 34/68 | 0/21 | 0/4 | 1672 / 2064 / 1674 |
| **moment BB** `bb_a0.05_m3` | **25/55** | 32.6 | 0.039 | **11/18** | 72.4 | **55/68** | 16/21 | 1/4 | 50 / 159 / 50 |
| MLE BB `mle_a0.05_m3` | 23/55 | 19.0 | 0.028 | 11/18 | 65.4 | 52/68 | 14/21 | 1/4 | 22 / 121 / 22 |
| **MLE BB `mle1_a0.05_m3`** | 22/55 | **3.5** | **0.093** | 9/18 | **8.4** | 48/68 | 13/21 | 1/4 | 7.9 / 52 / 8.1 |
| MLE BB `mle1_a0.1_m3` | 22/55 | 4.4 | 0.093 | 9/18 | 10.8 | 49/68 | 13/21 | 1/4 | 10.2 / 63 / 10.2 |
| Rust screen (default) | 14/55 | 5.6 | 0.016 | 2/18 | 10.4 | 33/68 | 6/21 | 0/4 | 8.0 / 18 / 9.0 |

The 3 jcal events `mle1_a0.05_m3` loses against the moment BB all have 4 novel-junction reads. H7b deep-intronic
screen (pulsar-analyses): 4/4, precision 1.0 for every arm (unchanged code).

**Real data** (Geuvadis 464 / MAGE 779):

| caller | calls/sample median (p99) Geuvadis | MAGE | flagged G / M | RR ±20 bp [95% CI] | RR gained vs current | RR ±2 bp | RR dbscSNV-high | cross-study replication (null) | MAGE replicate runs (null) |
|---|---|---|---|---|---|---|---|---|---|
| current floor | 1836 (4830) | 4735 (9684) | 4 / 1 | 1.61 [1.57-1.66] | – | 3.6 | 9.6 | 0.080 (0.055) | 0.227 (0.119) |
| **moment BB** | 92 (1886) | 1053 (5145) | 27 / 25 | 3.53 [3.36-3.70] | 2.98 [2.72-3.23] | 11.3 | 34 | 0.039 (0.011) | 0.086 (0.028) |
| MLE BB `mle_a0.05_m3` | 82 (1788) | 917 (4780) | 27 / 26 | 3.77 [3.57-3.97] | 3.13 [2.82-3.42] | 12.4 | 37 | 0.041 (0.011) | 0.087 (0.028) |
| **MLE BB `mle1_a0.05_m3`** | **7 (110)** | **20 (341)** | 19 / 35 | **31.3 [25.5-37.0]** | 19.8 [14.8-25.0] | 151 | 452 | **0.109 (0.010)** | **0.148 (0.016)** |
| MLE BB `mle1_a0.1_m3` | 8 (170) | 25 (690) | 21 / 42 | 23.7 [19.6-28.7] | 14.8 [10.7-18.7] | 113 | 343 | 0.089 (0.011) | 0.126 (0.015) |
| MLE BB `mle1_a0.05_m5` | 6 (101) | 12 (287) | 17 / 37 | 41.1 [32.3-51.2] | 27.4 [18.0-36.7] | 200 | 595 | 0.130 (0.012) | 0.222 (0.013) |
| Rust screen (default) | 6 (46) | 8 (56) | 8 / 14 | 66.6 [57.2-76.3] | 23.3 [15.4-31.2] | 339 | 1155 | 0.223 (0.020) | n/a (primary runs only) |

**Reading.** ML ρ alone (10% trimming) changes little: the bias was the trimming (Amendment 3). With unbiased ρ
(`mle1`) the caller sits between the two: on simulations it finds 22/55 jcal events (moment caller 25/55; the 3 lost have 4 reads) and 48-49/68
holdout events (moment caller 55/68) while cutting false calls per control 4-9x to the Rust
screen's level; on real data it cuts calls per sample 13x (Geuvadis) / 50x (MAGE), raises the rare-variant RR 9x
to half the Rust screen's, and its cross-study replication is 11x the null (Rust 11x, moment BB 3.5x). MAGE remains
the harder cohort (20 vs 7 calls per sample, 35 flagged runs): no latent-factor correction.

**Decision under the pre-registered rule (Amendment 2).** `mle1_a0.05_m3` passes gates 1-4 and has higher real RR and
fewer MAGE calls, but its jcal recall (22/55) is 3 events below `bb_a0.05_m3` (allowed: 1) and its holdout recall
(48/68; best mle1 setting 49/68) 6-7 below (allowed: 2). `mle_a0.05_m3` misses the jcal margin too (23/55, 2 below).
**So `bb_a0.05_m3` stays the `h7c_events.py` junction caller** (the benchmark caller that must not lose simulated
events). Tie-break wording: resolved in Amendment 2 (false calls first, then closeness to current); it did not
bind here.

**Recommendation for PULSAR's CLI splice screen (outside the pre-registered rule, for the coordinator's decision):**
the per-junction ML ρ with leave-one-out (single most extreme sample) estimation and logit shrinkage to a coverage
trend, BH padj < 0.05 per sample, |ΔJ| >= 0.1, >= 3 split reads (`mle1_a0.05_m3`). A clinical / real-cohort screen
lives on calibration, and this setting gives ~7-20 calls per sample with RR ~31 and 11x-null replication while
losing only the weakest (<= 4-read) simulated events relative to the moment caller; the current Rust screen is
better calibrated still but misses most 0.10-0.15 events (holdout 6/21 vs 13/21) because of its test, not its
ΔJ cutoff. Expected further gain: adding the Rust screen's confounder basis to `mle1`.

Runtime: the real-data run took 3 h 13 min (two 48-point ML grids per junction chunk) vs 47 min before.

### 2.8 Matched operating points, ablation, cohort size (Amendments 4, 4b, 4c)

Run 2026-11-13 on slurm-hpc; outputs `$SCR/jcal/out3/` (raw copies: `results/raw/h14/out3/`, all tables
`results/raw/h14/out3/tables.md` from `h14_matched_table.py`). Code: harness ced7b85 (`h14_matched.py`,
`h14_inject.py`, `h14_rust_ablate/`), plus a one-line table-script fix (this commit). Seeds: bootstrap 14, calibration
draws 14-18, injection draws 21-23, jcal control subsets 14. **Vendoring check:** `h14-rust-ablate` with default
switches reproduces `h14-rust-arm` on jcal exactly (501 / 501 calls, max |Δp| 5e-9). U = Python candidate cells
(Amendment 4); Rust ran on exactly the Python reference runs (MAGE: primary + two swap cohorts).

**First finding (Amendment 4c): the Rust screen's confounder basis is never active.** Rank 0 on every simulated
cohort, Geuvadis-464, MAGE-731 and every 24-100-run draw. The top eigenvalue is 8.7x (Geuvadis) / 8.9x (MAGE) the
Marchenko-Pastur edge but explains 4.5% / 3.3% of the trace, below the hard-coded 0.15 gate. So `q0`, `q2`, `qN`
and `mle1Rb` equal their basis-free versions, `muP` = `q0muP`, and the leakage check is moot for the shipped code. The
hypothesis "simulations lack the confounders the Rust basis removes" is **falsified**: the basis removes nothing.

#### Simulated (recall of junction-kind events, truth J >= 0.1, at matched false calls per control F; U-wide AP)

| caller | jcal AP | jcal F1 / F5 / F20 | holdout F1 / F5 / F20 | holdout J 0.10-0.15 F5 | **pooled F5** | jcal default recall (false/ctrl) |
|---|---|---|---|---|---|---|
| moment BB | 0.033 | 4 / 21 / 23 of 55 | 5 / 37 / 51 of 68 | 9/21 | 58/123 | 25/55 (32.6) |
| mle1 | 0.104 | 15 / 22 / 23 | 25 / 43 / 51 | 11/21 | 65/123 | 22/55 (3.5) |
| **Rust default** | 0.023 | 5 / 14 / 18 | 9 / 27 / 43 | 4/21 | **41/123** | 14/55 (5.6) |
| q0, q2, qN, noloo | 0.023 | 5 / 14 / 18 | 9 / 27 / 43 | 4/21 | 41/123 | 14/55 (5.5-5.6) |
| cov3 (min denominator 3) | 0.022 | 5 / 15 / 20 | 12 / 29 / 44 | 4/21 | 44/123 | 11/55 (4.9) |
| muP (pooled μ) | 0.032 | 6 / 16 / 25 | 11 / 29 / 48 | 4/21 | 45/123 | 17/55 (6.6) |
| **rhoM (mle1's ρ)** | **0.134** | 17 / 21 / 23 | 35 / 46 / 50 | 12/21 | **67/123** | 21/55 (9.5) |
| H = rhoM + mask + qN | 0.132 | 17 / 21 / 23 | 35 / 46 / 50 | 12/21 | 67/123 | 21/55 (9.5) |
| mle1R (mle1 recipe in Rust) | 0.124 | 16 / 23 / 23 | 40 / 48 / 53 | 12/21 | 71/123 | 23/55 (8.2) |
| Hg (H, basis gate 0; expl.) | 0.128 | 14 / 20 / 22 | 35 / 43 / 50 | 11/21 | 63/123 | 22/55 (26.0) |
| g0nl (Rust, gate 0, noloo; expl.) | 0.026 | 5 / 12 / 15 | 15 / 27 / 37 | 7/21 | 39/123 | 14/55 (12.0) |

`mle1R` tracks Python mle1 (AP 0.124 vs 0.104; pooled 71 vs 65), validating the switch implementation. H7b (8 events,
4 pseudoexons): every arm <= 1 found at F <= 20 (unchanged conclusion: deep-intronic events need the separate screen).
BH scope (default operating point, jcal): per-sample BH adds 0-1 events and 0.1-1.3 false calls per control for every
variant, so it is not the gap either. jcal with fewer controls (40 / 24 / 16 samples, F5): Rust 14 / 11 / 16, rhoM 21
/ 18 / 16, mle1 22 / 17 / 15 of 55.

**Ablation verdict (pre-registered rule): `rhoM` alone explains the gap.** mle1 − Rust = 24 events (65 − 41); `rhoM`
recovers 26 (108%); no other single switch recovers > 4 (17%). Real top-10 RR of `rhoM` = 87.0 vs Rust 77.8 (>= 0.8x:
pass). Mechanism (as hypothesised in Amendment 4, now measured): the shipped estimator fits ρ by ML even when the
background cells are (nearly) all k = 0; the likelihood then increases with ρ and only the log-normal prior at 0.01
holds it, so novel-junction outliers get an inflated ρ and a weak p. In the injected real draws (subset N 24/40, k <= 2,
2,160 carrier cells, r = 10) Rust's recall on **novel** junctions is 0.104 vs 0.556-0.600 for the ρ-swapped arms, while on up/down shifts of existing junctions it is
equal or slightly better (0.225 vs 0.233; 0.128 vs 0.114).

#### Real cohorts at matched budgets (Geuvadis 464 + MAGE 779; RR = MH ±20 bp; ratio = paired bootstrap vs mle1)

| caller | budget | calls/run median (p99) G / M | flagged G / M | RR ±20 bp | depth-stratified RR | RR / RR_mle1 | RR ±2 bp | cross-study rep (null) | MAGE rep (null) |
|---|---|---|---|---|---|---|---|---|---|
| mle1 | top 10 / run | 10 / 10 | – | 75.7 [69.2-82.4] | 73.3 | 1 | 367 | 0.298 (0.009) | 0.446 (0.016) |
| Rust | top 10 | 10 / 10 | – | 77.8 [71.0-84.4] | 76.2 | 0.97-1.09 | 377 | 0.303 (0.010) | 0.588 (0.019) |
| **H** | top 10 | 10 / 10 | – | **86.5 [79.7-93.7]** | 84.1 | **1.10-1.20** | 425 | **0.344 (0.010)** | **0.624 (0.017)** |
| moment BB | top 10 | 10 / 10 | – | 16.7 [14.3-19.8] | 14.5 | 0.19-0.26 | 75 | 0.045 (0.006) | 0.110 (0.023) |
| mle1 | top 50 | 50 / 50 | – | 28.0 | 26.9 | 1 | 130 | 0.116 | 0.195 |
| Rust | top 50 | 50 / 50 | – | 28.0 | 27.9 | 0.96-1.03 | 126 | 0.124 | 0.269 |
| H | top 50 | 50 / 50 | – | 31.8 | 31.5 | 1.11-1.17 | 147 | 0.143 | 0.297 |
| mle1 | cohort-wide 10/run | 7 (51) / 9 (30) | 11 / 8 | 71.6 [61.7-81.2] | 69.0 | 1 | 359 | 0.232 (0.017) | 0.438 (0.015) |
| Rust | cohort-wide 10/run | 6 (59) / 8 (53) | 13 / 16 | 68.0 [58.0-78.4] | 66.3 | 0.88-1.02 | 336 | 0.222 (0.018) | 0.569 (0.018) |
| **H** | cohort-wide 10/run | 7 (52) / 9 (34) | 8 / 10 | **81.0 [71.7-92.0]** | 78.4 | **1.08-1.20** | 408 | **0.278 (0.023)** | **0.651 (0.020)** |
| Hg (expl.) | cohort-wide 10/run | 8 (35) / 9 (26) | 8 / 4 | 81.8 [72.7-90.9] | 78.7 | 1.07-1.22 | 398 | 0.316 (0.024) | 0.710 (0.017) |
| mle1 | T = Rust default total | 6 (40) / 9 (31) | 8 / 7 | 71.7 | 69.0 | 1 | 360 | 0.245 | 0.423 |
| Rust | T = Rust default | 5 (46) / 8 (57) | 9 / 15 | 68.1 | 66.5 | 0.89-1.02 | 342 | 0.232 | 0.548 |
| H | T = Rust default | 6 (39) / 9 (38) | 10 / 8 | 80.8 | 78.3 | 1.08-1.18 | 399 | 0.297 | 0.639 |
| mle1 | **default** (BH 0.05/sample) | 7 (110) / 20 (341) | 19 / 35 | 31.3 [25.5-37.0] | 30.2 | 1 | 151 | 0.109 (0.010) | 0.148 (0.009) |
| Rust | **default** (BH 0.1 global) | 6 (46) / 8 (56) | 8 / 14 | 66.6 [57.2-76.3] | 64.6 | 1.91-2.37 | 339 | 0.228 (0.020) | 0.534 (0.017) |
| H | **default** (BH 0.1 global) | 15 (156) / 32 (315) | 20 / 33 | 33.4 [29.7-37.1] | 32.8 | 0.96-1.18 | 157 | 0.147 (0.018) | 0.310 (0.013) |
| Hg (expl.) | default | 100 (536) / 571 (1465) | 20 / 2 | 6.2 | 6.2 | – | 21 | 0.041 | 0.086 |

All budgets (top 5/20, cohort-wide 5/20, T = mle1 total) and all arms are in `tables.md`; on these full cohorts the ordering H > Rust ≈ mle1
on RR and H > Rust > mle1 on replication holds at every budget (not in the small uninjected draws: see cohort size). Depth-decile stratification lowers every RR by 2-4%
and changes no ordering. Reading: **at matched volume the Rust screen is not better calibrated than mle1 — its earlier
"66.6 vs 31.3" advantage was call volume** (Rust default ≈ 6/8 calls per run, mle1 7/20). Its MAGE-replicate edge
over mle1 (0.588 vs 0.446 at top 10) is real and is kept by H. Activating the basis (Hg) helps a little at full
cohort size (fewer flagged MAGE runs at matched volume, replication 0.316 vs 0.278) but wrecks the default threshold
(571 calls per MAGE run) and costs recall in small draws (below): exploratory, not recommended.

#### Semi-synthetic injection into real draws (24 draws, 2,880 events, 4,608 carrier cells; recall per carrier cell)

| caller | N | r = 5 / 10 / 20 calls per run | r10 k = 1 / 2 / 3 | r10 all carriers (k > 1) | default recall | default calls/run median (p99) MAGE / Geuvadis |
|---|---|---|---|---|---|---|
| mle1 | 24 | 0.115 / 0.149 / 0.288 | 0.242 / 0.155 / 0.051 | 0.060 | 0.539 | 139 (1261) / 70 (1065) |
| Rust | 24 | 0.046 / 0.082 / 0.137 | 0.215 / 0.007 / 0.000 | 0.000 | 0.179 | 64 (200) / 25 (287) |
| H | 24 | 0.142 / 0.227 / 0.323 | 0.293 / 0.255 / 0.142 | 0.150 | 0.611 | 412 (1351) / 219 (1111) |
| mle1 | 40 | 0.135 / 0.264 / 0.367 | 0.394 / 0.252 / 0.144 | 0.164 | 0.503 | 64 (1865) / 33 (463) |
| Rust | 40 | 0.059 / 0.109 / 0.170 | 0.258 / 0.046 / 0.002 | 0.019 | 0.183 | 43 (259) / 16 (92) |
| H | 40 | 0.189 / 0.300 / 0.409 | 0.338 / 0.303 / 0.261 | 0.225 | 0.591 | 190 (1363) / 91 (509) |
| mle1 | 100 | 0.259 / 0.378 / 0.471 | 0.458 / 0.358 / 0.310 | 0.285 | 0.500 | 28 (1114) / 15 (172) |
| Rust | 100 | 0.102 / 0.150 / 0.229 | 0.220 / 0.135 / 0.090 | 0.094 | 0.189 | 19 (110) / 10 (49) |
| H | 100 | 0.276 / 0.401 / 0.495 | 0.407 / 0.392 / 0.400 | 0.333 | 0.595 | 68 (779) / 32 (260) |
| Hg (expl.) | 100 | 0.218 / 0.348 / 0.461 | 0.396 / 0.333 / 0.310 | 0.278 | 0.695 | 959 (1958) / 165 (629) |

Shared outliers: the Rust default misses essentially every k = 2-3 event at N <= 40 (a second carrier with k > 0 in an
otherwise all-zero junction drives its ML ρ up); mle1 (breakdown point 1) loses k = 3 events (0.051 at N 24); the
`mask` switch restores them (rhoM 0.117 → H 0.142 at k = 3, N 24; 0.310 → 0.400 at N 100) at a small cost for k = 1.
Leakage (basis fitted before vs after injection): no difference for any arm (Hg 0.278 vs 0.277, g0nl 0.129 vs 0.129;
shipped arms have rank 0). Subset N 24/40, k <= 2 (2,160 carrier cells; pooled Rust 0.152, mle1 0.272, H 0.301, the
governing-rule population; Rust over all N and k: 0.082 / 0.109 / 0.150 at N 24 / 40 / 100): by design glab / gmulti / MAGE r10 recall Rust 0.190 / 0.165 / 0.101, H 0.347 / 0.351 /
0.204. By ΔJ 0.10 / 0.15 / 0.20 / 0.30: Rust 0.035 / 0.091 / 0.176 / 0.307, H 0.143 / 0.243 / 0.356 / 0.463.

#### Cohort size (real draws of individuals sequenced in both studies; 5 draws per N, pooled)

| caller | N | default calls/run median (p99) G / M | default RR ±20 bp | top-10 RR ±20 bp | top-10 cross-study rep (null) | cw10 RR | cw10 rep |
|---|---|---|---|---|---|---|---|
| Rust | 24 | 19 (815) / 84 (1086) | 20.0 [15.5-25.4] | 90.2 [68.0-112.1] | 0.291 (0.043) | 71.0 | 0.255 |
| Rust | 40 | 12 (615) / 40 (524) | 30.0 [22.6-39.5] | 91.6 [72.4-108.7] | 0.287 (0.025) | 70.7 | 0.256 |
| Rust | 100 | 8 (154) / 16 (108) | 49.1 [40.1-59.0] | 101.0 [88.8-112.9] | 0.281 (0.008) | 78.6 | 0.249 |
| H | 24 | 186 (1308) / 532 (3768) | 6.5 [5.4-7.6] | 79.3 [58.4-104.8] | 0.353 (0.046) | 67.2 | 0.307 |
| H | 40 | 72 (1044) / 193 (2226) | 11.0 [8.9-13.0] | 75.4 [57.9-91.0] | 0.354 (0.030) | 69.2 | 0.329 |
| H | 100 | 28 (697) / 67 (777) | 22.6 [19.7-25.7] | 96.8 [86.3-109.5] | 0.345 (0.010) | 84.9 | 0.320 |
| mle1 | 24 | 56 (1641) / 139 (4807) | 8.7 [6.6-11.7] | 73.0 [50.8-94.2] | 0.292 (0.046) | 65.7 | 0.217 |
| mle1 | 40 | 18 (1528) / 50 (3725) | 12.6 [9.1-17.6] | 77.0 [61.0-93.9] | 0.317 (0.028) | 66.3 | 0.270 |
| mle1 | 100 | 9 (451) / 26 (1293) | 21.8 [16.6-27.6] | 88.4 [78.0-100.5] | 0.297 (0.009) | 79.2 | 0.259 |

Ranking quality holds down to N = 24 for every ML caller (top-10 RR 73-90, CIs overlapping; H has the best
replication at every N). **Per regime:** in these uninjected small draws the shipped Rust screen has the higher
rare-variant RR at top 10 (90 / 92 / 101 vs H 79 / 75 / 97 at N 24 / 40 / 100) and at cw10 for N 24 / 40 (71 vs 67, 71 vs
69; N 100: 79 vs 85), all CIs overlapping, while H replicates better (0.35 vs 0.29); on the full cohorts H is ahead on
both. Small-draw RRs are not comparable with full-cohort RRs: the draws are the 93 individuals sequenced in both
studies (mostly EUR/YRI) with each study weighted 1:1, which is why N = 100 (101 / 97) exceeds the full cohorts (78 / 87). **Default-threshold calibration does not:** every caller's calls per run inflate as N falls.
Pre-registered criterion (median default calls <= 2x full cohort, top-10 RR CI > 1 and >= 0.5x full): Rust holds at
N = 100 (Geuvadis 8 <= 12, MAGE 16 <= 16) and fails at 40 (MAGE 40 > 16); mle1 holds at 100 (9 <= 14, 26 <= 40), fails
at 40; H fails at 100 (MAGE 67 > 64). Simulated cohorts (jcal subsets) agree: false calls per control at the default
rise from 5.6 (40 samples) to 11.4 (24) for Rust and 9.5 → 26 for H.

#### Decision (Amendment 4b governing rule)
- Condition 1: on injected real draws N 24/40, k <= 2 (2,160 carrier cells), r = 10 recall Rust 0.152 vs mle1 0.272:
  0.152 < 0.75 x 0.272 = 0.204 → **met** (Rust loses 44%; H 0.301).
- Condition 2: H's MAGE-draw p99 calls per run at its default (BH 0.1 global, |ΔJ| >= 0.1) < 60: N 24 1,351, N 40 1,363
  → **not met** (Rust default itself: 200 / 259).
- **Outcome: the Rust default stays** the CLI caller. Its threshold under the Amendment 4 rule: BH FDR 0.1 global (6 /
  8 calls per run on the full cohorts, closest to 10 without exceeding the simulated F = 5 cut). **Minimum cohort size:
  100** (pre-registered calibration criterion; at 24-40 the default gives 12-84 calls per run, MAGE p99 500-1,100).
- For the record, the Amendment 4 recommendation rule (superseded by 4b) would have chosen `rhoM`: pooled F5 67 vs
  Rust 41, real top-10 RR 87.0 vs 77.8, replication excess 0.323 vs 0.293.

**What the rule does not capture (for the coordinator):** at every matched budget on simulated cohorts, injected real
draws and the full real cohorts — but not on rare-variant RR in the uninjected 24-100-run draws, where Rust is ahead
within overlapping CIs — the Rust screen with mle1's ρ estimator and k > 1 masking (H) ranks better than the shipped
screen: +26 simulated events at F 5, recall 0.30 vs 0.15 on injected draws, RR 81-87 vs 68-78 and higher replication
on Geuvadis/MAGE. It fails the rule only because its BH 0.1 threshold over-calls (full cohorts 15 / 32 per run;
exploratory, not pre-registered: BH 1e-3 gives 7 / 11, p99 51 / 44, vs Rust's 6 / 8, p99 46 / 56). The shipped
estimator's prior-held, inflated ρ acts as an implicit conservative threshold, and buys it by losing novel-junction and
shared outliers. Adopting H would need a pre-registered threshold calibration (and a re-run of the cohort-size
criterion), not another ranking test.

#### Caveats
- One confirmed hypothesis came from reading the code before the data; Amendment 4c was added after the basis
  diagnostics and one injected draw's summary were seen (labelled exploratory; outside every rule).
- Injection rewrites fraser.tsv counts (no realignment): novel junctions get reads with zero unsplit support; shifts
  conserve donor reads. The k > 1 events share ΔJ, not reads (deviation from 4b, which said "same junction and reads").
  H's test μ is the shipped per-cell LOO mean J; the pooled μ (Σk + 0.5)/(ΣN + 1) is used only inside the ρ fit (`muP` is
  not part of H). 2,880 events but only 24 draws (3 per configuration).
- The MAGE swap cohorts score replicate runs for Rust against a reference that contains them; Python scores them
  against the primary reference (one sample of 731).
- RR proxies use the 1000G panel (singletons dropped, MAC >= 2); no SpliceAI at scale (not redistributable).
  Depth-decile strata adjust junction depth only, not gene class or mapping bias near variants.
- The cohort-size draws come from the 93 individuals sequenced in both studies (n = 100 adds 7 per study): mostly
  Geuvadis populations, so the MAGE draws are not representative of all 26 MAGE populations.
- Python mle1's n_i / mean-N use all reference samples; the Rust `rhoM` uses cells with denominator >= 10 (`cov`),
  so the two shrinkage weights differ slightly (mle1R ≈ mle1 nonetheless).

### 2.9 Adversarial review of §2.8 (Gemini Carbon, relayed by the coordinator)

Checked against `results/raw/h14/out3/` and the Rust TSVs; one read-only check (strand duplicates, emission depth)
on `$SCR/jcal/out3/real/*.tsv`, no new runs. §2.8 is corrected where marked.
1. **"H > Rust on RR at every budget" — held (prose overreach), corrected.** True for the full cohorts and the
   injected draws, not for rare-variant RR in the uninjected 24-100-run draws (Rust 90 / 92 / 101 vs H 79 / 75 / 97 at top
   10; cw10 Rust ahead at N 24 / 40), all CIs overlapping; H replicates better there. Stated per regime now. The proposed
   mechanism (mask + LOO drop up to 4 of 24 cells → ρ too low → common sQTLs promoted) is **not supported as stated**:
   the deficit is shared by callers without masking (mle1 73, mle1R 83 at N 24), so it belongs to the trend-shrunk ML ρ
   vs the shipped prior-held ρ, not to masking; `mask` drops at most 2 extra cells and only when the next cell has
   p < 1e-3, and the LOO target is usually the masked extreme. Whether H's higher replication / lower rare-variant RR
   in small draws reflects common sQTLs is untested (no sQTL annotation used).
2. **Unstated subsets — held, corrected.** The by-design / by-kind / by-ΔJ numbers and 0.152 are the governing-rule
   subset (N 24/40, k <= 2, 2,160 cells); all-N, all-k Rust recall is 0.082 / 0.109 / 0.150 at N 24 / 40 / 100.
3. **N = 100 RR above the full cohort — held, noted** (overlap individuals, mostly EUR/YRI, studies weighted 1:1).
4. **Table 3 columns flipped — rebutted.** The script writes MAGE then Geuvadis (`dc["mage"], dc["gmulti"]`), matching
   the header, and MAGE > Geuvadis for every caller as on the full cohorts. The p99 gap (H, N 24: 1,351 injected vs
   3,768 uninjected) is aggregation plus population: Table 3 averages per-draw p99s over 3 draws of 24 random MAGE runs;
   Table 4 takes p99 over 120 pooled runs of the overlap individuals (medians 412 vs 532). Not traced further.
5. **Flagged-run metric breaks under global inflation — held, noted.** Q3 + 3 IQR is relative: Hg's default (571
   median MAGE calls) flags 2 runs. Read flagged counts only at matched budgets; median and p99 carry the default
   comparison. A fixed-threshold count needs per-run counts the summary JSON does not store (not rerun).
6. **Spec consistency.** H does **not** use pooled μ for the test (per-cell LOO mean J, as shipped; pooled μ only
   inside the ρ fit) — now stated. k > 1 events share ΔJ, not reads — a deviation from 4b's wording, now stated. The
   jcal Rust F5 rise 11 → 16 at 6 controls: with 6 controls the F cut is estimated from 6 samples, and every caller
   converges to 15-17 of 55 there (moment BB 15, mle1 15, rhoM 16), so it is coarse F matching, not a Rust effect. Date
   fixed (2026-11-13).
7. **Scoring asymmetry — checked, small or nil.** (a) Strand collapse: no (sample, junction) key has rows on both
   strands in any Rust output (Geuvadis 366,510 keys, MAGE 1.76 M, H MAGE 3.0 M), so min(p) never acts. (b) Emission
   cut: every run has >= 175 (Geuvadis) / >= 400 (MAGE) emitted Rust cells with |ΔJ| >= 0.1 at p <= 0.01, top-50 budgets
   are full (median and p99 50), and the largest cohort-wide budget is 20 per run, so p > 0.01 → 1 does not bind on
   real data. (c) MAGE replicates: `mle1R` (the mle1 recipe inside the Rust code, scored in-cohort with swap cohorts
   like Rust, denominator >= 3) gets 0.458 at top 10 vs Python mle1 0.446, so the scoring path accounts for about 0.012
   of Rust's 0.142 edge (0.588); `rhoM` under the same path 0.599. The edge comes from the Rust test (LOO-mean-J μ,
   denominator >= 10), not from scoring.

**Net effect on conclusions:** the decision is unchanged (Rust default stays, minimum cohort 100, Amendment 4b rule).
H's advantage is now stated as full-cohort and injected-recall evidence; on uninjected small cohorts the
rare-variant proxy slightly favours the shipped screen (within CIs), which strengthens keeping it until H has a
pre-registered threshold.

### 2.6 Commands
```bash
# simulation (slurm-hpc; $J = $SCR/jcal)
B=$(for t in 10-30 30-100 100-400; do for i in 1 2 3 4 5 6 7 8; do printf '%s,' $t; done; done); B=${B%,}
python3 -I h7c_pick_events.py data/gencode.v46.chr1-22.gtf $SCR/h7b/sim/cohort/truth_de.tsv GRCh38.fa 10 14 "$B" \
  exon_skip,a5ss,a3ss,readthrough_chimera > events_pick.toml
python3 -I h14_set_effects.py events_pick.toml > events_jcal.toml
H7C_SIM=$J/target_sim/release/pulsar-sim sbatch h7c_sim.sh $J/jcal 40 10 10000000 events_jcal.toml --single --read-len 100
H7C_PULSAR=pulsar_v0180 H7C_TAG=v0180 H7C_ASE=0 sbatch --array=1-40 h7c_align.sh $J/jcal sr-se
# scoring (all simulated sets; list lines "<setup> <align_dir> <out_prefix>")
H14_RUST=$J/target_rust/release/h14-rust-arm sbatch --array=1-9 h14_sim.sh sim_sets.txt <code>
# real data
sbatch --array=1-22 h14_fetch_1kgp.sh $J/data/1kgp individuals.txt genes_merged.bed
h14-rust-arm rust_paths_<study>.txt 0.05 0.1 > real_rust_<study>.tsv
H14_RUST_PREFIX=$J/out/real_rust sbatch h14_real.sh <code> samples_1243_lab.tsv $SCR/pulsar_analyses/align $J/data/1kgp $J/out/real_all
python3 -I h14_jcal.py   # selftest (threshold logic + end-to-end cohort case)
# Amendment 4/4b/4c ($O = $SCR/jcal/out3; scripts in $O and $O/{real,inject,inject_g,calib}; binary built by $O/build.sh)
sbatch --array=1-8 $O/sim.sh                     # h14_matched.py sim, 8 simulated sets (sim_sets.txt)
python3 -I h14_matched.py lists samples_1243_lab.tsv $ALIGN $O/real
sbatch --array=1-44 $O/real/rust.sh; sbatch --array=1-8 $O/real/rust2.sh   # h14-rust-ablate per variant x cohort
sbatch $O/real/real.sh                           # h14_matched.py real -> real_matched.json
sbatch --array=1-24 $O/inject/inject.sh; sbatch --array=1-24 $O/inject_g/inject.sh
sbatch --array=1-15 $O/calib/calib.sh; for n in 24 40 100; do python3 -I h14_inject.py pool_calib $O/calib $n; done
python3 -I h14_matched_table.py $O > tables.md
```

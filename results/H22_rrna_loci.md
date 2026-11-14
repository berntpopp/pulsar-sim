# H22: rRNA / chrM locus contamination with fragment hot spots, exact library size, junction-call tail

Pre-registration: `experiments/HYPOTHESES.md` H22 (commit `6a8125b`, before any H22 fit or validation run).

- **Verdict: FAIL, 1 / 5 gates (gate 1 passes).** Gates 2 and 3 (duplicate tail, locus concentration) fail;
  gate 4 passes for library size (KS 0.83 -> 0.21) but fails for rRNA share; gate 5 fails (max junction calls
  8,309 -> 2,482, but the median rises 3x). The 8,309-call sample is diagnosed (H21 calibration artefact, not a
  simulator bug) and its cause fixed in the fit.
- **Code:** pulsar-sim `feat/rrna-loci`: `f6974e4` (`[[loci]]`, `loci_share_sdlog`, `exact_library_size`; the
  cluster binary `b499fa8`), `05b74a1` (review fix: a share locus off the reference fails at planning, ends
  clipped to the contig; traces were already clipped, so outputs of the fitted preset are unchanged). Preset
  frozen in `a22c939` before any *after* run. PULSAR `v0.19.0` (int191 build, `--primary-only --low-mem`) for every
  alignment, junction caller `h14_jcal.CHOSEN`.
- **Seeds:** baseline sim 601, check sim 602, evaluation 42-45 (`before_<s>`, `after_<s>`); cohorts seed 42. Cost: cohort D 80 samples, 32 threads, 2 h 45 min, 7.7 GB peak RSS (C: 2 h 7 min, 7.2 GB);
  single-sample 6M pairs 75-90 s (16 threads).
- **Data:** the 8 H20 Geuvadis runs (first 6M pairs, re-streamed and re-aligned with v0.19.0); H21 fit / eval
  sets (v0.19.0 QC, duplicate and junction-call results of real eval and arm C).
- **Commands (slurm-hpc, `$SCR/rrna`):** `scripts/cluster/h22_run.sh real | rscan | ssim | fit | techfit | csim |
  calign | cqc | eval` (sbatch lines in the header), `h22_loci.py fit|scan|top`, `h22_eval.py`; gate 1
  `scripts/cluster/h22_gate.sh`. Raw: `results/raw/H22/` (gitignored).

## Gate 1: unset keys are a no-op (PASS)

18/18 byte-identical between `7223cc4` and `05b74a1` (also `b499fa8`): the 12 H15 local cases (sr PE / SE,
ont-cdna, hifi, events, cohort; threads 1 and 8) and sr PE / SE with the H20b preset (threads 1 and 8). With
the new keys set (`[[loci]]` with share and theta, `loci_share_sdlog`, `exact_library_size`), threads 1 = 8 for
sr PE and a 3-sample cohort (and unit test `loci_are_thread_invariant_with_pcr`).

## Fit (train only)

Top-20 100-kb bins of the 4 train runs by share of pairs in duplicate sets >= 5: chr21:8.2 Mb (rDNA-adjacent),
chrM, EEF1A1, ACTB, TMSB4X, chr1:0.6 Mb, GAPDH, chr9:133.0 Mb, IGH, B2M, HLA, ... Two overlap rRNA-family genes and
became contamination loci (excess over baseline sim 601): chr21:8,209,000-8,219,000 share 0.0577 (theta 80,852),
two small chr21 windows (0.0002, 0.0007), chrM:0-17,000 share 0.0349 (theta 306,983); the other 16 bins are
theta-only (theta 4,500-47,700). `loci_share_sdlog` = 0.533 (robust SD of ln rRNA share over the 80 H21 fit
libraries). The rDNA share is the train **mean**, which one run dominates: chr21:8.2 Mb holds 0.9 / 0.5 / 5.8 /
19.5 % of the pairs of HG00285 / HG00380 / HG00180 / NA12399. Check sim 602: duplicate fraction 0.186 vs train
0.122 (PCR 0.118 from the truth BAM) -> pre-registered correction `pcr_library_size` 62.87M -> 135.78M.
Cohort technical table re-fitted with the nuclear intronic share (row 79 `pre_mrna_fraction` 0.510 -> 0.342; mean
0.132 -> 0.115; `rrna_fraction` dropped), `depth_sdlog` 0.0196 -> 0.0039 (robust).

## Gates 2-3: single-sample duplicate tail (held-out, mean of 4 replicates; FAIL, 0/4 and 1/4)

| held-out | arm | sets of 2 | sets >= 5 | ge5 in train top-20 bins | duplicate fraction | set-size JSD (floor) |
|---|---|---|---|---|---|---|
| NA20758 | real | 0.073 | 0.0324 | 0.706 | 0.092 | |
| | before | 0.179 | 0.0025 | 0.399 | 0.123 | 0.031 (0.010) |
| | after | 0.129 | 0.0184 | 0.969 | 0.110 | 0.009 (0.010) |
| HG00315 | real | 0.069 | 0.0321 | 0.749 | 0.089 | |
| | before / after | 0.179 / 0.129 | 0.0025 / 0.0184 | 0.399 / 0.969 | 0.123 / 0.110 | 0.032 / 0.010 (0.010) |
| HG00123 | real | 0.070 | 0.0365 | 0.629 | 0.093 | |
| | before / after | 0.179 / 0.129 | 0.0025 / 0.0184 | 0.399 / 0.969 | 0.123 / 0.110 | 0.034 / 0.011 (0.009) |
| NA19117 | real | 0.061 | 0.0316 | 0.838 | 0.081 | |
| | before / after | 0.179 / 0.129 | 0.0025 / 0.0184 | 0.399 / 0.969 | 0.123 / 0.110 | 0.037 / 0.014 (0.011) |

2. **FAIL:** sets >= 5 rise 7.4x (0.0025 -> 0.018) but stay at 0.50-0.58x real (bound 0.67); sets of 2 0.129 vs
   0.061-0.073 (bound +-0.02).
3. **FAIL (1/4):** 97 % of simulated pairs in sets >= 5 lie in the 20 loci vs 63-84 % real (only NA19117 within 0.15).

Reported: set-size JSD falls 3x (0.031-0.037 -> 0.009-0.014) and is within the real-vs-real floor on 2/4;
duplicate fraction 0.123 -> 0.110 (real 0.081-0.093). Per replicate the >= 5 share is 0.022 / 0.015 / 0.024 / 0.012
(per-sample share factor).

**Why it misses (diagnostic, after the evaluation):** the simulated tail sits in the wrong loci. In *after_42*
78 % of pairs in sets >= 5 are at chr21:8.2 Mb and 2 % at EEF1A1; in the held-out runs chr21:8.2 Mb holds
0.2-0.3 % of all pairs in 3/4 (3.9 % in NA19117), and the tail is chrM (12-23 %), EEF1A1 (11-12 %), ACTB
(7-10 %), TMSB4X (5-10 %). (a) The rDNA share is a train mean set by one heavily contaminated library (NA12399,
19.5 %); with a median-1 log-normal factor every simulated sample gets ~5 % rDNA reads. A median (or a
log-normal fitted to the per-run shares) would describe the held-out runs better. (b) A Dirichlet process fitted
to the distinct-fragment count `K` of a locus reproduces `K` but not the size tail: the real locus families are
heavier-tailed (a few fragments with tens of copies) than the Ewens law at the same `K`, so the expression
loci (theta-only) give 5-10x fewer sets >= 5 than real. A two-parameter (Pitman-Yor) process or a per-locus
fit of the set-size tail is the next step. Not tuned on the held-out runs.

## Junction-call tail: diagnosis (Crep)

`Crep` (H21 arm C re-simulated with `7223cc4`: `samples.tsv` and `truth_counts.tsv` byte-identical to H21 C,
re-aligned, fraser tables kept) reproduces H21 exactly (mean 247.7, median 38, p90 63.7, max 8,309). The two
largest call counts are the two samples that drew technical row 79 (fit library HG00280): CTRL_23 / HG00327
8,309 and CTRL_29 / HG00360 8,079 calls (`pre_mrna_fraction` 0.510, intronic share 0.287 / 0.285); the next
sample has 255 (row 26, `pre_mrna_fraction` 0.302, intronic 0.171). Without them the mean is 44. Not a simulator
bug: the H21 calibration varied `mt_fraction` together with `pre_mrna_fraction` across the pilots, so the
intronic share of the high pilots was diluted by chrM reads (pilot 5: 0.141 of all reads, 0.202 of nuclear
reads) and HG00280's real intronic share 0.189 was extrapolated past the grid to 0.510, giving a simulated
intronic share 0.287 (1.5x its real library). Two samples that unspliced in an 80-sample cohort lower every
Jaccard index (non-split reads at the splice sites enter its denominator) at thousands of junctions. Fix: invert
the nuclear intronic share (`h21_fit.py ... h22`); HG00280 now gets 0.342.

## Gates 4-5: cohort D vs real eval 80

| metric | real p10 / p50 / p90 (max) | C (H21, = Crep) | D (H22) | gate | verdict |
|---|---|---|---|---|---|
| library size n | 5.885M / 5.938M / 5.959M | KS 0.83; ratios 1.00 / 1.04 / 1.10 | KS 0.21; 1.00 / 1.00 / 1.00 | KS <= 0.25, ratios in [0.75, 1.33] | **PASS** |
| rRNA share | 1.1e-5 / 2.4e-5 / 1.0e-4 | KS 0.61; 1.15 / 1.30 / 3.76 | KS 0.95; 7.2 / 12.4 / 13.6 | same + D(D) < D(C) | **FAIL** |
| junction calls / sample | mean 68.2; 22.9 / 42 / 90.1 (756) | mean 247.7; 20.9 / 38 / 63.7 (8,309) | mean 186.6; 97.7 / 128 / 165.3 (2,482) | mean, p50, p90 ratios in [0.67, 1.5]; max <= 1,512 | **FAIL** (2.7x, 3.0x, 1.8x; max 2,482) |

4. **FAIL** (n passes, rRNA fails). 5. **FAIL**.

Reported (not gated), D vs real: mt KS 0.11 (C 0.23); intronic KS 0.65, median 2.9x real (C 0.30, 1.7x); bias3
KS 0.74, p90 0.57x (C 0.34); positional duplicate sets (`h21_dups.py`, median over samples) sets of 2 0.124 / sets
>= 5 0.023 / chrM share of >= 5 0.04 vs real 0.069 / 0.034 / 0.16 (C 0.015 / 0.0005 / 0.35). The two row-79
samples still have the most junction calls (HG00360 2,482, HG00327 2,451; intronic 0.278 / 0.261), the next 198.

**What happened (diagnostic, after the evaluation):** the rDNA contamination is the common cause. With the train
mean share (5.8 %, x a median-1 per-sample factor) every cohort sample carries ~5-10 % reads at
chr21:8.209-8.219 Mb (HG00099: 586,726 of 5.93M R1), a locus inside a lncRNA gene span with RNA5-8SN exons: the
QC counts them as rRNA (exon hits: 7-14x real) and as intronic (no exon, inside a gene; the per-sample intronic
gain correlates with the rRNA share, Spearman 0.78; median gain +0.042). The extra intronic reads keep the two
row-79 samples on top of the junction-call list and lower Jaccard indices cohort-wide (median calls 3x). The
nuclear-intronic re-fit itself works as intended (row 79: 0.510 -> 0.342; the calibration predicts an
intronic share ~0.19 without the rDNA reads), and the per-sample tail shrinks 3.3x, but the contamination share has to be fitted
as a skewed per-sample distribution (median ~0.3 % in 3/4 held-out runs) before gates 4-5 can be read for the
technical model. `exact_library_size` does what it should (n ratios 1.00 / 1.00 / 1.00).

## Limits

- The rDNA share and its per-sample spread come from 4 train runs whose rDNA content spans 40x; the arithmetic
  mean (pre-registered) is not a good centre for such a skewed quantity, and it confounds every cohort QC metric
  read at that locus (rRNA, intronic) and the junction background. Next: fit the per-locus share as a log-normal
  over runs (median and robust SD), and judge gates 4-5 again.
- Arm D changed several things at once (preset with PCR / biases / loci, technical re-fit, exact library size);
  the junction-call median rise is attributed to the rDNA reads by the intronic correlation, not by an ablation.
- The Dirichlet process has one parameter per locus; it matches the number of distinct fragments, not the
  family-size tail. Hot spots are seeded per transcript (shared by all samples of a cohort).
- Contamination fragments are read on `+` only (unstranded here, so no effect); theta-only loci are 100-kb bins
  and split theta by expected molecules.
- Real per-sample junction calls of the eval set were not kept by H21; gate 5 compares with the stored summary.

**Merge note (v0.2-maturity):** the frozen H22 preset ships as `presets/libprep_geuvadis_h22.toml`;
`presets/libprep_geuvadis.toml` stays the H20b fit because the H22 rDNA share fails gate 4 (rRNA 7-14x real).

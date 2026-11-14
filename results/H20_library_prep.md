# H20 — Short-read library-prep artefacts vs held-out Geuvadis

- **Verdict: 3 / 5 pre-registered gates pass.** Gates 1 (no-op when unset), 2 (duplicate fragment fix) and 4 (GC curve) pass; gate 3 (read-start composition) fails on its absolute criterion (1/4 held-out within max(0.03, floor); the other three sit 0.003-0.004 above a high floor) while beating `base` 4/4; gate 5 (duplicates) fails on the set-size shape (`set_size_jsd` 0/4) while duplicate fraction and library size pass 4/4.
- **Pre-registration:** `experiments/HYPOTHESES.md` H20, committed in `58caa92` before any fit simulation or held-out metric. Fit frozen in `4a3640e` (`presets/libprep_geuvadis.toml`) before the held-out runs were read.
- **Code under test:** `feat/libprep` `0ddd42c` (built on slurm-hpc from that tree; `h20_run.sh` contig filter added afterwards, no simulator change). Baseline for gate 1: `v0.2-maturity` `2dd3575`.
- **Seeds:** fit sims 201, 202 (IPF), 301 (PCR grid); evaluation 42-45 per arm (sample ids `base_<seed>` / `libprep_<seed>`); individual draw `random.Random(20)`; GC expected-fragment placement `random.Random(20)` in `h20_libprep.py`.
- **Raw:** `results/raw/H20/` (gitignored): `stats/*.json` (per-run metrics), `stats/table.json` (distances, curves), `fit/` (v0, v1, v2, grid TOMLs), `gate.txt` (gate 1 log).

## Design

- **Real:** H16 PULSAR alignments (first 6M pairs per Geuvadis run, GRCh38 + GENCODE v46). Train HG00285, HG00380, HG00180, NA12399; held-out NA20758, HG00315, HG00123, NA19117.
- **Simulated:** `pulsar-sim simulate`, GRCh38 + GENCODE v46, `--expression-tsv` H16 fit-set TPM (371 other individuals), 6M pairs, `--read-len 75 --frag-mean 185 --frag-sd 90 --strandedness unstranded`, aligned with the H16 PULSAR command (`--primary-only --low-mem`). Arms: `base` (no `[libprep]`) and `libprep` (`presets/libprep_geuvadis.toml`).
- **Fit (train only):** start weights and GC curve from the train runs, two IPF steps on 2M-pair truth-BAM sims, then `pcr_library_size` interpolated on a 6M-pair grid (duplicate fraction 0.263 / 0.150 / 0.084 / 0.048 / 0.030 at 1e7 / 2e7 / 4e7 / 8e7 / 1.6e8 molecules; train mean 0.122 -> 2.67e7). PCR 15 cycles, efficiency 0.9 (protocol values).

## Commands

```bash
# local (gate 1): bin/base = 2dd3575, bin/perf = 0ddd42c, target/gate/{in,ev.toml,lp.toml}
scripts/cluster/h15_gate_local.sh target/gate
# slurm-hpc, $SCR/libprep (src/ = rsync of this branch)
sbatch -c 16 --mem 16G h20_run.sh build ; sbatch -c 2 --mem 8G h20_run.sh regions
sbatch -c 2 --mem 12G h20_run.sh real <individual>                     # 8 individuals
python3 -I h20_libprep.py fit - fit/v0.toml --real stats/real_<train>.json ...
sbatch -c 16 --mem 48G h20_run.sh sim ipf1 201 2000000 fit/v0.toml truth   # -> fit/v1.toml (fit v0 ... --sim)
sbatch -c 16 --mem 48G h20_run.sh sim ipf2 202 2000000 fit/v1.toml truth   # -> fit/v2.toml
sbatch -c 16 --mem 48G h20_run.sh sim grid_<L> 301 6000000 fit/grid_<L>.toml truth   # L in 1e7..1.6e8
sbatch -c 16 --mem 48G h20_run.sh sim base_<s> <s> 6000000 none align             # s = 42..45
sbatch -c 16 --mem 48G h20_run.sh sim libprep_<s> <s> 6000000 fit/preset.toml align
python3 -I h20_libprep.py table stats train.txt test.txt
```

## Gate 1 — unset `[libprep]` is a no-op (PASS)

sha256 of every output equal between `2dd3575` and `0ddd42c` in 12/12 runs: sr PE with events + `aligner.gtf`, sr SE, sr PE with events (external genome), ont-cdna, hifi with events, 4-sample cohort, each at `--threads 1` and `8` (17-70 files per run). With a `[libprep]` table (start bias, GC curve with per-sample SD, PCR, UMIs) `--threads 1` = `--threads 8` for sr PE, sr SE and a 3-sample cohort. `scripts/check.sh full` passes.

## Gate 2 — a duplicate copies its original's fragment (PASS)

`libprep::tests::pcr_duplicate_copies_its_originals_fragment`: with `pcr_dup_rate = 0.3`, every duplicate (> 100) has its original's transcript and both mate positions. Before the fix a duplicate got `frag_len_mean` as its length (and so a different start and TLEN); the original was not even guaranteed to be the read it followed (`mol_idx - 1` might itself be a duplicate of something else). Duplicates now replay the original's molecule / fragment stream and draw their own sequencing errors.

## Gates 3-5 — held-out realism

`d` = mean over the 4 replicates; `P` = within `max(threshold, floor)`. Floor = mean distance of the 4 train runs to the held-out run.

| Metric (threshold) | Held-out | base | libprep | Floor |
|---|---|---:|---:|---:|
| `start_maxabs` (0.03) | NA20758 | 0.217 | 0.054 | 0.050 |
| | HG00315 | 0.266 | 0.102 | 0.099 |
| | HG00123 | 0.270 | 0.107 | 0.103 |
| | NA19117 | 0.174 | 0.024 P | 0.030 |
| `gc_rms_log2` (0.15) | NA20758 | 0.245 | 0.165 | 0.164 |
| | HG00315 | 0.216 | 0.088 P | 0.176 |
| | HG00123 | 0.148 P | 0.091 P | 0.181 |
| | NA19117 | 0.189 P | 0.102 P | 0.220 |
| `dup_frac_abs` (0.03) | NA20758 | 0.086 | 0.024 P | 0.041 |
| | HG00315 | 0.083 | 0.027 P | 0.043 |
| | HG00123 | 0.088 | 0.023 P | 0.040 |
| | NA19117 | 0.076 | 0.035 P | 0.046 |
| `lib_size_log2` (0.5) | NA20758 | 4.238 | 0.327 P | 0.543 |
| | HG00315 | 4.185 | 0.379 P | 0.569 |
| | HG00123 | 4.233 | 0.332 P | 0.546 |
| | NA19117 | 4.035 | 0.529 P | 0.644 |
| `set_size_jsd` (0.01) | NA20758 | 0.057 | 0.037 | 0.010 |
| | HG00315 | 0.054 | 0.038 | 0.010 |
| | HG00123 | 0.057 | 0.039 | 0.009 |
| | NA19117 | 0.048 | 0.042 | 0.010 |

GC curve (observed / expected, 5% bins 25-75% GC, mean over runs):

| GC bin | .25 | .30 | .35 | .40 | .45 | .50 | .55 | .60 | .65 | .70 |
|---|---|---|---|---|---|---|---|---|---|---|
| held-out real | 0.75 | 0.90 | 0.96 | 1.05 | 1.07 | 1.07 | 1.08 | 1.04 | 0.92 | 0.88 |
| libprep | 0.79 | 0.89 | 0.97 | 1.03 | 1.07 | 1.08 | 1.08 | 1.02 | 0.95 | 0.94 |
| base | 1.00 | 0.99 | 0.98 | 1.00 | 1.02 | 1.01 | 0.99 | 1.00 | 1.03 | 0.96 |

Pearson r of the log2 mean curves vs the mean held-out curve: `libprep` 0.975, `base` 0.176.

Duplicate-set sizes (share of pairs in sets of size 1 / 2 / 3 / 4 / 5-8 / 9-16 / 17+):

| Run | dup frac | Picard library size | 1 | 2 | 3 | 4 | 5-8 | 9-16 | 17+ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| real NA20758 (held-out) | 0.092 | 2.95e7 | 0.856 | 0.073 | 0.026 | 0.013 | 0.020 | 0.008 | 0.004 |
| real NA19117 (held-out) | 0.081 | 3.39e7 | 0.874 | 0.061 | 0.022 | 0.012 | 0.018 | 0.009 | 0.005 |
| sim base 42 | 0.005 | 5.58e8 | 0.990 | 0.009 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| sim libprep 42 | 0.116 | 2.34e7 | 0.779 | 0.191 | 0.027 | 0.003 | 0.001 | 0.000 | 0.000 |

### Verdicts

3. **Start composition FAIL** (pre-registered: <= max(0.03, floor) on >= 3/4, below `base` on 4/4). Below `base` 4/4 (mean 0.232 -> 0.072, 3.2x closer), but within the floor-or-threshold on 1/4 only; on the other three held-out runs `libprep` is 0.003-0.004 above a floor that is itself 0.05-0.10. Those three runs differ from every train run (floor 0.10 for HG00315 / HG00123: a library batch the train set does not contain), so a single fitted profile cannot be closer than the train runs are.
4. **GC curve PASS.** `gc_rms_log2` within max(0.15, floor) 3/4 (NA20758: 0.165 vs 0.164), below `base` 4/4, mean-curve r 0.975 >= 0.8.
5. **Duplicates FAIL.** Duplicate fraction (mean |Δ| 0.083 -> 0.027) and Picard library size (|log2| 4.17 -> 0.39) pass 4/4, but the set-size distribution misses on 4/4 (JSD 0.054 -> 0.039, floor 0.010): the model makes too many pairs in sets of 2 (0.19 vs 0.07) and almost none in sets of 5+ (0.001 vs ~0.03). Branching PCR with one efficiency and Poisson sampling gives near-Poisson families; real families are overdispersed (per-molecule amplification efficiency varies, and highly expressed short transcripts add natural duplicates the uniform-within-transcript fragment model does not).

### Reported, not gated

- TLEN median (first proper pairs): `base` 224, `libprep` 231, real NA20758 223, HG00315 229 (sim from the first 400k records, real from chr1; approximate).
- Simulation wall (6M pairs, 16 threads, GRCh38 load included): `base` 58-60 s, `libprep` 75-81 s.

## Limits

- `start_bias` and the GC curve reweight fragment placement within a transcript; transcript-level GC effects stay with the expression input (`gc_bias_strength`).
- The GC curve is measured only on unspliced fragments inside merged exons >= 1 kb, 25-75% GC; outside that range the preset extrapolates flat (the low-GC end of the preset sits at 1.0 after the IPF steps, untested).
- `frag_gc_sample_sd` (per-sample GC variation for cohorts) is implemented and unit-tested but not fitted or evaluated (set to 0 here).
- UMIs are unit-tested only (family sharing, read errors, name vs FASTQ comment); no real UMI data was compared.
- PCR families never exceed 1024 reads and are written as adjacent reads; long-read duplicates keep the old behaviour (own span, shared molecule).
- 4 train / 4 held-out individuals of one consortium; held-out floors show at least two library batches.
- Next step (needs its own pre-registration): per-molecule efficiency heterogeneity (e.g. Beta-distributed efficiency) for the duplicate-set tail.

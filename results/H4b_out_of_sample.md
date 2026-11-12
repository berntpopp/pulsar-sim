# H4b — Out-of-sample realism with frozen parameters

- **Verdict:** `FAIL`. After the leave-one-out-selected changes (`7226ef8`, see the update section below), 57/103 cells pass. The original run at `cb2ca0b` is described here: Within the pre-declared gate, 52 of 103 metric × sample cells pass: `ont-drna` 22/40, `hifi` 18/30, `sr` 12/33. Two parameter groups fitted on the single HG002 PacBio run are **overfit to that run**: the Revio quality profile and the deletion rate. The RNA004 error model **transfers** to new samples from the same lab. Its remaining gaps are the same against new samples as against the fit sample, so they come from the model's structure, not from overfitting.
- **Simulator under test:** `cb2ca0b` (release build on bih-hpc in a private scratch target dir). No model constant was changed for this run.
- **Seed:** `42` for every `simulate`. `realism` is deterministic.
- **Raw JSON:** `results/raw/H4b_<mode>_{sim_vs_fit,sim_vs_<new>,fit_vs_<new>}.json`, with new-vs-new pairs in `results/raw/H4b_<mode>_<a>_vs_<b>.json` and per-sample parameter fits in `results/raw/H4b_fits/`. All are gitignored.
- **Gate (pre-declared in `experiments/HYPOTHESES.md` before the run):** a metric passes for a new sample if `d(sim, new) <= max(threshold, d(fit, new))` on every component: `D_KS` and `W_1/IQR` against 0.10, `JSD` against 0.02 bits. `d(fit, new)` is the real-vs-real distance between the fit sample and the new sample, measured with the same extractor and with the new sample as reference. For long reads the fit sample is the H4 held-out half.

## Datasets

All rows are in `data_manifest.toml`. For each long-read run only the first 200k reads were streamed (`curl | samtools fastq | head`), then aligned with minimap2 2.28 exactly as in `fit_platforms.sh`: `-ax splice -uf -k14 --secondary=no` for ONT and `-ax splice:hq -uf --secondary=no` for PacBio, against GRCh38.

| Mode | Id | Source | What differs from the fit run |
|---|---|---|---|
| `ont-drna` | `rna004_hg002_rep2` | ONT open data `HG002_RNA004_PolyA_2` | flow cell only (technical replicate) |
| `ont-drna` | `rna004_uhrr` | ONT open data `UHRR_RNA004_PolyA_1` | sample (UHRR) |
| `ont-drna` | `rna004_hek293t` | ENA `ERR13726215` (PRJEB76145, Mainz) | lab, cell line, basecaller setup |
| `ont-drna` | `rna004_vcap` | SRA `SRR30786403` (PRJNA1164773, VCaP) | lab, cell line, basecaller setup |
| `hifi` | `kinnex_scri_heart` | PacBio Kinnex Revio SCRI Sample3 heart control `flnc.bam` | lab, tissue |
| `hifi` | `kinnex_uhrr` | PacBio Kinnex Revio UHRR `flnc-1.bam` | sample |
| `hifi` | `isoseq_sq2_uhrr` | PacBio Kinnex Sequel II UHRR `flnc-1.bam` | instrument (unbinned CCS qualities) |
| `sr` | `ERR188428`, `ERR188454`, `ERR204916` | Geuvadis chrX subsets (nf-core rnasplice) | individual (HG00099, NA19207, NA19225) |

For `sr`, the fit sample `ERR188383` and the three new subsets were all re-aligned with one STAR command (chrX subset reference, `--sjdbOverhang 74`). The `sr` fit was originally made on the nf-core STAR BAM, which is not reproduced here. The SHA-256 of every subset is in `data_manifest.toml`. The ERR188383 and ERR188428 sums match the PULSAR manifest. All `sr` input sums are listed below.

## Commands

```bash
# build in a private scratch target dir, then run everything (48 min, 30 GB peak RSS, 16 cores)
S=/data/cephfs-1/scratch/groups/scholl/users/$USER/h4b_validate
sbatch -p short -c 16 --mem 48G -t 4:00:00 --wrap "CARGO_TARGET_DIR=$S/target cargo build --release -q && \
  PULSAR_SIM=$S/target/release/pulsar-sim GIT_SHA=cb2ca0b scripts/cluster/h4_validate.sh"
python3 -I scripts/cluster/h4b_table.py results/raw > results/raw/H4b_tables.md
# new-vs-new pairs and per-sample parameter fits (diagnostics, not gated)
pulsar-sim realism --mode hifi --real-bam kinnex_uhrr.bam --fasta GRCh38.fa --sim-dir <dir with truth.bam -> kinnex_scri_heart.bam, reference.fa -> GRCh38.fa>
samtools view -s 42.15 <id>.bam | python3 -I scripts/cluster/fit_platform.py GRCh38.fa 25000 > fits/<id>.json
```

Simulated side, as in `h4_fit_platforms.sh`:
- long reads: GRCh38 chr1 + chr22 with GENCODE v46, 20k reads per mode;
- `sr`: chrX subset, 4000 pairs, `--read-len 75 --frag-mean 450 --frag-sd 150`, the same as the H4 command.

## Summary: per metric, how many new samples pass

`H4 (fit)` is the plain threshold gate against the fit sample. `H4b` shows one character per new sample, in the dataset order above (`P` = pass).

| Metric | `ont-drna` H4 / H4b | `hifi` H4 / H4b | `sr` H4 / H4b |
|---|---|---|---|
| `quality_r1` | FAIL / `P.PP` 3/4 | FAIL / `..P` 1/3* | PASS / `.PP` 2/3 |
| `quality_r2` | — | — | PASS / `PPP` 3/3 |
| `quality_first_10pct_cycles` | FAIL / `..PP` 2/4 | **PASS / `..P` 1/3*** | FAIL / `...` 0/3 |
| `quality_last_10pct_cycles` | FAIL / `....` 0/4 | FAIL / `..P` 1/3* | FAIL / `...` 0/3 |
| `read_length_bp` | FAIL / `....` 0/4 | FAIL / `.PP` 2/3 | PASS / `PPP` 3/3 |
| `unspliced_tlen_bp` | — | — | FAIL / `...` 0/3 |
| `mismatch_rate_per_read` | FAIL / `.P..` 1/4 | FAIL / `P..` 1/3 | — |
| `mismatches_per_read` | — | — | PASS / `PPP` 3/3 |
| `indel_rate_per_read` | FAIL / `....` 0/4 | FAIL / `...` 0/3 | — |
| `indel_length_class` | PASS / `PPPP` 4/4 | PASS / `PPP` 3/3 | FAIL / `...` 0/3 |
| `soft_clipped_read` | PASS / `PPPP` 4/4 | PASS / `PPP` 3/3 | FAIL / `...` 0/3 |
| `spliced_read` | PASS / `PPPP` 4/4 | PASS / `PPP` 3/3 | **PASS / `.P.` 1/3** |
| `junction_motif` | PASS / `PPPP` 4/4 | PASS / `PPP` 3/3 | FAIL / `...` 0/3 |

\* The HiFi quality passes on Sequel II carry no evidence. Sequel II qualities are unbinned (median Q93), so the floor is about 0.89 `D_KS`, and anything passes against it.
**Bold** rows are flagged by the pre-declared overfit rule (pass on the fit sample, fail on at least half of the new samples).

### What sits within the real-vs-real noise floor

- **Within the floor on every new sample:** the 4 discrete RNA004 metrics, the 4 discrete HiFi metrics, `sr` `quality_r2`, `sr` `read_length_bp` and `sr` `mismatches_per_read`.
- **Within the floor on most samples:**
  - RNA004 `quality_r1` (3/4; fails only on UHRR, where the floor is unusually small at 0.019 `D_KS`);
  - `sr` `quality_r1` (2/3);
  - HiFi `read_length_bp` (2/3; fails on SCRI heart, `D_KS` 0.12 against a floor of 0.04).
- **Within the floor only through a huge inter-lab floor:** RNA004 quality on HEK293T and VCaP. Those runs differ from the fit run by 0.2–0.5 `D_KS`, which looks like a basecaller-model difference (median Q35 on HEK293T against Q26–27 for ONT's HAC runs). A pass there is weak evidence.
- **Outside the floor everywhere:**
  - RNA004 and HiFi `indel_rate_per_read`;
  - RNA004 `read_length_bp` and late-cycle quality;
  - for `sr`: first- and last-cycle quality, TLEN, indel length, soft clipping and junction motif.

## Overfit analysis

A parameter is overfit when the simulator sits close to the fit sample, but the new samples (which agree with each other) sit away from both. Comparing new samples with each other tells this apart from a fit run that is simply noisy:

| Pair (new vs new) | `quality_r1` `D_KS` / `W_1` | `indel_rate` | `read_length` | `mismatch_rate` |
|---|---|---|---|---|
| HiFi SCRI heart vs Revio UHRR | **0.012 / 0.005** | 0.044 / 0.033 | 0.241 / 0.493 | 0.050 / 0.174 |
| RNA004 HG002 rep2 vs UHRR | 0.080 / 0.113 | 0.025 / 0.077 | 0.030 / 0.077 | 0.023 / 0.174 |

Per-sample parameter fits (`fit_platform.py`, 25k primary reads each, same code as the original fit):

| Run | sub | ins | del | per-read log-SD | hp>=6 p_del | quality q30/q60/q100 | quality `read_var` | median length |
|---|---:|---:|---:|---:|---:|---|---:|---:|
| **HiFi HG002 (fit)** | 0.106% | 0.056% | **0.162%** | 0.98 | **1.45%** | 40/**50**/50 | **0.44** | 1863 |
| HiFi SCRI heart | 0.082% | 0.065% | 0.102% | 0.89 | 1.00% | 40/40/40 | 0.27 | 1923 |
| HiFi Revio UHRR | 0.090% | 0.077% | 0.093% | 0.88 | 0.90% | 40/40/40 | 0.28 | 1539 |
| HiFi Sequel II UHRR | 0.085% | 0.097% | 0.109% | 0.86 | 0.81% | 79/93/93 | 0.55 | 1535 |
| **RNA004 HG002 rep1 (fit)** | 0.72% | 0.31% | 0.74% | 0.83 | 4.26% | 24/29/50 | 0.16 | 1038 |
| RNA004 HG002 rep2 | 0.69% | 0.30% | 0.66% | 0.83 | 4.18% | 24/30/50 | 0.13 | 1030 |
| RNA004 UHRR | 0.60% | 0.28% | 0.63% | 0.80 | 3.95% | 24/29/50 | 0.12 | 978 |
| RNA004 HEK293T (Mainz) | 0.84% | 0.37% | 0.58% | 0.87 | 3.12% | 30/40/50 | 0.19 | 662 |
| RNA004 VCaP | 1.30% | 0.82% | 1.66% | 0.68 | 7.27% | 21/32/50 | 0.09 | 712 |

Flags:

1. **HiFi quality profile: overfit (strong).**
   - The HG002 Revio run puts at least 40% of bases in a Q50 bin (60th percentile = Q50) and has a per-read quality variance share of 0.44.
   - Both independent Revio runs (other lab and tissue; other sample) top out at Q40, have `read_var` 0.27–0.28, and agree with each other to 0.012 `D_KS`.
   - The simulator copies HG002 (`D_KS` 0.04) and is therefore 0.33–0.42 from both. This is the cause of the formal flag on `quality_first_10pct_cycles`; `quality_r1` and `quality_last_10pct_cycles` show the same pattern but had already failed H4 on `W_1`.
   - The most likely cause is a run- or software-specific binning (an HG002 run made with a Q50 bin). It is not a property of Kinnex.
2. **HiFi deletion rate and homopolymer curve: overfit (strong).**
   - HG002 deletes at 0.162% per base, while the three other runs, including the Sequel II one, delete at 0.093–0.109%. The same holds for homopolymers of 6 or more: 1.45% against 0.81–1.00%.
   - Simulated indels per read (median 0.00142) are above every real run (0.00080–0.00115), so `indel_rate_per_read` fails on 3/3.
   - The pre-declared rule did not flag this metric only because it had already missed the H4 gate on the fit sample (`W_1/IQR` 0.117).
3. **`sr` `spliced_read`: flagged by the rule but not overfit.**
   - Simulated pairs are spliced 15% of the time against 27–30% in all four real samples, and the real-vs-real floor is about 0.
   - `JSD` against the fit sample (0.0165) is just under 0.02, and against the new samples it is just over (0.016–0.023). The simulator is equally far from all four, so this is a threshold-edge effect.
4. **RNA004 error spectrum: not overfit.**
   - The flow-cell replicate and UHRR reproduce the fit-run rates to within about 15%: sub 0.60–0.72%, del 0.63–0.74%, ins 0.28–0.31%, per-read SD 0.80–0.83. Indel lengths and homopolymer curves agree too.
   - For every failing RNA004 metric, `d(sim, new)` ≈ `d(sim, fit)`. The misfit is structural (per-read `W_1` shape, read length, late-cycle quality).
   - The one fit-run-specific value is the deletion rate: 0.74% is the highest of the three same-lab runs, against 0.63–0.66% in the other two.
5. **RNA004 across labs: dominated by the basecaller.**
   - HEK293T reads are about 9 Phred higher. VCaP ("default" basecalling) has 2× the substitutions and deletions and a 7.3% hp>=6 deletion rate.
   - Real-vs-real floors here (0.4–0.7 `D_KS` on error rates and quality) are much larger than any simulator error, so one `rna004` preset cannot represent "RNA004". It represents ONT's own Dorado HAC release.
6. **`sr`: not overfit, structurally off.**
   - The four Geuvadis subsets agree with each other almost perfectly (floors ≤ 0.11 `D_KS`, `JSD` ≤ 0.021).
   - The simulator misses all of them by the same amounts:
     - first-cycle quality: `D_KS` 0.30;
     - unspliced TLEN: simulated median 408 against 161–174 real; the H4 command's `--frag-mean 450` is the cause;
     - soft clipping: 0% simulated against 5.5–7.6% real;
     - indel lengths: 93% 1 bp simulated against 71–82% real;
     - junction motif: 16.5% "other".
   - The motif excess comes from one annotated transcript with a GG-AT intron (`ENST00000398297`). The random expression draw gave it 194 reads; the truth junction table confirms that every simulated junction is annotated.

## Proposed model changes (as first proposed; the update below shows which ones LOO accepted)

Ranked by out-of-sample evidence. Expected effects are estimates from the tables above and still need a re-run of this harness.

1. **HiFi quality: make the Revio top bin a run property and default to Q40.**
   - Change: add `hifi_quality_bins = "revio_q40" | "revio_q50"`, and refit quantiles, `read_var` and `lag1` on the pooled Q40 Revio runs.
   - Expected: HiFi quality `D_KS` against SCRI and UHRR drops from about 0.36 to about 0.02–0.05. Against HG002 it rises to about 0.3 unless `revio_q50` is selected.
   - Evidence: 2 of 3 independent Revio runs, which agree to 0.012.
2. **HiFi indel rate: scale deletions and the homopolymer deletion curve by about 0.6, and raise insertions from 0.056% to about 0.075%.**
   - Change: target the pooled median of the four PacBio runs (del about 0.10%, ins about 0.07–0.08%).
   - Expected: the simulated median indel rate per read moves from 0.00142 to about 0.0009, within the 0.0008–0.0012 real range. `D_KS` against the new runs falls from 0.15–0.18 to roughly the 0.10–0.12 floor.
   - Cost: the HG002 held-out row in H4 gets worse. That is intended, because HG002 is the outlier.
3. **RNA004 deletion rate: optional, small change.**
   - Change: refit on HG002 rep1 + rep2 + UHRR pooled (del 0.74% → about 0.68%, sub 0.72% → about 0.67%).
   - Expected: below 0.02 `D_KS` on any metric. It removes the one fit-run-specific value but will not change any verdict.
4. **RNA004 per-read error shape (structural).**
   - Problem: the per-read `W_1` of the mismatch and indel rates fails on every in-lab sample by a similar amount (0.20–0.40 against floors of 0.09–0.26).
   - Change: couple the per-read log-normal error scale to the read-level latent of the quality copula, so that low-quality reads carry more errors, instead of drawing the two independently.
   - Expected: lower `W_1` for the mismatch and indel rates, size unknown.
5. **Document `rna004` as "ONT Dorado HAC (2026 open-data release)".** Other labs' basecaller setups differ by more than the whole simulator error, so no refit to them is warranted.
6. **`sr` harness and length law.**
   - Use `--frag-mean ~170 --frag-sd ~60` in the H4 and H4b `sr` commands; this is CLI only, not a model constant.
   - Refit the `sr` indel-length law on the four pooled subsets (about 76/17/2/5% for 1/2/3/>=4 bp). The current law misses even the fit sample.
   - The subsets are only about 4k pairs each, so treat the length law as provisional.

## Limitations

- **One simulation seed (42) at 20k reads.** The simulator's own sampling noise is about 0.01–0.02 `D_KS` and was not measured separately.
- **The floor is pair-specific.** `d(fit, new)` is one real-vs-real pair. New-vs-new pairs can be wider: HG002 rep2 vs UHRR quality is 0.08 `D_KS` against 0.02 for fit vs UHRR. Using the widest pair would pass a few more cells. The pre-declared verdict stands as reported.
- **The simulated side covers only chr1 + chr22 (long reads) or the chrX subset (`sr`), while the real reads span the whole genome.** Read length, spliced fraction and junction motif depend on that choice and on the expression model as much as on any fitted constant.
- **"First 200k reads" means the start of each run** (first FLNC ZMWs, first basecalled reads), as it did for the fit.
- **Sample germline variants count as errors on every real side.**


## Update: leave-one-out model selection and re-run (`7226ef8`)

- **Verdict (same pre-declared gate):** `FAIL`, **57/103** cells pass, up from 52/103.
  - `hifi`: 18 → 20/30
  - `sr`: 12 → 15/33
  - `ont-drna`: 22/40, unchanged (no RNA004 constant changed)
- **Seed:** `42`.
- **Raw data:**
  - after the change: `results/raw/H4b_after/`
  - before: `results/raw/H4b_before/`
  - LOO: `results/raw/H4b_loo_*.json`
  - pooled quality fits: `results/raw/H4b_loo_q/`

### Method

Each proposal had to win a leave-one-out test before it became a default:
1. For every independent run, refit the parameter on the *other* runs, with equal weight per run.
2. Build a patched simulator in scratch, simulate (seed 42), and score it against the held-out run.
3. Compare with the current HG002-only model on the same held-out run.
4. The floor is the mean real-vs-real distance from the training runs to the held-out run.

For HG002 the "current" model is in-sample (fitted on its other half), so that comparison is tilted toward the current model.

```bash
sbatch -p short -c 16 --mem 48G -t 4:00:00 scripts/cluster/h4b_loo.sh     # folds B1-B5 + floors
python3 -I scripts/cluster/h4b_loo_table.py results/raw > results/raw/H4b_loo_table.md
```

Fold design:

| Fold | `hifi` errors from | `hifi` quality from | held out | RNA004 deletions from | held out | `sr` indel law from | held out |
|---|---|---|---|---|---|---|---|
| B1 | SCRI, UHRR | SCRI+UHRR | HG002 | rep2, UHRR | rep1 | 3 others | ERR188383 |
| B2 | HG002, UHRR | HG002+UHRR | SCRI | rep1, UHRR | rep2 | 3 others | ERR188428 |
| B3 | HG002, SCRI | HG002+SCRI | UHRR | rep1, rep2 | UHRR | 3 others | ERR188454 |
| B4 | HG002, UHRR | UHRR (Q40 regime only) | SCRI | — | — | 3 others | ERR204916 |
| B5 | HG002, SCRI | SCRI (Q40 regime only) | UHRR | — | — | — | — |

### LOO results

Per-fold distances (`D_KS / W_1/IQR`, or `JSD`):

| Mode | Held-out run | Metric | Current (HG002-only) | LOO (other runs) | Floor (mean real-vs-real) |
|---|---|---|---:|---:|---:|
| `hifi` | HG002 | `quality_r1` | 0.038 / 0.181 | 0.289 / 0.457 | 0.318 / 0.330 |
| `hifi` | HG002 | `quality_first_10pct_cycles` | 0.018 / 0.037 | 0.312 / 0.342 | 0.312 / 0.318 |
| `hifi` | HG002 | `quality_last_10pct_cycles` | 0.119 / 0.628 | 0.204 / 0.730 | 0.323 / 0.335 |
| `hifi` | HG002 | `indel_rate_per_read` | 0.077 / 0.117 | 0.076 / 0.211 | 0.111 / 0.221 |
| `hifi` | HG002 | `indel_length_class` | 0.0003 | 0.0002 | 0.0002 |
| `hifi` | SCRI | `quality_r1` | 0.357 / 0.136 | 0.168 / 0.085 | 0.165 / 0.047 |
| `hifi` | SCRI | `quality_first_10pct_cycles` | 0.330 / 0.095 | 0.139 / 0.043 | 0.163 / 0.045 |
| `hifi` | SCRI | `quality_last_10pct_cycles` | 0.418 / 0.256 | 0.246 / 0.209 | 0.167 / 0.049 |
| `hifi` | SCRI | `indel_rate_per_read` | 0.179 / 0.254 | 0.142 / 0.152 | 0.074 / 0.145 |
| `hifi` | SCRI | `indel_length_class` | 0.0007 | 0.0006 | 0.0001 |
| `hifi` | UHRR | `quality_r1` | 0.357 / 0.134 | 0.168 / 0.082 | 0.165 / 0.048 |
| `hifi` | UHRR | `quality_first_10pct_cycles` | 0.330 / 0.092 | 0.139 / 0.040 | 0.163 / 0.046 |
| `hifi` | UHRR | `quality_last_10pct_cycles` | 0.418 / 0.259 | 0.246 / 0.213 | 0.167 / 0.047 |
| `hifi` | UHRR | `indel_rate_per_read` | 0.164 / 0.226 | 0.133 / 0.133 | 0.081 / 0.130 |
| `hifi` | UHRR | `indel_length_class` | 0.0007 | 0.0007 | 0.0001 |
| `hifi` | SCRI (qual: Q40 run only) | `quality_r1` | 0.357 / 0.136 | 0.029 / 0.054 | 0.165 / 0.047 |
| `hifi` | SCRI (qual: Q40 run only) | `quality_first_10pct_cycles` | 0.330 / 0.095 | 0.023 / 0.011 | 0.163 / 0.045 |
| `hifi` | SCRI (qual: Q40 run only) | `quality_last_10pct_cycles` | 0.418 / 0.256 | 0.119 / 0.176 | 0.167 / 0.049 |
| `hifi` | SCRI (qual: Q40 run only) | `indel_rate_per_read` | 0.179 / 0.254 | 0.142 / 0.152 | 0.074 / 0.145 |
| `hifi` | SCRI (qual: Q40 run only) | `indel_length_class` | 0.0007 | 0.0006 | 0.0001 |
| `hifi` | UHRR (qual: Q40 run only) | `quality_r1` | 0.357 / 0.134 | 0.029 / 0.050 | 0.165 / 0.048 |
| `hifi` | UHRR (qual: Q40 run only) | `quality_first_10pct_cycles` | 0.330 / 0.092 | 0.009 / 0.005 | 0.163 / 0.046 |
| `hifi` | UHRR (qual: Q40 run only) | `quality_last_10pct_cycles` | 0.418 / 0.259 | 0.119 / 0.176 | 0.167 / 0.047 |
| `hifi` | UHRR (qual: Q40 run only) | `indel_rate_per_read` | 0.164 / 0.226 | 0.133 / 0.133 | 0.081 / 0.130 |
| `hifi` | UHRR (qual: Q40 run only) | `indel_length_class` | 0.0007 | 0.0007 | 0.0001 |
| `ont-drna` | HG002 rep1 | `indel_rate_per_read` | 0.175 / 0.349 | 0.216 / 0.358 | 0.070 / 0.189 |
| `ont-drna` | HG002 rep1 | `indel_length_class` | 0.0001 | 0.0001 | 0.0003 |
| `ont-drna` | HG002 rep2 | `indel_rate_per_read` | 0.144 / 0.401 | 0.164 / 0.371 | 0.041 / 0.120 |
| `ont-drna` | HG002 rep2 | `indel_length_class` | 0.0008 | 0.0007 | 0.0002 |
| `ont-drna` | UHRR | `indel_rate_per_read` | 0.127 / 0.385 | 0.142 / 0.355 | 0.053 / 0.160 |
| `ont-drna` | UHRR | `indel_length_class` | 0.0005 | 0.0005 | 0.0001 |
| `sr` | ERR188383 | `indel_length_class` | 0.0381 | 0.0381 | 0.0174 |
| `sr` | ERR188428 | `indel_length_class` | 0.0364 | 0.0364 | 0.0200 |
| `sr` | ERR188454 | `indel_length_class` | 0.0525 | 0.0595 | 0.0201 |
| `sr` | ERR204916 | `indel_length_class` | 0.0786 | 0.1075 | 0.0177 |


Mean over the three main folds (B1–B3), current vs LOO:

- `hifi` `quality_r1`: 0.250 / 0.150 vs 0.208 / 0.208 (floor 0.216 / 0.142)
- `hifi` `quality_first_10pct_cycles`: 0.226 / 0.075 vs 0.197 / 0.142 (floor 0.212 / 0.136)
- `hifi` `quality_last_10pct_cycles`: 0.318 / 0.381 vs 0.232 / 0.384 (floor 0.219 / 0.144)
- `hifi` `indel_rate_per_read`: 0.140 / 0.199 vs 0.117 / 0.165 (floor 0.089 / 0.165)
- `hifi` `indel_length_class`: 0.0006 vs 0.0005 (floor 0.0001)
- `ont-drna` `indel_rate_per_read`: 0.149 / 0.378 vs 0.174 / 0.361 (floor 0.055 / 0.156)
- `ont-drna` `indel_length_class`: 0.0005 vs 0.0004 (floor 0.0002)
- `sr` `indel_length_class`: 0.0514 vs 0.0604 (floor 0.0188)

### Decisions

| Proposal | LOO evidence | Decision |
|---|---|---|
| 2. HiFi indels pooled | LOO beats the current model on every fold in `D_KS` (0.076 / 0.142 / 0.133 against 0.077 / 0.179 / 0.164). Fitted on SCRI and UHRR alone, the model scores HG002 as well as its own in-sample fit does (`D_KS` 0.076). | **Applied.** Defaults are the 3-run mean: ins 0.056% → 0.066%; deletion at hp 1 0.029% → 0.0217%; hp curve `[1, 5.11, 10.57, 18.0, 26.69, 51.58]`. |
| 1. HiFi quality | A pooled mixture of Q40 and Q50 runs only reaches the floor (0.168 against 0.165). A profile fitted on the other Q40 run reaches **0.029** `D_KS` on SCRI and UHRR (floor 0.165), against 0.357 for the HG002 Q50 profile. As a default, Q40 has mean held-out `quality_r1` `D_KS` 0.116 (0.289 / 0.029 / 0.029) against 0.251 for Q50 (0.038 in-sample / 0.357 / 0.357). | **Applied as an option.** `--hifi-quality-bins revio-q40|revio-q50` (TOML `hifi_quality_bins`). The default `revio-q40` uses a profile fitted on SCRI + UHRR. `revio-q50` keeps the HG002 profile and reproduces the old HG002 numbers exactly (`quality_r1` 0.038 / 0.181). |
| 3. RNA004 pooled deletion rate | LOO is **worse** on all three folds in `D_KS` (0.216 / 0.164 / 0.142 against 0.175 / 0.144 / 0.127). `W_1` is marginally better. The simulator already produces slightly fewer indels than the real runs, and the pooled rate lowers it further. | **Rejected.** HG002 values kept. |
| 6b. `sr` indel-length law | LOO equal or worse (mean `JSD` 0.0604 against 0.0514). The simulated `sr` indels are mostly synthetic germline indels, for example a 1 bp deletion in the highly expressed `ENST00000398297`. The read-error indel rate is about 3e-5 per base, so the law moves only a handful of events. | **Rejected.** Law unchanged. |
| 6a. `sr` harness fragments | ERR188383 unspliced TLEN has median 164 bp and IQR 130–250; the other three subsets have medians 161–174. A log-normal with that median and IQR has σ 0.47, giving arithmetic mean 185 and SD 90. A literal `--frag-mean 170` would put the median near 152. | **Applied** to the H4 and H4b commands (CLI only). |
| 5. Document `rna004` as Dorado HAC | — | **Applied** (doc comment and README). |
| 4. Couple per-read error to the quality read effect | Not a small change: `sample_quality_track` would have to return its latent read effect to the error loop. No LOO evidence yet. | **Not applied.** |

### Before / after on the new samples

Rows are the metrics the changes touch. `fit` rows use the plain H4 threshold. Other rows use the H4b gate.

| Mode | Reference | Metric | Before (`cb2ca0b`) | After (`7226ef8`) | Floor d(fit,new) | Gate before → after |
|---|---|---|---:|---:|---:|---|
| `hifi` | fit | `quality_r1` | 0.038 / 0.181 | 0.289 / 0.457 | (H4 threshold) | FAIL → FAIL |
| `hifi` | fit | `quality_first_10pct_cycles` | 0.018 / 0.037 | 0.312 / 0.342 | (H4 threshold) | PASS → FAIL **(worse)** |
| `hifi` | fit | `quality_last_10pct_cycles` | 0.119 / 0.628 | 0.204 / 0.730 | (H4 threshold) | FAIL → FAIL |
| `hifi` | fit | `indel_rate_per_read` | 0.077 / 0.117 | 0.058 / 0.155 | (H4 threshold) | FAIL → FAIL |
| `hifi` | kinnex_scri_heart | `quality_r1` | 0.357 / 0.136 | 0.029 / 0.054 | 0.318 / 0.089 | FAIL → PASS |
| `hifi` | kinnex_scri_heart | `quality_first_10pct_cycles` | 0.330 / 0.095 | 0.023 / 0.010 | 0.312 / 0.085 | FAIL → PASS |
| `hifi` | kinnex_scri_heart | `quality_last_10pct_cycles` | 0.418 / 0.256 | 0.119 / 0.176 | 0.323 / 0.092 | FAIL → FAIL |
| `hifi` | kinnex_scri_heart | `indel_rate_per_read` | 0.179 / 0.254 | 0.126 / 0.134 | 0.105 / 0.254 | FAIL → FAIL |
| `hifi` | kinnex_uhrr | `quality_r1` | 0.357 / 0.134 | 0.029 / 0.050 | 0.318 / 0.090 | FAIL → PASS |
| `hifi` | kinnex_uhrr | `quality_first_10pct_cycles` | 0.330 / 0.092 | 0.009 / 0.006 | 0.312 / 0.087 | FAIL → PASS |
| `hifi` | kinnex_uhrr | `quality_last_10pct_cycles` | 0.418 / 0.259 | 0.119 / 0.176 | 0.323 / 0.089 | FAIL → FAIL |
| `hifi` | kinnex_uhrr | `indel_rate_per_read` | 0.164 / 0.226 | 0.123 / 0.123 | 0.118 / 0.226 | FAIL → FAIL |
| `hifi` | isoseq_sq2_uhrr | `quality_r1` | 0.860 / 1.823 | 0.908 / 1.987 | 0.889 / 1.896 | PASS → FAIL **(worse)** |
| `hifi` | isoseq_sq2_uhrr | `quality_first_10pct_cycles` | 0.885 / 1.799 | 0.934 / 1.959 | 0.885 / 1.804 | PASS → FAIL **(worse)** |
| `hifi` | isoseq_sq2_uhrr | `quality_last_10pct_cycles` | 0.768 / 1.594 | 0.816 / 1.745 | 0.888 / 1.892 | PASS → PASS |
| `hifi` | isoseq_sq2_uhrr | `indel_rate_per_read` | 0.151 / 0.162 | 0.117 / 0.182 | 0.112 / 0.073 | FAIL → FAIL |
| `sr` | fit | `unspliced_tlen_bp` | 0.685 / 1.563 | 0.118 / 0.411 | (H4 threshold) | FAIL → FAIL |
| `sr` | fit | `indel_length_class` | 0.0381 | 0.0290 | (H4 threshold) | FAIL → FAIL |
| `sr` | fit | `soft_clipped_read` | 0.0297 | 0.0008 | (H4 threshold) | FAIL → PASS |
| `sr` | fit | `junction_motif` | 0.0928 | 0.0770 | (H4 threshold) | FAIL → FAIL |
| `sr` | ERR188428 | `unspliced_tlen_bp` | 0.659 / 1.328 | 0.176 / 0.508 | 0.111 / 0.127 | FAIL → FAIL |
| `sr` | ERR188428 | `indel_length_class` | 0.0364 | 0.0265 | 0.0150 | FAIL → FAIL |
| `sr` | ERR188428 | `soft_clipped_read` | 0.0316 | 0.0013 | 0.0000 | FAIL → PASS |
| `sr` | ERR188428 | `junction_motif` | 0.0898 | 0.0743 | 0.0001 | FAIL → FAIL |
| `sr` | ERR188454 | `unspliced_tlen_bp` | 0.697 / 1.738 | 0.127 / 0.466 | 0.029 / 0.043 | FAIL → FAIL |
| `sr` | ERR188454 | `indel_length_class` | 0.0525 | 0.0547 | 0.0159 | FAIL → FAIL |
| `sr` | ERR188454 | `soft_clipped_read` | 0.0282 | 0.0006 | 0.0000 | FAIL → PASS |
| `sr` | ERR188454 | `junction_motif` | 0.0927 | 0.0770 | 0.0001 | FAIL → FAIL |
| `sr` | ERR204916 | `unspliced_tlen_bp` | 0.691 / 1.597 | 0.136 / 0.458 | 0.034 / 0.054 | FAIL → FAIL |
| `sr` | ERR204916 | `indel_length_class` | 0.0786 | 0.0693 | 0.0212 | FAIL → FAIL |
| `sr` | ERR204916 | `soft_clipped_read` | 0.0393 | 0.0036 | 0.0010 | FAIL → PASS |
| `sr` | ERR204916 | `junction_motif` | 0.0887 | 0.0732 | 0.0003 | FAIL → FAIL |

Per-metric pass pattern on the new samples, before → after:
- **`hifi` `quality_r1` and `quality_first_10pct_cycles`:** `..P` → `PP.`. Both Revio runs now pass. The Sequel II pass is lost.
- **`hifi` `indel_rate_per_read`:** still `...`, but closer. `D_KS` against SCRI, UHRR and Sequel II fell from 0.179 / 0.164 / 0.151 to 0.126 / 0.123 / 0.117, against floors of 0.105 / 0.118 / 0.112.
- **`sr` `soft_clipped_read`:** `...` → `PPP`. Shorter fragments now produce adapter read-through clips; the soft-clip rate itself was never fitted.
- **`sr` `unspliced_tlen_bp`:** still fails everywhere, but `D_KS` fell from about 0.69 to 0.12–0.18. The real TLEN tail (q90 about 575 bp) is heavier than a log-normal.

What got worse:
- **`hifi` against the HG002 held-out half (H4 view):** `quality_first_10pct_cycles` changed from `PASS` to `FAIL` (0.018 → 0.312), and `quality_r1` moved from 0.038 to 0.289. This is the intended trade, because HG002 is the one Q50 run. `--hifi-quality-bins revio-q50` restores it.
- **`hifi` indel `W_1` against HG002:** 0.117 → 0.155 (`D_KS` improved, 0.077 → 0.058).
- **`hifi` vs Sequel II:** `quality_r1` and `quality_first_10pct_cycles` went from `PASS` to `FAIL`, with `D_KS` 0.86 → 0.91. Both before and after are about 0.9 from unbinned Sequel II qualities, so the earlier pass depended on a floor of 0.885 and carried no evidence.
- **`sr` `indel_length_class` against ERR188454:** 0.0525 → 0.0547. This is noise from a different random draw; the law did not change.

Caveats:
- The default Q40 profile and the pooled indel rates were fitted partly on SCRI and UHRR, so the after-change rows for those two runs are partly in-sample. The LOO table above gives the out-of-sample estimate, and it matches (`quality_r1` 0.029; indel `D_KS` 0.142 / 0.133 in LOO against 0.126 / 0.123 after the change).
- The other-lab RNA004 runs and Sequel II were never used for fitting.

## Full three-way tables (before, `cb2ca0b`)

`d(sim, fit)` uses the fit sample as reference. `d(sim, new)` and `d(fit, new)` use the new sample as reference. Continuous cells show `D_KS / W_1/IQR`; discrete cells show `JSD` in bits.

### `ont-drna` vs `rna004_hek293t`

| Metric | Median fit / new / sim | d(sim, fit) | d(sim, new) | d(fit, new) floor | Gate |
|---|---|---:|---:|---:|---|
| `quality_r1` | 26 / 35 / 27 | 0.064 / 0.114 | 0.525 / 0.529 | 0.535 / 0.576 | `PASS` |
| `quality_first_10pct_cycles` | 24 / 32 / 25 | 0.104 / 0.173 | 0.459 / 0.463 | 0.483 / 0.502 | `PASS` |
| `quality_last_10pct_cycles` | 25 / 31 / 25 | 0.094 / 0.142 | 0.404 / 0.299 | 0.377 / 0.259 | `FAIL` |
| `read_length_bp` | 1041 / 662 / 836 | 0.138 / 0.251 | 0.218 / 1.279 | 0.260 / 1.071 | `FAIL` |
| `mismatch_rate_per_read` | 0.005348 / 0.006224 / 0.005111 | 0.066 / 0.239 | 0.102 / 0.303 | 0.102 / 0.193 | `FAIL` |
| `indel_rate_per_read` | 0.00878 / 0.007622 / 0.007624 | 0.175 / 0.349 | 0.065 / 0.213 | 0.140 / 0.164 | `FAIL` |
| `indel_length_class` |  | 0.0001 | 0.0014 | 0.0008 | `PASS` |
| `soft_clipped_read` |  | 0.0015 | 0.0034 | 0.0006 | `PASS` |
| `spliced_read` |  | 0.0141 | 0.0102 | 0.0003 | `PASS` |
| `junction_motif` |  | 0.0112 | 0.0110 | 0.0001 | `PASS` |

6/10 metrics within max(threshold, real-vs-real floor).

### `ont-drna` vs `rna004_hg002_rep2`

| Metric | Median fit / new / sim | d(sim, fit) | d(sim, new) | d(fit, new) floor | Gate |
|---|---|---:|---:|---:|---|
| `quality_r1` | 26 / 27 / 27 | 0.064 / 0.114 | 0.040 / 0.066 | 0.060 / 0.084 | `PASS` |
| `quality_first_10pct_cycles` | 24 / 25 / 25 | 0.104 / 0.173 | 0.055 / 0.136 | 0.051 / 0.083 | `FAIL` |
| `quality_last_10pct_cycles` | 25 / 26 / 25 | 0.094 / 0.142 | 0.087 / 0.164 | 0.050 / 0.054 | `FAIL` |
| `read_length_bp` | 1041 / 1022 / 836 | 0.138 / 0.251 | 0.136 / 0.267 | 0.009 / 0.027 | `FAIL` |
| `mismatch_rate_per_read` | 0.005348 / 0.005087 / 0.005111 | 0.066 / 0.239 | 0.053 / 0.234 | 0.027 / 0.091 | `FAIL` |
| `indel_rate_per_read` | 0.00878 / 0.008206 / 0.007624 | 0.175 / 0.349 | 0.144 / 0.401 | 0.058 / 0.163 | `FAIL` |
| `indel_length_class` |  | 0.0001 | 0.0008 | 0.0004 | `PASS` |
| `soft_clipped_read` |  | 0.0015 | 0.0014 | 0.0000 | `PASS` |
| `spliced_read` |  | 0.0141 | 0.0155 | 0.0000 | `PASS` |
| `junction_motif` |  | 0.0112 | 0.0118 | 0.0000 | `PASS` |

5/10 metrics within max(threshold, real-vs-real floor).

### `ont-drna` vs `rna004_uhrr`

| Metric | Median fit / new / sim | d(sim, fit) | d(sim, new) | d(fit, new) floor | Gate |
|---|---|---:|---:|---:|---|
| `quality_r1` | 26 / 26 / 27 | 0.064 / 0.114 | 0.083 / 0.131 | 0.019 / 0.049 | `FAIL` |
| `quality_first_10pct_cycles` | 24 / 24 / 25 | 0.104 / 0.173 | 0.123 / 0.254 | 0.019 / 0.052 | `FAIL` |
| `quality_last_10pct_cycles` | 25 / 25 / 25 | 0.094 / 0.142 | 0.094 / 0.120 | 0.020 / 0.026 | `FAIL` |
| `read_length_bp` | 1041 / 956 / 836 | 0.138 / 0.251 | 0.115 / 0.306 | 0.037 / 0.104 | `FAIL` |
| `mismatch_rate_per_read` | 0.005348 / 0.004914 / 0.005111 | 0.066 / 0.239 | 0.074 / 0.204 | 0.048 / 0.261 | `PASS` |
| `indel_rate_per_read` | 0.00878 / 0.007973 / 0.007624 | 0.175 / 0.349 | 0.127 / 0.385 | 0.082 / 0.242 | `FAIL` |
| `indel_length_class` |  | 0.0001 | 0.0005 | 0.0002 | `PASS` |
| `soft_clipped_read` |  | 0.0015 | 0.0015 | 0.0000 | `PASS` |
| `spliced_read` |  | 0.0141 | 0.0040 | 0.0031 | `PASS` |
| `junction_motif` |  | 0.0112 | 0.0124 | 0.0001 | `PASS` |

5/10 metrics within max(threshold, real-vs-real floor).

### `ont-drna` vs `rna004_vcap`

| Metric | Median fit / new / sim | d(sim, fit) | d(sim, new) | d(fit, new) floor | Gate |
|---|---|---:|---:|---:|---|
| `quality_r1` | 26 / 27 / 27 | 0.064 / 0.114 | 0.182 / 0.207 | 0.190 / 0.225 | `PASS` |
| `quality_first_10pct_cycles` | 24 / 25 / 25 | 0.104 / 0.173 | 0.166 / 0.170 | 0.192 / 0.236 | `PASS` |
| `quality_last_10pct_cycles` | 25 / 25 / 25 | 0.094 / 0.142 | 0.192 / 0.207 | 0.148 / 0.165 | `FAIL` |
| `read_length_bp` | 1041 / 708 / 836 | 0.138 / 0.251 | 0.140 / 0.735 | 0.194 / 0.547 | `FAIL` |
| `mismatch_rate_per_read` | 0.005348 / 0.01142 / 0.005111 | 0.066 / 0.239 | 0.420 / 0.769 | 0.445 / 0.675 | `FAIL` |
| `indel_rate_per_read` | 0.00878 / 0.02381 / 0.007624 | 0.175 / 0.349 | 0.663 / 1.364 | 0.720 / 1.306 | `FAIL` |
| `indel_length_class` |  | 0.0001 | 0.0071 | 0.0060 | `PASS` |
| `soft_clipped_read` |  | 0.0015 | 0.0021 | 0.0001 | `PASS` |
| `spliced_read` |  | 0.0141 | 0.0035 | 0.0036 | `PASS` |
| `junction_motif` |  | 0.0112 | 0.0109 | 0.0000 | `PASS` |

6/10 metrics within max(threshold, real-vs-real floor).

### `hifi` vs `isoseq_sq2_uhrr`

| Metric | Median fit / new / sim | d(sim, fit) | d(sim, new) | d(fit, new) floor | Gate |
|---|---|---:|---:|---:|---|
| `quality_r1` | 40 / 93 / 40 | 0.038 / 0.181 | 0.860 / 1.823 | 0.889 / 1.896 | `PASS` |
| `quality_first_10pct_cycles` | 40 / 93 / 40 | 0.018 / 0.037 | 0.885 / 1.799 | 0.885 / 1.804 | `PASS` |
| `quality_last_10pct_cycles` | 40 / 93 / 40 | 0.119 / 0.628 | 0.768 / 1.594 | 0.888 / 1.892 | `PASS` |
| `read_length_bp` | 1856 / 1524 / 1903 | 0.104 / 0.215 | 0.251 / 0.340 | 0.275 / 0.466 | `PASS` |
| `mismatch_rate_per_read` | 0.0005559 / 0.0005488 / 0.0004968 | 0.082 / 0.335 | 0.070 / 0.239 | 0.055 / 0.139 | `FAIL` |
| `indel_rate_per_read` | 0.001151 / 0.0009124 / 0.001419 | 0.077 / 0.117 | 0.151 / 0.162 | 0.112 / 0.073 | `FAIL` |
| `indel_length_class` |  | 0.0003 | 0.0005 | 0.0001 | `PASS` |
| `soft_clipped_read` |  | 0.0000 | 0.0019 | 0.0017 | `PASS` |
| `spliced_read` |  | 0.0004 | 0.0063 | 0.0035 | `PASS` |
| `junction_motif` |  | 0.0104 | 0.0103 | 0.0000 | `PASS` |

8/10 metrics within max(threshold, real-vs-real floor).

### `hifi` vs `kinnex_scri_heart`

| Metric | Median fit / new / sim | d(sim, fit) | d(sim, new) | d(fit, new) floor | Gate |
|---|---|---:|---:|---:|---|
| `quality_r1` | 40 / 40 / 40 | 0.038 / 0.181 | 0.357 / 0.136 | 0.318 / 0.089 | `FAIL` |
| `quality_first_10pct_cycles` | 40 / 40 / 40 | 0.018 / 0.037 | 0.330 / 0.095 | 0.312 / 0.085 | `FAIL` |
| `quality_last_10pct_cycles` | 40 / 40 / 40 | 0.119 / 0.628 | 0.418 / 0.256 | 0.323 / 0.092 | `FAIL` |
| `read_length_bp` | 1856 / 1884 / 1903 | 0.104 / 0.215 | 0.120 / 0.212 | 0.043 / 0.063 | `FAIL` |
| `mismatch_rate_per_read` | 0.0005559 / 0.0005227 / 0.0004968 | 0.082 / 0.335 | 0.041 / 0.103 | 0.042 / 0.281 | `PASS` |
| `indel_rate_per_read` | 0.001151 / 0.0008032 / 0.001419 | 0.077 / 0.117 | 0.179 / 0.254 | 0.105 / 0.254 | `FAIL` |
| `indel_length_class` |  | 0.0003 | 0.0007 | 0.0002 | `PASS` |
| `soft_clipped_read` |  | 0.0000 | 0.0112 | 0.0108 | `PASS` |
| `spliced_read` |  | 0.0004 | 0.0158 | 0.0113 | `PASS` |
| `junction_motif` |  | 0.0104 | 0.0123 | 0.0003 | `PASS` |

5/10 metrics within max(threshold, real-vs-real floor).

### `hifi` vs `kinnex_uhrr`

| Metric | Median fit / new / sim | d(sim, fit) | d(sim, new) | d(fit, new) floor | Gate |
|---|---|---:|---:|---:|---|
| `quality_r1` | 40 / 40 / 40 | 0.038 / 0.181 | 0.357 / 0.134 | 0.318 / 0.090 | `FAIL` |
| `quality_first_10pct_cycles` | 40 / 40 / 40 | 0.018 / 0.037 | 0.330 / 0.092 | 0.312 / 0.087 | `FAIL` |
| `quality_last_10pct_cycles` | 40 / 40 / 40 | 0.119 / 0.628 | 0.418 / 0.259 | 0.323 / 0.089 | `FAIL` |
| `read_length_bp` | 1856 / 1524 / 1903 | 0.104 / 0.215 | 0.252 / 0.343 | 0.274 / 0.469 | `PASS` |
| `mismatch_rate_per_read` | 0.0005559 / 0.0005734 / 0.0004968 | 0.082 / 0.335 | 0.085 / 0.263 | 0.042 / 0.097 | `FAIL` |
| `indel_rate_per_read` | 0.001151 / 0.0008569 / 0.001419 | 0.077 / 0.117 | 0.164 / 0.226 | 0.118 / 0.226 | `FAIL` |
| `indel_length_class` |  | 0.0003 | 0.0007 | 0.0002 | `PASS` |
| `soft_clipped_read` |  | 0.0000 | 0.0023 | 0.0021 | `PASS` |
| `spliced_read` |  | 0.0004 | 0.0061 | 0.0034 | `PASS` |
| `junction_motif` |  | 0.0104 | 0.0103 | 0.0000 | `PASS` |

5/10 metrics within max(threshold, real-vs-real floor).

### `sr` vs `ERR188428`

| Metric | Median fit / new / sim | d(sim, fit) | d(sim, new) | d(fit, new) floor | Gate |
|---|---|---:|---:|---:|---|
| `quality_r1` | 38 / 38 / 38 | 0.041 / 0.080 | 0.051 / 0.104 | 0.019 / 0.030 | `FAIL` |
| `quality_r2` | 38 / 38 / 38 | 0.043 / 0.078 | 0.043 / 0.086 | 0.010 / 0.012 | `PASS` |
| `quality_first_10pct_cycles` | 35 / 34 / 35 | 0.295 / 0.792 | 0.295 / 0.729 | 0.012 / 0.066 | `FAIL` |
| `quality_last_10pct_cycles` | 35 / 35 / 35 | 0.106 / 0.331 | 0.107 / 0.331 | 0.031 / 0.107 | `FAIL` |
| `read_length_bp` | 75 / 75 / 75 | 0.002 / 0.000 | 0.002 / 0.000 | 0.000 / 0.000 | `PASS` |
| `unspliced_tlen_bp` | 165 / 174 / 408 | 0.685 / 1.563 | 0.659 / 1.328 | 0.111 / 0.127 | `FAIL` |
| `indel_length_class` |  | 0.0381 | 0.0364 | 0.0150 | `FAIL` |
| `soft_clipped_read` |  | 0.0297 | 0.0316 | 0.0000 | `FAIL` |
| `spliced_read` |  | 0.0165 | 0.0227 | 0.0005 | `FAIL` |
| `junction_motif` |  | 0.0928 | 0.0898 | 0.0001 | `FAIL` |
| `mismatches_per_read` |  | 0.0018 | 0.0028 | 0.0009 | `PASS` |

3/11 metrics within max(threshold, real-vs-real floor).

### `sr` vs `ERR188454`

| Metric | Median fit / new / sim | d(sim, fit) | d(sim, new) | d(fit, new) floor | Gate |
|---|---|---:|---:|---:|---|
| `quality_r1` | 38 / 38 / 38 | 0.041 / 0.080 | 0.063 / 0.048 | 0.022 / 0.045 | `PASS` |
| `quality_r2` | 38 / 38 / 38 | 0.043 / 0.078 | 0.048 / 0.056 | 0.026 / 0.062 | `PASS` |
| `quality_first_10pct_cycles` | 35 / 34 / 35 | 0.295 / 0.792 | 0.295 / 0.425 | 0.057 / 0.132 | `FAIL` |
| `quality_last_10pct_cycles` | 35 / 35 / 35 | 0.106 / 0.331 | 0.094 / 0.292 | 0.037 / 0.096 | `FAIL` |
| `read_length_bp` | 75 / 75 / 75 | 0.002 / 0.000 | 0.002 / 0.000 | 0.000 / 0.000 | `PASS` |
| `unspliced_tlen_bp` | 165 / 162 / 408 | 0.685 / 1.563 | 0.697 / 1.738 | 0.029 / 0.043 | `FAIL` |
| `indel_length_class` |  | 0.0381 | 0.0525 | 0.0159 | `FAIL` |
| `soft_clipped_read` |  | 0.0297 | 0.0282 | 0.0000 | `FAIL` |
| `spliced_read` |  | 0.0165 | 0.0164 | 0.0000 | `PASS` |
| `junction_motif` |  | 0.0928 | 0.0927 | 0.0001 | `FAIL` |
| `mismatches_per_read` |  | 0.0018 | 0.0041 | 0.0006 | `PASS` |

5/11 metrics within max(threshold, real-vs-real floor).

### `sr` vs `ERR204916`

| Metric | Median fit / new / sim | d(sim, fit) | d(sim, new) | d(fit, new) floor | Gate |
|---|---|---:|---:|---:|---|
| `quality_r1` | 38 / 38 / 38 | 0.041 / 0.080 | 0.065 / 0.042 | 0.030 / 0.073 | `PASS` |
| `quality_r2` | 38 / 38 / 38 | 0.043 / 0.078 | 0.058 / 0.094 | 0.039 / 0.119 | `PASS` |
| `quality_first_10pct_cycles` | 35 / 34 / 35 | 0.295 / 0.792 | 0.295 / 0.417 | 0.080 / 0.149 | `FAIL` |
| `quality_last_10pct_cycles` | 35 / 35 / 35 | 0.106 / 0.331 | 0.115 / 0.227 | 0.072 / 0.208 | `FAIL` |
| `read_length_bp` | 75 / 75 / 75 | 0.002 / 0.000 | 0.002 / 0.000 | 0.000 / 0.000 | `PASS` |
| `unspliced_tlen_bp` | 165 / 161 / 408 | 0.685 / 1.563 | 0.691 / 1.597 | 0.034 / 0.054 | `FAIL` |
| `indel_length_class` |  | 0.0381 | 0.0786 | 0.0212 | `FAIL` |
| `soft_clipped_read` |  | 0.0297 | 0.0393 | 0.0010 | `FAIL` |
| `spliced_read` |  | 0.0165 | 0.0224 | 0.0005 | `FAIL` |
| `junction_motif` |  | 0.0928 | 0.0887 | 0.0003 | `FAIL` |
| `mismatches_per_read` |  | 0.0018 | 0.0007 | 0.0037 | `PASS` |

4/11 metrics within max(threshold, real-vs-real floor).


## `sr` input checksums (SHA-256)

```
cfec9980526019d57bc8fb3a22eff80da9b3178e8bec4df9e04013979627f4c6  ./ERR188383_1.fq.gz
b1168bad775162123e1d0b485dcd3161b4dcb601a394c6cf01a95711aaceba1d  ./ERR188383_2.fq.gz
86ba62598285c692571e0c0c35af82c0356d1313cc4d4a2bc45963664da686ff  ./ERR188428_1.fq.gz
0564b771e67289233e51ea643c3c6485808d708d0012f51339fb040bda8bfc2c  ./ERR188428_2.fq.gz
28b68dd62dcab4a989a4846a24e9b9c1fda06529babde070fe4865003de80705  ./ERR188454_1.fq.gz
a429376c71178c2e08d6116bf36e4210a6bab203d6f8178a30f4e2799a7961bc  ./ERR188454_2.fq.gz
c18212cce187565b73c17e09d9eadac0e8b681e531128fb864f23034eb554fd1  ./ERR204916_1.fq.gz
4d0950610f5d97e1097d68e7f6f2fbd86bcde4ff7d2e790e5545d47479bcee7c  ./ERR204916_2.fq.gz
f7f7f046d009323e607b47057b472df67aaa4c58aee751d7c4d26fad51430cae  X.fa.gz
adc104b38b7e0090b95d685a53a08b972d5ce6c77b6e6bf821972596d4ab6608  genes_chrX.gtf
```

## Full three-way tables (after, `7226ef8`)

### `ont-drna` vs `rna004_hek293t`

| Metric | Median fit / new / sim | d(sim, fit) | d(sim, new) | d(fit, new) floor | Gate |
|---|---|---:|---:|---:|---|
| `quality_r1` | 26 / 35 / 27 | 0.064 / 0.114 | 0.525 / 0.529 | 0.535 / 0.576 | `PASS` |
| `quality_first_10pct_cycles` | 24 / 32 / 25 | 0.104 / 0.173 | 0.459 / 0.463 | 0.483 / 0.502 | `PASS` |
| `quality_last_10pct_cycles` | 25 / 31 / 25 | 0.094 / 0.142 | 0.404 / 0.299 | 0.377 / 0.259 | `FAIL` |
| `read_length_bp` | 1041 / 662 / 836 | 0.138 / 0.251 | 0.218 / 1.279 | 0.260 / 1.071 | `FAIL` |
| `mismatch_rate_per_read` | 0.005348 / 0.006224 / 0.005111 | 0.066 / 0.239 | 0.102 / 0.303 | 0.102 / 0.193 | `FAIL` |
| `indel_rate_per_read` | 0.00878 / 0.007622 / 0.007624 | 0.175 / 0.349 | 0.065 / 0.213 | 0.140 / 0.164 | `FAIL` |
| `indel_length_class` |  | 0.0001 | 0.0014 | 0.0008 | `PASS` |
| `soft_clipped_read` |  | 0.0015 | 0.0034 | 0.0006 | `PASS` |
| `spliced_read` |  | 0.0141 | 0.0102 | 0.0003 | `PASS` |
| `junction_motif` |  | 0.0112 | 0.0110 | 0.0001 | `PASS` |

6/10 metrics within max(threshold, real-vs-real floor).

### `ont-drna` vs `rna004_hg002_rep2`

| Metric | Median fit / new / sim | d(sim, fit) | d(sim, new) | d(fit, new) floor | Gate |
|---|---|---:|---:|---:|---|
| `quality_r1` | 26 / 27 / 27 | 0.064 / 0.114 | 0.040 / 0.066 | 0.060 / 0.084 | `PASS` |
| `quality_first_10pct_cycles` | 24 / 25 / 25 | 0.104 / 0.173 | 0.055 / 0.136 | 0.051 / 0.083 | `FAIL` |
| `quality_last_10pct_cycles` | 25 / 26 / 25 | 0.094 / 0.142 | 0.087 / 0.164 | 0.050 / 0.054 | `FAIL` |
| `read_length_bp` | 1041 / 1022 / 836 | 0.138 / 0.251 | 0.136 / 0.267 | 0.009 / 0.027 | `FAIL` |
| `mismatch_rate_per_read` | 0.005348 / 0.005087 / 0.005111 | 0.066 / 0.239 | 0.053 / 0.234 | 0.027 / 0.091 | `FAIL` |
| `indel_rate_per_read` | 0.00878 / 0.008206 / 0.007624 | 0.175 / 0.349 | 0.144 / 0.401 | 0.058 / 0.163 | `FAIL` |
| `indel_length_class` |  | 0.0001 | 0.0008 | 0.0004 | `PASS` |
| `soft_clipped_read` |  | 0.0015 | 0.0014 | 0.0000 | `PASS` |
| `spliced_read` |  | 0.0141 | 0.0155 | 0.0000 | `PASS` |
| `junction_motif` |  | 0.0112 | 0.0118 | 0.0000 | `PASS` |

5/10 metrics within max(threshold, real-vs-real floor).

### `ont-drna` vs `rna004_uhrr`

| Metric | Median fit / new / sim | d(sim, fit) | d(sim, new) | d(fit, new) floor | Gate |
|---|---|---:|---:|---:|---|
| `quality_r1` | 26 / 26 / 27 | 0.064 / 0.114 | 0.083 / 0.131 | 0.019 / 0.049 | `FAIL` |
| `quality_first_10pct_cycles` | 24 / 24 / 25 | 0.104 / 0.173 | 0.123 / 0.254 | 0.019 / 0.052 | `FAIL` |
| `quality_last_10pct_cycles` | 25 / 25 / 25 | 0.094 / 0.142 | 0.094 / 0.120 | 0.020 / 0.026 | `FAIL` |
| `read_length_bp` | 1041 / 956 / 836 | 0.138 / 0.251 | 0.115 / 0.306 | 0.037 / 0.104 | `FAIL` |
| `mismatch_rate_per_read` | 0.005348 / 0.004914 / 0.005111 | 0.066 / 0.239 | 0.074 / 0.204 | 0.048 / 0.261 | `PASS` |
| `indel_rate_per_read` | 0.00878 / 0.007973 / 0.007624 | 0.175 / 0.349 | 0.127 / 0.385 | 0.082 / 0.242 | `FAIL` |
| `indel_length_class` |  | 0.0001 | 0.0005 | 0.0002 | `PASS` |
| `soft_clipped_read` |  | 0.0015 | 0.0015 | 0.0000 | `PASS` |
| `spliced_read` |  | 0.0141 | 0.0040 | 0.0031 | `PASS` |
| `junction_motif` |  | 0.0112 | 0.0124 | 0.0001 | `PASS` |

5/10 metrics within max(threshold, real-vs-real floor).

### `ont-drna` vs `rna004_vcap`

| Metric | Median fit / new / sim | d(sim, fit) | d(sim, new) | d(fit, new) floor | Gate |
|---|---|---:|---:|---:|---|
| `quality_r1` | 26 / 27 / 27 | 0.064 / 0.114 | 0.182 / 0.207 | 0.190 / 0.225 | `PASS` |
| `quality_first_10pct_cycles` | 24 / 25 / 25 | 0.104 / 0.173 | 0.166 / 0.170 | 0.192 / 0.236 | `PASS` |
| `quality_last_10pct_cycles` | 25 / 25 / 25 | 0.094 / 0.142 | 0.192 / 0.207 | 0.148 / 0.165 | `FAIL` |
| `read_length_bp` | 1041 / 708 / 836 | 0.138 / 0.251 | 0.140 / 0.735 | 0.194 / 0.547 | `FAIL` |
| `mismatch_rate_per_read` | 0.005348 / 0.01142 / 0.005111 | 0.066 / 0.239 | 0.420 / 0.769 | 0.445 / 0.675 | `FAIL` |
| `indel_rate_per_read` | 0.00878 / 0.02381 / 0.007624 | 0.175 / 0.349 | 0.663 / 1.364 | 0.720 / 1.306 | `FAIL` |
| `indel_length_class` |  | 0.0001 | 0.0071 | 0.0060 | `PASS` |
| `soft_clipped_read` |  | 0.0015 | 0.0021 | 0.0001 | `PASS` |
| `spliced_read` |  | 0.0141 | 0.0035 | 0.0036 | `PASS` |
| `junction_motif` |  | 0.0112 | 0.0109 | 0.0000 | `PASS` |

6/10 metrics within max(threshold, real-vs-real floor).

### `hifi` vs `isoseq_sq2_uhrr`

| Metric | Median fit / new / sim | d(sim, fit) | d(sim, new) | d(fit, new) floor | Gate |
|---|---|---:|---:|---:|---|
| `quality_r1` | 40 / 93 / 40 | 0.289 / 0.457 | 0.908 / 1.987 | 0.889 / 1.896 | `FAIL` |
| `quality_first_10pct_cycles` | 40 / 93 / 40 | 0.312 / 0.342 | 0.934 / 1.959 | 0.885 / 1.804 | `FAIL` |
| `quality_last_10pct_cycles` | 40 / 93 / 40 | 0.204 / 0.730 | 0.816 / 1.745 | 0.888 / 1.892 | `PASS` |
| `read_length_bp` | 1856 / 1524 / 1904 | 0.104 / 0.214 | 0.253 / 0.341 | 0.275 / 0.466 | `PASS` |
| `mismatch_rate_per_read` | 0.0005559 / 0.0005488 / 0.0004985 | 0.081 / 0.334 | 0.070 / 0.241 | 0.055 / 0.139 | `FAIL` |
| `indel_rate_per_read` | 0.001151 / 0.0009124 / 0.001199 | 0.058 / 0.155 | 0.117 / 0.182 | 0.112 / 0.073 | `FAIL` |
| `indel_length_class` |  | 0.0002 | 0.0004 | 0.0001 | `PASS` |
| `soft_clipped_read` |  | 0.0000 | 0.0018 | 0.0017 | `PASS` |
| `spliced_read` |  | 0.0004 | 0.0063 | 0.0035 | `PASS` |
| `junction_motif` |  | 0.0104 | 0.0103 | 0.0000 | `PASS` |

6/10 metrics within max(threshold, real-vs-real floor).

### `hifi` vs `kinnex_scri_heart`

| Metric | Median fit / new / sim | d(sim, fit) | d(sim, new) | d(fit, new) floor | Gate |
|---|---|---:|---:|---:|---|
| `quality_r1` | 40 / 40 / 40 | 0.289 / 0.457 | 0.029 / 0.054 | 0.318 / 0.089 | `PASS` |
| `quality_first_10pct_cycles` | 40 / 40 / 40 | 0.312 / 0.342 | 0.023 / 0.010 | 0.312 / 0.085 | `PASS` |
| `quality_last_10pct_cycles` | 40 / 40 / 40 | 0.204 / 0.730 | 0.119 / 0.176 | 0.323 / 0.092 | `FAIL` |
| `read_length_bp` | 1856 / 1884 / 1904 | 0.104 / 0.214 | 0.120 / 0.211 | 0.043 / 0.063 | `FAIL` |
| `mismatch_rate_per_read` | 0.0005559 / 0.0005227 / 0.0004985 | 0.081 / 0.334 | 0.041 / 0.103 | 0.042 / 0.281 | `PASS` |
| `indel_rate_per_read` | 0.001151 / 0.0008032 / 0.001199 | 0.058 / 0.155 | 0.126 / 0.134 | 0.105 / 0.254 | `FAIL` |
| `indel_length_class` |  | 0.0002 | 0.0006 | 0.0002 | `PASS` |
| `soft_clipped_read` |  | 0.0000 | 0.0110 | 0.0108 | `PASS` |
| `spliced_read` |  | 0.0004 | 0.0158 | 0.0113 | `PASS` |
| `junction_motif` |  | 0.0104 | 0.0123 | 0.0003 | `PASS` |

7/10 metrics within max(threshold, real-vs-real floor).

### `hifi` vs `kinnex_uhrr`

| Metric | Median fit / new / sim | d(sim, fit) | d(sim, new) | d(fit, new) floor | Gate |
|---|---|---:|---:|---:|---|
| `quality_r1` | 40 / 40 / 40 | 0.289 / 0.457 | 0.029 / 0.050 | 0.318 / 0.090 | `PASS` |
| `quality_first_10pct_cycles` | 40 / 40 / 40 | 0.312 / 0.342 | 0.009 / 0.006 | 0.312 / 0.087 | `PASS` |
| `quality_last_10pct_cycles` | 40 / 40 / 40 | 0.204 / 0.730 | 0.119 / 0.176 | 0.323 / 0.089 | `FAIL` |
| `read_length_bp` | 1856 / 1524 / 1904 | 0.104 / 0.214 | 0.253 / 0.344 | 0.274 / 0.469 | `PASS` |
| `mismatch_rate_per_read` | 0.0005559 / 0.0005734 / 0.0004985 | 0.081 / 0.334 | 0.085 / 0.264 | 0.042 / 0.097 | `FAIL` |
| `indel_rate_per_read` | 0.001151 / 0.0008569 / 0.001199 | 0.058 / 0.155 | 0.123 / 0.123 | 0.118 / 0.226 | `FAIL` |
| `indel_length_class` |  | 0.0002 | 0.0007 | 0.0002 | `PASS` |
| `soft_clipped_read` |  | 0.0000 | 0.0022 | 0.0021 | `PASS` |
| `spliced_read` |  | 0.0004 | 0.0061 | 0.0034 | `PASS` |
| `junction_motif` |  | 0.0104 | 0.0103 | 0.0000 | `PASS` |

7/10 metrics within max(threshold, real-vs-real floor).

### `sr` vs `ERR188428`

| Metric | Median fit / new / sim | d(sim, fit) | d(sim, new) | d(fit, new) floor | Gate |
|---|---|---:|---:|---:|---|
| `quality_r1` | 38 / 38 / 38 | 0.042 / 0.083 | 0.053 / 0.107 | 0.019 / 0.030 | `FAIL` |
| `quality_r2` | 38 / 38 / 38 | 0.044 / 0.079 | 0.044 / 0.087 | 0.010 / 0.012 | `PASS` |
| `quality_first_10pct_cycles` | 35 / 34 / 35 | 0.297 / 0.787 | 0.297 / 0.724 | 0.012 / 0.066 | `FAIL` |
| `quality_last_10pct_cycles` | 35 / 35 / 35 | 0.106 / 0.331 | 0.106 / 0.331 | 0.031 / 0.107 | `FAIL` |
| `read_length_bp` | 75 / 75 / 75 | 0.002 / 0.000 | 0.002 / 0.000 | 0.000 / 0.000 | `PASS` |
| `unspliced_tlen_bp` | 165 / 174 / 164 | 0.118 / 0.411 | 0.176 / 0.508 | 0.111 / 0.127 | `FAIL` |
| `indel_length_class` |  | 0.0290 | 0.0265 | 0.0150 | `FAIL` |
| `soft_clipped_read` |  | 0.0008 | 0.0013 | 0.0000 | `PASS` |
| `spliced_read` |  | 0.0175 | 0.0239 | 0.0005 | `FAIL` |
| `junction_motif` |  | 0.0770 | 0.0743 | 0.0001 | `FAIL` |
| `mismatches_per_read` |  | 0.0020 | 0.0032 | 0.0009 | `PASS` |

4/11 metrics within max(threshold, real-vs-real floor).

### `sr` vs `ERR188454`

| Metric | Median fit / new / sim | d(sim, fit) | d(sim, new) | d(fit, new) floor | Gate |
|---|---|---:|---:|---:|---|
| `quality_r1` | 38 / 38 / 38 | 0.042 / 0.083 | 0.063 / 0.049 | 0.022 / 0.045 | `PASS` |
| `quality_r2` | 38 / 38 / 38 | 0.044 / 0.079 | 0.046 / 0.053 | 0.026 / 0.062 | `PASS` |
| `quality_first_10pct_cycles` | 35 / 34 / 35 | 0.297 / 0.787 | 0.297 / 0.423 | 0.057 / 0.132 | `FAIL` |
| `quality_last_10pct_cycles` | 35 / 35 / 35 | 0.106 / 0.331 | 0.092 / 0.292 | 0.037 / 0.096 | `FAIL` |
| `read_length_bp` | 75 / 75 / 75 | 0.002 / 0.000 | 0.002 / 0.000 | 0.000 / 0.000 | `PASS` |
| `unspliced_tlen_bp` | 165 / 162 / 164 | 0.118 / 0.411 | 0.127 / 0.466 | 0.029 / 0.043 | `FAIL` |
| `indel_length_class` |  | 0.0290 | 0.0547 | 0.0159 | `FAIL` |
| `soft_clipped_read` |  | 0.0008 | 0.0006 | 0.0000 | `PASS` |
| `spliced_read` |  | 0.0175 | 0.0173 | 0.0000 | `PASS` |
| `junction_motif` |  | 0.0770 | 0.0770 | 0.0001 | `FAIL` |
| `mismatches_per_read` |  | 0.0020 | 0.0046 | 0.0006 | `PASS` |

6/11 metrics within max(threshold, real-vs-real floor).

### `sr` vs `ERR204916`

| Metric | Median fit / new / sim | d(sim, fit) | d(sim, new) | d(fit, new) floor | Gate |
|---|---|---:|---:|---:|---|
| `quality_r1` | 38 / 38 / 38 | 0.042 / 0.083 | 0.066 / 0.043 | 0.030 / 0.073 | `PASS` |
| `quality_r2` | 38 / 38 / 38 | 0.044 / 0.079 | 0.056 / 0.092 | 0.039 / 0.119 | `PASS` |
| `quality_first_10pct_cycles` | 35 / 34 / 35 | 0.297 / 0.787 | 0.297 / 0.416 | 0.080 / 0.149 | `FAIL` |
| `quality_last_10pct_cycles` | 35 / 35 / 35 | 0.106 / 0.331 | 0.113 / 0.227 | 0.072 / 0.208 | `FAIL` |
| `read_length_bp` | 75 / 75 / 75 | 0.002 / 0.000 | 0.002 / 0.000 | 0.000 / 0.000 | `PASS` |
| `unspliced_tlen_bp` | 165 / 161 / 164 | 0.118 / 0.411 | 0.136 / 0.458 | 0.034 / 0.054 | `FAIL` |
| `indel_length_class` |  | 0.0290 | 0.0693 | 0.0212 | `FAIL` |
| `soft_clipped_read` |  | 0.0008 | 0.0036 | 0.0010 | `PASS` |
| `spliced_read` |  | 0.0175 | 0.0236 | 0.0005 | `FAIL` |
| `junction_motif` |  | 0.0770 | 0.0732 | 0.0003 | `FAIL` |
| `mismatches_per_read` |  | 0.0020 | 0.0006 | 0.0037 | `PASS` |

5/11 metrics within max(threshold, real-vs-real floor).

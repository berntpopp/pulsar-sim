# Pre-Registered Hypotheses (`pulsar-sim` `v0.1.0`)

All hypotheses and quantitative acceptance gates below are pre-registered prior to running the Slice 7 realism evaluation. Raw JSON outputs are written to `results/raw/` (gitignored) and committed summaries to `results/`.

---

## `H1` — Exact Reference-Coordinate CIGAR & Sequence Self-Verification Invariant

- **Hypothesis:** Composing maternal (`H1`) and paternal (`H2`) haplotype indels/SNVs with spliced transcript exon chains (`N`) and base-level sequencing errors (`M/I/D/S`) produces a mathematically exact reference-coordinate alignment for every simulated read across all modes (`sr`, `ont-drna`, `ont-cdna`, `hifi`) and all 10 adversarial presets.
- **Quantitative Gate:**
  1. `ref_span == sum(M) + sum(D) + sum(N)` on 100% of simulated reads (`0` violations).
  2. `read_len == sum(M) + sum(I) + sum(S)` on 100% of simulated reads (`0` violations).
  3. Replaying recorded edits against `ref_seq` reproduces the exact emitted read sequence and `NM:i` tag on 100% of simulated reads (`0` violations).
- **Verification Command:**
  ```bash
  cargo test --workspace --locked
  ```

---

## `H2` — Multi-Threaded Stream-Per-Task Bitwise Determinism

- **Hypothesis:** Deriving independent `ChaCha8Rng` streams per `(sample_idx, transcript_idx, read_idx)` task and reducing outputs in deterministic order guarantees byte-identical simulation outputs regardless of worker thread count.
- **Quantitative Gate:**
  - `sha256sum` of all emitted files (`R1.fq`, `R2.fq`, `truth.sam`, `truth_reads.tsv`, `truth_variants.vcf`, `truth_ase.tsv`, `truth_asj.tsv`, `truth_junctions.tsv`, `truth_editing.tsv`, `truth_outliers.tsv`) under `--threads 1` and `--threads 16` must match 100% (`0` differing bytes).
- **Verification Command:**
  ```bash
  cargo run --release -- simulate --config sim.toml --threads 1 --out-dir target/det_t1
  cargo run --release -- simulate --config sim.toml --threads 16 --out-dir target/det_t16
  ```

---

## `H3` — Scorer Self-Consistency & Error-Class Discrimination

- **Hypothesis:** `pulsar-sim score` achieves perfect scores when evaluating `truth.sam` against itself and strictly penalizes the corresponding metric when individual synthetic alignment or calling perturbations are introduced.
- **Quantitative Gate:**
  1. Self-score on `truth.sam`: `mapping_f1 == 1.0`, `base_cigar_accuracy == 1.0`, `edit_diff == 0`, `junction_f1_0bp == 1.0`, `snp_f1 == 1.0`, `indel_f1 == 1.0`, `editing_fpr == 0.0`, `mec_switch_error == 0.0`.
  2. Perturbation sensitivity:
     - Shifted splice junction (`+4 bp`) strictly lowers `junction_f1_0bp` (`< 1.0`) while preserving `junction_f1_10bp == 1.0`.
     - Dropped indel strictly lowers `base_cigar_accuracy` and `indel_f1` (`< 1.0`).
     - Unmapped mate strictly lowers `mapping_f1` (`< 1.0`).
     - Swapped `HP:i` tag strictly raises `mec_switch_error` (`> 0.0`).
     - False variant call at an `ADAR`/`APOBEC` RNA editing locus strictly raises `editing_fpr` (`> 0.0`) and lowers `snp_f1` (`< 1.0`).
- **Verification Command:**
  ```bash
  cargo test -p sim-score --locked
  ```

---

## `H4` — Empirical Distribution Realism Against REAL Geuvadis, SG-NEx & PacBio Data

- **Revision note (circular gate retired):** the original `H4` run compared simulated reads with "reference" samples drawn from the simulator's own parametric distributions (labelled Geuvadis/SG-NEx, but no real data was read). That gate was circular and its `PASS` carried no evidence; it is withdrawn. The gate thresholds below are unchanged; only the reference is now real data.
- **Hypothesis:** distributions extracted from `pulsar-sim` truth BAMs match the same distributions extracted from real primary alignments: Illumina `sr` vs Geuvadis `ERR188383` (STAR, chrX), `ont-drna` / `ont-cdna` vs SG-NEx `K562_directRNA_replicate6` / `K562_directcDNA_replicate4` (minimap2, chr22), and `hifi` vs `alz.ccs.fastq.gz` (unaligned CCS; length and quality only). Simulations run on the same reference FASTA + GTF as the real data.
- **Metrics (one extractor for both sides):** per-mate Phred quality, first/last 10% cycle quality, read length, unspliced-mate `TLEN <= 1 kb`, per-read mismatch rate (`NM - I - D`) and indel-event rate (long reads), mismatches-per-read classes (`sr`), indel length classes, soft-clipped and spliced read fractions, strand-agnostic junction motif mix (`GT-AG` / `GC-AG` / `AT-AC` / other).
- **Quantitative Gate:**
  - $D_{\text{KS}} \le 0.10$ and $\widetilde{W}_1 = W_1 / \text{IQR}(Q_{\text{real}}) \le 0.10$ on every continuous metric (range replaces IQR when $\text{IQR} = 0$).
  - $\text{JSD}(P_{\text{sim}} \parallel Q_{\text{real}}) \le 0.02$ bits on every discrete metric.
- **Verification Command:** see `results/H4_realism.md` (exact `simulate` + `realism --real-bam|--real-fastq --mode <mode> --sim-dir <dir> --fasta <ref>` invocations per platform).

---

## `H5` — End-to-End Platform Coverage with the PULSAR Aligner

- **Hypothesis:** Every library/platform combination PULSAR supports (Illumina PE dUTP-stranded, PE unstranded, SE, 2x250 PE; ONT dRNA; ONT cDNA; PacBio HiFi) can be simulated, aligned by PULSAR, and scored with `pulsar-sim score` from a valid BGZF `truth.bam` / PULSAR BAM or SAM.
- **Quantitative Gate:** every run completes (no simulator, aligner, or scorer error) and `mapping_f1 >= 0.95` per run. Junction F1 on the synthetic genome (31 junctions) is reported but not gated: single-read false junctions dominate at this size.
- **Verification Command:**
  ```bash
  scripts/e2e_pulsar.sh <path/to/pulsar> 20000
  ```

---

## `H6` — Whole-Genome Simulation Scaling (GRCh38 + GENCODE v46 + real phased VCF)

- **Hypothesis:** `pulsar-sim simulate` runs on the full human reference (GRCh38 primary, 3.1 Gbp; GENCODE v46, 254k transcripts) with a real phased genotype (GIAB HG002 v4.2.1) in bounded memory, without super-linear planning.
- **Quantitative Gate:** 1M stranded PE pairs complete in <= 5 min wall on 16 cores with peak RSS <= 16 GB, all truth tables written, `truth.bam` passes `samtools quickcheck`.
- **Verification Command (slurm-hpc):**
  ```bash
  scripts/cluster_run.sh --cpus 16 --mem 64G -- /usr/bin/time -v ./target/release/pulsar-sim simulate \
    --fasta GRCh38.fa --gtf gencode.v46.gtf --vcf HG002_GRCh38_v4.2.1_phased.vcf.gz \
    --reads 1000000 --threads 16 --gzip --no-sam --seed 42 --sample-id HG002_SIM --out-dir simwg/sr_1m
  ```

---

## `H7` — Real-Genome Rare-Disease Cohort: PULSAR + pulsar-analyses vs Simulated Truth

- **Hypothesis:** On GRCh38 + GENCODE v46 with the GIAB HG002 genotype, a 24-sample NB cohort (20 controls, 4 cases; 3 latent factors, 2 batches, Student-t5 residuals, injected expression/splicing outliers) in which each case carries a private heterozygous deep-intronic pseudoexon (donor-gain model) and a private PTC, PULSAR run exactly as `pulsar-analyses` runs it (no truth VCF, `--primary-only --low-mem`) reproduces true junction and gene counts, and `discover_deep_intronic.py` recovers the private pseudoexons in their carriers.
- **Quantitative Gates:** (1) per-sample annotated-junction recall >= 0.95 and split-count Pearson(log1p) >= 0.95; (2) novel pseudoexon junction recall >= 0.8; (3) `discover_deep_intronic.py` pseudoexon recall >= 0.75 at 10M fragments, precision >= 0.5.
- **Verification Command (slurm-hpc):**
  ```bash
  python3 -I scripts/cluster/pick_event_genes.py gencode.v46.gtf <1M-run>/truth_de.tsv 4 > events_cases.toml
  sbatch scripts/cluster/h7_cohort_benchmark.sh events_cases.toml 24 4 10000000
  ```

---

## `H8` — CIGAR Indel Recall: Scoring Artefact vs Real Aligner Misses

- **Hypothesis:** PULSAR's low `cigar_indel_recall` (0.72 on H7 `CTRL_01`) is partly a scorer artefact: equivalent placements of an indel inside a homopolymer/tandem repeat more than 10 bp from the truth placement are counted as misses.
- **Quantitative Gate:** classify every missed truth indel (unmapped/elsewhere, soft-clip, repeat shift, equivalent score, near junction, genuine miss) on a >= 500k-pair subsample; if repeat shifts are >= 10 % of misses, make the scorer representation-invariant and report old/new recall for PULSAR and minimap2 `-ax sr`.
- **Verification Command (slurm-hpc):**
  ```bash
  sbatch -p short -c 8 --mem 32G -t 2:00:00 scripts/cluster/h8_indel_diag.sh
  ```

## `H9` — Event × Platform Coverage on Real Genes

- **Hypothesis:** each of the 10 event kinds can be placed on real GRCh38 + GENCODE v46 genes, and each one shows up in the reads of all five library setups (short-read paired-end, short-read single-end, ONT dRNA, ONT cDNA, HiFi) at its expected share and alt-allele fraction.
- **Quantitative Gate:** for every event × platform cell, `|observed - expected|` must be at most `max(0.05, 4·sqrt(p(1-p)/n))`, both for the event's share of gene molecules and for the alt-allele fraction, with `n` > 0 gene molecules.
- **Verification Command (slurm-hpc):**
  ```bash
  scripts/cluster_run.sh --cpus 16 --mem 32G --time 1:00:00 -- bash -c 'cargo build --release -q && scripts/cluster/h9_event_matrix.sh'
  ```

---

## `H4b` — Out-of-Sample Realism with Frozen Parameters

- **Why:** the v0.2 RNA004 and Kinnex models were fitted on one HG002 run each, and the `H4` "held-out" half is the same run. That is not independent evidence.
- **Hypothesis:** with every model constant frozen at the commit under test, the simulator is as close to *new* real samples (different sample, run, lab, and for one PacBio set, instrument) as the fit sample itself is.
- **Reference sets (`data_manifest.toml`, first 200k reads each, minimap2 exactly as `fit_platforms.sh`):**
  - `ont-drna` RNA004: ONT `HG002_RNA004_PolyA_2` (same sample, other flow cell), ONT `UHRR_RNA004_PolyA_1` (other sample), ENA `ERR13726215` (HEK293T, Mainz), SRA `SRR30786403` (VCaP, other lab).
  - `hifi`: PacBio Kinnex Revio SCRI heart control (other lab and tissue), Kinnex Revio UHRR (`flnc-1`), Iso-Seq Sequel II UHRR (`flnc-1`; other instrument).
  - `sr`: Geuvadis `ERR188428`, `ERR188454`, `ERR204916` (nf-core rnasplice chrX subsets), all re-aligned with the same STAR command as the fit sample `ERR188383`.
- **Noise floor:** the real-vs-real distance `d(fit, new)` between the fit sample (held-out half for long reads) and each new sample, computed by the same `realism` extractor with the new sample as reference.
- **Quantitative gate (per metric, per new sample):** pass if `d(sim, new) <= max(threshold, d(fit, new))` for every component (`D_KS` and `W_1/IQR` against 0.10, `JSD` against 0.02 bits). A metric is flagged **overfit** if `d(sim, fit)` passes the `H4` threshold but `d(sim, new)` fails this gate on at least half of the new samples.
- **Verification Command (slurm-hpc):**
  ```bash
  GIT_SHA=$(git rev-parse --short HEAD) sbatch -p short -c 16 --mem 48G -t 4:00:00 scripts/cluster/h4_validate.sh
  python3 -I scripts/cluster/h4b_table.py results/raw > results/raw/H4b_tables.md
  # model changes are adopted only if they win leave-one-out over the independent runs:
  sbatch -p short -c 16 --mem 48G -t 4:00:00 scripts/cluster/h4b_loo.sh
  python3 -I scripts/cluster/h4b_loo_table.py results/raw > results/raw/H4b_loo_table.md
  ```

---

## `H4d` — `sr` Structural Realism by Mechanism (pre-registered 2026-11-12, before any H4d run)

- **Why:** after H4b (`7226ef8`) the `sr` model still misses all four Geuvadis chrX subsets on first/last-cycle quality, TLEN, indel length, spliced fraction and junction motif, while the four runs agree with each other. A pooled refit of the indel-length law already lost LOO (H4b) and is not repeated.
- **Diagnosis (on the H4b data, before any H4d simulation):**
  - Quality: real per-cycle distributions change *shape*, not just location: HiSeq cycles 1-3 top out at Q34, cycles 4+ at Q37, later ones at Q41, and the last cycles carry Q2 tails. The current model shifts one shared marginal by a cycle offset, which turns a lower early mean into a heavy low tail (15% < Q20 at cycle 1 against 1% real).
  - Indels: 60-70% of real indels sit in homopolymers of 6+ bp, at the same sites in all four individuals, with a per-crossing rate that rises from ~0.4% at 6 bp to ~20% at 11 bp in every run. That is polymerase slippage, not germline variation. The simulator has a flat 3x ramp capped at 6 bp and produces almost none; its indel mix is one synthetic 1 bp germline deletion that landed in the most-expressed transcript (101 of 130 events).
  - Spliced fraction, junction motif, TLEN tail: the random expression draw gives 22% of reads to the single-exon pseudogene `AL590763.5` (whose annotated GG-AT gap is the "other" motif), while the real runs are dominated by `TMSB4X`, `PGK1`, `RPS4X`, `RPL10`. Within shared genes the per-gene spliced fraction agrees. The real TLEN tail is mostly mates with an annotated intron between them (14-16% of unspliced pairs, 3% simulated); the non-intronic tail agrees. Soft clipping already passes (H4b update).
- **Changes under test:**
  - **C1** (model): `sr` quality uses one marginal quantile table per cycle anchor `k/20` with the existing AR(1) copula (no offset).
  - **C2** (model): `sr` homopolymer runs of 6-12 bp get indels with per-crossing probability `logistic(a + b L)` and a fitted insertion share; shorter runs keep the current ramp; length law unchanged.
  - **C3** (harness, not a model default): `--expression-tsv` with gene TPMs counted on the training runs.
  - **Amendment (2026-11-12, after a local smoke run and before any H4d LOO result):** `sr` reads gained or lost a base per indel, so C2's extra indels would break the fixed 75-cycle `read_length_bp`. Part of C2: Illumina mates are now fixed-cycle (indels shift the read along the template; a too-short insert reads into adapter). The first LOO submission was cancelled during its build.
  - **Amendment 2 (2026-11-12, after the `205b330` LOO, before any C4 run):** **C4** (model): `sr` substitutions for Q2 and Q3-Q10 bases are drawn at the per-base mismatch rate measured on aligned bases of the training runs (germline sites with >= 2 mismatching reads and >= 20% of covering reads excluded), not at Phred `p` (Q2 = 0.63; measured 0.09-0.17). Gate: `mismatches_per_read` passes the H4b gate on 4/4 held-out runs in `model` and `full`, and no metric loses a passing cell or gets worse in mean distance by more than 0.01 `D_KS` / 0.002 `JSD` compared with the `205b330` LOO. Same harness, seeds and output layout (new output dir).
- **LOO design:** for each held-out run, C1/C2 constants and the C3 table are fitted on the other three runs only (`scripts/cluster/h4d_sr.py`). Arms: `base` (`1d1edb3`, random expression), `expr` (`base` + C3), `model` (C1+C2, random expression), `full` (C1+C2+C3). 4000 pairs, `--read-len 75 --frag-mean 185 --frag-sd 90`, seeds 42/43/44 (distances averaged). Floor = mean real-vs-real distance of the three training runs to the held-out run.
- **Quantitative gates (a change is accepted only if it passes its gate):**
  1. **C1:** on `quality_first_10pct_cycles` and `quality_last_10pct_cycles`, `model` has lower `D_KS` than `base` on >= 3/4 folds and lower mean `D_KS` and `W_1/IQR`; mean `D_KS` of `quality_r1`/`quality_r2` is not worse by more than 0.01.
  2. **C2:** on `indel_length_class`, `full` has lower `JSD` than `expr` on >= 3/4 folds and a lower mean.
  3. **C3:** on `spliced_read`, `junction_motif` and `unspliced_tlen_bp`, `expr` beats `base` (first component) on >= 3/4 folds each. Accepted as the recommended `sr` validation harness, not as a default.
  4. Reported, not gated: H4b-gate pass counts per metric and arm over the four folds.
- **Verification Command (slurm-hpc):**
  ```bash
  sbatch -p short -c 8 --mem 16G -t 3:00:00 --exclude=hpc-node scripts/cluster/h4d_loo.sh
  python3 -I scripts/cluster/h4d_table.py $SCRATCH/h4d_sr/raw > results/raw/H4d_table.md
  ```

---

## `H10` — Head-to-Head vs Established Aligners on Ground Truth

- **Hypothesis:** on identical pulsar-sim truth (GRCh38 + GENCODE v46 + GIAB HG002, seed 42), PULSAR `0.17.0` matches established tools run in their documented RNA-seq mode with matched threads (16): STAR 2.7.11b (GTF sjdb index, per-sample `--twopassMode Basic`), HISAT2 2.2.1 (`--ss`/`--exon` index), subjunc 2.1.1 and Salmon 1.10.3 (decoy-aware, gene-level) for short reads; minimap2 2.31 (`splice -uf -k14` dRNA, `splice` cDNA, `splice:hq -uf` HiFi, all with GENCODE `--junc-bed`) for long reads. Fix branches `fix/variant-created-junctions` (`8302536`) and `fix/long-short-reads` (`f5ab8a7`) are benchmarked alongside `main` (`5707f5d`).
- **Data:** 200k reads/pairs per platform (SR PE 2x150 dUTP, SR SE, SR PE 2x250, ONT dRNA RNA004, ONT cDNA, HiFi), plus H7 cohort `CTRL_01`, `CASE_01..04` (10M pairs each).
- **Quantitative Gates (declared before any H10 number was seen; PULSAR = `main` unless stated):**
  1. **SR mapping:** PULSAR `mapping_f1` >= best competitor - 0.01 on `sr_pe`, `sr_se` and every H7 sample.
  2. **Long-read mapping:** PULSAR `mapping_f1` >= minimap2 - 0.02 on `ont_drna`, `ont_cdna`, `hifi`.
  3. **Variant-created junctions:** pooled fragment recall of the variant-created pseudoexon junctions in `CASE_01..04` >= best competitor (reported for `main` and `fix/variant-created-junctions`).
  4. **Gene counts:** median Pearson log1p of PULSAR `--out-counts` vs `truth_counts` over the 5 H7 samples >= best competitor (featureCounts on each BAM, Salmon) - 0.01.
  5. **Indels:** PULSAR `cigar_indel_recall` >= best competitor - 0.02 on `sr_pe` and H7 `CTRL_01`; >15 bp recall reported, not gated.
  6. **Cost:** PULSAR wall time and peak RSS <= STAR's on every H7 sample (10M pairs, 16 threads).
  7. **2x250:** `fix/long-short-reads` completes `sr_pe250` with `mapping_f1` >= best competitor - 0.01.
- **Verification Command (slurm-hpc):**
  ```bash
  # copy competitor_bench.sh, h10_tools.py, h8_indel_diag.py to $SCRATCH/competitor_bench/scripts first
  $SCRATCH/competitor_bench/scripts/competitor_bench.sh submit
  ```

## `H7b` — Rare-Disease Cohort at Observable Depth (pre-registered 2026-11-12, before any H7b run)

- **Rationale:** in H7, two of the four injected pseudoexons (CASE_03, CASE_04) had only one truth read on the variant-created junction at 10M fragments. No aligner recovered them (H10), so H7 mixes sequencing-depth limits with tool performance. H7b keeps every H7 setting but selects pseudoexon genes with baseline TPM >= 150, so each created junction carries tens of truth reads.
- **Design:** identical to H7: 24 samples, 4 cases, 10M fragments, GRCh38 + GENCODE v46 + HG002, NB cohort with outliers; no VCF given to PULSAR, run with `--primary-only --low-mem`.
  - Gene choice: `pick_event_genes.py <gtf> <truth_de.tsv> 4 150 43`, i.e. min TPM 150 and seed 43, which picks new genes, not the H7 ones.
  - Pseudoexon placement: 90 bp in the longest intron of at least 3 kb; donor-gain model; psi 0.5; NMD escape 0.3.
- **Quantitative Gates (same as H7):**
  1. Per-sample annotated-junction recall >= 0.95, and split-count Pearson(log1p) >= 0.95.
  2. Novel pseudoexon junction recall >= 0.8.
  3. `discover_deep_intronic.py` pseudoexon recall >= 0.75 with precision >= 0.5.

  Comparators on the same reads: STAR and HISAT2, aligned exactly as in H10, with created-junction read recall reported.
- **Verification Command (slurm-hpc):**
  ```bash
  python3 -I scripts/cluster/pick_event_genes.py gencode.v46.gtf <1M-run>/truth_de.tsv 4 150 43 > events_cases_h7b.toml
  H7_OUT=<scratch>/h7b H7_PULSAR=<build> H7_ANALYSES=<analyses> sbatch scripts/cluster/h7_cohort_benchmark.sh events_cases_h7b.toml 24 4 10000000
  ```

## `H4c` — RNA004 Read Structure: Edge Quality, Per-Read Error Scale, Length-Dependent Truncation (pre-registered 2026-11-12, before any H4c LOO run)

- **Why:** H4b found the RNA004 misfit structural, not overfit: `quality_last_10pct_cycles` 0/4, `read_length_bp` 0/4, and per-read mismatch/indel shape outside the floor on the in-lab runs. Diagnostics on the real same-lab runs (`scripts/cluster/h4c_diag.py`, `h4c_cov.py`, run before this entry; numbers in `results/H4c_rna004.md`) show three structures the simulator lacks:
  1. Quality has absolute-position edge effects: about Q10 over the last ~8 bases (largely the soft-clipped 3' end) rising to Q25 by ~35 bases from the end, and Q6 -> Q22 over the first ~15 bases. The simulator uses relative-cycle offsets only and a flat Q20 on its poly(A) clip.
  2. Per-read indel rates are narrower than mismatch rates (inter-quartile log spread ~0.5 vs ~0.75 in real reads; simulated indels ~0.93 because one shared log-normal scale, sigma 0.75, drives both). Read-mean quality correlates with errors (Spearman -0.29 mismatches, -0.37 indels); simulated 0. The remaining per-read `W_1` gap sits in the top ~5% of reads, whose tail differs between runs (a two-component mixture fitted on rep2 + UHRR did not transfer to rep1 in a Monte Carlo on real read lengths, `W_1/IQR` 0.262 vs 0.267), so no tail model is proposed.
  3. Truncation depends on transcript length (reads of < 1 kb transcripts are ~full length, > 4 kb transcripts median coverage 0.4-0.5); the simulator's truncation fraction is length-independent.
- **Changes (each a separate commit, tested in this order, each against its parent):**
  - `C2` edge quality: 40 absolute head and tail latent offsets added to the RNA004 copula (relative offsets refitted on interior cycles), and the quality track spans the whole emitted read including the poly(A) soft clip. Target: `quality_last_10pct_cycles`; guard: `quality_r1`, `quality_first_10pct_cycles`.
  - `C3b` per-read error scales: separate per-read log-normal SDs for substitutions and for indels, driven by one shared latent. Each SD is fitted by Monte Carlo on the training runs' per-read counts (`h4c_err_fit.py`: Poisson counts at the pooled rate on the real aligned lengths, grid 0.20-0.90, minimising `D_KS + W_1/IQR`). The pooled fit gives 0.70 (mismatches; current 0.75) and 0.45 (indels; current 0.75). Target: `indel_rate_per_read`, `mismatch_rate_per_read`.
  - `C3a` (the H4b proposal) quality coupling: the shared latent = `rho * u + sqrt(1 - rho^2) * e`, `u` the quality read effect; `rho` from the real covariance of the per-read log mismatch rate with the read-mean latent quality residual. Target: as `C3b`. Prediction: coupling alone cannot move the marginal per-read distributions (the marginal of the scale is unchanged), so it is expected to pass only the no-harm part of the gate.
  - `C1` survival truncation: read span = `min(available, X)` nt from the 3' end, `X ~ LogNormal(mu, sigma)` matched to the Kaplan-Meier estimate of real transcript-assigned reads (`h4c_cov.py --km`). Target: `read_length_bp`. Prediction (Monte Carlo on the simulator's own transcript mix, made before this entry): `D_KS` gets *worse* (0.18 -> 0.21), because the default expression baseline over-samples short transcripts (assigned transcript median 1.06 kb simulated vs 1.46 kb real), which the current length-independent truncation partly hides. Tested anyway, because it is the physically measured law.
- **Fitting (no held-out data):** every constant is fitted on the training runs only: per fold, the two runs other than the held-out one (HG002 rep1 fit half, HG002 rep2, UHRR; 5000 reads each for the quality copula, equal weight). Defaults are the pooled three-run fit.
- **LOO gate (per change, vs its parent, held-out rep1 / rep2 / UHRR, seed 42, `realism` as H4b):** accept if, on the mean over the 3 folds, the target metric improves in both `D_KS` and `W_1/IQR` (for `C3b`/`C3a`: in at least one target metric in both components, and the other target not worse by > 0.01 in either), no single fold worsens a target metric by > 0.02 `D_KS`, and no other `ont-drna` metric's 3-fold mean worsens by > 0.02 (`D_KS` or `W_1/IQR`) or > 0.002 bits `JSD`. Otherwise the change is rejected and reverted. The H4b floor verdict (`d(sim, held-out) <= max(threshold, mean real-vs-real floor)`) is reported, not gated. Diagnostic Spearman correlations (`h4c_diag.py`) are reported, not gated.
- **Verification Command (slurm-hpc):**
  ```bash
  sbatch -p short --exclude=hpc-node -c 16 --mem 48G -t 4:00:00 scripts/cluster/h4c_loo.sh        # fits
  VARIANTS="base=<sha> c2=<sha> c3b=<sha> c3a=<sha> c1=<sha>" sbatch ... scripts/cluster/h4c_loo.sh  # LOO
  python3 -I scripts/cluster/h4c_loo_table.py <raw> results/raw > results/raw/H4c_loo_table.md
  ```

## `H7c` — 100-Sample Rare-Disease Cohort: Every Event Kind Across the Expression Range (pre-registered 2026-11-13, before any H7c run)

- **Why:** H7/H7b tested 4 donor-gain pseudoexons and PTCs in 24 samples. A diagnostic cohort sees many event kinds at every expression level, so we want to know which kinds the PULSAR + pulsar-analyses chain recovers, and from how many truth reads on.
- **Design:** 100 samples (85 controls, 15 cases), stranded 2x150 (dUTP), 10M fragments, GRCh38 + GENCODE v46 + GIAB HG002, seed 42. H7 NB design (3 latent factors, 2 batches, t5 residuals, 1e-3 expression outliers at |z| = 3, 1e-3 splicing outliers) with `de_fraction = 0` (no case/control DE, so case groups do not look like outliers).
  - **Private case events** (`h7c_pick_events.py <gtf> <H7b truth_de.tsv> GRCh38.fa 15 47 3-10,10-30,30-100,100-300,300-600,600-inf`): 12 kinds x 6 baseline-TPM bins = 72 events, each in its own protein-coding gene (Ensembl canonical, autosomal), dealt round robin to the 15 cases. Kinds: donor-gain pseudoexon (het, psi 0.5, NMD escape 0.3), acceptor-gain pseudoexon (canonical donor on the reference, acceptor created by one SNV), homozygous pseudoexon (psi 0.5 on both haplotypes; variant on both, fixed in `dc687cd`), exon skip (middle exon, psi_H1 0.6), intron retention (300 bp - 3 kb intron, psi_H1 0.5), A5SS / A3SS (site moved 4-40 bp onto a canonical motif, psi_H1 0.6), PTC with incomplete NMD (H2, escape 0.3), monoallelic (H2 silenced), allelic imbalance (H1 AAF 0.8), DoG readthrough (fraction 0.2, 10 kb decay, no gene within 30 kb downstream), readthrough chimera (fraction 0.1 into the nearest same-strand multi-exon gene within 100 kb). Expression outliers come from the cohort model (injected in every sample).
  - **PULSAR** (`main` `bb780c0`, built in scratch) run as pulsar-analyses does (no VCF, `--primary-only --low-mem`, the H7 index), adding `--out-ir --out-dog`; cases are run a second time with `--vcf HG002` for ASE (an oracle genotype, reported as such). pulsar-analyses `master` `ca92ce6`, H7 config.
  - **Callers** (`h7c_events.py`; fixed here): (a) pseudoexons: `DeepIntronic_Pseudoexon` in the carrier, both ends within 10 bp; (b) FRASER-style junction caller on `--out-fraser` intron Jaccard: junctions with >= 3 split reads in some sample, absent = 0, call |delta| >= 0.1 and |z| >= 3 vs the cohort median (SD = max(1.4826 MAD, 0.05)), up-calls need >= 3 split reads, down-calls a denominator >= 10; an event is found if one of its novel junctions is called in the carrier; (c) IR / DoG: log2((mean depth + 0.1) / (gene CPM + 0.1)) per `--out-ir` intron / `--out-dog` region, call delta >= 1 and z >= 3 (SD floor 0.25) with carrier depth >= 1; (d) ASE: `ase_padj_fdr < 0.05` on the event gene in the `--vcf` run; (e) expression outliers: log2(CPM + 1) of genes with median count >= 10, top 5 principal components removed, robust z, two-sided normal p, per-sample BH FDR < 0.05. The same expression caller is run on the truth counts as a ceiling.
  - **Amendment (2026-11-13, after the first H11 score, `results/H11_expr_calibration.md`):** caller (e) was miscalibrated (N(0,1) on a 16-sample MAD z after in-sample PCA: ~700 calls per sample on null genes). Replaced by a leave-one-out deleted-residual t (mean + top 5 PCs fitted on the other samples, limma-trend moderated gene variance), p from one Student-t fitted to all t of the cohort, per-sample BH < 0.05; average precision of |t| over all injected outliers is reported next to recall/precision. Gate 7 is unchanged.
  - **Primary method per kind:** pseudoexons (a); exon skip, A5SS, A3SS, chimera (b); IR and DoG (c); monoallelic, allelic imbalance, PTC (d). pulsar-analyses `Aberrant_ExonSkip` (+-2 bp on the skip junction) is reported, not gated.
  - **Truth support per event:** pseudoexon = truth reads on its weaker novel junction; other junction kinds = truth reads on its novel junctions; IR / DoG = event molecules; ASE kinds = truth reads over heterozygous SNPs of the gene (`truth_ase.tsv`). **Observable** = support >= 5 (pseudoexon; the screen needs 3 split reads), >= 10 (junction kinds), >= 50 molecules (IR / DoG), >= 20 het-SNP reads (ASE).
- **Quantitative Gates:**
  1. Per-sample annotated-junction recall >= 0.95 and split-count Pearson(log1p) >= 0.95, median and minimum over 100 samples (H7).
  2. Gene-count Pearson(log1p) median >= 0.95 (H7/H7b observed 0.953-0.958).
  3. Pseudoexons (3 subtypes pooled): screen recall >= 0.75 over observable events and precision >= 0.5 (H7). Per subtype reported.
  4. Junction-level events (exon skip, A5SS, A3SS, chimera pooled): junction-caller recall >= 0.8 over observable events (H7b: PULSAR junction recall 0.985 and >= 0.67 of created-junction reads, so >= 10-read junctions should be callable); each of these kinds with >= 3 observable events >= 0.6 (small n). Junction-caller precision (calls on a gene with a truth splicing outlier or private event in that sample) >= 0.5.
  5. IR and DoG (exploratory, no prior PULSAR data): recall >= 0.5 each over observable events.
  6. ASE: monoallelic recall >= 0.8, allelic imbalance and PTC recall >= 0.5 each over observable events; ASE call precision against `truth_ase.tsv` skewed genes (or private events) >= 0.8.
  7. Expression outliers: PULSAR-count recall (all injected) >= truth-count recall - 0.05 and precision >= truth-count precision - 0.05 (the caller's own ceiling).
  8. Created-junction reads (H10 gate 3, H7b table) on all 15 cases: PULSAR pooled read recall on pseudoexon junctions >= best of STAR 2-pass / HISAT2 (H10 commands and indexes). Other kinds reported.
  Recall as a function of truth support (bins 0, 5, 10, 30, 100, 300) is reported, not gated.
- **Verification Command (slurm-hpc):**
  ```bash
  python3 -I scripts/cluster/h7c_pick_events.py gencode.v46.gtf <h7b>/sim/cohort/truth_de.tsv GRCh38.fa 15 47 3-10,10-30,30-100,100-300,300-600,600-inf > $R/events_h7c.toml
  H7C_PULSAR=<bb780c0 build> H7C_TAG=main_bb780c0 scripts/cluster/h7c_submit.sh h7c
  # re-score another PULSAR build on the same reads:
  H7C_NO_SIM=1 H7C_NO_CMP=1 H7C_PULSAR=<bin> H7C_TAG=<label> scripts/cluster/h7c_submit.sh h7c
  ```

## `H11` — Other Library Types: SE 1x100, Unstranded 2x100, 2x250, ONT dRNA (RNA004, RNA002), ONT cDNA, HiFi (pre-registered 2026-11-13, before any H11 run)

- **Design:** one 16-sample cohort (12 controls, 4 cases) per library type, H7c design and seed 42; 10M fragments (short) or 1M reads (long). Cases carry the 12 H7c kinds once each, genes with baseline TPM 100-600 (`h7c_pick_events.py ... 4 48 100-600`), 3 per case. Simulator flags: `--single --read-len 100`; `--strandedness unstranded --read-len 100`; `--read-len 250 --frag-mean 500 --frag-sd 80`; `--mode ont-drna` (RNA004), `--mode ont-drna --drna-chemistry rna002`, `--mode ont-cdna`, `--mode hifi`. PULSAR as in H7c (short reads: all count tracks; long reads: `--preset <mode> --long`, BAM only, because PULSAR emits count tracks only for `--pair/--single`), for CTRL_01 and the cases. Comparators on CTRL_01 and the cases: STAR 2-pass + HISAT2 (short), minimap2 with the H10 presets (long).
- **Quantitative Gates:**
  1. Short-read types: per-sample annotated-junction recall >= 0.95 and split Pearson >= 0.95 (median of 16); PULSAR `mapping_f1` >= best of STAR / HISAT2 - 0.01 on CTRL_01 and CASE_01 (H10 gates 1 and 7).
  2. Long-read types: PULSAR `mapping_f1` >= minimap2 - 0.02 on CTRL_01 and CASE_01 (H10 gate 2). Junction F1 reported.
  3. Short-read types: events found by their H7c primary method, pooled over the observable events of the 3 types, recall >= 0.75. Long reads: pooled novel-junction read recall of PULSAR vs minimap2 reported (no PULSAR caller exists for long reads).
- **Verification Command (slurm-hpc):**
  ```bash
  python3 -I scripts/cluster/h7c_pick_events.py gencode.v46.gtf <h7b>/sim/cohort/truth_de.tsv GRCh38.fa 4 48 100-600 > $R/events_h11.toml
  H7C_PULSAR=<bb780c0 build> H7C_TAG=main_bb780c0 scripts/cluster/h7c_submit.sh h11_se100 h11_pe100u h11_pe250 h11_ont_drna h11_ont_drna002 h11_ont_cdna h11_hifi
  ```

## `H12` — Expression Count Model Fitted to Real Data, OUTRIDER-Style Truth, Calibrated Outlier Callers (amendment 2026-11-13, after the H11 expression diagnosis)

- **Why:** H11 expression precision was 2-3 % (`results/H11_expr_calibration.md`): the caller was miscalibrated, and the H7 design (Student-t5 residuals clipped at |t| = 8, hand-set NB trend, |z| = 3 of the *total* cohort SD) made injected outliers indistinguishable from its own null.
- **Model change (pulsar-sim `fix/expr-benchmark`):** Gamma-Poisson (NB) default, `alpha_g = (a0 + a1 / mu_g^p) exp(N(0, scatter^2) + hv_shift Bernoulli(hv_frac))`; 20 latent factors with geometric loading decay and a log-normal per-gene confounder sensitivity; sex covariate; batch effects absorbed by the latent factors (`batch_sd = 0` unless set). Parameters fitted to GTEx v8 EBV-transformed lymphocytes (fit half, 87 of 174 samples, seed 42) by the simulated method of moments (`scripts/fit_expression.py`). t5 kept as a stress test, truncated by redrawing. Outliers: lambda x FC, `|log2 FC|` log-uniform in [0.5, 1) (30 %) or [1, log2 10]; truth `z_resid` on the NB noise at the confounder-adjusted mean; private-event expression effects in `truth_event_expression.tsv`.
- **Gates (set during development, after exploratory counts-only runs; not pre-registered):**
  1. Realism: on held-out GTEx (other LCL half; fibroblasts with LCL noise parameters), KS of the new model below the H7 model on >= 6 of the 10 mean-binned CV^2 / zero-fraction metrics and on the dispersion distribution. Reported per metric, with the real-vs-real floor.
  2. Null calibration (controls-only / no-outlier counts-only cohort, 16 samples): `P(p < a) / a <= 1.5` at a = 1e-2, 1e-3, 1e-4 for the h7c LOO caller and for PULSAR `outrider`; at most 1 call per 4 samples at per-sample BH 0.05.
  3. Precision of both callers >= 0.8 on a 100-sample counts-only cohort; recall reported by `|z_resid|` stratum (not gated).
- **Verification (slurm-hpc):** `sbatch --chdir=<root> scripts/cluster/h12_validate.sh <scripts> <pulsar-sim>`; `sbatch --chdir=<root> scripts/cluster/h12_bench.sh <scripts/cluster> <pulsar-sim> <pulsar fix> <template genes.tsv> <pulsar v0.18.0>`; full H11-style SE 1x100 re-simulation: `H7C_ROOT=<root>/h12 H7C_NO_CMP=1 H7C_TAG=fix_outrider scripts/cluster/h7c_submit.sh h11_se100`.

## `H13` — Cross-Simulator Benchmark: Realism, Features, Speed, and the PULSAR Anti-Overfitting Check (pre-registered 2026-11-13, before any H13 simulation)

- **Why:** every realism number so far (H4–H4d) compares pulsar-sim only with real data, and every PULSAR accuracy number (H10, H11) comes from pulsar-sim truth. Neither says whether pulsar-sim is more realistic than established simulators, nor whether PULSAR's lead is an artefact of being tuned on pulsar-sim reads.
- **Simulators:** short reads Polyester 1.38, RSEM 1.3.3 `rsem-simulate-reads` (model fitted on the training run), ART 2016.06.05 (HS20, on transcripts), Flux Simulator 1.2.1, BEERS2 1.0; long reads Trans-NanoSim 3.2.3 (trained on the training run), PBSIM3 3.0.5 (transcript mode; QSHMM with the training run's accuracy and sub:ins:del ratio for ONT; ERRHMM-SEQUEL 10 passes + ccs for HiFi), IsoSeqSim 0.2 (training-run error rates), SQANTI-SIM 0.3.1 (ONT cDNA on the trained NanoSim model, 500 ISM / 1000 NIC / 1000 NNC hidden from a reduced GTF). pulsar-sim at `v0.2-maturity` `97bb1f9` with its committed models (`pulsar`) and with `learn-profile` on the training BAM (`pulsar_fit`).
- **Platforms and runs (train = what pulsar-sim's committed models were fitted on; test = held out for every simulator):** `sr` Geuvadis 2x75 unstranded, train ERR188383, test ERR188052 (another individual, never used by pulsar-sim), first 2M pairs each; `cdna` SG-NEx PCR cDNA, train Hct116 rep1 run6, test HepG2 rep1 run4; `drna` RNA004, train ONT HG002 rep1, tests ENA ERR13726215 HEK293T (other lab, never fitted) and ONT UHRR (pooled into pulsar-sim's RNA004 defaults, so partly in-sample for pulsar-sim only); `hifi` Kinnex FLNC, train HG002 Revio, test Revio UHRR2024 flnc-1 (never fitted). Long reads: first 100k reads of each run.
- **Abundance (Gemini design review):** one table per platform estimated on the TEST run (Salmon for `sr`, oarfish on minimap2 transcriptome alignments for long reads), fed to every simulator that accepts one, so the comparison measures read-level realism, not cell-type expression differences.
- **Realism:** simulated FASTQs and real runs are aligned with the same command (STAR 2-pass for `sr`, the H10 minimap2 presets for long reads) and compared with `pulsar-sim realism` (H4 metrics) plus `simbench_metrics.py` (exonic/intronic/intergenic class, annotated junction share, junction overhang, read GC, 20-bin gene-body coverage, transcript coverage fraction; JSD). Floor = train-vs-test real distance. A cell passes when `d(sim, test) <= max(threshold, floor)` (H4b gate).
- **Aligner ranking:** each simulator's reads aligned by PULSAR `v0.18.0` (`3ac6396`), STAR 2.7.11b 2-pass, HISAT2 2.2.1 and minimap2 2.31 `splice:sr` (`sr`), or PULSAR and minimap2 H10 presets (long). One scorer for all (`simbench_score.py`): truth from each simulator's own coordinates projected through GENCODE; correct = same chromosome and >= 50% aligned-base overlap with the truth blocks; read and set junction metrics exact.
- **Quantitative Gates:**
  1. Realism: pulsar-sim (`pulsar`) has at least as many cells within the floor as every other simulator on each platform's never-fitted test run.
  2. Speed: pulsar-sim wall time is the lowest of all simulators on every platform at equal read count and 16 offered threads.
  3. Features: pulsar-sim emits ground truth for strictly more of {novel junctions, pseudoexons, intron retention, read-through, ASE from a VCF, DE/outliers, cohorts, >= 3 platforms, genome truth BAM} than any other simulator, each verified by a run.
  4. Anti-overfitting: for every metric (mapping F1, read junction recall, read junction precision, junction-set F1) where PULSAR ranks first on pulsar-sim data, it ranks first on at least half of the other simulators that provide that truth. A metric where PULSAR is first only on pulsar-sim data is a red flag and is investigated.
- **Verification Command (slurm-hpc):**
  ```bash
  B=$SCRATCH/users/$USER/simbench; S=$B/scripts   # copy of scripts/cluster/simbench*
  for s in prep real expr; do SB_SCRIPTS=$S sbatch ... $S/simbench.sh $s; done
  SB_SCRIPTS=$S $S/simbench.sh submit <plat> <sim>      # sim -> norm -> align x aligners -> score, realism
  SB_SCRIPTS=$S $S/simbench.sh table
  ```

## `H14` — Junction-Outlier Caller Threshold: SD Floor Grid vs Beta-Binomial (pre-registered 2026-11-13, before any H14 run)

- **Hypothesis:** the H7c junction caller's SD floor 0.05 at z >= 3 makes the effective minimum ΔJ 0.15 (documented 0.10) for junctions absent in controls; a lower floor or a beta-binomial test recovers events with truth J 0.10-0.15 without unacceptable false calls on simulated controls and on Geuvadis/MAGE (rare-variant enrichment as accuracy proxy).
- **Design, settings, metrics, gates and decision rule:** pre-registered in full in `results/H14_junction_threshold.md` §1 (floor {0.01, 0.02, 0.033, 0.05} x z {2.5, 3, 4} x up-call reads {3, 5}; beta-binomial α {0.05, 0.1} x reads {3, 5}; new 40-sample `jcal` simulation with 96 junction events; H11/H7c/H7b re-scored; Geuvadis 464 + MAGE 779 runs with 1000G 30x rare variants).
- **Verification Command (slurm-hpc):**
  ```bash
  python3 -I scripts/cluster/h14_jcal.py                                   # selftest of the threshold logic
  sbatch --array=1-<n> scripts/cluster/h14_sim.sh <list: setup align out> <code dir>
  sbatch --array=1-22 scripts/cluster/h14_fetch_1kgp.sh <out> <individuals.txt> <genes_merged.bed>
  python3 -I scripts/cluster/h14_real.py <samples.tsv> <align_dir> <rare_dir> <dbscSNV.vcf.gz> <out_prefix> 16
  ```

## `H15` — Simulator Hot Paths: Faster and Leaner With Byte-Identical Output (gates set 2026-11-14, after exploratory profiling, before the measured runs)

- **Hypothesis:** streaming / parallel input parsing, background input hashing, a writer thread overlapped with generation, a concurrent reference copy, lazy short-read trace windows and run-length CIGAR gaps (`perf/sim-hotspots`) cut whole-genome `pulsar-sim` wall time without changing a single output byte.
- **Quantitative Gates:**
  1. sha256 of every output file equal to `v0.2-maturity` (`177381a`) at `--threads 1` and `--threads 8`: `simulate` sr PE / SE, `ont-cdna`, `hifi`, sr and hifi with fusion + poison-exon events, `cohort` (synthetic genome locally; GRCh38 + GENCODE v46 + HG002 on slurm-hpc).
  2. 10M-pair 2x150 sr on GRCh38 + GENCODE v46 + HG002, 16 threads: median wall (3 reps) of perf <= 0.8x base.
  3. Peak RSS of perf <= 1.25x base for sr 10M and hifi 200k at 8 and 16 threads.
- **Reported, not gated:** CPU time, fixed (load + plan + reference/table writing) vs sample wall split via a 1000-read run of the same command.
- **Verification Command:** `scripts/cluster/h15_gate_local.sh <workdir>` (local); on slurm-hpc `sbatch scripts/cluster/h15_build.sh`, then `h15_gate.sh` and `h15_time.sh <sr10m|hifi> <8|16>` (staging in `results/H15_performance.md`).
- **Result (2026-11-14):** all gates pass: 26/26 comparisons byte-identical; sr 10M 2.33x faster at 16 threads (2.59x at 8), hifi 2.3-2.5x; peak RSS 0.71-0.78x. Details: `results/H15_performance.md`.

## `H16` — Per-Sample Cohort Genotypes: 1000G Haplotypes, GTEx eQTL aFC and sQTL Effects vs Real Geuvadis (pre-registered 2026-11-13, before any H16 simulation, alignment or metric)

- **Hypothesis:** giving each cohort sample its own phased 1000G haplotypes plus genotype-driven cis-eQTL (aFC model, Mohammadi et al. 2017) and sQTL effects makes simulated controls match real LCL RNA-seq of the same individuals in heterozygous-site ASE and eQTL effects, and gives outlier callers a genotype-driven false-call background closer to real than the shared-genotype model.
- **Code:** pulsar-sim `feat/cohort-genotypes` `a9b989f` (`genotype_vcf`, `genotype_samples`, `qtl_tsv`). PULSAR `fix/outrider-calibration` `d6cfcab` for every alignment (`--primary-only --low-mem`, as pulsar-analyses) and for `pulsar outrider`; junction caller `h14_jcal.CHOSEN` (`bb_a0.05_m3`).
- **Individuals (no fitting on them):** 80 Geuvadis individuals in the 1000G 30x NYGC panel (61 EUR, 19 YRI), drawn with seed 16 (`scripts/cluster/h16_prep.py`). The other 371 Geuvadis individuals (fit set) are used only for the baseline TPM (mean PULSAR TPM of the full-depth pulsar-analyses run). NB noise parameters are the H12 GTEx fit; QTL effects come from GTEx v8 LCL (other donors). Nothing is tuned on the 80.
- **QTLs:** GTEx v8 *Cells - EBV-transformed lymphocytes* eGenes q <= 0.05 with uncapped `log2_aFC` (4,742) and sGenes q <= 0.05 whose intron is an intron of some but not all GENCODE v46 transcripts (1,704); sQTL |ΔΨ| per alt allele drawn 80 % U(0.05, 0.2) / 20 % U(0.2, 0.5) with the GTEx slope sign (GTEx sQTL slopes are on normalised ratios, no open ΔΨ table).
- **Arms (each 80 samples, null cohorts: no injected expression / splicing outliers, no DE):** *real* = first 6M read pairs of each individual's Geuvadis run (ENA ERP001942); *sim-G* = `pulsar-sim cohort` with the panel subset (the 80 individuals, GENCODE exons + QTL lead variants, SNVs/indels) as `genotype_vcf`; *sim-S* = same design, one shared HG002 genotype (`--vcf`, as H7c). Both: GRCh38 + GENCODE v46, `--expression-tsv` fit-set TPM, depth 5M molecules, `--read-len 75 --frag-mean 185 --frag-sd 90 --strandedness unstranded` (H13 Geuvadis setting), seed 42, `--mode sr` defaults.
- **Metrics and gates:**
  1. Unset keys are a no-op: sha256 of every output of a 2-sample GRCh38 read cohort and a 20-sample counts-only GRCh38 cohort identical between `4a7bca7` and `a9b989f`.
  2. Heterozygous expressed SNVs per sample (panel het SNVs with >= 10 reads, `bcftools mpileup` on the PULSAR BAM): median over individuals of sim-G / real within [0.67, 1.5] and Spearman across individuals >= 0.5.
  3. Reference-allele ratio at het SNVs with >= 20 reads: |median(sim-G) − median(real)| <= 0.02 (KS reported).
  4. ASE concordance: per (individual, gene) phased `log((h1 + 0.5) / (h2 + 0.5))` summed over het SNVs (>= 20 reads in both arms); Spearman sim-G vs real over pairs whose individual is heterozygous at the gene's GTEx lead eQTL >= 0.3 and above the 99th percentile of 200 individual-label permutations (all pairs also reported).
  5. eQTL effect recovery: per eGene `log2 aFC` re-estimated in each arm from PULSAR gene counts (size-factor-normalised, least squares of log(count + 1) under the aFC model over a grid) for eGenes with >= 5 alt carriers, >= 5 reference homozygotes and mean count >= 10: Spearman(sim-G, real) >= 0.5 and |Spearman(sim-S, real)| <= 0.1; Spearman(GTEx, real) and (GTEx, sim-G) reported.
  6. False-outlier background (no outliers injected, so every call is background): calls per sample of `pulsar outrider` and of the H14 junction caller. Gates, for both callers: sim-G mean > sim-S mean, and |log2(sim-G / real)| < |log2(sim-S / real)| on mean calls per sample. Reported: share of sim-G expression calls in eGenes, junction calls in sGenes.
- **Verification (slurm-hpc, `$SCR/geno`):** `scripts/cluster/h16_*.{sh,py}`; summary `results/H16_cohort_genotypes.md`.

## `H17` — Gene Fusions: Chimeric Truth That Real Fusion Callers Recover (pre-registered 2026-11-13, before any H17 whole-genome run)

- **Hypothesis:** `[[event]] kind = "fusion"` produces fusion reads whose per-segment truth records verify, whose panel coordinates match GENCODE v46, that established fusion callers detect like real fusions, and whose split-read / spanning-pair balance matches a real fusion-positive sample.
- **Design:** GRCh38 + GENCODE v46 + HG002 phased VCF, seed 42. Panel A = the 16 two-gene fusions of the Seraseq Fusion RNA Mix v4 technical spreadsheet (MKT-00482; hg19 breakpoints lifted to GRCh38 with the UCSC chain) + BCR-ABL1 e14a2; panel B = 7 further known partner pairs with synthetic intra-exonic / intronic breakpoints (retained intronic sequence). `fraction = 0.5` of the carrier haplotype, haplotype alternating. Platforms: `sr` 2x150 (30 M pairs), `hifi` (2 M reads), `ont-cdna` (2 M reads). Callers (black boxes): STAR 2.7.11b chimeric mode + Arriba 2.5.1 (blacklist only, no known-fusion list), STAR-Fusion 1.15.1 (CTAT GRCh38 GENCODE v44 lib) for `sr`; CTAT-LR-Fusion for long reads; PULSAR v0.18.1 long-read split detector where its API exposes it. Scoring: `pulsar-sim score-fusions`, ±10 bp.
- **Gates:**
  1. *Truth integrity:* every whole-genome run completes (every segment of every fusion read passes the per-read invariant; a failure aborts the run), `samtools quickcheck` passes, truth scored against itself gives recall = precision = 1; default outputs byte-identical without fusion events (sha256 of all outputs, 5 configurations).
  2. *Coordinates:* >= 15 of the 16 lifted Seraseq breakpoint pairs fall exactly on exon boundaries of a GENCODE v46 transcript of the named genes, and every coding fusion is computed `in-frame` from the GTF CDS.
  3. *Detectability:* Arriba recall >= 0.8 on truth fusions with >= 3 junction reads (split + spanning) in `sr`; CTAT-LR-Fusion recall >= 0.8 on truth fusions with >= 3 split reads in `hifi`. Precision is reported, not gated (background ligation chimeras and caller false positives are not truth fusions).
  4. *Realism:* the Arriba split-read / discordant-mate ratio of BCR-ABL1 on real K562 (SG-NEx `K562_Illumina_replicate4_run1`) and on a simulated K562-like sample (matched read length and insert size) agree within a factor of 2.
- **Verification Command (slurm-hpc):**
  ```bash
  python3 -I scripts/cluster/h17_panel.py <gencode.v46.gtf> <lifted.bed> > events.toml   # gate 2 table on stderr
  sbatch scripts/cluster/h17_sim.sh <out> <mode> <reads> events.toml
  sbatch scripts/cluster/h17_arriba.sh <sim_dir|real fastq pair> <out>
  pulsar-sim score-fusions --truth <sim>/truth_fusions.tsv --calls <caller.tsv> --tolerance 10
  ```
- **Result (2026-11-14):** gates 1-3 pass; gate 4 passes only with a quantile-matched insert model (the first, moment-matched estimate fails by 9x). Details: `results/H17_fusions.md`.

## `H18` — Aligner Annotation That Is Not the Truth: Hidden Isoforms and Novelty Classes (pre-registered 2026-11-13, before any H18 run)

- **Why:** until now every aligner got `transcripts.gtf`, the full simulated annotation including event isoforms (README Limits), so "novel" junction recall was only measurable with an external reduced GTF (H13b gap 5, SQANTI-SIM). `aligner_gtf_hide_fraction` (`--aligner-gtf-hide-fraction`) writes `aligner.gtf`: annotated isoforms minus a seeded fraction of multi-exon ones (Bernoulli per transcript id, so every cohort sample hides the same isoforms), never event-derived or unannotated isoforms. Truth: `truth_hidden_transcripts.tsv` and `truth_junction_novelty.tsv` (`annotated` / `novel_in_catalog` = both splice sites are sites of `aligner.gtf` introns / `novel_not_in_catalog`; coordinates, strand-agnostic). Default off: no new files, config TOML unchanged.
- **Design:** `pulsar-sim` (`feat/aligner-gtf-poison`) `simulate`, GRCh38 + GENCODE v46, 2M pairs 2x150 (default `sr` model), `--aligner-gtf-hide-fraction 0.1`, seed 42. Every aligner gets only `aligner.gtf`: PULSAR `0c0b7a1` an index built on it, STAR 2.7.11b 2-pass with it as sjdb (`--sjdbOverhang 149`), HISAT2 2.2.1 a plain GRCh38 index plus its splice sites. Scored by `simbench_score.py` (H13 rules) against `aligner.gtf`, split by novelty class.
- **Quantitative Gates:**
  1. Default outputs byte-identical to `4a7bca7` (sha256 of every file of 4 synthetic runs: `simulate` sr / with events / `hifi`, `cohort` with a private event); with the option on, `--threads 1` and `--threads 4` byte-identical.
  2. Realised hidden fraction of annotated multi-exon transcripts within 4 binomial SE of 0.1.
  3. The scorer's classes (from `aligner.gtf` alone) equal `truth_junction_novelty.tsv` for 100% of truth junctions with reads.
  4. At least 200 truth junctions with reads in each novel class (NIC, NNC), so per-class recall has SE <= 0.035.
- **Reported, not gated:** novel read-junction recall, novel junction-set recall and false novel junctions per class and aligner (H13b gap 5 found STAR / HISAT2 ahead of PULSAR on recall, PULSAR ahead on false novel junctions).
- **Verification Command (slurm-hpc):** `scripts/cluster/annot_bench.sh simA | normA | index <pulsar|star|hisat2> | align <a> | score <a>` (header of the script has the `sbatch` lines).

## `H19` — Poison-Exon Event: Observed Ψ and Gene-Count Reduction on GRCh38 (pre-registered 2026-11-13, before any H19 run)

- **Model:** `kind = "poison_exon"` splices the exon into every annotated isoform whose intron contains it, moving share `Ψ_h` of each onto an inclusion copy; a copy whose first in-frame stop (frame of the isoform's longest ATG ORF) is a new PTC > 55 nt upstream of its last exon junction survives NMD with `r` (`1` with `--nmd-inhibition`). Expected: observed Ψ = `Ψ r / (Ψ r + 1 − Ψ)`, gene molecules scale by `1 − Ψ (1 − r) m_h` (`m_h` = NMD-target share of the gene's isoform weight). Exons that create no NMD-eligible PTC in any isoform are rejected.
- **Design:** preset `presets/poison_exon_scn1a.toml` (SCN1A 20N, chr2:166007230-166007293, Ψ_H1 0.4, Ψ_H2 0.1, r 0.2) and a Ψ = 0 copy as baseline; GRCh38 + GENCODE v46, 4M pairs 2x150, SCN1A set to 2000 TPM on the H18 baseline draw, `--pre-mrna 0 --splice-noise 0` (pre-mRNA / noise molecules count toward the gene but not the event isoforms), seed 42. PULSAR `0c0b7a1` (full GENCODE v46 index) on both runs: `--out-fraser`, `--out-counts`.
- **Quantitative Gates:**
  1. Unit tests: Ψ / gene-scale arithmetic, PTC detection on both strands, rejection of in-frame / exonic exons, and a streamed two-gene run where observed share and gene-count ratio match the model (`cargo test`).
  2. The preset applies (`nmd_targets >= 1`).
  3. Observed share of SCN1A molecules from inclusion copies within the 99% binomial CI of `expected_obs_share`; per haplotype, Ψ among the target isoform families (copies / (copies + parents), `truth_reads.tsv`) within the 99% binomial CI of `psi_obs_h`.
  4. Per haplotype, SCN1A molecules Ψ-run / baseline within the 99% CI (Poisson, log-ratio) of `gene_scale_h`.
  5. PULSAR FRASER-style counts show the event: reads on each 20N junction within 10% of truth `read_count`, and 20N inclusion (mean of the two 20N junctions / (that + skip junction)) higher in the Ψ run than the baseline with non-overlapping 99% binomial CIs; PULSAR SCN1A gene-count ratio within the 99% CI of the truth ratio.
- **Verification Command (slurm-hpc):** `scripts/cluster/annot_bench.sh simB 0|1`, `alignB 0|1`, then `python3 -I scripts/cluster/annot_poison_check.py $SCR/annot`.

## `H20` — Short-Read Library-Prep Artefacts vs Held-Out Geuvadis (pre-registered 2026-11-14, before any H20 fit simulation or held-out metric)

- **Hypothesis:** the opt-in `[libprep]` model (`--libprep`; `feat/libprep` `0ddd42c`) — random-hexamer read-start weights (Hansen et al. 2010), an alpine-style fragment GC curve (Love et al. 2016), branching-process PCR families — fitted on four Geuvadis individuals makes simulated 2x75 reads match four *other* individuals on read-start composition, fragment GC curve and duplicate structure better than the default model, within the real-vs-real spread. Bug fix in the same commit: a PCR duplicate copies its original's fragment (start, length, strand) instead of taking `frag_len_mean`.
- **Data (no new download):** the H16 PULSAR alignments (first 6M pairs per ENA run, ERP001942; GRCh38 + GENCODE v46). 8 of the 80 H16 individuals drawn with `random.Random(20).sample(sorted(ids), 8)`: **train** HG00285, HG00380, HG00180, NA12399; **held-out** NA20758, HG00315, HG00123, NA19117. Only the train BAMs were read before this entry (exploration: start composition, GC curve, duplicate stats of the train runs).
- **Metrics** (`scripts/cluster/h20_libprep.py stats` / `compare`, on PULSAR `--primary-only` BAMs for real and evaluated sims):
  - `start_maxabs`: max over mates, read positions 1-12 and bases of |p_sim − p_real| (base composition in read orientation).
  - `gc_rms_log2` / `gc_r`: fragment GC curve = observed / expected fragment share per 5% GC bin (proper unspliced pairs inside one merged exon >= 1 kb; expected = same length placed uniformly in the same exon); RMS of the log2 difference and Pearson r of the log2 curves over bins with >= 1% expected share in both.
  - `dup_frac_abs`, `lib_size_log2`, `set_size_jsd`: proper pairs keyed by (chrom, unclipped leftmost start, TLEN, orientation); duplicate fraction, Picard Lander-Waterman library size (|log2 ratio|), JSD (bits) of the share of pairs in sets of size 1, 2, 3, 4, 5-8, 9-16, 17+.
- **Fit (train only, frozen before the evaluation):** (F1) start weights = mean train composition / mean train positions 31-60 composition per mate; GC curve = mean train curve (max 1). (F2) two iterative-proportional-fitting steps: simulate 2M pairs (truth BAM, seeds 201, 202), multiply weights by train / sim. (F3) PCR `pcr_cycles = 15`, `pcr_efficiency = 0.9` (protocol values, not fitted); `pcr_library_size` from the grid {1e7, 2e7, 4e7, 8e7, 1.6e8} (6M pairs, F2 biases, truth BAM, seed 301), log-linear interpolation of duplicate fraction to the train mean; PCR off if the grid's largest library already exceeds it. `frag_gc_sample_sd = 0` in the evaluation. Result committed as `presets/libprep_geuvadis.toml`.
- **Evaluation:** arms `base` (no `[libprep]`) and `libprep` (preset), 4 replicates each (seeds 42-45, sample ids distinct), 6M pairs, `--read-len 75 --frag-mean 185 --frag-sd 90 --strandedness unstranded --expression-tsv` H16 fit-set TPM, PULSAR as H16. `d(arm, j)` = mean over replicates of the distance to held-out individual j; floor_j = mean distance of the four train runs to j.
- **Quantitative gates:**
  1. Unset `[libprep]` is a no-op: sha256 of every output equal to `v0.2-maturity` `2dd3575` for sr PE / SE, ont-cdna, hifi, sr and hifi with events, cohort, at `--threads 1` and `8` (`h15_gate_local.sh`); with `[libprep]` set, `--threads 1` = `--threads 8`.
  2. Bug fix: unit test — every duplicate has its original's transcript and both mate positions.
  3. Start: `libprep` `start_maxabs` <= max(0.03, floor_j) on >= 3/4 held-out, and below `base` on 4/4.
  4. GC curve: `libprep` `gc_rms_log2` <= max(0.15, floor_j) on >= 3/4 held-out and below `base` on >= 3/4; Pearson r between the mean `libprep` curve and the mean held-out curve >= 0.8.
  5. Duplicates: on >= 3/4 held-out each, `dup_frac_abs` <= max(0.03, floor_j), `lib_size_log2` <= max(0.5, floor_j) and `set_size_jsd` <= max(0.01, floor_j).
- **Reported, not gated:** `base` vs `libprep` per metric, TLEN median, simulation wall time.
- **Verification (slurm-hpc, `$SCR/libprep`):** `scripts/cluster/h20_run.sh` (`build | regions | real <id> | sim <label> <seed> <pairs> <toml|none> truth|align`), `h20_libprep.py fit | compare`; summary `results/H20_library_prep.md`.
- **Result (2026-11-14):** 3/5 gates pass (1, 2, 4). Gate 3 fails (start composition 3.2x closer than `base` on 4/4, but within max(0.03, floor) on 1/4); gate 5 fails on the duplicate-set size shape (fraction and library size pass 4/4). Details: `results/H20_library_prep.md`.

## `H20b` — Duplicate-Set Size Tail: Per-Molecule PCR Efficiency Heterogeneity (pre-registered 2026-11-14, before any H20b code, fit or run)

- **Why:** H20 gate 5 failed on the duplicate-set size shape: one efficiency for every molecule plus Poisson sampling gives near-Poisson families (pairs in sets of 2: 0.19 vs 0.07 real; in sets of >= 5: 0.001 vs ~0.03; JSD 0.037-0.042 vs floor 0.010).
- **Change under test:** `pcr_efficiency_concentration` (`[libprep]`, 0 = off = H20 model): each template molecule draws its own per-cycle efficiency `e_m ~ Beta(c mu, c (1 - mu))`, `mu = pcr_efficiency`, so copy numbers spread over orders of magnitude (amplification-efficiency heterogeneity measured with single-molecule barcodes: Best et al. 2015, *Sci Rep* 5:14629, doi:10.1038/srep14629; PCR as the main source of amplification skew: Kebschull & Zador 2015, *Nucleic Acids Res* 43:e143, doi:10.1093/nar/gkv717). The family-size law uses the Monte-Carlo mean copy number when `c > 0`. Side item (reported, not gated): `start_bias_sample_sd`, a per-sample exponent `a = exp(sd z)` on the read-start weights (as `frag_gc_sample_sd`), drawn from the sample id, so cohort samples differ in priming-bias strength.
- **Data / split:** as H20 (train HG00285, HG00380, HG00180, NA12399; held-out NA20758, HG00315, HG00123, NA19117; H16 PULSAR BAMs, 6M pairs).
- **Fit (train only):** start weights, GC curve, `pcr_cycles = 15`, `pcr_efficiency = 0.9` kept from `presets/libprep_geuvadis.toml`. `(c, pcr_library_size)` by grid search with the offline family-size model (`h20_libprep.py tailfit`, the simulator's copy-number model in Python): `c` in {1, 2, 5, 10, 20, 50, 100}, for each `c` the library size that matches the train mean duplicate fraction, pick the `c` minimising the JSD to the train mean set-size shares; then one 6M-pair truth-BAM check sim (seed 401) and, if its duplicate fraction misses the train mean by > 0.01, one log-linear library-size correction. `start_bias_sample_sd`: per train run the exponent `a_s` (grid 0.25-4) that best matches its start composition under `p_j(b) ∝ bg(b) w_j(b)^a`; sd = SD(ln a_s). Result: `presets/libprep_geuvadis.toml` updated (committed before the held-out runs).
- **Evaluation:** arms `libprep` (H20 preset, `90c4b36`) and `tail` (updated preset), 4 replicates (seeds 42-45), 6M pairs, PULSAR as H20. Floor_j = mean distance of the 4 train runs to held-out j.
- **Quantitative gates:**
  1. Unset keys are a no-op: sha256 of every output equal to `90c4b36` for the H15 local cases at `--threads 1` and `8`, and for sr PE / SE runs with the H20 preset (no new keys) at `--threads 1` and `8`; with the new keys set, `--threads 1` = `--threads 8`.
  2. `tail` `set_size_jsd` <= floor_j on >= 3/4 held-out.
  3. On >= 3/4 held-out: |share of pairs in sets of 2, `tail` − real| <= 0.02 and share in sets >= 5 within [0.67, 1.5] x real.
  4. On >= 3/4 held-out: `dup_frac_abs` <= max(0.03, floor_j) and `lib_size_log2` <= max(0.5, floor_j).
- **Reported, not gated:** `start_bias_sample_sd` fit; 8 simulated samples (1M pairs, truth BAM, distinct sample ids): per held-out run its mean `start_maxabs` to the simulated samples vs the 95th percentile of pairwise `start_maxabs` among them; `start_maxabs`, GC and duplicate metrics of both arms.
- **Verification (slurm-hpc, `$SCR/libprep`):** `scripts/cluster/h20_run.sh`, `h20_libprep.py tailfit | table`; summary `results/H20b_dup_tail.md`.
- **Amendment (2026-11-14, after writing the unit test, before any H20b fit or run on real data):** with `pcr_efficiency = 0.9` a molecule can have at most `(2 / 1.9)^15 = 2.2x` the mean copy number, so Beta heterogeneity mostly adds low-copy molecules that are rarely sequenced and barely moves the tail (unit test: share of reads in families >= 5 0.0036 -> 0.0059 at `c = 2`). The fit grid therefore also frees the mean efficiency: `pcr_efficiency` in {0.5, 0.6, 0.7, 0.8, 0.9} x `c` in {1, 2, 5, 10, 20, 50, 100}, same objective (library size matched to the train duplicate fraction, minimum JSD to the train set-size shares); `pcr_cycles = 15` stays. Gates unchanged.
- **Result (2026-11-14):** FAIL, 2/4 gates (1 and 4 pass). Set-size JSD 0.030-0.037 vs floor 0.010 (H20 0.037-0.042); sets of 2 0.18 vs 0.07 real, sets >= 5 0.003 vs 0.03. Post-hoc diagnostic: 80-87% of real pairs in sets >= 5 sit in 20 loci (rRNA-adjacent chr21:8.2 Mb, chrM, IG, ACTB, EEF1A1). Details: `results/H20b_dup_tail.md`.

## `H21` — Cohort Technical Confounders and Winner's-Curse eQTL Correction vs Real Geuvadis (pre-registered 2026-11-14, before any H21 calibration, simulation, alignment or metric)

- **Why:** H16 found simulated eQTL effects 1.5x real (median |log2 aFC| 0.44 vs 0.28; GTEx lead-eQTL winner's curse) and a real junction-outlier background 1.7x the simulated one with a far heavier tail (max 748 vs 141): real libraries differ technically from each other, simulated ones barely do.
- **Hypothesis:** (a) drawing each sample's technical covariates from their joint empirical distribution on real libraries (`technical_tsv`: nascent pre-mRNA share, 3' degradation bias, chrM and rRNA library shares; library size through the existing `depth`/`depth_sdlog`) makes the across-sample distributions of QC metrics and of junction-outlier and OUTRIDER background calls match held-out real Geuvadis; (b) the winner's-curse correction of GTEx lead-eQTL effects (`eqtl_winners_curse`: mean of the significance-conditional likelihood, Ghosh, Zou & Wright 2008 AJHG 82:1064; Zhong & Prentice 2008 Biostatistics 9:621; GTEx z = slope / slope_se, selection |z| >= Phi^-1(1 - pval_nominal_threshold / 2)) removes the eQTL magnitude excess.
- **Code:** pulsar-sim `feat/cohort-confounders` `3f33075`. PULSAR `v0.19.0` (`a56c67e`) for every alignment (`--primary-only --low-mem`, H16 index), `pulsar outrider`, junction caller `h14_jcal.CHOSEN` (`bb_a0.05_m3`). Scripts `scripts/cluster/h21_{prep.py,qc.py,fit.py,run.sh,eval.py,identity.sh}`.
- **Individuals:** *eval* = the 80 H16 individuals (`prep/eval_ids.txt`, seed 16), never used for any fit. *fit* = 80 drawn with seed 21 from the 371 other Geuvadis individuals of the 1000G panel (H16 `prep/fit.tsv`). Real reads: first 6M pairs of each ERP001942 run, as H16; both real sets are (re-)aligned with v0.19.0 so every arm shares one aligner.
- **QC metrics** (`h21_qc.py`, primary mapped R1 only, `n` = their count = library size): `mt` = share on chrM; `rrna` = share with an aligned block on an exon of a nuclear GENCODE v46 `rRNA` / `rRNA_pseudogene` gene; `intronic` = share whose blocks touch no GENCODE v46 exon but lie inside a gene span; `bias3` = median over 1,000 genes (highest fit-set TPM, protein-coding, Ensembl_canonical transcript 1.5-10 kb, not chrM) of (depth over the last 20 % of the spliced transcript + 1) / (depth over the first 20 % + 1), `samtools bedcov`.
- **Fit (fit set only):** 5 calibration one-sample cohorts (GRCh38 + GENCODE v46, depth 2M, 2x75 unstranded, fit TPM, seed 42), one technical row each on the grid `pre_mrna_fraction` {0, .05, .1, .2, .35} x `degradation_per_kb` {0, .25, .5, 1, 2} x `mt_fraction` {.01, .05, .1, .2, .3} x `rrna_fraction` {0, .002, .01, .03, .08} (row k = k-th value of each), aligned and QC'd like the real libraries. Each metric is a monotone piecewise-linear function of its parameter (extrapolated linearly, clipped); inverting it for every fit-set library gives the 80-row table `presets/technical_geuvadis_lcl.tsv`. `depth` = median fit-set `n` / pilot `n` per simulated molecule; `depth_sdlog` = SD of log `n` over the fit set.
- **Arms (80 samples, null cohorts, H16 sim-G design: `genotype_vcf` panel + GTEx LCL `qtl_tsv`, `--expression-tsv` fit TPM, `--read-len 75 --frag-mean 185 --frag-sd 90 --strandedness unstranded`, seed 42):** *B* (before) = H16 sim-G design unchanged (depth 5M, default `depth_sdlog`); *C* (after) = B + `technical_tsv` + fitted `depth` / `depth_sdlog` + `eqtl_winners_curse = true`. *real* = eval 80.
- **Quantitative Gates:**
  1. Unset keys are a no-op: sha256 of every output of a synthetic-genome read cohort, a counts-only cohort and a `simulate` run at `--threads 1` and `--threads 8` identical between `v0.2-maturity` `2dd3575` and the final H21 commit (`h21_identity.sh`); with the keys set, threads 1 vs 4 identical (unit test).
  2. QC realism, C vs real, for each of `bias3`, `rrna`, `mt`, `intronic` and `n`: two-sample KS D <= 0.25 and the p10, p50 and p90 ratios C / real (fractions + 1e-4) in [0.75, 1.33]; for the four technical metrics also D(C) < D(B). Fit-vs-eval real (floor) reported.
  3. Junction-outlier background calls per sample, C vs real: mean, median and p90 ratios in [0.67, 1.5], KS D <= 0.25 and D(C) < D(B).
  4. `pulsar outrider` calls per sample, C vs real: mean and p90 ratios in [0.5, 2] and D(C) <= D(B) + 0.05.
  5. eQTL magnitude: median |re-estimated log2 aFC| (H16 gate-5 estimator and eGene filters, genotypes from the panel) C / real in [0.8, 1.25] and Spearman(C, real) >= 0.5.
- **Reported, not gated:** B and fit-set floor for every metric, max calls per sample, Spearman of junction calls with each QC metric across samples (real, C), the realised technical rows.
- **Verification (slurm-hpc, `$SCR/confound`):** `scripts/cluster/h21_run.sh build | prep | real fit|eval | pilot | qc <dir> | fit | sim B|C | align B|C | eval` (header has the `sbatch` lines); summary `results/H21_cohort_confounders.md`.
- **Result (2026-11-14):** 2 of 5 gates pass (1 identity, 4 OUTRIDER); gate 2 passes for mt only (bias3, intronic, rRNA, library size miss), gate 3 fails on the mean (one sample with 8,309 junction calls; median and p90 within bounds), gate 5 fails (eQTL magnitude 1.43x real, from 1.57x). Details: `results/H21_cohort_confounders.md`.

## `H22` — rRNA / chrM Locus Contamination With Fragment Hot Spots, Exact Library Size, Junction-Call Tail (pre-registered 2026-11-14, before any H22 fit or validation run)

- **Why:** H20b: 80-87 % of real pairs in duplicate sets >= 5 lie in 20 100-kb loci (rDNA-adjacent chr21:8.2 Mb, chrM, highly expressed LCL genes); simulated share in sets >= 5 is 0.003 vs 0.03 and PCR heterogeneity cannot create it. H21: rRNA share fails (KS 0.61, p90 3.8x), library size fails (KS 0.83: latent factors and composition change each sample's total), one simulated sample had 8,309 junction-outlier calls (real max 756).
- **Changes under test (all opt-in; unset = byte-identical):** (a) `[[loci]]` rows in the `--libprep` table (`chrom, start, end, share, theta`) and `loci_share_sdlog`: `share` = library share of unspliced genomic fragments from the locus (residual rRNA); `theta` = Dirichlet-process concentration of the fragments of every molecule in the locus (its own and those of overlapping transcripts; stick-breaking, Sethuraman 1994; `E[K] = theta ln(1 + n / theta)` distinct fragments among `n` molecules, Ewens 1972 / Antoniak 1974), so duplicate sets emerge at highly covered loci; `loci_share_sdlog` = per-sample log-normal factor on the shares. (b) cohort `exact_library_size`: each sample's expected molecules are rescaled to its drawn library size. (c) Junction-call tail: diagnosis first (re-run of H21 arm C, `Crep`, same binary semantics, per-sample calls kept); hypothesis to test: the 8,309-call sample drew technical row 79 (`pre_mrna_fraction` 0.51), whose value is an artefact of the H21 calibration (pilot grid varied `mt_fraction` with `pre_mrna_fraction`, so the intronic share of the high pilots was diluted by chrM reads, and 0.51 is extrapolated past the grid: simulated intronic 0.287 vs its real library 0.189). Fix if confirmed: invert `intronic / (1 - mt - rrna)` (nuclear share) for pilots and real libraries; `rrna_fraction` is dropped from the table (rRNA now comes from the loci).
- **Data / splits:** *single-sample* = H20 split (train HG00285, HG00380, HG00180, NA12399; held-out NA20758, HG00315, HG00123, NA19117), first 6M pairs re-streamed and re-aligned with PULSAR v0.19.0; *cohort* = H21 split (fit 80 / eval 80; the H21 v0.19.0 QC, duplicate and junction-call results of eval and arm C; real per-sample junction calls were not kept, only their summary in `eval/h21.json`).
- **Fit (train / fit set only; `scripts/cluster/h22_loci.py`):** fragments = leftmost mate of properly paired primary pairs, key `(chrom, start, |tlen|)`; duplicate sets as `h20_libprep.py stats`. Top-20 bins = 100-kb bins ranked by the mean (4 train runs) share of pairs in sets >= 5. Baseline sim = H20b preset, seed 601, 6M pairs, aligned like the real runs. Contamination loci: in top-20 bins that overlap a GENCODE v46 `rRNA` / `rRNA_pseudogene` / `Mt_rRNA` gene, 1-kb windows whose mean train share exceeds the baseline sim's by >= 2e-5, adjacent windows merged; `share` = summed excess. Theta-only loci: the other top-20 bins. `theta` per locus solves `theta ln(1 + n (1 - d) / theta) = K` (`n` pairs, `K` distinct fragments, `d` = PCR duplicate fraction of the baseline sim from its truth BAM), geometric mean over the train runs; no solution (`K >= n (1 - d)`) = 0. `loci_share_sdlog` = 1.4826 MAD of ln(`rrna`) over the 80 H21 fit libraries. Check sim (seed 602, preset + loci): if its duplicate fraction misses the train mean by > 0.01, one correction `pcr_library_size *= d_pcr / max(d_train - d_natural, 0.01)` (`d_pcr` from the truth BAM, `d_natural` = duplicate fraction − `d_pcr`). Cohort: technical table re-fitted as in (c); `depth` as H21, `depth_sdlog` = 1.4826 MAD of ln `n` over the fit set (the SD is inflated by a few short runs). The cohort uses the preset with the chrM locus shares set to 0 (`mt_fraction` already sets the chrM share; thetas kept).
- **Arms:** single-sample *before* = H20b preset (7223cc4), *after* = preset + loci (+ PCR correction), 4 replicates each (seeds 42-45), 6M pairs, PULSAR v0.19.0 (`--primary-only --low-mem`). Cohort *C* = H21 arm C (stored); *D* = C + updated preset (`--libprep`) + `exact_library_size = true` + re-fitted technical table + robust `depth_sdlog`, seed 42, same aligner, QC (`h21_qc.py`), duplicate sets (`h21_dups.py`) and junction caller (`h14_jcal.CHOSEN`) as H21.
- **Quantitative gates:**
  1. Unset keys are a no-op: sha256 of every output of the H15 local cases (sr PE / SE, ont-cdna, hifi, events, cohort) at `--threads 1` and `8` identical between 7223cc4 and the final H22 commit; with the new keys set, threads 1 = threads 8 (unit test).
  2. Duplicate tail (single-sample, *after* vs held-out real, >= 3/4 held-out): share of pairs in sets >= 5 within [0.67, 1.5] x real and |share in sets of 2 − real| <= 0.02.
  3. Locus concentration (single-sample, >= 3/4 held-out): share of the pairs in sets >= 5 that lie in the train top-20 bins, *after* vs real, |difference| <= 0.15.
  4. Cohort QC, D vs real eval 80: for `rrna` and `n`, KS D <= 0.25 and p10 / p50 / p90 ratios in [0.75, 1.33] (fractions + 1e-4, as H21); for `rrna` also D(D) < D(C).
  5. Junction-outlier calls per sample, D vs real eval: mean, p50 and p90 ratios in [0.67, 1.5] and max <= 2 x real max (1,512).
- **Reported, not gated:** *before* for gates 2-3, duplicate fraction and set-size JSD (H20 metrics), the fitted loci; `Crep` per-sample junction calls and the 8,309-call sample's technical row and QC; D's `bias3` / `mt` / `intronic` and duplicate sets (`h21_dups.py`) vs real; Spearman of junction calls with each QC metric.
- **Verification (slurm-hpc, `$SCR/rrna`):** `scripts/cluster/h22_run.sh` (sbatch lines in the header), `h22_loci.py`, `h22_eval.py`; summary `results/H22_rrna_loci.md`.
- **Result (2026-11-14):** FAIL, 1 / 5 gates (gate 1 passes). Single-sample: sets >= 5 0.0025 -> 0.018 (real 0.032, 0.57x), sets of 2 0.179 -> 0.129 (real 0.07), 97 % of the tail in the 20 loci (real 63-84 %); set-size JSD 0.031-0.037 -> 0.009-0.014 (reported). Cohort: library size passes (KS 0.83 -> 0.21), rRNA share fails (KS 0.95, 7-14x); junction calls max 8,309 -> 2,482 but median 3x real. Diagnosis confirmed: the 8,309 / 8,079-call samples are the two draws of row 79 (calibration artefact, fixed by the nuclear intronic share); the train-mean rDNA share (dominated by NA12399, 19.5 %) overshoots held-out runs and inflates rRNA, intronic share and junction calls. Details: `results/H22_rrna_loci.md`.

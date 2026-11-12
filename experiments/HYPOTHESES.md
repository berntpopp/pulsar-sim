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

## `H4` — Empirical Distribution Realism Against Geuvadis & SG-NEx Reference Summaries

- **Hypothesis:** `pulsar-sim` summary distributions for paired-end short reads (`sr` vs Geuvadis `ERR188383`) and Nanopore long reads (`ont-drna` / `ont-cdna` vs SG-NEx `Hct116`) satisfy pre-registered effect-size realism bounds across fragment/read length, Phred quality scores, indel lengths, splice donor/acceptor dinucleotide motifs, and `ont-drna` 3'→5' truncation ratios.
- **Quantitative Gate:**
  - Two-sample Kolmogorov-Smirnov distance: $D_{\text{KS}} = \sup_x |F_{\text{sim}}(x) - F_{\text{real}}(x)| \le 0.10$ on all continuous distributions (short-read fragment length, `ont-drna` read length, `ont-cdna` read length, Phred quality, `ont-drna` 3'→5' truncation fraction).
  - IQR-normalized 1-Wasserstein distance: $\widetilde{W}_1 = W_1(P_{\text{sim}}, Q_{\text{real}}) / \text{IQR}(Q_{\text{real}}) \le 0.10$ on all continuous distributions.
  - Jensen-Shannon divergence (base-2): $\text{JSD}(P_{\text{sim}} \parallel Q_{\text{real}}) \le 0.02\text{ bits}$ on discrete/categorical distributions (indel length classes, splice donor/acceptor dinucleotide motifs `GT-AG` / `GC-AG` / `AT-AC`).
- **Verification Command:**
  ```bash
  cargo run --release -- realism --out-json results/raw/SIM_realism.json --out-md results/realism.md
  ```

---

## `H5` — End-to-End Platform Coverage with the PULSAR Aligner

- **Hypothesis:** Every library/platform combination PULSAR supports (Illumina PE dUTP-stranded, PE unstranded, SE, 2x250 PE; ONT dRNA; ONT cDNA; PacBio HiFi) can be simulated, aligned by PULSAR, and scored with `pulsar-sim score` from a valid BGZF `truth.bam` / PULSAR BAM or SAM.
- **Quantitative Gate:** every run completes (no simulator, aligner, or scorer error) and `mapping_f1 >= 0.95` per run. Junction F1 on the synthetic genome (31 junctions) is reported but not gated: single-read false junctions dominate at this size.
- **Verification Command:**
  ```bash
  scripts/e2e_pulsar.sh <path/to/pulsar> 20000
  ```

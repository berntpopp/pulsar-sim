# Scoring, Scenarios & Benchmarks

[← Documentation index](README.md)

Reference for `pulsar-sim` evaluation subcommands, streaming and stratified scoring, built-in `--scenario` presets, shipped `presets/` files, and the `H4`–`H22` validation ledger. For simulation flags and cohort design, see [`cli-guide.md`](cli-guide.md); for scope limits and realism gaps, see [`known-limits.md`](known-limits.md).

---

## Aligner-Agnostic Scoring Suite

> **pulsar compatibility note:** pulsar `v0.20+` `--out-fraser` tables require `pulsar-sim >= v0.2.1`. In `v0.2.8`, `score-outliers` and `score-fusions` also accept native pulsar column names directly.

### `pulsar-sim score` (Alignment, Junction, Variant, Phasing, ASE/ASJ)

```bash
pulsar-sim score --truth-dir out/demo --sam aligned.bam [--vcf calls.vcf] [--out score.json]
```

`pulsar-sim score` streams both the candidate SAM/BAM and `truth.bam` directly, scoring 10 million read pairs in 1m03s using 1.57 GiB of RAM.

**`ScoreReport` fields:**

| Group | Fields |
|---|---|
| Mapping & CIGAR | `mapping_precision`, `mapping_recall`, `mapping_f1`, `base_cigar_accuracy`, `edit_diff`, `cigar_indel_recall` |
| Splice junctions | `junction_f1_0bp`, `junction_f1_10bp` (junctions with `>= 2` reads), `read_junction_recall_0bp`, `read_junction_precision_0bp` |
| Variants & editing | `snp_f1`, `indel_f1`, `editing_fpr` (`null` when `--vcf` is omitted) |
| Phasing & allelic balance | `mec_switch_error`, `phase_block_n50`, `ase_spearman_r`, `asj_f1` |
| Stratified variants (`v0.2.8`) | `stratified.{dp8, near_sj, homopolymer_flank}` — SNV & short-indel counts, precision, recall, and F1 over: `dp8` (`DP >= 8` primary truth alignments), `near_sj` (`<= 10 bp` from any truth splice junction), and `homopolymer_flank` (inside/flanking a `>= 4 bp` reference homopolymer when `reference.fa` is present) |

### Cohort & Fusion Scoring (`score-*`)

> **AUPRC note:** When scoring pulsar splicing outliers for AUPRC, run `pulsar splice-screen --all` so the table contains every tested cell rather than only filtered top-`k` or FDR calls.

```bash
# Expression or splicing outlier p-values (precision, recall, AUPRC)
pulsar-sim score-outliers --truth out/cohort/cohort/truth_splicing_outliers.tsv --calls splice_outliers.tsv \
  --format pulsar-fraser|outrider|generic [--alpha 0.05] [--out outliers_score.json]

# Gene-level count correlation against realised cohort truth
pulsar-sim score-counts --truth out/cohort/cohort/truth_counts.tsv --counts sample.counts.tsv \
  [--sample CASE_01] [--out counts_score.json]

# Per-sample FRASER junction count agreement (optionally stratified on truth splicing outliers)
pulsar-sim score-junction-counts --truth-dir out/cohort/CASE_01 --calls sample.fraser.tsv \
  [--outliers out/cohort/cohort/truth_splicing_outliers.tsv] [--out junc_score.json]

# Fusion breakpoint precision, recall, F1, by SV class and junction support bin
pulsar-sim score-fusions --truth out/demo/truth_fusions.tsv --calls fusions.tsv \
  [--tolerance 10] [--out fusion_score.json]
```

**Supported call table formats:**
- `score-outliers`:
  - `pulsar-fraser`: `sample_id` (or `sample`), `chrom`, `donor_0b`, `acceptor_0b`, `p_value`
  - `outrider`: `sampleID` (or `sample` / `sample_id`), `geneID` (or `gene_id`), `pValue` (or `p_value`)
  - `generic`: `sample_id` (or `sample`), `id` (or `gene_id`), `p_value`
- `score-fusions`: auto-detects Arriba (`breakpoint1`/`breakpoint2`), STAR-Fusion / CTAT-LR-Fusion (`LeftBreakpoint`/`RightBreakpoint`), native pulsar (`chrom_a`/`bp_a_0b`/`chrom_b`/`bp_b_0b`, converted from 0-based to 1-based), or headed BEDPE (`chrom1`/`end1`/`chrom2`/`end2`).

---

## Built-in Adversarial Scenarios (`--scenario`)

These 11 scenarios are built into the `pulsar-sim` binary and run without a config file via `pulsar-sim simulate --scenario <name> --out-dir <dir>`:

| Scenario | Focus |
|---|---|
| `short-indel-grid` | Short-read `1..=5 bp` insertions and deletions near splice junctions |
| `short-discordant-mates` | Discordant / large-insert paired-end mates across multi-exon genes |
| `short-nm-semantics` | Strict `NM:i` vs intron `N` semantics with SNVs and indels |
| `long-microexon-indel` | Long-read ultra-short micro-exons (`6..=27 bp`) flanked by nearby indels |
| `long-cassette-skip` | Unannotated skipped cassette exon (`Psi = 0`) vs annotated reference |
| `long-nagnag-rare` | Rare `NAGNAG` (`±3 bp`) tandem acceptor usage |
| `adar-editing-strand` | Strand-specific `ADAR` (`A→G`/`T→C`) and `APOBEC` (`C→T`/`G→A`) clusters |
| `ase-fdr-null` | Balanced (`Beta(50,50)`) vs skewed ASE null-FDR calibration |
| `mec-hub-phase` | Dense heterozygous SNV/indel hub for MEC haplotype phasing |
| `cohort-outlier` | Multi-sample `FRASER 2.0`-style zero-sum splicing outlier cohort |
| `smn1-smn2` (`v0.2.8`) | Human 5q13 `SMN1`/`SMN2` inverted-duplication paralog locus: 100%-identical Exons/Introns 1–6 (`NH=2` multi-mapping), `SMN2 c.840C>T` driving 85% Exon-7 skipping, Exon-8 paralog SNV, cryptic Intron-4 `+30 bp` donor, and deterministic `CN = 0..4` scaling in `cohort` mode |

---

## Shipped Preset Files (`presets/`)

Separate from the 11 built-in `--scenario` presets above, the repository ships 8 standalone preset files in `presets/` (7 TOML config, event, cohort, and library-prep files plus 1 technical-covariate TSV):

| Preset | Purpose |
|---|---|
| [`presets/smn1_smn2.toml`](../presets/smn1_smn2.toml) | `SMN1`/`SMN2` paralog scenario config (`--config presets/smn1_smn2.toml`) |
| [`presets/cohort_25.toml`](../presets/cohort_25.toml) | Lightweight 25-sample cohort design (`--design presets/cohort_25.toml`, depth 2,000) |
| [`presets/complete_ir_low_k.toml`](../presets/complete_ir_low_k.toml) | Low-coverage complete intron-retention test config |
| [`presets/clinical_deep_intronic.toml`](../presets/clinical_deep_intronic.toml) | `TIMMDC1 c.596+2146A>G` 80 bp cryptic pseudoexon on GRCh38 + GENCODE v46 (`--events`) |
| [`presets/poison_exon_scn1a.toml`](../presets/poison_exon_scn1a.toml) | `SCN1A` poison exon 20N (64 bp NMD cassette exon) on GRCh38 + GENCODE v46 (`--events`) |
| [`presets/libprep_geuvadis.toml`](../presets/libprep_geuvadis.toml) | Geuvadis TruSeq 2x75 `[libprep]` fit (`H20` / `H20b`, `--libprep`) |
| [`presets/libprep_geuvadis_h22.toml`](../presets/libprep_geuvadis_h22.toml) | Experimental GRCh38 `[libprep]` with rDNA/chrM `[[loci]]` (`H22`, non-default) |
| [`presets/technical_geuvadis_lcl.tsv`](../presets/technical_geuvadis_lcl.tsv) | Per-sample technical covariate table from 80 Geuvadis LCL libraries (`H21`) |

---

## Realism & Benchmark Ledger (`H4`–`H22`)

Realism checks run via `pulsar-sim realism --mode <mode> (--real-bam <bam> | --real-fastq <fq.gz>) [--fasta <ref.fa.gz>] [--sim-dir <dir>]`. End-to-end pulsar validation runs via [`scripts/e2e_pulsar.sh`](../scripts/e2e_pulsar.sh).

- **Whole-genome scaling ([`H15`](../results/H15_performance.md)):** `10M` GRCh38 `2×150` PE pairs + HG002 phased VCF in `3.91 min` (`5.81 GiB` peak RSS, 16 threads); `200k` HiFi reads in `0.50 min` (`6.27 GiB` RSS, 16 threads); `26/26` byte-identical output comparisons.
- **Cross-simulator realism ([`H13`](../results/H13_cross_simulator.md), [`H13b`](../results/H13b_simulator_gaps.md)):** Against Polyester, RSEM, ART, Flux, Trans-NanoSim, PBSIM3, IsoSeqSim, and SQANTI-SIM on held-out real datasets (BEERS2 was tested but produced no reads), `pulsar-sim` matches more metrics within the combined tolerance (fixed threshold or real-run-to-real-run difference) on Illumina (`9/11`), ONT cDNA (`6/10`), and PacBio HiFi (`8/10`), and ties Trans-NanoSim on ONT RNA004 HEK293T (`7/10`). Using only the real-run difference without fixed tolerance, Trans-NanoSim leads on ONT cDNA (`4` vs `3`) and RNA004 HEK293T (`5` vs `4`); ART, RSEM, and PBSIM3 also ran faster in `H13`. `pulsar-sim` is the only tested simulator that emits genome-coordinate ground truth across all four platforms with novel junctions, pseudoexons, intron retention, read-through transcripts, VCF-backed ASE, differential expression, and multi-sample cohorts.

> **Missed realism targets:** Several pre-registered experiments missed part of their real-data targets — notably per-sample cohort genotypes (`H16`, passed 4 of 6 gates), library-prep models (`H20`, 3 of 5; `H20b`, 2 of 4), per-sample technical covariates and winner's-curse eQTL correction (`H21`, passed 2 of 5 gates), and experimental rRNA/chrM contamination loci (`H22`, passed 1 of 5 gates). See [`known-limits.md`](known-limits.md) for a plain-English summary and the linked reports below for full gate tables.

| Id | Question & Measured Outcome | Report |
|---|---|---|
| `H4` / `H4b` / `H4c` / `H4d` | Realism vs real Geuvadis, SG-NEx, ONT RNA004, PacBio; out-of-sample; RNA004 structure; `sr` mechanisms | [`H4`](../results/H4_realism.md), [`H4b`](../results/H4b_out_of_sample.md), [`H4c`](../results/H4c_rna004.md), [`H4d`](../results/H4d_sr.md) |
| `H5` | Every pulsar platform end to end (`scripts/e2e_pulsar.sh`) | [`H5`](../results/H5_e2e.md) |
| `H6` | Whole-genome scaling | [`H6`](../results/H6_whole_genome_scaling.md) |
| `H7` / `H7b` / `H7c` / `H7d` | Rare-disease cohorts through pulsar; 100-sample all-event cohort; library types; two-pass | [`pilot`](../results/H7_pilot.md), [`H7`](../results/H7_cohort.md), [`H7b`](../results/H7b_cohort.md), [`H7c`](../results/H7c_cohort.md), [`H7c libs`](../results/H7c_library_types.md), [`H7d`](../results/H7d_two_pass.md) |
| `H8` | CIGAR indel recall | [`H8`](../results/H8_indel_recall.md) |
| `H9` | Event × platform coverage matrix | [`H9`](../results/H9_event_matrix.md) |
| `H10` | pulsar vs established aligners | [`H10`](../results/H10_competitor_benchmark.md) |
| `H11` / `H11b` | Library types & short-read event-screen misses | [`H11`](../results/H11_expr_calibration.md), [`H11b`](../results/H11b_sr_event_screen.md) |
| `H12` | GTEx-fitted expression model & calibrated outlier callers (`N >= 60` for 80% recall at `\|z\| >= 10`) | [`H12`](../results/H12_expression_model.md) |
| `H13` / `H13b` | Cross-simulator benchmark & gap closers | [`H13`](../results/H13_cross_simulator.md), [`H13b`](../results/H13b_simulator_gaps.md) |
| `H14` | Junction-outlier caller: beta-binomial benchmark & matched-budget Rust screen ablation | [`H14`](../results/H14_junction_threshold.md) |
| `H15` | Streaming parser/writer performance (`2.33×` faster on 10M GRCh38 PE, `26/26` byte-identical) | [`H15`](../results/H15_performance.md) |
| `H16` | Per-sample 1000G genotypes + GTEx eQTL aFC / sQTL vs 80 held-out Geuvadis (passed 4 of 6 gates) | [`H16`](../results/H16_cohort_genotypes.md) |
| `H17` | Gene fusions: Seraseq v4 panel on GRCh38 (Arriba recall `0.95`, CTAT-LR-Fusion HiFi `0.83`) | [`H17`](../results/H17_fusions.md) |
| `H18` | `aligner.gtf` with 10% hidden isoforms: novel-junction recall by class (pulsar / STAR / HISAT2) | [`H18`](../results/H18_aligner_gtf.md) |
| `H19` | Poison exon (`SCN1A` 20N): observed Ψ and gene-count drop match model | [`H19`](../results/H19_poison_exon.md) |
| `H20` / `H20b` | Opt-in `[libprep]` GC/start/PCR fit on Geuvadis (`r = 0.975`) & Beta PCR efficiency tail diagnosis | [`H20`](../results/H20_library_prep.md), [`H20b`](../results/H20b_dup_tail.md) |
| `H21` | Per-sample technical covariates + winner's-curse eQTL correction vs 80 held-out Geuvadis (passed 2 of 5 gates) | [`H21`](../results/H21_cohort_confounders.md) |
| `H22` | `[[loci]]` rRNA/chrM contamination + Dirichlet-process hot spots & `exact_library_size` (passed 1 of 5 gates) | [`H22`](../results/H22_rrna_loci.md) |

*(Note: `H7b`, `H7c`, and `H11` were simulated prior to the `v0.2` splicing-noise, pre-mRNA, and GTEx count defaults; their published numbers remain tied to the git SHA recorded in each report.)*

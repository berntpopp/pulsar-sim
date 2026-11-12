# `pulsar-sim`

Clean-room deterministic diploid RNA-seq read simulator and aligner-agnostic ground-truth scoring suite (`MIT OR Apache-2.0`).

`pulsar-sim` generates paired-end Illumina short reads (`sr`), Oxford Nanopore direct RNA (`ont-drna`) and cDNA (`ont-cdna`) long reads, and PacBio HiFi (`hifi`) transcripts with:
- **Exact Haplotype-to-Reference CIGAR Composition:** Composes maternal (`H1`) and paternal (`H2`) phased SNVs/indels, spliced exon chains (`N`), and sequencing errors (`M/I/D/S`) into reference-coordinate `truth.sam` / `truth.bam` with mandatory per-read self-verification (`ref_span == M + D + N`, `read_len == M + I + S`, exact sequence & `NM:i` replay).
- **Allele-Specific Expression & Splicing (`ASE` / `ASJ`):** Beta-Binomial allelic ratios (`truth_ase.tsv`), cis-sQTL haplotype junction shifts (`truth_asj.tsv`), and phased `HP:i:1|2` + `PS:i` SAM tags.
- **Splicing Events & Adversarial Cases:** `SE`, `A5SS`, `A3SS`, `MXE`, `RI` (intron retention), `NAGNAG` (`±3 bp` tandem acceptors), ultra-short micro-exons (`6..=27 bp` with nearby indels), unannotated skipped cassette exons (`Ψ = 0`), and cohort-level `FRASER 2.0` splicing outliers realised in reads (`pulsar-sim cohort`, below).
- **Strand-Aware RNA Editing:** `ADAR` (`A→G` on `+`, `T→C` on `-` in `5'-UAG-3'` / `Alu` clusters) and `APOBEC` (`C→T` on `+`, `G→A` on `-` in `5'-UCA-3'`) recorded in `truth_editing.tsv` and excluded from `truth_variants.vcf`.
- **Aligner-Agnostic Scoring (`pulsar-sim score`):** Evaluates any SAM/BAM/VCF/TSV output against ground truth across mapping accuracy, base-level CIGAR/indel accuracy, splice junction F1 (`0 bp` and `±10 bp`), SNP/indel F1, RNA editing false-positive rate, MEC switch error & phase block N50, ASE Spearman *r* and ASJ F1; `score-outliers` / `score-counts` / `score-junction-counts` score caller p-values, gene counts and FRASER junction counts against cohort truth.

## Platforms, Libraries & Performance

| Platform (`--mode`) | Library options | Error / quality model (fitted on real data, `results/H4_realism.md`) |
|---|---|---|
| `sr` Illumina PE / SE (`--single`), 2x75–2x250 | `--strandedness reverse` (dUTP, default, 1% antisense leakage) / `forward` / `unstranded`; LogNormal inserts; adapter + poly-G read-through when insert < read | per-cycle Markov quality (R1/R2), quality-calibrated substitutions, optional NovaSeq Q-binning |
| `ont-drna` | sense, 3'-anchored with 5' truncation, `U` alphabet; `--drna-chemistry rna004` (default) / `rna002` | RNA004: ONT open-data HG002 spectrum + quality (Dorado HAC; other basecaller setups differ more than the model error, see `H4b`); RNA002: SG-NEx; homopolymer deletions, internal-adapter chimeras |
| `ont-cdna` | unstranded (50/50), internal priming at A-rich stretches | SG-NEx cDNA spectrum, ligation chimeras |
| `hifi` (Iso-Seq / Kinnex) | sense FLNC | PacBio Kinnex Revio FLNC spectrum (indels: mean of 3 public Revio runs) + binned quality, `--hifi-quality-bins revio-q40` (default) / `revio-q50`, homopolymer deletions, 2.1% chimeras; truncated-array rate opt-in |

Configs saved before the RNA004 default have no `drna_chemistry` key and now load as `rna004`; add `drna_chemistry = "rna002"` to reproduce an old dRNA run. With a GENCODE GTF, isoforms are weighted from its tags: `Ensembl_canonical` 10×, `retained_intron` 0.3×, and non-poly(A) small-RNA genes 0.01×. Transcript-level rows in `--expression-tsv` override them; gene-level rows keep them for the split between isoforms.

- **Streaming engine:** bounded memory (~200 MB synthetic, 8.1 GB on GRCh38 + GENCODE v46 + HG002), byte-identical output for any `--threads`, spec-conformant BGZF `truth.bam` (`samtools quickcheck`-clean), parallel BGZF `--gzip` FASTQ, optional `truth.sam` (`--no-sam`), per-file SHA-256 in `truth.prov.json`.
- **Throughput:** ~200k read pairs/s with BAM + FASTQ.gz on 16 threads (synthetic); 1M stranded pairs on the whole human genome in 61 s (`results/H6_whole_genome_scaling.md`).
- **Validation:** `results/H4_realism.md` (real-data realism), `results/H5_e2e.md` (every PULSAR platform, `scripts/e2e_pulsar.sh`), `results/H6_whole_genome_scaling.md`, `results/H7_pilot.md` (real-genome rare-disease cohort through PULSAR + pulsar-analyses; `scripts/cluster/h7_cohort_benchmark.sh`). Heavy runs go to SLURM via `scripts/cluster_run.sh`.

## Quick Start

```bash
# Run simulation from config or built-in preset
cargo run --release -- simulate --config sim.toml --out-dir out/demo

# Run built-in adversarial scenario
cargo run --release -- simulate --scenario long-microexon-indel --out-dir out/microexon

# Score candidate alignments against truth
cargo run --release -- score --truth-dir out/demo --sam out/demo/truth.sam --out out/demo/score.json

# Realism (H4): compare simulated truth against a REAL BAM (see results/H4_realism.md)
cargo run --release -- realism --mode sr --real-bam real.bam --fasta real_ref.fa.gz --sim-dir out/demo
```

## Biological events (`[[event]]`)

Events target a gene / transcript id of the synthetic genome or of an external annotation
(`--fasta ref.fa[.gz] --gtf ann.gtf[.gz]`), either inline in `sim.toml` or via `--events events.toml`.
Exon / intron numbers are 1-based in transcript (5'->3') order; `start` / `end` / `pos` are 1-based genomic.
Without `tx`, the longest annotated isoform of `gene` is used. Events apply in file order.

```toml
[[event]]
id = "SKIP3"          # unique; becomes tx suffix, VCF ID and INFO/EVENT
kind = "exon_skip"    # exon_skip | intron_retention | alt_ss | pseudoexon | sqtl | ptc_nmd
gene = "ENSG00000093072"  #   | allelic_imbalance | monoallelic | readthrough_dog | readthrough_chimera
exon = 3
psi = 0.3             # or psi_h1 / psi_h2 (haplotype-specific)

[[event]]
id = "PTC1"
kind = "ptc_nmd"      # SNV on `haplotype`; NMD target iff > 55 nt upstream of the last EJ
gene = "ENSG00000093072"
haplotype = 1
nmd_escape = 0.2      # expected AAF = r / (1 + r)
```

Parameters per kind: `intron_retention {intron, psi}`, `alt_ss {intron, site = "a5ss"|"a3ss", shift, psi}`,
`pseudoexon {start, end, haplotype, psi, nmd_escape, pos?, alt?}`, `sqtl {tx, psi_h1, psi_h2}`,
`allelic_imbalance {aaf, haplotype}`, `monoallelic {haplotype = silenced, leak?}`,
`readthrough_dog {fraction, decay_len?}`, `readthrough_chimera {fraction, downstream_gene?}`.
Real clinical example: `presets/clinical_deep_intronic.toml` (TIMMDC1 c.596+2146A>G, an 80 bp cryptic pseudoexon at chr3:119515860-119515939 on GRCh38 + GENCODE v46, checked against Ensembl, the reference motifs and SpliceAI).
Truth: `truth_events.tsv` (expected vs observed haplotype molecule counts), `truth_dog.tsv`,
chimera junctions in `truth_junctions.tsv` (`event_kind = readthrough_chimera`), causal variants in
`truth_variants.vcf` (`ID` / `INFO/EVENT`).

## Expression & Cohorts

Baseline gene TPM ~ `LogNormal(ln 10, 1.5)` (or `--expression-tsv` salmon `quant.sf` / RSEM / `id<TAB>TPM`,
gene or transcript ids). Short-read fragments are allocated ∝ TPM × effective length; long-read molecules ∝ TPM.

```bash
pulsar-sim cohort --samples 12 --cases 6 --design cohort.toml --out-dir out/cohort [--fasta ref.fa --gtf genes.gtf] [--threads 8]
```

```toml
# cohort.toml (all keys optional; defaults shown)
depth = 1000000.0            # mean library size (molecules); s_i ~ LogNormal(ln depth, depth_sdlog)
depth_sdlog = 0.25
batches = 1                  # round-robin; gamma_gb ~ N(0, batch_sd^2) when > 1
batch_sd = 0.3
latent_factors = 2           # h_i ~ N(0, I_q), W_g ~ N(0, latent_sd^2)
latent_sd = 0.2
dispersion_a0 = 0.05         # alpha_g = (a0 + a1/mu_g) * exp(N(0, scatter_sd^2))
dispersion_a1 = 1.5
dispersion_scatter_sd = 0.5
de_fraction = 0.05           # FC = 1.5 + Exp(1), random sign
residuals = "nb"             # or "t5" (Student-t5 on the log scale)
expression_outlier_freq = 1e-3
expression_outlier_z = 3.0
splicing_outlier_freq = 1e-3
splicing_delta_min = 0.2
splicing_delta_max = 0.8
```

Every sample is streamed to `<out>/<sample_id>/` by the normal engine (one sample in memory at a time);
outliers are injected into that sample's molecule weights, so truth only describes what the reads contain.
`[[event]]` specs apply to every sample; each sample dir has its own `truth_events.tsv` / `truth_dog.tsv`.

**Proband-private events (rare-disease design).** `[[sample_event]]` tables in `cohort.toml` take the
`[[event]]` fields plus `sample = "<sample_id>"` (`CTRL_NN` / `CASE_NN`) and apply — with their causal
variant — to that sample only; shared `[[event]]`s still apply to everyone. Samples without private
events reuse the shared plan; a sample with private events gets a fork of it (shared annotation + its
events; only the touched transcripts are re-prepared, the genome is not copied or re-read) and the same
NB expression / outlier model, so it differs from the controls only by its events and sampling noise.
Unknown sample ids and event ids that repeat anywhere in the cohort (shared or private) are rejected.

```toml
[[sample_event]]
sample = "CASE_01"
id = "PE_CASE01"      # deep-intronic heterozygous SNV activating a pseudoexon
kind = "pseudoexon"
gene = "ENSG00000093072"   # start / end (1-based) optional: default places it in an intron
haplotype = 1
psi = 0.6
nmd_escape = 0.3

[[sample_event]]
sample = "CASE_02"
id = "PTC_CASE02"     # heterozygous PTC, NMD-depleted allele
kind = "ptc_nmd"
gene = "ENSG00000093072"
haplotype = 2
nmd_escape = 0.2
```

The sample's `truth_events.tsv` and `truth_variants.vcf` hold shared + private events / variants;
`cohort/truth_sample_events.tsv` lists every private event as simulated
(`sample_id event_id kind gene_id chrom start_0b end_0b haplotype expected_aaf expected_obs_share
obs_mols_h1 obs_mols_h2 observed_aaf gene_mols_h1 gene_mols_h2`). The cohort `transcripts.gtf` is the
shared annotation (private event isoforms are not in it).
`<out>/cohort/` holds `reference.fa`, `transcripts.gtf`, `design.toml` and:

| File | Columns |
|---|---|
| `samples.tsv` | `sample_id group batch library_size realised_molecules latent_1..q` |
| `truth_counts.tsv` | `gene_id <sample_1> ... <sample_N>` — realised molecules (fragments) per gene, from the streamed tally |
| `truth_de.tsv` | `gene_id baseline_tpm base_mean dispersion log2_fc is_de` |
| `truth_expression_outliers.tsv` | `sample_id gene_id z direction sd_log2 expected_before expected_after realised_count cohort_median_count` |
| `truth_splicing_outliers.tsv` | `sample_id gene_id junction_id chrom intron_start_0b intron_end_0b strand baseline_psi target_psi delta_psi direction realised_junction_reads realised_gene_molecules cohort_median_junction_fraction` |

Limits: all cohort samples share one diploid genotype (variants, ASE priors, editing sites) apart from
`[[sample_event]]` causal variants; the GTF given to
the aligner is the full simulated annotation; `truth_counts` count fragments by gene of origin (no
strand-unaware overlap resolution).

## Architecture

- `crates/sim-core`: Pure, synchronous, zero-filesystem-I/O simulation engine and mandatory self-verifier.
- `crates/sim-io`: FASTA, GTF, VCF, FASTQ/FASTQ.gz, SAM/BAM, truth TSV/JSON readers/writers, and `.prov.json` / `.config.toml` sidecars.
- `crates/sim-score`: Truth-vs-alignment and cohort outlier evaluator.
- `crates/sim-cli`: `pulsar-sim` command-line interface.

## Licence

Licensed under either of [Apache License, Version 2.0](LICENSE-APACHE) or [MIT License](LICENSE-MIT) at your option.

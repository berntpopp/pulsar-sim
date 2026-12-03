# `pulsar-sim`

Clean-room deterministic diploid RNA-seq read simulator and aligner-agnostic ground-truth scoring suite (`MIT OR Apache-2.0`).

Companion of the [PULSAR](https://github.com/berntpopp/PULSAR) aligner. PULSAR v0.20+ `--out-fraser` tables need pulsar-sim v0.2.1 or newer to score correctly.

`pulsar-sim` generates paired-end Illumina short reads (`sr`), Oxford Nanopore direct RNA (`ont-drna`) and cDNA (`ont-cdna`) long reads, and PacBio HiFi (`hifi`) transcripts with:
- **Exact Haplotype-to-Reference CIGAR Composition:** Composes maternal (`H1`) and paternal (`H2`) phased SNVs/indels, spliced exon chains (`N`), and sequencing errors (`M/I/D/S`) into reference-coordinate `truth.sam` / `truth.bam` with mandatory per-read self-verification (`ref_span == M + D + N`, `read_len == M + I + S`, exact sequence & `NM:i` replay).
- **Allele-Specific Expression & Splicing (`ASE` / `ASJ`):** Beta-Binomial allelic ratios (`truth_ase.tsv`), cis-sQTL haplotype junction shifts (`truth_asj.tsv`), and phased `HP:i:1|2` + `PS:i` SAM tags.
- **Splicing Events & Adversarial Cases:** `SE`, `A5SS`, `A3SS`, `MXE`, `RI` (intron retention), `NAGNAG` (`±3 bp` tandem acceptors), ultra-short micro-exons (`6..=27 bp` with nearby indels), unannotated skipped cassette exons (`Ψ = 0`), and cohort-level `FRASER 2.0` splicing outliers realised in reads (`pulsar-sim cohort`, below).
- **Strand-Aware RNA Editing:** `ADAR` (`A→G` on `+`, `T→C` on `-` in `5'-UAG-3'` / `Alu` clusters) and `APOBEC` (`C→T` on `+`, `G→A` on `-` in `5'-UCA-3'`) recorded in `truth_editing.tsv` and excluded from `truth_variants.vcf`.
- **Aligner-Agnostic Scoring (`pulsar-sim score`):** Evaluates any SAM/BAM/VCF/TSV output against ground truth across mapping accuracy, base-level CIGAR/indel accuracy, splice junction F1 (`0 bp` and `±10 bp`), SNP/indel F1, RNA editing false-positive rate, MEC switch error & phase block N50, ASE Spearman *r* and ASJ F1; `score-outliers` / `score-counts` / `score-junction-counts` score caller p-values, gene counts and FRASER junction counts against cohort truth.

## What's new in v0.2

- **Platforms:** `sr` PE / SE (2x75–2x250, any strandedness), `ont-cdna`, `ont-drna` (RNA004 default, RNA002), PacBio `hifi` (Kinnex FLNC, Revio Q40 / Q50 binning); one streaming engine, byte-identical output for any `--threads`.
- **Events:** `[[event]]` / `[[sample_event]]` exon skip, intron retention, alt 5'/3' site, pseudoexon, sQTL, PTC / NMD, allelic imbalance, monoallelic, read-through (DoG, chimera), gene fusions (translocation, inversion, deletion/read-through, duplication; split + supplementary truth records), each with its causal variant in truth. Structural events edit every isoform that uses the edited introns, and a defaulted PTC lands where NMD acts (`results/H11b_sr_event_screen.md`).
- **Cohort / expression model:** Gamma-Poisson counts fitted to GTEx v8 LCL (20 decaying latent factors, gene-specific confounder sensitivity, trended + hypervariable dispersion), OUTRIDER-style residual-z truth for injected expression outliers, tracer outliers for power studies, FRASER-style splicing outliers (`results/H12_expression_model.md`).
- **Noise:** calibrated background splicing noise (shifted sites, skipped exons; `splicing_noise` in truth), nascent pre-mRNA, empirical long-read 5'/3' end loss, refitted ONT cDNA quality (`results/H13b_simulator_gaps.md`).
- **Realism vs other simulators (H13 / H13b):** against Polyester, RSEM, ART, Flux, BEERS2, Trans-NanoSim, PBSIM3, IsoSeqSim and SQANTI-SIM on held-out real runs, pulsar-sim has the most metric cells within the real-vs-real floor on `sr`, ONT cDNA and HiFi, and ties Trans-NanoSim on RNA004 HEK293T (H4b gate). It is the only one with verified truth for all 9 feature classes; it is not the fastest (ART / RSEM / PBSIM3 are; most of pulsar-sim's time is loading GRCh38 + GENCODE).

### Benchmarks

| Id | Question | Result |
|---|---|---|
| H4 / H4b / H4c / H4d | realism vs real Geuvadis, SG-NEx, ONT RNA004, PacBio; out-of-sample; RNA004 structure; `sr` mechanisms | [H4](results/H4_realism.md), [H4b](results/H4b_out_of_sample.md), [H4c](results/H4c_rna004.md), [H4d](results/H4d_sr.md) |
| H5 | every PULSAR platform end to end | [H5](results/H5_e2e.md) |
| H6 | whole-genome scaling | [H6](results/H6_whole_genome_scaling.md) |
| H7 / H7b / H7c / H7d | rare-disease cohorts through PULSAR; 100-sample all-event cohort; library types; two-pass | [pilot](results/H7_pilot.md), [H7](results/H7_cohort.md), [H7b](results/H7b_cohort.md), [H7c](results/H7c_cohort.md), [H7c libraries](results/H7c_library_types.md), [H7d](results/H7d_two_pass.md) |
| H8 | CIGAR indel recall | [H8](results/H8_indel_recall.md) |
| H9 | event x platform coverage | [H9](results/H9_event_matrix.md) |
| H10 | PULSAR vs established aligners | [H10](results/H10_competitor_benchmark.md) |
| H11 / H11b | other library types; short-read event-screen misses | [H11 expression](results/H11_expr_calibration.md), [H11b](results/H11b_sr_event_screen.md) |
| H12 | fitted expression model, calibrated outlier callers; ≥60 samples for 80% recall at \|z\|≥10; aberrant-sample detection | [H12](results/H12_expression_model.md) |
| H13 / H13b | cross-simulator benchmark; gap closers | [H13](results/H13_cross_simulator.md), [H13b](results/H13b_simulator_gaps.md) |
| H14 | junction-outlier caller: beta-binomial benchmark caller; matched-budget comparison and Rust screen ablation for the PULSAR CLI (keep the shipped screen, N ≥ 100) | [H14](results/H14_junction_threshold.md) |
| H16 | per-sample 1000G genotypes + GTEx eQTL aFC / sQTL vs 80 held-out Geuvadis: eQTL recovery ρ 0.69, ASE at het lead eQTLs ρ 0.37, ref ratio matched; no added OUTRIDER background (4/6 gates) | [H16](results/H16_cohort_genotypes.md) |
| H21 | per-sample technical covariates (pre-mRNA, 3' degradation, chrM / rRNA share) bootstrapped from 80 Geuvadis libraries + winner's-curse eQTL correction vs 80 held-out: mt matched, bias3 / intronic / rRNA much closer but not within gates, junction median / p90 matched but one extreme sample; eQTL excess only 1.57x -> 1.43x (2/5 gates) | [H21](results/H21_cohort_confounders.md) |
| H17 | gene fusions: Seraseq v4 panel on GRCh38 (15 / 16 on GENCODE exon boundaries); Arriba recall 0.95, CTAT-LR-Fusion (HiFi) 0.83 at >= 3 reads; K562 BCR-ABL1 split / discordant within 1.5x only with a quantile-matched insert model | [H17](results/H17_fusions.md) |
| H18 | `aligner.gtf` with 10% of isoforms hidden: novel-junction recall by class (PULSAR / STAR / HISAT2) | [H18](results/H18_aligner_gtf.md) |
| H19 | poison exon (SCN1A 20N): observed Ψ and gene-count drop match the model; PULSAR sees it | [H19](results/H19_poison_exon.md) |
| H20 | opt-in library prep (`[libprep]`) fitted on 4 Geuvadis runs vs 4 held-out: GC curve r 0.975 (default 0.18), duplicate fraction and library size within the real spread, start composition 3.2x closer but above the floor on 3/4, duplicate-set tail too light (3/5 gates) | [H20](results/H20_library_prep.md) |
| H20b | per-molecule Beta PCR efficiency for the duplicate-set tail: shape improves (JSD 0.039 -> 0.033) but stays 3x the floor; the real tail sits at rRNA / chrM / IG / ACTB / EEF1A1 loci, not in PCR skew (2/4 gates) | [H20b](results/H20b_dup_tail.md) |
| H22 | `[[loci]]` rRNA / chrM contamination + Dirichlet-process fragment hot spots, cohort `exact_library_size`, junction-tail diagnosis vs held-out Geuvadis: sets >= 5 7x closer (0.0025 -> 0.018, real 0.032) and set-size JSD 3x lower, library size matched (KS 0.83 -> 0.21); the 8,309-call sample was an H21 calibration artefact (fixed); the train-mean rDNA share overshoots held-out runs and inflates rRNA / intronic / junction calls (1/5 gates) | [H22](results/H22_rrna_loci.md) |

### Defaults

| Setting | v0.1 / before H12–H13b | v0.2 |
|---|---|---|
| Cohort count model | NB, 2 latent factors (SD 0.2), batch SD 0.3, `alpha = 0.05 + 1.5/mu`, scatter 0.5 | GTEx LCL fit (see `cohort.toml` below) |
| Expression outliers | `|z| = 3` of the total cohort SD | fold change, `|log2 FC|` log-uniform 0.5–1 (30 %) or 1–log2 10; truth `z_resid` |
| Splicing noise (`--splice-noise`, scale) | none | `1.0` = fitted rate per platform |
| Pre-mRNA fraction (`--pre-mrna`) | 0 | `sr` 0.0472, `ont-cdna` 0.0654, RNA004 / RNA002 / HiFi 0 |
| Long-read ends | 3'-anchored, 5' truncation | empirical joint 5'/3' loss per length bin for cDNA, RNA004, HiFi; RNA002 unchanged |
| ONT cDNA quality | SG-NEx K562 direct cDNA | SG-NEx Hct116 PCR cDNA |
| Structural events / default PTC | parent isoform only / 1/3 of spliced length | every isoform using the edited introns / inside the NMD-eligible part |

These apply to `simulate` and `cohort` with `--mode` or with no mode (bare = `--mode sr`). Scenario presets
(`--scenario`) keep splicing noise and pre-mRNA at 0, and so does a `--config` TOML without
`splice_noise` / `pre_mrna_fraction` keys, so saved configs reproduce. H7b, H7c and H11 were simulated
before these defaults (H11 `sr` and long-read cohorts would now gain splicing-noise junctions, nascent
RNA and, for long reads, two-sided end loss; their counts used `latent_factors = 3`, `residuals = "t5"`,
`expression_outlier_z = 3` and would now follow the GTEx-fitted model);
they are not re-run, and their numbers hold for the commit each one names. H12's re-simulation already used
the fitted count model but no splicing noise or pre-mRNA.

## Platforms, Libraries & Performance

| Platform (`--mode`) | Library options | Error / quality model (fitted on real data, `results/H4_realism.md`) |
|---|---|---|
| `sr` Illumina PE / SE (`--single`), 2x75–2x250 | `--strandedness reverse` (dUTP, default, 1% antisense leakage) / `forward` / `unstranded`; LogNormal inserts; adapter + poly-G read-through when insert < read | per-cycle Markov quality (R1/R2), quality-calibrated substitutions, optional NovaSeq Q-binning |
| `ont-drna` | sense, 3'-anchored with 5' truncation, `U` alphabet; `--drna-chemistry rna004` (default) / `rna002` | RNA004: ONT open-data HG002 spectrum + quality (Dorado HAC; other basecaller setups differ more than the model error, see `H4b`); RNA002: SG-NEx; homopolymer deletions, internal-adapter chimeras |
| `ont-cdna` | unstranded (50/50), internal priming at A-rich stretches | SG-NEx cDNA spectrum, ligation chimeras |
| `hifi` (Iso-Seq / Kinnex) | sense FLNC | PacBio Kinnex Revio FLNC spectrum (indels: mean of 3 public Revio runs) + binned quality, `--hifi-quality-bins revio-q40` (default) / `revio-q50`, homopolymer deletions, 2.1% chimeras; truncated-array rate opt-in |

Configs saved before the RNA004 default have no `drna_chemistry` key and now load as `rna004`; add `drna_chemistry = "rna002"` to reproduce an old dRNA run. With a GENCODE GTF, isoforms are weighted from its tags: `Ensembl_canonical` 10×, `retained_intron` 0.3×, and non-poly(A) small-RNA genes 0.01×. Transcript-level rows in `--expression-tsv` override them; gene-level rows keep them for the split between isoforms.

- **Streaming engine:** bounded memory (~170–245 MB synthetic across SR / ONT cDNA / HiFi, ~4.0 GB on GRCh38 + GENCODE v46 via single-pass parallel exon+CDS GTF streaming), chunk-boundary-invariant spec-conformant BGZF `truth.bam` (`samtools quickcheck`-clean) and `--gzip` FASTQ (byte-identical for any `--threads`), optional `truth.sam` (`--no-sam`), per-file SHA-256 in `truth.prov.json`.
- **Throughput:** ~250k SR read pairs/s, ~110k ONT cDNA reads/s, and ~100k HiFi reads/s with BAM + FASTQ.gz on 16 threads (synthetic); 200k SR pairs on GRCh38 + GENCODE v46 in 8.1 s; `realism --real-fastq` streams up to `--max-reads` with exact integer Phred histograms (`-75%` RSS, `2.15×` faster on SG-NEx cDNA).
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
gene = "ENSG00000093072"  #   | allelic_imbalance | monoallelic | readthrough_dog | readthrough_chimera | poison_exon | fusion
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
`readthrough_dog {fraction, decay_len?}`, `readthrough_chimera {fraction, downstream_gene?}`,
`poison_exon {exon | start/end, psi | psi_h1/psi_h2, nmd_escape?, pos?, alt?, haplotype?}`.
A poison exon (`exon` of `tx` / the longest isoform, or any `start`..`end`) is spliced into every annotated
isoform whose intron contains it at pre-NMD inclusion Ψ; an inclusion copy whose first in-frame stop (frame of
the isoform's longest ORF) is a new PTC > 55 nt upstream of its last exon junction survives NMD with `r`
(default 0.25, `1` with `--nmd-inhibition`), so observed Ψ = Ψr / (Ψr + 1 − Ψ) and the gene loses
`Ψ(1 − r)` of those isoforms' molecules. Copies without such a PTC escape NMD (`nmd_targets` in `params`);
an exon that triggers NMD in no isoform is rejected. `params` also gives `psi_obs_h1/h2`, `gene_scale_h1/h2`,
`ptc_pos_1b` and `annotated_exon`; `pos` adds a causal SNV on `haplotype` (default 1).
Poison-exon preset: `presets/poison_exon_scn1a.toml` (SCN1A 20N, chr2:166007230-166007293, the GENCODE v46 /
Ensembl exon in legacy intron 20; Tang et al. 2025 *JCI Insight*, PMID 39946203).

`fusion {gene|tx, exon|pos, partner_gene|partner_tx, partner_exon|partner_pos, fraction?, haplotype?, reciprocal?}`.

```toml
[[event]]
id = "EML4-ALK"            # Seraseq v4 E13;A20, GRCh38 + GENCODE v46 (results/H17_fusions.md)
kind = "fusion"
tx = "ENST00000318522.10"  # 5' partner: head = exons 1..13 (`exon`), or up to base `pos`
exon = 13
partner_tx = "ENST00000389048.8"  # 3' partner: tail = exons 20.. (`partner_exon`), or from `partner_pos`
partner_exon = 20
fraction = 0.5             # share of the carrier haplotype's 5' partner molecules (default 0.5)
haplotype = 1              # carrier (default 1)
# reciprocal = true        # also express the 3' partner head + 5' partner tail
```

An intronic `pos` keeps the intronic sequence up to the breakpoint; the SV class follows from the
partners' chromosomes, strands and order. Reads crossing the junction get one truth record per partner
(longest = primary, others supplementary `0x800` with `SA:Z`; mates point at each other's primary),
each verified on its own chromosome. Truth: `truth_fusions.tsv` (BEDPE junction bases + class, CDS
frame from GTF `CDS` lines, DNA breakpoints, split reads, spanning pairs, expected / observed
molecules), `truth_fusions.fa`, and a VCF 4.3 `BND` pair per fused transcript in `truth_variants.vcf`
(exon-boundary breakpoints put the DNA break mid-intron). Score callers with
`pulsar-sim score-fusions --truth truth_fusions.tsv --calls <Arriba | STAR-Fusion / CTAT-LR-Fusion | BEDPE> [--tolerance 10]`.
Real clinical example: `presets/clinical_deep_intronic.toml` (TIMMDC1 c.596+2146A>G, an 80 bp cryptic pseudoexon at chr3:119515860-119515939 on GRCh38 + GENCODE v46, checked against Ensembl, the reference motifs and SpliceAI).
Truth: `truth_events.tsv` (expected vs observed haplotype molecule counts), `truth_dog.tsv`,
chimera junctions in `truth_junctions.tsv` (`event_kind = readthrough_chimera`), causal variants in
`truth_variants.vcf` (`ID` / `INFO/EVENT`).

## Aligner annotation (`aligner.gtf`)

`transcripts.gtf` is the truth: every simulated isoform, events included. `--aligner-gtf-hide-fraction <f>`
(TOML `aligner_gtf_hide_fraction`; off by default, outputs then unchanged) also writes `aligner.gtf`, the
annotation to give an aligner: annotated isoforms only (no event-derived or unannotated isoforms), minus a
seeded fraction `f` of the multi-exon ones (drawn per transcript id, so every cohort sample hides the same; a
cohort writes one `cohort/aligner.gtf`). Truth: `truth_hidden_transcripts.tsv`
(`tx_id gene_id chrom strand exons novel_introns`) and, per sample, `truth_junction_novelty.tsv`
(`junction_id novelty`, one row per `truth_junctions.tsv` row): `annotated` (intron in `aligner.gtf`),
`novel_in_catalog` (both splice sites are sites of `aligner.gtf` introns), `novel_not_in_catalog`; matched by
coordinate, strand-agnostic, as an aligner sees them (SQANTI-SIM's FSM / NIC / NNC idea, reimplemented).

## Library prep (`[libprep]`)

Opt-in `sr` library artefacts, as a `[libprep]` table in `--config` or bare keys in `--libprep <file>`
(`simulate` and `cohort`). Unset keys change no output byte (H20 gate 1). `presets/libprep_geuvadis.toml` is
fitted on four Geuvadis TruSeq 2x75 libraries (`results/H20_library_prep.md`, H20b). The H22 fit with GRCh38
`[[loci]]` is the separate, experimental `presets/libprep_geuvadis_h22.toml` (a share locus must exist on the
reference): its rDNA share (5.8 %, a train mean) is above most held-out libraries and inflates rRNA / intronic /
junction calls (`results/H22_rrna_loci.md`), so it is not the default preset.

```toml
start_bias_r1 = [[0.47, 1.63, 1.28, 0.66], ...]  # per read position: A, C, G, T weight (random-hexamer priming)
start_bias_r2 = [...]                             # same for R2 (paired-end)
frag_gc_curve = [1.0, ..., 0.66]                 # fragment-GC weight at GC 0, 1/n, ..., 1 (alpine-style)
frag_gc_sample_sd = 0.0                          # per-sample exponent a = exp(sd z) on the curve (cohorts vary)
pcr_cycles = 15                                  # branching-process PCR: 0 = off
pcr_efficiency = 0.5                             # mean per-cycle copy probability
pcr_library_size = 62870000                      # unique molecules entering PCR (library complexity)
pcr_efficiency_concentration = 20.0              # per-molecule efficiency ~ Beta(c mu, c (1 - mu)); 0 = one efficiency
start_bias_sample_sd = 0.049                     # per-sample exponent on the start weights (bias strength varies)
umi_len = 8                                      # UMIs: 0 = off
umi_error_rate = 0.001                           # per-base UMI substitution rate per read
umi_location = "name"                            # "name" (qname_UMI) | "comment" (FASTQ `RX:Z:UMI`)
loci_share_sdlog = 0.0                           # per-sample factor exp(sd z) on every locus share
[[loci]]                                         # repeatable; `[[libprep.loci]]` inside --config
chrom = "chr21"                                  # 0-based half-open [start, end)
start = 8_205_000
end = 8_213_000
share = 0.01                                     # library share of unspliced genomic fragments (residual rRNA)
theta = 5000.0                                   # Dirichlet-process concentration of the locus' fragments; 0 = uniform
```

- **Start / GC bias:** each fragment is chosen among 32 candidate (start, length) draws with probability
  proportional to R1-start x R2-start x GC weight (sampling-importance-resampling), so start composition and
  fragment GC follow the fitted weights while expression is unchanged.
- **PCR duplicates:** copy numbers after `pcr_cycles` Galton-Watson cycles, reads per molecule
  Poisson(`N reads / (library_size E[N])`), conditioned on >= 1; a family is written as adjacent reads
  (BAM flag `0x400` on all but the first; families never exceed 1024 reads). A duplicate copies its original's
  molecule, fragment and strand and has its own sequencing errors (also with the older `pcr_dup_rate`, which
  before this release gave duplicates `frag_len_mean` instead of the original's length).
- **Loci (H22):** `share` adds unspliced genomic fragments of the locus (truth `event_kind` `contamination`,
  gene id `locus_<chrom>_<start>_<end>`; read on `+`); every other molecule keeps `1 - sum share`. With `theta`,
  the fragments of molecules in the locus (its own and those of overlapping transcripts) are draws from a
  Dirichlet process (stick-breaking hot spots seeded per transcript): `n` molecules hold
  `theta ln(1 + n / theta)` distinct fragments (Ewens / Antoniak), so positional duplicate sets appear at highly
  covered loci without PCR. `theta` is split among a locus' transcripts by expected molecules.
- **UMIs:** one random UMI per family, read with independent errors; `truth_umi.tsv`
  (`qname family umi_true umi_read`, `family` = the original's read name).

## Expression & Cohorts

Baseline gene TPM ~ `LogNormal(ln 10, 1.5)` (or `--expression-tsv` salmon `quant.sf` / RSEM / `id<TAB>TPM`,
gene or transcript ids). Short-read fragments are allocated ∝ TPM × effective length; long-read molecules ∝ TPM.

```bash
pulsar-sim cohort --samples 12 --cases 6 --design cohort.toml --out-dir out/cohort [--fasta ref.fa --gtf genes.gtf] [--threads 8]
```

**Sharding (many nodes).** Samples are independent given the seed, so a large cohort can run as `N` jobs
with the same arguments plus `--shard K/N` (0-based; job `K` simulates samples `i % N == K`, in design order)
and then one `--merge` job, which simulates nothing and writes `<out>/cohort/` from the per-sample
`<out>/<sample_id>/cohort_tally.json` sidecars (every run writes them; a missing one, or one from another design / seed, is an
error naming the path). All jobs need the same `--out-dir`, design, seed and inputs; the result is byte-identical to the
unsharded run. `--counts-only` is not shardable.

```bash
for k in $(seq 0 19); do sbatch --wrap "pulsar-sim cohort <args> --out-dir out/cohort --shard $k/20"; done
pulsar-sim cohort <args> --out-dir out/cohort --merge   # after all shards finish
```

```toml
# cohort.toml (all keys optional; defaults shown = GTEx v8 LCL fit, results/H12_expression_model.md)
depth = 1000000.0            # mean library size (molecules); s_i ~ LogNormal(ln depth, depth_sdlog)
depth_sdlog = 0.262
exact_library_size = false   # true: rescale each sample's expected molecules to s_i (effects change composition only)
batches = 1                  # round-robin; gamma_gb ~ N(0, batch_sd^2) when > 1
batch_sd = 0.0               # batch effects are absorbed by the latent factors
latent_factors = 20          # h_i ~ N(0, I_q), W_gk ~ N(0, (latent_sd * latent_decay^(k-1))^2)
latent_sd = 0.0906
latent_decay = 0.777
latent_gene_sdlog = 0.825    # per-gene confounder sensitivity c_g ~ LogNormal(0, tau^2)
sex_sd = 0.0
dispersion_a0 = 0.0233       # alpha_g = (a0 + a1/mu_g^p) * exp(N(0, scatter_sd^2) + hv_shift * Bernoulli(hv_frac))
dispersion_a1 = 2.06
dispersion_power = 0.649
dispersion_scatter_sd = 1.02
dispersion_hv_frac = 0.0528
dispersion_hv_shift = 4.29
de_fraction = 0.05           # FC = 1.5 + Exp(1), random sign
residuals = "nb"             # Gamma-Poisson; "t5" = Student-t5 log residuals (stress test, redrawn at |t| > 8)
expression_outlier_freq = 1e-3
expression_outlier_modest_frac = 0.3   # |log2 FC| log-uniform in [0.5, 1); the rest in [1, log2 max_fc]
expression_outlier_max_fc = 10.0
expression_tracer_z = []     # tracer outliers at fixed residual |z| (power studies)
expression_tracers_per_z = 0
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

**Per-sample genotypes (population cohorts).** With `genotype_vcf` each sample gets the phased
haplotypes of its `genotype_samples` entry (one per sample, in sample order) instead of the shared
`--vcf` / synthetic genotype; `qtl_tsv` adds genotype-driven cis-QTLs. The VCF is re-read for one sample
at a time and applied as a variant overlay on a fork of the shared plan (no genome copy); RNA editing
sites at a sample's own variants are dropped. Unset, every output is byte-identical to before.

```toml
genotype_vcf = "panel.vcf.gz"        # multi-sample phased VCF, e.g. 1000G 30x subset to exons + QTL sites
genotype_samples = ["HG00096", "NA18486"]
qtl_tsv = "qtl.tsv"                  # header, then: kind gene_id variant_id effect tx_id
```

- `eqtl` rows (`variant_id` = `chrom_pos_ref_alt`, GTEx style, `effect` = `log2` aFC, `tx_id` `.`): haplotype
  `h` expresses `e_h = 2^(sum aFC x alt_h)`; the gene's NB mean is scaled by `(e_1 + e_2) / 2` over its cohort
  mean (so the baseline stays the cohort average) and its H1 allelic ratio is `e_1 / (e_1 + e_2)`
  (allelic fold change model, Mohammadi et al. 2017). `truth_ase.tsv` marks these genes `genotype_eqtl`.
- `sqtl` rows (`effect` = isoform-share change per alt allele on `tx_id`): the isoform's share on
  haplotype `h` is `p0 + (alt_h - AF) x effect` (`AF` = cohort alt frequency), applied as an `sqtl` event
  `sQTL:<gene>:<variant>` in the sample's `truth_events.tsv` (not in `cohort/truth_sample_events.tsv`).
- QTLs whose variant is not in the VCF, eQTLs of genes not simulated and sQTL targets without an
  expressed sibling isoform are dropped. `cohort/truth_qtl.tsv` lists the applied ones
  (`kind gene_id variant_id effect tx_id <sample_1> ...`, phased `H1|H2` alt dosage per sample) and
  `samples.tsv` gains a `genotype_sample` column. `[[sample_event]]`s still apply on top.
  `scripts/cluster/h16_prep.py` builds such a table from GTEx v8 LCL eGenes / sGenes (H16).

**Technical covariates and winner's-curse correction (H21).** Real libraries differ in RNA quality and
composition; `technical_tsv` gives each sample one row (drawn with replacement, seeded per sample) of a table
of technical parameters fitted on real libraries, i.e. their joint empirical distribution:

```toml
technical_tsv = "presets/technical_geuvadis_lcl.tsv"   # 80 Geuvadis LCL libraries (H21 fit set); other columns ignored
eqtl_winners_curse = true                             # needs qtl_tsv columns z, z_threshold for eqtl rows
```

- `pre_mrna_fraction`: the sample's nascent pre-mRNA share (intronic reads).
- `degradation_per_kb` (`--degradation` for `simulate`, `sr` only): RNA broken before poly(A) capture keeps only
  fragments with no break between them and the 3' end, so fragment starts `d` kb from the 3' end have density
  `exp(-k d)` (Gallego Romero et al. 2014; transcript integrity, Wang et al. 2016).
- `mt_fraction`, `rrna_fraction`: expected library share of chrM genes / nuclear `rRNA` + `rRNA_pseudogene`
  genes (GTF `gene_type`); every other gene is rescaled so the library size is unchanged.
- Library size uses the existing `depth` / `depth_sdlog`. `samples.tsv` gains `technical_row pre_mrna_fraction
  degradation_per_kb mt_share rrna_share` (expected shares). Counts-only cohorts use the composition only.
- `eqtl_winners_curse`: GTEx lead-eQTL effects are inflated by selection on significance; each eQTL `effect`
  is multiplied by `z~ / z`, `z~` = mean of the significance-conditional likelihood `phi(z - mu) / P(|Z + mu| >= c)`
  (Ghosh, Zou & Wright 2008; Zhong & Prentice 2008), from `qtl_tsv` columns 6-7 `z` (slope / SE) and
  `z_threshold` (`c`). `scripts/cluster/h21_prep.py` adds them from the GTEx eGenes table.

Unset, every output is byte-identical to before (`scripts/cluster/h21_identity.sh`).

The sample's `truth_events.tsv` and `truth_variants.vcf` hold shared + private events / variants;
`cohort/truth_sample_events.tsv` lists every private event as simulated
(`sample_id event_id kind gene_id chrom start_0b end_0b haplotype expected_aaf expected_obs_share
obs_mols_h1 obs_mols_h2 observed_aaf gene_mols_h1 gene_mols_h2`). The cohort `transcripts.gtf` is the
shared annotation (private event isoforms are not in it).
`<out>/cohort/` holds `reference.fa`, `transcripts.gtf`, `design.toml` and:

| File | Columns |
|---|---|
| `samples.tsv` | `sample_id group batch sex library_size realised_molecules latent_1..q [genotype_sample] [technical_row pre_mrna_fraction degradation_per_kb mt_share rrna_share]` |
| `truth_qtl.tsv` | `kind gene_id variant_id effect tx_id <sample_1> ... <sample_N>` (genotype cohorts only; `H1\|H2` alt dosage) |
| `truth_counts.tsv` | `gene_id <sample_1> ... <sample_N>` — realised molecules (fragments) per gene, from the streamed tally |
| `truth_de.tsv` | `gene_id baseline_tpm base_mean dispersion log2_fc is_de` |
| `truth_expression_outliers.tsv` | `sample_id gene_id direction log2_fc z_resid sd_resid_log2 expected_mean expected_before expected_after realised_count cohort_median_count tracer` (`z_resid`: OUTRIDER-style residual z on the NB noise at the confounder-adjusted mean) |
| `truth_event_expression.tsv` | `sample_id gene_id event_id kind expected_mean expected_before realised_count log2_fc_realised z_resid_realised cohort_median_count` — expression effect of each private event |
| `truth_splicing_outliers.tsv` | `sample_id gene_id junction_id chrom intron_start_0b intron_end_0b strand baseline_psi target_psi delta_psi direction realised_junction_reads realised_gene_molecules cohort_median_junction_fraction` |

Limits: without `genotype_vcf` all cohort samples share one diploid genotype (variants, ASE priors,
editing sites) apart from `[[sample_event]]` causal variants; with it, ASE priors of non-eQTL genes and the
editing sites stay shared, variants outside the VCF regions (e.g. intronic, seen by pre-mRNA reads) are
absent, and GTEx sQTL magnitudes are drawn (GTEx gives normalised slopes, see H16); `transcripts.gtf` is the full simulated annotation
(give aligners `aligner.gtf`, above); `truth_counts` count fragments by gene of origin (no
strand-unaware overlap resolution).

## Architecture

- `crates/sim-core`: Pure, synchronous, zero-filesystem-I/O simulation engine and mandatory self-verifier.
- `crates/sim-io`: FASTA, GTF, VCF, FASTQ/FASTQ.gz, SAM/BAM, truth TSV/JSON readers/writers, and `.prov.json` / `.config.toml` sidecars.
- `crates/sim-score`: Truth-vs-alignment and cohort outlier evaluator.
- `crates/sim-cli`: `pulsar-sim` command-line interface.

## Licence

Licensed under either of [Apache License, Version 2.0](LICENSE-APACHE) or [MIT License](LICENSE-MIT) at your option.

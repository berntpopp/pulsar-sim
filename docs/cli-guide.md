# CLI & Simulation Guide

[← Documentation index](README.md)

Reference for `pulsar-sim` simulation subcommands, platform error models, biological events, aligner annotation masking, library preparation, cohort generation, and benchmark datasets. For scoring commands, presets, and benchmark ledgers, see [`scoring-and-scenarios.md`](scoring-and-scenarios.md); for scope limits and realism gaps, see [`known-limits.md`](known-limits.md).

---

## Subcommand Overview

| Subcommand | Purpose |
|---|---|
| `simulate` | Generate single-sample diploid FASTQ/FASTQ.gz, BGZF `truth.bam`, optional `truth.sam`, truth tables, VCF, and provenance sidecars |
| `matched` | Simulate all four platforms (`sr`, `ont-drna`, `ont-cdna`, `hifi`) from the same diploid reference and expression state |
| `cohort` | Simulate multi-sample case/control or population cohorts with GTEx-fitted NB counts, confounders, outliers, private events, and optional `--shard K/N` / `--merge` |
| `learn-profile` | Learn empirical error/quality parameters from an existing SAM/BAM into a TOML profile (`--profile`) |
| `realism` | Compare simulated truth distributions against a real BAM or FASTQ (`H4` gates) |
| `export-fixtures` | Export compact deterministic scenario fixtures (`< 200 KB`) and `MANIFEST.tsv` |
| `score`, `score-*` | Evaluate candidate SAM/BAM/VCF/TSV outputs against truth (see [`scoring-and-scenarios.md`](scoring-and-scenarios.md)) |

---

## Core Guarantees

- **Verified CIGAR & sequence replay:** Every read's CIGAR, sequence, and `NM` tag is checked against the reference before it is written, composing maternal (`H1`) and paternal (`H2`) phased SNVs/indels, spliced exon chains (`N`), and sequencing errors (`M/I/D/S`) into reference-coordinate `truth.bam` / `truth.sam`.
- **Allele-Specific Expression & Splicing (`ASE` / `ASJ`):** Beta-Binomial allelic ratios (`truth_ase.tsv`), cis-sQTL haplotype junction shifts (`truth_asj.tsv`), and phased `HP:i:1|2` + `PS:i` SAM tags.
- **Splicing Events & Adversarial Cases:** `SE`, `A5SS`, `A3SS`, `MXE`, `RI`, `NAGNAG` (`±3 bp` tandem acceptors), ultra-short micro-exons (`6..=27 bp` with nearby indels), unannotated skipped cassette exons (`Ψ = 0`), and cohort-level `FRASER 2.0` splicing outliers realized in reads.
- **Strand-Aware RNA Editing:** `ADAR` (`A→G` on `+`, `T→C` on `-` in `5'-UAG-3'` / `Alu` clusters) and `APOBEC` (`C→T` on `+`, `G→A` on `-` in `5'-UCA-3'`) recorded in `truth_editing.tsv` and excluded from `truth_variants.vcf`.
- **Streaming Determinism:** Bounded memory (~170–245 MB synthetic; about 4–6.3 GiB on GRCh38 + GENCODE v46 via single-pass parallel FASTA/GTF/VCF streaming), chunk-boundary-invariant BGZF `truth.bam` (`samtools quickcheck`-clean) and `--gzip` FASTQ (byte-identical for any `--threads`), optional `truth.sam` (`--no-sam`), and per-file SHA-256 checksums in `truth.prov.json`.

---

## Platforms, Libraries & `v0.2` Defaults

| Platform (`--mode`) | Library options | Fitted error / quality model ([`H4`](../results/H4_realism.md)) |
|---|---|---|
| `sr` Illumina PE / SE (`--single`), `2x75`–`2x250` | `--strandedness reverse` (dUTP default, 1% antisense leakage) / `forward` / `unstranded`; LogNormal inserts; adapter + poly-G read-through when insert < read | Per-cycle Markov quality (R1/R2), quality-calibrated substitutions, optional `--quality-binning` and `--two-colour` |
| `ont-drna` | Sense, 3'-anchored with 5' truncation, `U` alphabet; `--drna-chemistry rna004` (default) / `rna002` | RNA004: ONT open-data HG002 spectrum + quality (Dorado HAC; [`H4b`](../results/H4b_out_of_sample.md)); RNA002: SG-NEx; homopolymer deletions, internal-adapter chimeras |
| `ont-cdna` | Unstranded (50/50), `--internal-priming-rate` at A-rich stretches | SG-NEx Hct116 PCR cDNA spectrum, ligation chimeras |
| `hifi` (Iso-Seq / Kinnex) | Sense FLNC | PacBio Kinnex Revio FLNC spectrum + binned quality, `--hifi-quality-bins revio-q40` (default) / `revio-q50`, homopolymer deletions, 2.1% chimeras, opt-in `--kinnex-truncation-rate` |

With a GENCODE GTF, isoforms are weighted from GTF tags: `Ensembl_canonical` `10×`, `retained_intron` `0.3×`, and non-poly(A) small-RNA genes `0.01×`. Transcript-level rows in `--expression-tsv` override them; gene-level rows keep them for isoform splitting. Configs saved before the RNA004 default have no `drna_chemistry` key and now load as `rna004`; set `drna_chemistry = "rna002"` to reproduce an older dRNA run.

### `v0.2` vs `v0.1` Default Changes

| Setting | `v0.1` (pre-H12–H13b) | `v0.2` default |
|---|---|---|
| Cohort count model | NB, 2 latent factors (SD `0.2`), batch SD `0.3`, `alpha = 0.05 + 1.5/mu`, scatter `0.5` | GTEx v8 LCL fit (see `cohort.toml` below) |
| Expression outliers | `\|z\| = 3` of total cohort SD | Fold change: `\|log2 FC\|` log-uniform `0.5–1` (30%) or `1–log2 10`; truth `z_resid` |
| Splicing noise (`--splice-noise`) | None (`0`) | `1.0` (fitted rate per platform) |
| Pre-mRNA fraction (`--pre-mrna`) | `0` | `sr` `0.0472`, `ont-cdna` `0.0654`, RNA004 / RNA002 / HiFi `0` |
| Long-read ends | 3'-anchored, 5' truncation | Empirical joint 5'/3' loss per length bin for cDNA, RNA004, HiFi (RNA002 unchanged) |
| ONT cDNA quality | SG-NEx K562 direct cDNA | SG-NEx Hct116 PCR cDNA |
| Structural events / default PTC | Parent isoform only / `1/3` of spliced length | Every isoform using the edited introns / inside NMD-eligible region |

These defaults apply to `simulate` and `cohort` with `--mode` or bare `simulate` (`--mode sr`). Built-in `--scenario` presets and `--config` TOMLs without `splice_noise` or `pre_mrna_fraction` keys keep both at `0`. Old configs reproduce, except ONT dRNA runs: set `drna_chemistry = "rna002"` to match pre-RNA004 outputs.

---

## Biological Events (`[[event]]`)

Events target a gene or transcript ID of the synthetic genome or an external annotation (`--fasta ref.fa[.gz] --gtf ann.gtf[.gz]`), inline in `--config` ([`sim.toml`](../sim.toml)) or via `--events events.toml`. (Remember that `--config` files omitting `splice_noise` or `pre_mrna_fraction` default both to `0`; pass `--splice-noise` / `--pre-mrna` or set them in TOML if you want the `v0.2` background noise defaults.) Exon/intron numbers are 1-based in transcript (`5'->3'`) order; `start`/`end`/`pos` are 1-based genomic. Without `tx`, the longest annotated isoform of `gene` is used. Events apply in file order.

```toml
[[event]]
id = "SKIP3"               # unique; becomes tx suffix, VCF ID and INFO/EVENT
kind = "exon_skip"         # exon_skip | intron_retention | alt_ss | pseudoexon | sqtl | ptc_nmd
gene = "ENSG00000093072"   #   | allelic_imbalance | monoallelic | readthrough_dog | readthrough_chimera | poison_exon | fusion
exon = 3
psi = 0.3                  # or psi_h1 / psi_h2 (haplotype-specific)

[[event]]
id = "PTC1"
kind = "ptc_nmd"           # SNV on `haplotype`; NMD target iff > 55 nt upstream of the last EJ
gene = "ENSG00000093072"
haplotype = 1
nmd_escape = 0.2           # expected AAF = r / (1 + r)
```

### Event Parameters

- `intron_retention { intron, psi }`
- `alt_ss { intron, site = "a5ss"|"a3ss", shift, psi }`
- `pseudoexon { start, end, haplotype, psi, nmd_escape, pos?, alt? }` — disease-gene preset: [`presets/clinical_deep_intronic.toml`](../presets/clinical_deep_intronic.toml) (`TIMMDC1 c.596+2146A>G`)
- `sqtl { tx, psi_h1, psi_h2 }`
- `allelic_imbalance { aaf, haplotype }`
- `monoallelic { haplotype = silenced, leak? }`
- `readthrough_dog { fraction, decay_len? }`
- `readthrough_chimera { fraction, downstream_gene? }`
- `poison_exon { exon | start/end, psi | psi_h1/psi_h2, nmd_escape?, pos?, alt?, haplotype? }` — spliced into every annotated isoform whose intron contains it at pre-NMD `Ψ`; inclusion copies whose first in-frame stop (longest ORF) is a new PTC `> 55 nt` upstream of the last exon junction survive NMD with `r` (default `0.25`, `1.0` with `--nmd-inhibition`), giving observed `Ψ = Ψr / (Ψr + 1 − Ψ)` and gene loss `Ψ(1 − r)`. Disease-gene preset: [`presets/poison_exon_scn1a.toml`](../presets/poison_exon_scn1a.toml) (`SCN1A` 20N).
- `fusion { gene|tx, exon|pos, partner_gene|partner_tx, partner_exon|partner_pos, fraction?, haplotype?, reciprocal? }`

```toml
[[event]]
id = "EML4-ALK"                   # Seraseq v4 E13;A20 on GRCh38 + GENCODE v46 (results/H17_fusions.md)
kind = "fusion"
tx = "ENST00000318522.10"         # 5' partner: exons 1..13 (`exon`) or up to base `pos`
exon = 13
partner_tx = "ENST00000389048.8"  # 3' partner: exons 20.. (`partner_exon`) or from `partner_pos`
partner_exon = 20
fraction = 0.5                    # carrier haplotype 5' molecule share (default 0.5)
haplotype = 1                     # carrier (default 1)
# reciprocal = true               # also express 3' head + 5' tail
```

An intronic `pos` keeps intronic sequence up to the breakpoint; SV class follows from partner chromosomes, strands, and order. Junction-spanning reads receive one self-verified truth record per partner (longest = primary, others supplementary `0x800` with `SA:Z`). Truth outputs: `truth_events.tsv`, `truth_dog.tsv`, `truth_junctions.tsv` (`event_kind = readthrough_chimera`), `truth_fusions.tsv` (BEDPE junction bases, SV class, CDS frame, DNA breakpoints, split reads, spanning pairs), `truth_fusions.fa`, and causal variants / VCF 4.3 `BND` pairs in `truth_variants.vcf`.

---

## Aligner Annotation (`aligner.gtf`)

`transcripts.gtf` contains every simulated isoform including events. Setting `--aligner-gtf-hide-fraction <f>` (TOML `aligner_gtf_hide_fraction`; off by default) also writes `aligner.gtf` for aligners: annotated isoforms only, minus a deterministic seeded fraction `f` of multi-exon transcripts (identical across all samples of a cohort, which writes a single `cohort/aligner.gtf`). Accompanying truth files:

- `truth_hidden_transcripts.tsv` (`tx_id gene_id chrom strand exons novel_introns`)
- `truth_junction_novelty.tsv` (`junction_id novelty`: `annotated`, `novel_in_catalog`, or `novel_not_in_catalog`, coordinate-matched strand-agnostically)

---

## Library Prep (`[libprep]`)

Opt-in `sr` library artifacts configured via `[libprep]` in `--config` or bare keys in `--libprep <file>` (for both `simulate` and `cohort`). Unset keys change zero output bytes ([`H20`](../results/H20_library_prep.md)). Shipped presets: [`presets/libprep_geuvadis.toml`](../presets/libprep_geuvadis.toml) (default fitted Geuvadis TruSeq 2x75) and experimental GRCh38 [`presets/libprep_geuvadis_h22.toml`](../presets/libprep_geuvadis_h22.toml) (with rDNA/chrM `[[loci]]`; see [`H22`](../results/H22_rrna_loci.md)).

```toml
start_bias_r1 = [[0.47, 1.63, 1.28, 0.66], ...]  # per read position A, C, G, T weights
start_bias_r2 = [...]                             # R2 paired-end weights
frag_gc_curve = [1.0, ..., 0.66]                  # fragment-GC weight at GC 0, 1/n, ..., 1
frag_gc_sample_sd = 0.0                           # per-sample curve exponent a = exp(sd z)
pcr_cycles = 15                                   # Galton-Watson PCR cycles (0 = off)
pcr_efficiency = 0.5                              # mean per-cycle copy probability
pcr_library_size = 62870000                       # unique molecules entering PCR
pcr_efficiency_concentration = 20.0               # Beta(c mu, c (1 - mu)) per molecule; 0 = fixed
start_bias_sample_sd = 0.049                      # per-sample start-bias exponent
umi_len = 8                                       # UMIs (0 = off)
umi_error_rate = 0.001                            # per-base UMI substitution rate
umi_location = "name"                             # "name" (qname_UMI) | "comment" (FASTQ `RX:Z:UMI`)
loci_share_sdlog = 0.0                            # per-sample exp(sd z) factor on locus shares
[[loci]]                                          # repeatable; `[[libprep.loci]]` inside --config
chrom = "chr21"                                   # 0-based half-open [start, end)
start = 8_205_000
end = 8_213_000
share = 0.01                                      # unspliced genomic fragment share (residual rRNA)
theta = 5000.0                                    # Dirichlet-process concentration; 0 = uniform
```

- **Start / GC bias:** Sampling-importance-resampling over 32 candidate `(start, length)` draws weighted by `R1-start × R2-start × GC` while preserving transcript expression.
- **PCR duplicates:** Copy counts from `pcr_cycles` Galton-Watson cycles and `Poisson(N / (library_size E[N]))` conditioned on `>= 1` (capped at 1024 per family; BAM `0x400` on duplicates, preserving original fragment length and independent sequencing errors).
- **Loci (`H22`):** Adds unspliced `contamination` fragments (`gene_id = locus_<chrom>_<start>_<end>`); with `theta > 0`, fragments follow a Dirichlet-process stick-breaking hot-spot model producing positional duplicate sets without PCR.
- **UMIs:** One random UMI per family with independent read errors recorded in `truth_umi.tsv` (`qname family umi_true umi_read`).

---

## Expression & Cohorts

Baseline gene TPM follows `LogNormal(ln 10, 1.5)` or `--expression-tsv` (salmon `quant.sf`, RSEM, or `id<TAB>TPM`). Short-read fragments allocate proportionally to `TPM × effective_length`; long-read molecules proportionally to `TPM`.

> **Shared-genotype default & cohort size:** Without `genotype_vcf`, every sample in a cohort shares one diploid genotype (apart from proband-private `[[sample_event]]` causal variants). Even with `genotype_vcf`, non-eQTL ASE priors and RNA editing sites remain shared. PULSAR's `splice-screen` and `outrider` require at least `25` samples by default (`--samples 25`). See [`known-limits.md`](known-limits.md) for all cohort limits and realism gaps.

```bash
pulsar-sim cohort --samples 25 --cases 12 --design cohort.toml --out-dir out/cohort \
  [--fasta ref.fa --gtf genes.gtf] [--threads 8]
```

### Multi-Node Sharding (`--shard` / `--merge`)

Samples are independent given the seed. Split large cohorts across `N` workers (`0 <= K < N`, simulating samples `i % N == K`) and run one `--merge` job afterward using the per-sample `cohort_tally.json` sidecars. Output is byte-identical to an unsharded run (`--counts-only` cannot be sharded):

```bash
for k in $(seq 0 19); do
  sbatch --wrap "pulsar-sim cohort <args> --out-dir out/cohort --shard $k/20"
done
pulsar-sim cohort <args> --out-dir out/cohort --merge
```

### Cohort Design (`cohort.toml`)

```toml
# All keys optional; defaults shown = GTEx v8 LCL fit (results/H12_expression_model.md)
depth = 1000000.0            # mean library size (molecules); s_i ~ LogNormal(ln depth, depth_sdlog)
depth_sdlog = 0.262
exact_library_size = false   # true: rescale each sample's expected molecules to s_i
batches = 1                  # round-robin; gamma_gb ~ N(0, batch_sd^2) when > 1
batch_sd = 0.0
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
residuals = "nb"             # Gamma-Poisson; "t5" = Student-t5 log residuals (redrawn at |t| > 8)
expression_outlier_freq = 1e-3
expression_outlier_modest_frac = 0.3
expression_outlier_max_fc = 10.0
expression_tracer_z = []     # tracer outliers at fixed residual |z| (power studies)
expression_tracers_per_z = 0
splicing_outlier_freq = 1e-3
splicing_delta_min = 0.2
splicing_delta_max = 0.8
```

### Proband-Private Events (`[[sample_event]]`)

Add `[[sample_event]]` tables in `cohort.toml` with `sample = "<sample_id>"` (`CTRL_NN` / `CASE_NN`) plus any `[[event]]` fields. Samples without private events reuse the shared plan; samples with private events fork only the touched transcripts without copying the genome. In `v0.2.8`, cohorts without per-sample genotypes also emit a shared cohort VCF cleanly without per-sample duplication.

```toml
[[sample_event]]
sample = "CASE_01"
id = "PE_CASE01"
kind = "pseudoexon"
gene = "ENSG00000093072"
haplotype = 1
psi = 0.6
nmd_escape = 0.3
```

### Per-Sample Genotypes & cis-QTLs (`H16`)

```toml
genotype_vcf = "panel.vcf.gz"        # multi-sample phased VCF
genotype_samples = ["HG00096", "NA18486"]
qtl_tsv = "qtl.tsv"                  # header: kind gene_id variant_id effect tx_id
```

- **`eqtl` rows** (`variant_id = chrom_pos_ref_alt`, `effect = log2` aFC, `tx_id = .`): haplotype `h` expresses `e_h = 2^(sum aFC * alt_h)`, scaling the NB mean by `(e_1 + e_2) / 2` over its cohort mean and setting H1 allelic ratio `e_1 / (e_1 + e_2)` (marked `genotype_eqtl` in `truth_ase.tsv`).
- **`sqtl` rows** (`effect` = isoform-share shift per alt allele on `tx_id`): `p0 + (alt_h - AF) * effect`, recorded as `sQTL:<gene>:<variant>` in the sample's `truth_events.tsv`.
- Applied QTLs and phased `H1|H2` dosages are written to `cohort/truth_qtl.tsv`; `samples.tsv` gains `genotype_sample`. Helper script: [`scripts/cluster/h16_prep.py`](../scripts/cluster/h16_prep.py).

### Technical Covariates & Winner's-Curse Correction (`H21`)

```toml
technical_tsv = "presets/technical_geuvadis_lcl.tsv"  # 80 Geuvadis LCL libraries
eqtl_winners_curse = true                             # requires qtl_tsv columns z, z_threshold
```

Samples draw a seeded row (with replacement) specifying `pre_mrna_fraction`, `degradation_per_kb` (`--degradation` in `simulate`, `sr` only; exponential `exp(-k d)` 3' bias), `mt_fraction`, and `rrna_fraction`. Enabling `eqtl_winners_curse` adjusts inflated GTEx lead-eQTL slopes via significance-conditional likelihood (`scripts/cluster/h21_prep.py`). Unset, outputs remain byte-identical (`scripts/cluster/h21_identity.sh`).

### Cohort Outputs & Scope Limits

Each sample streams into `<out>/<sample_id>/`; shared truth lives under `<out>/cohort/` (`reference.fa`, `transcripts.gtf`, `design.toml`, and optional `aligner.gtf`):

| File | Columns |
|---|---|
| `samples.tsv` | `sample_id group batch sex library_size realised_molecules latent_1..q [genotype_sample] [technical_row pre_mrna_fraction degradation_per_kb mt_share rrna_share]` |
| `truth_qtl.tsv` | `kind gene_id variant_id effect tx_id <sample_1> ... <sample_N>` (genotype cohorts only) |
| `truth_counts.tsv` | `gene_id <sample_1> ... <sample_N>` — realized molecules per gene |
| `truth_de.tsv` | `gene_id baseline_tpm base_mean dispersion log2_fc is_de` |
| `truth_expression_outliers.tsv` | `sample_id gene_id direction log2_fc z_resid sd_resid_log2 expected_mean expected_before expected_after realised_count cohort_median_count tracer` |
| `truth_event_expression.tsv` | `sample_id gene_id event_id kind expected_mean expected_before realised_count log2_fc_realised z_resid_realised cohort_median_count` |
| `truth_sample_events.tsv` | `sample_id event_id kind gene_id chrom start_0b end_0b haplotype expected_aaf expected_obs_share obs_mols_h1 obs_mols_h2 observed_aaf gene_mols_h1 gene_mols_h2` |
| `truth_splicing_outliers.tsv` | `sample_id gene_id junction_id chrom intron_start_0b intron_end_0b strand baseline_psi target_psi delta_psi direction realised_junction_reads realised_gene_molecules cohort_median_junction_fraction` |

For scope limits (shared-genotype default, count attribution, `aligner.gtf`, and missed `H16`/`H21`/`H22` realism targets), see [`known-limits.md`](known-limits.md).

---

## Benchmark Datasets

Standard simulation runs use either the built-in synthetic genome or your own `--fasta`, `--gtf`, and `--vcf` files and require no external dataset download. Public datasets used for platform fitting and validation (`Geuvadis`, `SG-NEx`, `ONT Open Data`, `PacBio Kinnex`, `GTEx v8`, `1000 Genomes`, `Seraseq v4`) are pinned with URLs, SHA-256 checksums, and licenses in [`data_manifest.toml`](../data_manifest.toml) and kept out of git (`data/` is gitignored).

There is no single bulk download script; each benchmark script in `scripts/cluster/` streams only the subsets it needs (for example `scripts/cluster/fit_platforms.sh` streams 200k-read subsets of ONT RNA004 and PacBio Kinnex runs, `scripts/cluster/h4_validate.sh` fetches held-out realism runs, and `scripts/cluster/h14_fetch_1kgp.sh` fetches the 1000 Genomes panel). Submit cluster jobs with [`scripts/cluster_run.sh`](../scripts/cluster_run.sh).

# CLI guide

[Documentation index](README.md)

How to configure and run simulations. For scoring commands, scenarios, and presets, see
[Scoring and scenarios](scoring-and-scenarios.md).

## Commands

| Command | Purpose |
| --- | --- |
| `simulate` | Simulate one sample |
| `matched` | Simulate all four platforms from the same diploid reference and expression |
| `cohort` | Simulate many samples with known outliers |
| `learn-profile` | Learn an error profile from a SAM or BAM file, for use with `--profile` |
| `export-fixtures` | Export small, reproducible test cases |
| `score`, `score-*`, `realism` | [Score results](scoring-and-scenarios.md#scoring) against the truth or real data |

```bash
pulsar-sim simulate --mode hifi --reads 10000 --out-dir out/hifi --threads 8
pulsar-sim simulate --config sim.toml --out-dir out/config
pulsar-sim simulate --fasta ref.fa.gz --gtf genes.gtf.gz --vcf phased.vcf.gz --out-dir out/custom
pulsar-sim matched --reads 2000 --out-dir out/matched --threads 8
```

Run `pulsar-sim` without arguments to list all options.

`--mode`, `--config`, and `--scenario` each load a complete set of settings. Use only one; if you give several, the
last one wins. All other options then override single settings. [`sim.toml`](../sim.toml) is an example config.

## Output files

| File | Contents |
| --- | --- |
| `R1.fq`, `R2.fq` | Reads; `--gzip` writes `.fq.gz` |
| `reference.fa`, `transcripts.gtf` | Reference and every simulated isoform, including event isoforms |
| `truth.bam`, `truth.sam` | True alignments in genome coordinates, with `HP` and `PS` phasing tags; `--no-sam` skips the SAM file |
| `truth_variants.vcf` | Phased variants. RNA editing sites are left out |
| `truth_reads.tsv` | Origin, haplotype, position, and CIGAR of each read |
| `truth_junctions.tsv`, `truth_events.tsv`, `truth_dog.tsv` | Splice junctions, configured events, and read-through |
| `truth_ase.tsv`, `truth_asj.tsv` | Allele-specific expression and splicing |
| `truth_editing.tsv` | RNA editing sites with true and observed editing levels |
| `truth_de.tsv`, `truth_outliers.tsv` | Differential expression and splicing outliers |
| `truth.config.toml`, `truth.prov.json` | Settings, and SHA-256 checksums of input and output files |

All files, including the last two, are identical at any thread count. The saved config does not record thread count,
output directory, `--gzip`, or `--no-sam`.

## Platforms

| `--mode` | Library | Error model |
| --- | --- | --- |
| `sr` (default) | Illumina, paired-end or `--single`; `--strandedness reverse` (default), `forward`, or `unstranded` | Quality model per cycle, with substitutions tied to quality |
| `ont-cdna` | Unstranded, with internal priming at A-rich sites | SG-NEx Hct116 PCR cDNA |
| `ont-drna` | Sense strand, written with `U`; `--drna-chemistry rna004` (default) or `rna002` | RNA004: ONT open data (HG002, Dorado HAC). RNA002: SG-NEx |
| `hifi` | Sense strand, full-length (Iso-Seq, Kinnex); `--hifi-quality-bins revio-q40` (default) or `revio-q50` | PacBio Kinnex on Revio |

The long-read models include homopolymer errors and chimeric reads. The [realism report](../results/H4_realism.md)
describes how the models were fitted.

### Background noise

| Setting | `sr` | `ont-cdna` | `ont-drna` | `hifi` |
| --- | --- | --- | --- | --- |
| `--splice-noise` (1.0 is the rate fitted to real data) | 1.0 | 1.0 | 1.0 | 1.0 |
| `--pre-mrna` (fraction of unspliced molecules) | 0.0472 | 0.0654 | 0 | 0 |

These defaults apply with `--mode`, or with none of the three settings options. Built-in scenarios, and config files
without `splice_noise` or `pre_mrna_fraction`, use 0 for both.

### Optional effects

| Option | Effect |
| --- | --- |
| `--quality-binning` | Four quality levels, as on NovaSeq (`sr`) |
| `--two-colour` | Poly-G after the end of short fragments (`sr`) |
| `--antisense-rate` | Share of antisense reads in `reverse` libraries (default 1%) |
| `--degradation` | RNA degradation per kb, which adds 3' bias (`sr`) |
| `--internal-priming-rate` | Internal priming at A-rich sites (`ont-cdna`) |
| `--kinnex-truncation-rate` | Truncated Kinnex segments (`hifi`) |
| `--qual-coupled-errors` | Ties long-read errors to base quality and homopolymers |
| `--chimera-rate`, `--pcr-dup-rate`, `--gc-bias` | Chimeric reads, simple PCR duplicates, and simple GC bias |
| `--nmd-inhibition` | Turns off nonsense-mediated decay (NMD) |

### Expression

By default, gene TPM values are drawn from `LogNormal(ln 10, 1.5)`. To set your own, pass `--expression-tsv` with a
Salmon `quant.sf`, an RSEM table, or a two-column `id<TAB>TPM` file. Short reads are sampled in proportion to
TPM × effective length, and long reads in proportion to TPM.

With a GENCODE GTF, isoforms get relative weights from their tags: 10× for `Ensembl_canonical`, 0.3× for
`retained_intron`, and 0.01× for small-RNA genes without poly(A) tails. Transcript-level values in `--expression-tsv`
replace these weights. Gene-level values are split between isoforms using them.

## Biological events

Add events as `[[event]]` tables in a `--config` file, or in a separate file with `--events events.toml`:

```toml
[[event]]
id = "SKIP3"               # unique name, also used in the VCF
kind = "exon_skip"
gene = "ENSG00000093072"
exon = 3
psi = 0.3                  # share of transcripts; or psi_h1 / psi_h2 per haplotype

[[event]]
id = "PTC1"
kind = "ptc_nmd"
gene = "ENSG00000093072"
haplotype = 1
nmd_escape = 0.2           # share of affected transcripts that survive NMD
```

Exon and intron numbers start at 1 and follow the transcript direction. `start`, `end`, and `pos` are 1-based genomic
positions. Without `tx`, the longest annotated isoform is used. Events apply in file order.

| `kind` | Models | Settings (`?` = optional) |
| --- | --- | --- |
| `exon_skip` | Skipped exon | `exon`, `psi` |
| `intron_retention` | Retained intron | `intron`, `psi` |
| `alt_ss` | Shifted splice site | `intron`, `site` (`a5ss` or `a3ss`), `shift`, `psi` |
| `pseudoexon` | Deep-intronic exon activated by a variant | `start`, `end`, `haplotype`, `psi`, `nmd_escape?`, `pos?`, `alt?` |
| `poison_exon` | Exon that triggers NMD | `exon` or `start`/`end`, `psi` or `psi_h1`/`psi_h2`, `nmd_escape?`, `pos?`, `alt?`, `haplotype?` |
| `ptc_nmd` | Premature stop codon | `haplotype`, `nmd_escape?`, `pos?` |
| `sqtl` | Isoform use that differs by haplotype | `tx`, `psi_h1`, `psi_h2` |
| `allelic_imbalance` | Unequal expression of the two alleles | `aaf`, `haplotype` |
| `monoallelic` | One silenced allele | `haplotype` (the silenced one), `leak?` |
| `readthrough_dog` | Transcription past the gene end | `fraction`, `decay_len?` |
| `readthrough_chimera` | Splicing into the next gene | `fraction`, `downstream_gene?` |
| `fusion` | Gene fusion | See [Fusions](#fusions) |

### Nonsense-mediated decay

A premature stop codon triggers NMD when it lies more than 55 nt upstream of the last exon junction. A share `r`
(`nmd_escape`) of the affected transcripts survives.

- **Premature stop codon:** the expected alternative allele fraction is `r / (1 + r)`.
- **Poison exon:** with inclusion `Ψ` before NMD, observed inclusion is `Ψr / (Ψr + 1 − Ψ)`, and the gene loses
  `Ψ(1 − r)` of its transcripts. `r` defaults to 0.25, or 1.0 with `--nmd-inhibition`.

### Fusions

```toml
[[event]]
id = "EML4-ALK"                   # GRCh38 and GENCODE v46
kind = "fusion"
tx = "ENST00000318522.10"         # 5' partner: exons 1-13
exon = 13
partner_tx = "ENST00000389048.8"  # 3' partner: exon 20 onwards
partner_exon = 20
fraction = 0.5                    # share of 5' partner molecules on this haplotype (default 0.5)
haplotype = 1                     # default 1
# reciprocal = true               # also express the reverse fusion
```

You can use `gene` and `partner_gene` instead of transcript IDs, and `pos` and `partner_pos` instead of exon numbers.
An intronic `pos` keeps the intron sequence up to the breakpoint.

Reads across the junction get one truth alignment per partner: the longer is primary, and the other is supplementary
with an `SA` tag. `truth_fusions.tsv` lists breakpoints, reading frame, structural-variant class, and read support.
`truth_fusions.fa` contains the fused sequences, and the VCF contains `BND` records.

## Aligner annotation

`transcripts.gtf` contains every simulated isoform, so an aligner that uses it already knows the answers. To test the
discovery of new junctions, set `--aligner-gtf-hide-fraction 0.1` and give the aligner `aligner.gtf` instead. That
file leaves out all event isoforms and a random 10% of multi-exon transcripts. Cohorts share one `cohort/aligner.gtf`.

| Extra truth file | Contents |
| --- | --- |
| `truth_hidden_transcripts.tsv` | Hidden transcripts and their number of new introns |
| `truth_junction_novelty.tsv` | Each junction as `annotated`, `novel_in_catalog`, or `novel_not_in_catalog` |

## Library preparation

`[libprep]` adds sequence bias, PCR duplicates, and UMIs to `sr` libraries. Put it in a `--config` file, or pass the
same keys without the `[libprep]` header with `--libprep <file>`. Everything is off by default. Start from
[`libprep_geuvadis.toml`](../presets/libprep_geuvadis.toml), which is fitted to Geuvadis TruSeq 2×75 bp data.

| Key | Meaning |
| --- | --- |
| `start_bias_r1`, `start_bias_r2` | A, C, G, T weights for each position at the read start |
| `start_bias_sample_sd` | Variation of the start bias between samples |
| `frag_gc_curve` | Weights for fragment GC content from 0 to 1, evenly spaced |
| `frag_gc_sample_sd` | Variation of the GC curve between samples |
| `pcr_cycles` | Number of PCR cycles; 0 turns PCR off |
| `pcr_efficiency` | Mean chance that a molecule is copied in each cycle |
| `pcr_efficiency_concentration` | Variation in efficiency between molecules; 0 means none |
| `pcr_library_size` | Number of unique molecules before PCR |
| `umi_len` | UMI length; 0 turns UMIs off |
| `umi_error_rate` | Error rate per UMI base |
| `umi_location` | `name` (added to the read name) or `comment` (`RX:Z:` in the FASTQ comment) |
| `loci_share_sdlog` | Variation of the `[[loci]]` shares between samples |

- **Bias:** each fragment is chosen from 32 candidates, weighted by start sequence and GC content. Expression levels
  do not change.
- **Duplicates:** copies keep the original fragment but get their own sequencing errors. They are flagged `0x400` in
  the truth BAM.
- **UMIs:** `truth_umi.tsv` lists the true and observed UMI of each read.

### Contaminating loci

`[[loci]]` adds unspliced fragments from genomic regions, for example residual rRNA. Inside a `--config` file, write
`[[libprep.loci]]`.

```toml
[[loci]]
chrom = "chr21"
start = 8_205_000    # 0-based, half-open interval
end = 8_213_000
share = 0.01         # share of all fragments
theta = 5000.0       # lower values concentrate fragments at fewer positions; 0 = uniform
```

## Cohorts

```bash
pulsar-sim cohort --samples 25 --cases 12 --design cohort.toml --out-dir out/cohort --threads 8
```

`cohort` also accepts the `simulate` options, such as `--mode`, `--fasta`, and `--gtf`. Add `--counts-only` to write
only the count and outlier tables. By default, all samples share one genotype. pulsar's `splice-screen` and `outrider`
commands need at least 25 samples by default.

### Splitting a cohort across machines

Give each machine one part (`K/N`, starting at 0), then merge once all parts have finished. The result is identical to
a single run.

```bash
for k in $(seq 0 19); do
  sbatch --wrap "pulsar-sim cohort <args> --out-dir out/cohort --shard $k/20"
done
pulsar-sim cohort <args> --out-dir out/cohort --merge   # after all jobs have finished
```

### Cohort design

All keys in `cohort.toml` are optional. The defaults below were fitted to GTEx v8 lymphoblastoid cell lines
([report](../results/H12_expression_model.md)).

```toml
# Library size
depth = 1000000.0            # mean molecules per sample
depth_sdlog = 0.262
exact_library_size = false   # true: scale each sample to its drawn library size

# Batch, sex, and hidden confounders
batches = 1
batch_sd = 0.0
sex_sd = 0.0
latent_factors = 20
latent_sd = 0.0906
latent_decay = 0.777         # each factor is this much weaker than the one before
latent_gene_sdlog = 0.825

# Gene-level dispersion: a0 + a1 / mean^power, with log-normal scatter
dispersion_a0 = 0.0233
dispersion_a1 = 2.06
dispersion_power = 0.649
dispersion_scatter_sd = 1.02
dispersion_hv_frac = 0.0528  # share of highly variable genes
dispersion_hv_shift = 4.29
residuals = "nb"             # negative binomial; "t5" has heavier tails

# Differential expression between cases and controls
de_fraction = 0.05           # fold change 1.5 + Exp(1), up or down

# Expression outliers
expression_outlier_freq = 1e-3
expression_outlier_modest_frac = 0.3  # share with |log2 FC| of 0.5-1; the rest are stronger
expression_outlier_max_fc = 10.0
expression_tracer_z = []     # extra outliers at fixed |z|, for power studies
expression_tracers_per_z = 0

# Splicing outliers
splicing_outlier_freq = 1e-3
splicing_delta_min = 0.2
splicing_delta_max = 0.8
```

### Private events

Use `[[sample_event]]` to give one sample its own event. It takes the same keys as `[[event]]`, plus `sample`
(`CASE_NN` or `CTRL_NN`):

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

### Genotypes and QTLs

```toml
genotype_vcf = "panel.vcf.gz"               # multi-sample phased VCF
genotype_samples = ["HG00096", "NA18486"]   # one per simulated sample
qtl_tsv = "qtl.tsv"                         # columns: kind gene_id variant_id effect tx_id
```

- **`eqtl` rows:** `effect` is the log2 allelic fold change per alternative allele. Set `tx_id` to `.`.
- **`sqtl` rows:** `effect` is the change in the share of isoform `tx_id` per alternative allele.
- **`variant_id`** has the form `chrom_pos_ref_alt`.

### Technical variation

```toml
technical_tsv = "presets/technical_geuvadis_lcl.tsv"
eqtl_winners_curse = true    # needs columns z and z_threshold in qtl_tsv
```

`technical_tsv` gives each sample a randomly drawn row of real library properties: pre-mRNA fraction, degradation,
and mitochondrial and rRNA shares. `eqtl_winners_curse` reduces eQTL effects that are overestimated because only
significant results were selected.

### Cohort output

Each sample has its own directory. Shared files are in `cohort/`: `reference.fa`, `transcripts.gtf`, `design.toml`,
and these tables:

| File | Contents |
| --- | --- |
| `samples.tsv` | Group, batch, sex, library size, and confounders of each sample |
| `truth_counts.tsv` | Simulated molecules per gene and sample |
| `truth_de.tsv` | Differential expression per gene |
| `truth_expression_outliers.tsv` | Expression outliers with fold change and residual z-score |
| `truth_splicing_outliers.tsv` | Splicing outliers with baseline and target inclusion |
| `truth_sample_events.tsv` | Private events with expected and observed allele fractions |
| `truth_event_expression.tsv` | Effect of private events on gene expression |
| `truth_qtl.tsv` | Applied QTLs and genotypes (only with `genotype_vcf`) |

Columns ending in `_0b` are 0-based.

## Public datasets

Simulations need no downloads. The public datasets used for fitting and validation are listed with checksums and
licenses in [`data_manifest.toml`](../data_manifest.toml). The scripts in [`scripts/cluster/`](../scripts/cluster/)
download only the parts they need.

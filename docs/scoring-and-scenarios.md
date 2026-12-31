# Scoring and scenarios

[Documentation index](README.md)

How to score alignments and calls against simulated truth, which ready-made test cases are available, and how
pulsar-sim itself was validated.

## Scoring

| Command | Scores |
| --- | --- |
| [`score`](#alignments-and-variants) | Alignments, junctions, variants, RNA editing, phasing, and allele-specific expression and splicing |
| [`score-outliers`](#outliers) | Expression or splicing outlier calls |
| [`score-counts`](#counts) | Gene counts |
| [`score-junction-counts`](#counts) | Splice-junction counts for one sample |
| [`score-fusions`](#fusions) | Fusion calls |
| [`realism`](#realism) | Similarity of simulated reads to a real BAM or FASTQ file |

All commands write JSON. Use `--out` to save it to a file (`--out-json` for `realism`).

### Alignments and variants

```bash
pulsar-sim score --truth-dir out/demo --sam aligned.bam --vcf calls.vcf --out score.json
```

`--vcf` is optional. Without it, the variant and editing scores are `null`.

| Group | Fields |
| --- | --- |
| Mapping and CIGAR | `mapping_precision`, `mapping_recall`, `mapping_f1`, `base_cigar_accuracy`, `edit_diff`, `cigar_indel_recall` |
| Junctions with at least 2 reads | `junction_f1_0bp`, `junction_f1_10bp` |
| Junctions per read | `read_junction_recall_0bp`, `read_junction_precision_0bp` |
| Variants and editing | `snp_f1`, `indel_f1`, `editing_fpr` |
| Phasing and allelic balance | `mec_switch_error`, `phase_block_n50`, `ase_spearman_r`, `asj_f1` |

The `stratified` field repeats the SNV and short-indel scores in three contexts:

| Context | Variants included |
| --- | --- |
| `dp8` | Covered by at least 8 primary truth alignments |
| `near_sj` | Within 10 bp of a true splice junction |
| `homopolymer_flank` | In or next to a reference homopolymer of at least 4 bp (needs `reference.fa`) |

### Outliers

```bash
pulsar-sim score-outliers --truth out/cohort/cohort/truth_splicing_outliers.tsv \
  --calls splice_outliers.tsv --format pulsar-fraser --alpha 0.05
```

For expression outliers, use `truth_expression_outliers.tsv`. The report contains precision, recall, and the area
under the precision-recall curve (AUPRC).

| `--format` | Required columns (accepted alternatives) |
| --- | --- |
| `generic` (default) | `sample_id` (`sample`), `id` (`gene_id`), `p_value` |
| `outrider` | `sampleID` (`sample`, `sample_id`), `geneID` (`gene_id`), `pValue` (`p_value`) |
| `pulsar-fraser` | `sample_id` (`sample`), `chrom`, `donor_0b`, `acceptor_0b`, `p_value` |

AUPRC needs every tested junction, not only the significant ones. With pulsar, run `pulsar splice-screen --all`.

### Counts

```bash
# Gene counts for one sample
pulsar-sim score-counts --truth out/cohort/cohort/truth_counts.tsv \
  --counts sample.counts.tsv --sample CASE_01

# Junction counts for one sample, optionally split by true splicing outliers
pulsar-sim score-junction-counts --truth-dir out/cohort/CASE_01 --calls sample.fraser.tsv \
  --outliers out/cohort/cohort/truth_splicing_outliers.tsv
```

These commands read the tables written by pulsar's `--out-counts` and `--out-fraser` options.

### Fusions

```bash
pulsar-sim score-fusions --truth out/fusion/truth_fusions.tsv --calls fusions.tsv --tolerance 10
```

The simulation must include a [fusion event](cli-guide.md#fusions). The report gives precision, recall, and F1, with
results by structural-variant class and read support. `--tolerance` is the allowed breakpoint distance in bp
(default 10).

The format is detected from the column names: Arriba, STAR-Fusion, CTAT-LR-Fusion, pulsar, or BEDPE with a header.

### Realism

```bash
pulsar-sim realism --mode sr --real-bam real.bam --fasta GRCh38.fa --sim-dir out/demo --out-json realism.json
```

Use `--real-fastq` instead of `--real-bam` for unaligned reads.

## Built-in scenarios

Run any of these 11 scenarios with `pulsar-sim simulate --scenario <name> --out-dir <dir>`:

| Scenario | Tests |
| --- | --- |
| `short-indel-grid` | 1–5 bp insertions and deletions near splice junctions |
| `short-discordant-mates` | Read pairs with large or discordant inserts across several exons |
| `short-nm-semantics` | `NM` tags for spliced reads with SNVs and indels |
| `long-microexon-indel` | Micro-exons of 6–27 bp with nearby indels, in long reads |
| `long-cassette-skip` | An unannotated skipped exon |
| `long-nagnag-rare` | Rarely used NAGNAG acceptor sites, 3 bp apart |
| `adar-editing-strand` | ADAR and APOBEC editing on both strands |
| `ase-fdr-null` | False positives in allele-specific expression when genes are balanced |
| `mec-hub-phase` | Phasing through a dense cluster of heterozygous variants |
| `cohort-outlier` | Splicing outliers in FRASER 2.0 style |
| `smn1-smn2` | Near-identical *SMN1* and *SMN2* genes |

In `smn1-smn2`, exons and introns 1–6 are identical between the two genes, so many reads map equally well to both.
*SMN2* carries `c.840C>T` with 85% exon 7 skipping. In `cohort` runs, its copy number varies from 0 to 4.

## Preset files

The repository includes 8 presets. They are separate from the built-in scenarios:

| Preset | Use with | Contents |
| --- | --- | --- |
| [`smn1_smn2.toml`](../presets/smn1_smn2.toml) | `--config` | The `smn1-smn2` scenario as an editable file |
| [`complete_ir_low_k.toml`](../presets/complete_ir_low_k.toml) | `--config` | Complete and near-complete intron retention |
| [`cohort_25.toml`](../presets/cohort_25.toml) | `--design` | Small 25-sample cohort, about 2,000 molecules per sample |
| [`clinical_deep_intronic.toml`](../presets/clinical_deep_intronic.toml) | `--events` | *TIMMDC1* `c.596+2146A>G`, 80 bp pseudoexon |
| [`poison_exon_scn1a.toml`](../presets/poison_exon_scn1a.toml) | `--events` | *SCN1A* poison exon 20N, 64 bp |
| [`libprep_geuvadis.toml`](../presets/libprep_geuvadis.toml) | `--libprep` | Library bias and duplicates fitted to Geuvadis 2×75 bp data |
| [`libprep_geuvadis_h22.toml`](../presets/libprep_geuvadis_h22.toml) | `--libprep` | Experimental: adds residual rRNA and chrM reads on GRCh38 |
| [`technical_geuvadis_lcl.tsv`](../presets/technical_geuvadis_lcl.tsv) | `technical_tsv` in a cohort design | Technical covariates from 80 Geuvadis libraries |

The two `--events` presets need GRCh38 and GENCODE v46.

## Validation reports

Pass criteria were set before each experiment. Several experiments missed some of them; [Known limits](known-limits.md)
explains what that means in practice. The full criteria are in the [validation plans](../experiments/HYPOTHESES.md).

| ID | Question | Result |
| --- | --- | --- |
| H4 | Do simulated reads resemble real reads? | [Main](../results/H4_realism.md), [new samples](../results/H4b_out_of_sample.md), [RNA004](../results/H4c_rna004.md), [Illumina](../results/H4d_sr.md) |
| H5 | Does every platform run end to end with pulsar? | [Report](../results/H5_e2e.md) |
| H6 | Does simulation scale to whole genomes? | [Report](../results/H6_whole_genome_scaling.md) |
| H7 | Can pulsar find rare-disease events in cohorts? | [Pilot](../results/H7_pilot.md), [H7](../results/H7_cohort.md), [H7b](../results/H7b_cohort.md), [H7c](../results/H7c_cohort.md), [library types](../results/H7c_library_types.md), [two-pass](../results/H7d_two_pass.md) |
| H8 | How well are indels recovered in CIGARs? | [Report](../results/H8_indel_recall.md) |
| H9 | Does each event work on each platform? | [Report](../results/H9_event_matrix.md) |
| H10 | How does pulsar compare with other aligners? | [Report](../results/H10_competitor_benchmark.md) |
| H11 | How do library types affect event detection? | [Expression](../results/H11_expr_calibration.md), [short reads](../results/H11b_sr_event_screen.md) |
| H12 | Does the expression model match GTEx? | [Report](../results/H12_expression_model.md) |
| H13 | How does pulsar-sim compare with other simulators? | [Comparison](../results/H13_cross_simulator.md), [follow-up](../results/H13b_simulator_gaps.md) |
| H14 | Which junction-outlier caller and threshold work best? | [Report](../results/H14_junction_threshold.md) |
| H15 | Can simulation run faster with identical output? | 2.33× faster on 10 million pairs, 26/26 comparisons identical. [Report](../results/H15_performance.md) |
| H16 | Do cohorts with real genotypes match Geuvadis? | 4 of 6 criteria passed. [Report](../results/H16_cohort_genotypes.md) |
| H17 | Can fusion callers recover simulated fusions? | Recall with at least 3 supporting reads: Arriba 0.95, CTAT-LR-Fusion on HiFi 0.83. [Report](../results/H17_fusions.md) |
| H18 | Which junctions are found when 10% of isoforms are hidden? | [Report](../results/H18_aligner_gtf.md) |
| H19 | Does the poison-exon model behave as expected? | Exon inclusion and gene loss match the model. [Report](../results/H19_poison_exon.md) |
| H20 | Does the library model match Geuvadis? | 3 of 5 criteria passed; [duplicate follow-up](../results/H20b_dup_tail.md) 2 of 4. [Report](../results/H20_library_prep.md) |
| H21 | Do technical covariates improve cohorts? | 2 of 5 criteria passed. [Report](../results/H21_cohort_confounders.md) |
| H22 | Do rRNA and chrM reads explain large duplicate groups? | 1 of 5 criteria passed. [Report](../results/H22_rrna_loci.md) |

H7b, H7c, and H11 predate the current noise and expression defaults. Each report records the code version it used.

[`scripts/e2e_pulsar.sh`](../scripts/e2e_pulsar.sh) runs the end-to-end check with pulsar.

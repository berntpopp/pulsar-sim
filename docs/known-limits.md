# Known limits

[Documentation index](README.md)

This page lists what pulsar-sim does not model and where its output differs from real RNA-seq data. Each
experiment had several pass criteria, set in advance; the linked reports show all of them.

## Not modelled

- **Alternative polyadenylation and transcription start sites** are not available as event types.
- **5' coverage bias** is not modelled, so simulated 3'/5' coverage ratios cannot fall below about 0.80.
- **Raw nanopore signal, single-cell barcodes, and circular RNAs** are out of scope.

## Reads and platforms

- **Intronic reads in ONT direct RNA and HiFi:** these are under-represented because the pre-mRNA fraction defaults
  to 0. Adding pre-mRNA reads made other metrics worse on held-out data
  ([report](../results/H13b_simulator_gaps.md)). Set `--pre-mrna` if you need them.
- **Learned long-read profiles:** `learn-profile` counts germline variants as sequencing errors. On held-out ONT and
  HiFi data, learned profiles did worse than the built-in models ([report](../results/H13_cross_simulator.md)). Use
  the built-in models for long reads.
- **PCR duplicates:** real libraries contain more large duplicate groups than pulsar-sim produces
  ([report](../results/H20b_dup_tail.md)).
- **Residual rRNA and chrM reads:** the experimental preset
  [`libprep_geuvadis_h22.toml`](../presets/libprep_geuvadis_h22.toml) passed 1 of 5 criteria. It increased large
  duplicate groups, but only to 0.50–0.58× the real level, and placed too many of them at `chr21:8.2 Mb`
  ([report](../results/H22_rrna_loci.md)).

## Cohorts

- **Shared genotypes:** all samples share one diploid genotype unless you set `genotype_vcf`; only `[[sample_event]]`
  variants are private. Even with `genotype_vcf`, RNA editing sites and allelic ratios not driven by an eQTL are
  shared, and variants outside the VCF's regions are absent.
- **Real genotypes:** a comparison with 80 held-out Geuvadis samples passed 4 of 6 criteria
  ([report](../results/H16_cohort_genotypes.md)):
  - The correlation of expressed heterozygous SNV counts across individuals was 0.44 (target: at least 0.5).
  - Common eQTLs did not increase expression-outlier calls (0.91 vs 0.99 per sample).
  - Real samples had 1.7× more junction-outlier calls, with a maximum of 748 vs 141.
- **Technical variation:** adding per-sample covariates and eQTL effect-size correction passed 2 of 5 criteria
  ([report](../results/H21_cohort_confounders.md)):
  - 3'/5' coverage, intronic share, and rRNA share moved closer to real data but missed their targets.
  - Library size moved further from real data. Set `exact_library_size = true` to fix it.
  - Mean junction-outlier calls were too high, driven by samples with very high intronic content (up to 8,309 calls).
  - The correction reduced the median eQTL effect (`|log2 aFC|`) only from 0.44 to 0.40; the real value is 0.28.
- **Counts:** `truth_counts.tsv` assigns each fragment to its true gene. Read counters must guess where genes
  overlap, so some disagreement is expected.
- **Outlier detection:** plan at least 60 samples to find 80% of expression outliers at `|z| >= 10`
  ([report](../results/H12_expression_model.md)).

## Running pulsar-sim

- **Start-up cost:** each run on GRCh38 and GENCODE v46 loads the whole reference. At 16 threads this took 46 s for
  short reads and 26 s for HiFi, with peak memory of about 6 GiB ([report](../results/H15_performance.md)).
- **Noise in config files:** `--config` files without `splice_noise` or `pre_mrna_fraction`, and built-in scenarios,
  use 0 for both. `--mode` uses the fitted defaults.
- **ONT direct RNA chemistry:** the default is `rna004`. For older configs, set `drna_chemistry = "rna002"`.
- **Count-only cohorts:** `--counts-only` cannot be combined with `--shard` or `--merge`.
- **Network filesystems:** writers do not retry temporary filesystem errors. If a run stops, repeat it with the same
  seed to get the same output.

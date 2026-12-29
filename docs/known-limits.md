# Known Limits

[← Documentation index](README.md)

Plain-English ledger of what `pulsar-sim` leaves out, restricts, or does not yet reproduce against real RNA-seq data. Every item reflects measured results rather than unverified assumptions.

---

## Cohort Genotypes & Background Structure

- **Shared genotype by default:** Without `genotype_vcf`, every sample in a `cohort` run shares one diploid genotype apart from proband-private `[[sample_event]]` causal variants. With `genotype_vcf` and `qtl_tsv`, non-eQTL ASE priors and RNA editing sites still remain shared across samples, and variants outside the VCF's covered regions (such as intronic sites in exon-only panels) are absent.
- **Per-sample genotype & QTL gaps (`H16`, passed 4 of 6 gates):** Against 80 held-out Geuvadis samples ([`results/H16_cohort_genotypes.md`](../results/H16_cohort_genotypes.md)), reference-allele balance, lead-eQTL ASE concordance, and eQTL `log2` aFC recovery passed, while two gates failed: across-individual correlation of expressed het SNV counts was `0.44` (target `>= 0.5`), and common lead eQTLs did not raise the expression-outlier background (`0.91` vs `0.99` calls/sample) because factor models absorb shared genotype classes. Real Geuvadis cohorts also showed `1.7×` more junction-outlier calls per sample and a heavier tail (max `748` vs `141`).
- **True-origin count attribution:** `truth_counts.tsv` assigns every fragment to its exact simulated gene of origin without strand-unaware multi-gene overlap ambiguity, whereas read counters resolve overlapping genes heuristically.
- **Full vs aligner annotation:** `transcripts.gtf` includes every simulated event isoform. Pass `aligner.gtf` (created with `--aligner-gtf-hide-fraction`) to aligners when evaluating novel-junction discovery.

---

## Technical Covariates & Contamination (`H21`, `H22`)

- **Technical confounders & winner's-curse correction (`H21`, passed 2 of 5 gates):** Adding `technical_tsv` and `eqtl_winners_curse` moved all technical QC distributions toward real Geuvadis libraries ([`results/H21_cohort_confounders.md`](../results/H21_cohort_confounders.md)), passing unset-key identity, mitochondrial share, and OUTRIDER background gates. Three gates failed:
  - `3'/5'` coverage bias cannot fall below the simulator's uniform-coverage floor (`0.80`) because `5'` bias is not modeled.
  - Simulated intronic and rRNA shares remained wider than real; library size still drifted with latent factors unless `exact_library_size = true`.
  - Junction-outlier background did not match real covariate correlations and produced an extreme outlier sample (`8,309` calls) when drawing a high-intronic library row.
  - Significance-conditional winner's-curse correction only reduced median re-estimated `|log2 aFC|` from `0.44` to `0.40` (real `0.28`).
- **Experimental rRNA/chrM loci & duplicate tails (`H22`, passed 1 of 5 gates):** Opt-in `[[loci]]` contamination ([`presets/libprep_geuvadis_h22.toml`](../presets/libprep_geuvadis_h22.toml)) improved duplicate set-size JSD and fixed library-size spread (`exact_library_size = true`), but failed its duplicate-tail, locus-concentration, rRNA-share, and junction-call gates ([`results/H22_rrna_loci.md`](../results/H22_rrna_loci.md)). Real duplicate hot spots have heavier family-size tails than a one-parameter Dirichlet process produces, and mean-fitted rDNA shares over-concentrated duplicates at `chr21:8.2 Mb`. This preset remains opt-in and non-default.

---

## Platform & Read-Level Realism

- **Pre-mRNA on ONT RNA004 and PacBio HiFi:** Default `pre_mrna_fraction` is `0` on `ont-drna` and `hifi` because fixed-window pre-mRNA reads degraded held-out read-length and indel metrics ([`results/H13b_simulator_gaps.md`](../results/H13b_simulator_gaps.md)). Intronic reads on those platforms are therefore under-represented unless configured explicitly.
- **`learn-profile` on long reads:** Empirical profiles learned from aligned long-read BAMs (`pulsar-sim learn-profile`) conflate germline variants with sequencing errors and perform worse on held-out ONT and HiFi datasets than the built-in per-platform models ([`results/H13_cross_simulator.md`](../results/H13_cross_simulator.md)). Prefer the built-in models for long reads.
- **Unmodeled transcript features & start-up cost:** Alternative polyadenylation (APA) and alternative transcription start sites (TSS) are not modeled as dedicated event classes. Loading GRCh38 and GENCODE v46 takes about `46 s` and `4–6.3 GiB` RAM regardless of read count because there is no serialized reference cache yet.

---

## Config Defaults & Operational Constraints

- **Zero-noise defaults in saved configs:** Built-in `--scenario` presets and `--config` TOMLs that omit `splice_noise` or `pre_mrna_fraction` keep both at `0` so older configs reproduce.
- **ONT dRNA chemistry default:** `ont-drna` defaults to `rna004`. Older dRNA configs that omit `drna_chemistry` will run as `rna004` unless you set `drna_chemistry = "rna002"`.
- **Sharding & counts-only cohorts:** `--counts-only` cohorts cannot be split with `--shard` / `--merge`.
- **Transient cluster filesystem errors:** Streaming FASTQ/BAM writers do not retry `EAGAIN` errors on network filesystems; if a run is interrupted, re-running with the same seed reproduces identical output.

# H16: per-sample cohort genotypes (1000G haplotypes, GTEx eQTL aFC, sQTL) vs real Geuvadis

Pre-registration: `experiments/HYPOTHESES.md` H16 (commit `baee4e1`, before any H16 simulation, alignment or metric).

- **Code:** pulsar-sim `feat/cohort-genotypes` `a9b989f` (feature); scripts `scripts/cluster/h16_{prep.py,run.sh,eval.py}` (`2f5f2b2` + the two fixes in this commit: per-sample het filter `GT="het"`, `samtools` from a working env). PULSAR `fix/outrider-calibration` `d6cfcab` (`deprec/target_pulsar_fix5`) for all alignments (`--primary-only --low-mem`) and `pulsar outrider`; junction caller `h14_jcal.CHOSEN` (`bb_a0.05_m3`). Seeds: split 16, simulation 42, permutations 16.
- **Data:** 1000G 30x NYGC phased panel chr1-22 (subset: the 80 individuals, GENCODE v46 exons + QTL lead variants, SNVs/indels with AC >= 1: 1,034,242 sites, ~184k variants per individual); GTEx v8 LCL eGenes (4,742 at q <= 0.05 with uncapped aFC; slope and aFC signs agree for 99.98 %) and sGenes (1,704 of 2,360 at q <= 0.05 mappable to a GENCODE v46 intron used by some but not all isoforms); Geuvadis ERP001942, first 6M read pairs per run. All pinned in `data_manifest.toml`; bulk on slurm-hpc `$SCR/geno`.
- **Commands (slurm-hpc, `$SCR/geno`):** `h16_prep.py` (split, fit-set TPM, `qtl.tsv`, regions) -> `h16_run.sh build | panel | panelcat | identity | sim G | sim S | real | align G | align S | ase real | ase G` -> `python3 -I h16_eval.py $SCR/geno gencode.v46.gtf <pulsar d6cfcab> eval/h16.json`. Raw JSON: `results/raw/H16_cohort_genotypes.json` (gitignored).
- **Design:** 80 held-out Geuvadis individuals (61 EUR, 19 YRI); the other 371 only give the baseline TPM. Three arms: *real* (6M pairs), *sim-G* (`genotype_vcf` + `genotype_samples` + `qtl_tsv`), *sim-S* (one shared HG002 genotype, as H7c). Simulations: GRCh38 + GENCODE v46, depth 5M molecules, 2x75 unstranded, frag 185 / 90, GTEx-fitted NB model, no injected outliers (every outlier call is background). Assigned fragments per sample (median): real 5.63M, sim-G 5.15M, sim-S 5.16M.
- **Cost:** `pulsar-sim cohort` 80 samples, 32 threads: sim-G 3 h 08 min, 6.6 GB peak RSS; sim-S 2 h 01 min, 7.4 GB (genotype parsing + re-preparing every transcript per sample cost ~1 min per sample; memory is lower than the shared genome-wide HG002 VCF).

## Gates

| # | metric | real | sim-G | sim-S | gate | verdict |
|---|---|---|---|---|---|---|
| 1 | unset keys: sha256 of every output (2-sample GRCh38 read cohort + 20-sample counts-only), `4a7bca7` vs `a9b989f` | - | 45 / 45 files identical | - | identical | **PASS** |
| 2 | het expressed SNVs per sample (>= 10 reads), median | 4,849 | 6,054 | - | sim-G / real median ratio in [0.67, 1.5] | 1.21: pass |
| 2 | ... Spearman across the 80 individuals | | 0.44 | | >= 0.5 | **FAIL** |
| 3 | ref-allele ratio at het SNVs >= 20 reads, median (mean); KS | 0.513 (0.522) | 0.515 (0.518); KS 0.059 | - | abs diff of medians <= 0.02 | 0.002: **PASS** |
| 4 | ASE concordance, signed phased log ratio per (individual, gene), pairs het at the GTEx lead eQTL (n = 14,812) | | Spearman 0.37 | | >= 0.3 and > permutation p99 (0.043) | **PASS** |
| 5 | eQTL aFC re-estimated per eGene (n = 2,473), Spearman with real | (GTEx vs real 0.81) | 0.69 | -0.007 | sim-G >= 0.5, abs(sim-S) <= 0.1 | **PASS** |
| 6 | `pulsar outrider` calls per sample, mean (median / p90 / max) | 0.93 (0 / 2 / 22) | 0.91 (0 / 3 / 5) | 0.99 (0 / 3 / 9) | sim-G > sim-S, and sim-G closer to real | **FAIL** (G < S; closer to real) |
| 6 | H14 junction calls per sample, mean (median / p90 / max) | 65.6 (39 / 85 / 748) | 37.7 (34 / 58 / 141) | 36.2 (32 / 58 / 140) | sim-G > sim-S, and sim-G closer to real | pass (37.7 > 36.2; abs log2 ratio to real 0.80 vs 0.86) |

Overall: 4 of 6 gates pass (1, 3, 4, 5); gate 2 fails on the across-individual correlation and gate 6
fails on expression outliers (it passes for junctions).

## Details

- **ASE (gates 3-4).** The genotype arm reproduces the real reference-allele ratio after PULSAR alignment
  (median 0.515 vs 0.513; real has a slightly heavier ref tail, mean 0.522 vs 0.518, so a little real
  reference bias is not simulated). Per-gene allelic imbalance agrees where the individual is
  heterozygous at the lead eQTL (0.37; the shuffled-individual null is 0.008, p99 0.043), but not overall
  (0.08 over 124k pairs): outside GTEx lead eQTLs the simulator's allelic ratios are the shared prior
  (Beta(50, 50) or its synthetic cis component), not the individual's regulatory variants.
- **Het expressed SNVs (gate 2).** sim-G has 21 % more het SNVs with >= 10 reads than real at similar
  assigned depth (5.2M vs 5.6M fragments): simulated coverage is more even (no 3' bias / GC / mappability
  dropout in the real libraries). Ancestry is carried over (median EUR 4,774 real / 5,773 sim-G; YRI 6,487 /
  7,244), but the individual ranking is weak (0.44). *Post hoc, not a gate:* simulated library sizes are
  drawn independently of each real run's depth (Spearman of depths 0.02); regressing out log depth in each arm
  leaves 0.48 (`scripts/cluster/h16_posthoc.py`), so the miss is not a depth artefact.
- **eQTL recovery (gate 5).** The aFC re-estimated from the simulated counts tracks the injected GTEx aFC
  (0.83) and the real Geuvadis estimates (0.69, ceiling GTEx vs real 0.81); the shared-genotype arm has none
  (-0.007). Simulated effects are larger than real ones (median abs re-estimated log2 aFC 0.44 vs 0.28;
  noise floor from sim-S 0.16): GTEx lead-eQTL aFCs carry winner's-curse inflation and the simulator adds no
  other genotype-independent shrinkage.
- **False-outlier background (gate 6).** At 80 samples and ~5M fragments, genotype-driven eQTLs did not add
  expression-outlier calls (0.91 vs 0.99 per sample; the 73 vs 79 calls differ within noise), and the share of
  calls in eGenes is not enriched (sim-G 0.19, sim-S 0.23, real 0.16). Common lead eQTLs move whole genotype
  classes, which the leave-one-out factor model absorbs; they are not single-sample outliers. Both simulated
  arms match the real mean (0.93) but not its tail (real max 22). Junction calls gain a little with genotypes
  (37.7 vs 36.2) and move into sGenes (share 0.20 vs 0.16 in sim-S, tested-junction share 0.17; real 0.24),
  but real Geuvadis has 1.7x more junction calls and a much heavier tail (max 748): the remaining real
  background is not genotype-driven in this model (lab batches, RNA quality, unmodelled splicing noise).
  No sample was flagged aberrant in any arm.

## Limits

- Only GTEx lead eQTLs / sQTLs are genotype-driven; secondary eQTLs, rare regulatory variants and
  allele-specific NMD are not, so non-eQTL genes keep the shared ASE prior (gate 4 all-pairs 0.08).
- sQTL magnitudes are drawn (80 % U(0.05, 0.2), 20 % U(0.2, 0.5) per alt allele, GTEx sign); GTEx gives
  normalised slopes, not ΔΨ. The effect acts on the share of one isoform that contains the GTEx intron.
- The panel subset holds exons + QTL lead variants: intronic variants in pre-mRNA reads are absent.
- RNA editing sites stay shared (dropped only where a sample carries a variant).
- One transient cephfs write error (`EAGAIN` on `R2.fq.gz`, sample 19) killed the first sim-G run; it was
  re-run from scratch (deterministic). The writers do not retry.
- Every arm uses PULSAR alignments; aligner-specific reference bias is shared by design.

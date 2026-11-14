# H4 — Empirical realism against REAL data

- **Verdict:** `FAIL` (16 / 35 gated metrics pass; no platform passes all gates).
- **Git SHA:** `4dd7c28` (sim and realism binaries built from this commit, debug profile).
- **Seed:** `42` (`--seed 42` for every `simulate` run; realism itself is deterministic).
- **Raw JSON:** `results/raw/H4_realism_<mode>.json` (gitignored).
- **Gates (pre-registered, unchanged):** `D_KS <= 0.10` and `W_1/IQR <= 0.10` (continuous; range used when `IQR = 0`), `JSD <= 0.02` bits (discrete).

The previous `results/realism.md` (all `PASS`) was circular: its "Geuvadis / SG-NEx" reference samples were drawn from the simulator's own parametric distributions. It has been deleted. Every number below compares simulated truth against a real BAM/FASTQ through the *same* extractor (primary mapped records only, `flag & 0x904 == 0`).

## Commands

```bash
D=/home/bernt-popp/development/PULSAR/data/raw   # real data, read-only, not in git
# Illumina (Geuvadis ERR188383, HiSeq 2000 2x75, STAR, chrX subset)
# The table below used --frag-mean 450 --frag-sd 150. Use 185 / 90 from now on: ERR188383's real
# unspliced TLEN has median 164 bp (IQR 130-250), and three more Geuvadis subsets have 161-174 (H4b).
pulsar-sim simulate --mode sr --fasta $D/rnasplice_chrx/X.fa.gz --gtf $D/rnasplice_chrx/genes_chrX.gtf \
  --reads 4000 --read-len 75 --frag-mean 185 --frag-sd 90 --threads 4 --seed 42 --out-dir sim/sr
pulsar-sim realism --mode sr --real-bam $D/rnasplice_chrx/ERR188383.Aligned.out.bam \
  --fasta $D/rnasplice_chrx/X.fa.gz --sim-dir sim/sr --out-json results/raw/H4_realism_sr.json
# ONT (SG-NEx K562, minimap2, chr22:1-17.5 Mb); MODE=ont-drna BAM=K562_directRNA_replicate6.bam
#                                              MODE=ont-cdna BAM=K562_directcDNA_replicate4.bam
FA=$D/ensembl_grch38/Homo_sapiens.GRCh38.dna.chromosome.22.fa.gz
pulsar-sim simulate --mode $MODE --fasta $FA --gtf $D/nanoseq/chr22_1-17500000.gtf --reads 2000 \
  --threads 4 --seed 42 --out-dir sim/$MODE
pulsar-sim realism --mode $MODE --real-bam $D/nanoseq/$BAM --fasta $FA --sim-dir sim/$MODE \
  --out-json results/raw/H4_realism_$MODE.json
# PacBio (alz.ccs.fastq.gz, 100 unaligned Sequel CCS reads -> length + quality only)
pulsar-sim simulate --mode hifi --fasta $FA --gtf $D/nanoseq/chr22_1-17500000.gtf --reads 2000 \
  --threads 4 --seed 42 --out-dir sim/hifi
pulsar-sim realism --mode hifi --real-fastq $D/nanoseq/alz.ccs.fastq.gz --sim-dir sim/hifi \
  --out-json results/raw/H4_realism_hifi.json
```

## `sr`

| Metric | N real | N sim | Real median | Sim median | `D_KS` | `W_1 / IQR` | Gate |
|---|---:|---:|---:|---:|---:|---:|---|
| `quality_r1` | 295916 | 284321 | 38.0000 | 38.0000 | 0.0519 | 0.1150 | `FAIL` |
| `quality_r2` | 296158 | 284319 | 38.0000 | 38.0000 | 0.0442 | 0.1030 | `FAIL` |
| `quality_first_10pct_cycles` | 55655 | 52886 | 35.0000 | 34.0000 | 0.2915 | 0.8213 | `FAIL` |
| `quality_last_10pct_cycles` | 55655 | 52886 | 35.0000 | 35.0000 | 0.1351 | 0.5175 | `FAIL` |
| `read_length_bp` | 8000 | 8000 | 75.0000 | 75.0000 | 0.2186 | 3.3750 | `FAIL` |
| `unspliced_tlen_bp` | 799 | 2288 | 555.0000 | 328.0000 | 0.4938 | 0.9318 | `FAIL` |

| Metric | Categories | Real probs | Sim probs | `JSD (bits)` | Gate |
|---|---|---|---|---:|---|
| `indel_length_class` | `1bp, 2bp, 3bp, >=4bp` | 0.8000, 0.2000, 0.0000, 0.0000 | 0.9091, 0.0909, 0.0000, 0.0000 | 0.01763 | `PASS` |
| `soft_clipped_read` | `no, yes` | 0.9606, 0.0394 | 1.0000, 0.0000 | 0.01997 | `PASS` |
| `spliced_read` | `no, yes` | 0.3548, 0.6452 | 0.8096, 0.1904 | 0.16017 | `FAIL` |
| `junction_motif` | `GT-AG, GC-AG, AT-AC, other` | 0.9987, 0.0002, 0.0000, 0.0012 | 0.9719, 0.0204, 0.0000, 0.0077 | 0.01161 | `PASS` |
| `mismatches_per_read` | `0, 1, 2, >=3` | 0.8532, 0.1300, 0.0140, 0.0027 | 0.7704, 0.1604, 0.0426, 0.0266 | 0.01624 | `PASS` |

## `ont-drna`

| Metric | N real | N sim | Real median | Sim median | `D_KS` | `W_1 / IQR` | Gate |
|---|---:|---:|---:|---:|---:|---:|---|
| `quality_r1` | 520251 | 1825844 | 16.0000 | 17.0000 | 0.0383 | 0.0626 | `PASS` |
| `quality_first_10pct_cycles` | 51775 | 181696 | 16.0000 | 17.0000 | 0.0375 | 0.0606 | `PASS` |
| `quality_last_10pct_cycles` | 51775 | 181696 | 10.0000 | 16.0000 | 0.2165 | 0.2085 | `FAIL` |
| `read_length_bp` | 567 | 2000 | 829.0000 | 563.0000 | 0.2526 | 0.4784 | `FAIL` |
| `mismatch_rate_per_read` | 567 | 2000 | 0.0397 | 0.0402 | 0.0487 | 0.0931 | `PASS` |
| `indel_rate_per_read` | 567 | 2000 | 0.0621 | 0.0641 | 0.1500 | 0.5747 | `FAIL` |

| Metric | Categories | Real probs | Sim probs | `JSD (bits)` | Gate |
|---|---|---|---|---:|---|
| `indel_length_class` | `1bp, 2bp, 3bp, >=4bp` | 0.6233, 0.2230, 0.0919, 0.0618 | 0.7114, 0.1536, 0.0759, 0.0592 | 0.00732 | `PASS` |
| `soft_clipped_read` | `no, yes` | 0.0406, 0.9594 | 0.0000, 1.0000 | 0.02059 | `FAIL` |
| `spliced_read` | `no, yes` | 0.5732, 0.4268 | 0.5155, 0.4845 | 0.00242 | `PASS` |
| `junction_motif` | `GT-AG, GC-AG, AT-AC, other` | 0.9815, 0.0062, 0.0000, 0.0123 | 0.7145, 0.0266, 0.0000, 0.2589 | 0.11963 | `FAIL` |

## `ont-cdna`

| Metric | N real | N sim | Real median | Sim median | `D_KS` | `W_1 / IQR` | Gate |
|---|---:|---:|---:|---:|---:|---:|---|
| `quality_r1` | 1397668 | 1877276 | 12.0000 | 13.0000 | 0.0333 | 0.0350 | `PASS` |
| `quality_first_10pct_cycles` | 139304 | 186825 | 13.0000 | 15.0000 | 0.0988 | 0.0765 | `PASS` |
| `quality_last_10pct_cycles` | 139304 | 186825 | 10.0000 | 11.0000 | 0.0914 | 0.1242 | `FAIL` |
| `read_length_bp` | 1015 | 2000 | 1151.0000 | 583.0000 | 0.3632 | 0.4982 | `FAIL` |
| `mismatch_rate_per_read` | 1015 | 2000 | 0.0306 | 0.0297 | 0.0663 | 0.1181 | `FAIL` |
| `indel_rate_per_read` | 1015 | 2000 | 0.0461 | 0.0467 | 0.1745 | 0.5365 | `FAIL` |

| Metric | Categories | Real probs | Sim probs | `JSD (bits)` | Gate |
|---|---|---|---|---:|---|
| `indel_length_class` | `1bp, 2bp, 3bp, >=4bp` | 0.6367, 0.2179, 0.0781, 0.0672 | 0.7156, 0.1534, 0.0739, 0.0571 | 0.00607 | `PASS` |
| `soft_clipped_read` | `no, yes` | 0.0000, 1.0000 | 0.0120, 0.9880 | 0.00603 | `PASS` |
| `spliced_read` | `no, yes` | 0.4571, 0.5429 | 0.5040, 0.4960 | 0.00159 | `PASS` |
| `junction_motif` | `GT-AG, GC-AG, AT-AC, other` | 0.9002, 0.0099, 0.0028, 0.0870 | 0.6997, 0.0255, 0.0000, 0.2748 | 0.04999 | `FAIL` |

## `hifi`

| Metric | N real | N sim | Real median | Sim median | `D_KS` | `W_1 / IQR` | Gate |
|---|---:|---:|---:|---:|---:|---:|---|
| `quality_r1` | 272128 | 2274943 | 93.0000 | 93.0000 | 0.0605 | 0.0119 | `PASS` |
| `quality_first_10pct_cycles` | 27165 | 226613 | 93.0000 | 93.0000 | 0.0625 | 0.6350 | `FAIL` |
| `quality_last_10pct_cycles` | 27165 | 226613 | 93.0000 | 93.0000 | 0.0198 | 0.0084 | `PASS` |
| `read_length_bp` | 100 | 2000 | 2463.0000 | 704.0000 | 0.7245 | 1.5084 | `FAIL` |

| Metric | Categories | Real probs | Sim probs | `JSD (bits)` | Gate |
|---|---|---|---|---:|---|

## Interpretation (why gates fail)

- **Quality marginals are close** (`D_KS` 0.03–0.06 on every platform); the Illumina `W_1/IQR` (0.10–0.12) and first/last-cycle rows fail because the copula maps only a per-cycle *mean* shift, not the narrower per-cycle spread of real early/late cycles. ONT last-10% fails for dRNA (real 3'-of-read quality collapse is sharper than the fitted offset).
- **Read length / TLEN fail for reasons outside the error model:** ERR188383 reads were adapter-trimmed (`*_val_1.fq.gz`, q10 = 73 bp) while the simulator emits untrimmed 75 bp reads; the BAM is a junction-enriched name subset (64.5% spliced vs 19% simulated) whose TLEN is inflated by mate-spanning introns. Long-read lengths depend on which transcripts are expressed, and the simulator's expression model (not real K562 / brain expression) and the pseudogene-rich chr22 p-arm annotation dominate; for HiFi the real CCS reads also still carry primers.
- **Junction motif "other" (26–27% simulated on chr22)** comes from expressed annotated transcripts with non-canonical introns (pseudogenes) in `chr22_1-17500000.gtf`, i.e. the expression model, not alignment.
- **Per-read error rates match in median** (dRNA mismatch 0.040 vs 0.040, indel 0.064 vs 0.062; cDNA 0.030 vs 0.031) and dRNA mismatch passes; indel-rate tails remain too heavy (`W_1/IQR` > 0.5).
- **Not measured:** HiFi error spectrum (no aligned local HiFi/Kinnex data), RNA004 dRNA (SG-NEx BAMs are RNA002), R1-vs-R2 difference (ERR188383 R2 is not measurably worse than R1).

## v0.2 platform fits: `ont-drna` RNA004 and `hifi` Kinnex vs HELD-OUT real reads

- **Verdict:** `FAIL` (`ont-drna` RNA004 2 / 10, `hifi` 3 / 10 gated metrics pass).
- **Git SHA:** `f8eea10` (release build on bih-hpc). **Seed:** `42`. **Raw JSON:** `results/raw/H4_realism_{ont-drna,hifi}_fit.json`.
- **Real data** (`data_manifest.toml`): first 200k reads of ONT open data `HG002_RNA004_PolyA_1` (RNA004, Dorado HAC) and of PacBio Kinnex full-length RNA Revio HG002 `flnc.bam`, minimap2-aligned to GRCh38 (`-ax splice -uf -k14` / `-ax splice:hq -uf`). Reads are split by a read-name hash: the FIT half fed `scripts/cluster/fit_platform.py` (30% subsample), and the disjoint HELD-OUT half (~100k primary reads) is the realism reference below.
- **Simulated side:** GRCh38 chr1 + chr22, GENCODE v46, 20k reads, default `ont-drna` (now `rna004`) / `hifi` presets.

```bash
sbatch -p short -c 16 --mem 32G -t 3:00:00 scripts/cluster/fit_platforms.sh   # fetch subsets, align, split
samtools view -s 42.3 rna004_fit.bam | python3 -I scripts/cluster/fit_platform.py GRCh38.fa 30000   # likewise kinnex_*
scripts/cluster_run.sh --cpus 16 --mem 48G --time 1:00:00 -- bash -c 'cargo build --release && scripts/cluster/h4_fit_platforms.sh'
```

### `ont-drna` (`drna_chemistry = "rna004"`)

| Metric | Real median | Sim median | `D_KS` | `W_1 / IQR` | Gate |
|---|---:|---:|---:|---:|---|
| `quality_r1` | 26 | 27 | 0.0607 | 0.1071 | `FAIL` |
| `quality_first_10pct_cycles` | 24 | 25 | 0.1034 | 0.1729 | `FAIL` |
| `quality_last_10pct_cycles` | 25 | 24 | 0.0995 | 0.1655 | `FAIL` |
| `read_length_bp` | 1041 | 600 | 0.2481 | 0.3040 | `FAIL` |
| `mismatch_rate_per_read` | 0.0053 | 0.0049 | 0.1133 | 0.2836 | `FAIL` |
| `indel_rate_per_read` | 0.0088 | 0.0109 | 0.2051 | 0.7389 | `FAIL` |

| Metric | Real probs | Sim probs | `JSD (bits)` | Gate |
|---|---|---|---:|---|
| `indel_length_class` (1/2/3/>=4 bp) | 0.567, 0.221, 0.105, 0.107 | 0.732, 0.145, 0.072, 0.052 | 0.02259 | `FAIL` |
| `soft_clipped_read` | 0.003, 0.997 | 0.000, 1.000 | 0.00150 | `PASS` |
| `spliced_read` | 0.267, 0.734 | 0.461, 0.540 | 0.02962 | `FAIL` |
| `junction_motif` | 0.989, 0.008, 0.001, 0.003 | 0.938, 0.038, 0.002, 0.023 | 0.01482 | `PASS` |

### `hifi` (Kinnex FLNC)

| Metric | Real median | Sim median | `D_KS` | `W_1 / IQR` | Gate |
|---|---:|---:|---:|---:|---|
| `quality_r1` | 40 | 40 | 0.0885 | 0.2170 | `FAIL` |
| `quality_first_10pct_cycles` | 40 | 40 | 0.0680 | 0.0520 | `PASS` |
| `quality_last_10pct_cycles` | 40 | 40 | 0.1789 | 0.9470 | `FAIL` |
| `read_length_bp` | 1856 | 775 | 0.5755 | 1.1714 | `FAIL` |
| `mismatch_rate_per_read` | 0.0006 | 0.0000 | 0.2001 | 0.3920 | `FAIL` |
| `indel_rate_per_read` | 0.0012 | 0.0020 | 0.1808 | 0.2535 | `FAIL` |

| Metric | Real probs | Sim probs | `JSD (bits)` | Gate |
|---|---|---|---:|---|
| `indel_length_class` (1/2/3/>=4 bp) | 0.922, 0.047, 0.012, 0.020 | 0.738, 0.141, 0.071, 0.051 | 0.04739 | `FAIL` |
| `soft_clipped_read` | 0.310, 0.690 | 0.000, 1.000 | 0.17572 | `FAIL` |
| `spliced_read` | 0.203, 0.798 | 0.344, 0.656 | 0.01841 | `PASS` |
| `junction_motif` | 0.981, 0.009, 0.001, 0.009 | 0.941, 0.037, 0.002, 0.021 | 0.00864 | `PASS` |

### Interpretation

- **Error rates are now real-data fitted and close in median** (RNA004 mismatch 0.0049 vs 0.0053 per read; RNA002 had ~0.04). The HiFi homopolymer multiplier fitted by least squares on the deletion curve (40.6, commit `261574b`) produced 5x too many indels (`indel_rate` `W_1/IQR` 1.68); recalibrating to the mean deletion rate (11.2, `f8eea10`) brought it to 0.25. The remaining gap: the linear hp curve cannot be convex like the real one (RNA004 p_del 0.55% → 4.26%, HiFi 0.029% → 1.45% from hp 1 to >= 6).
- **Indel length class fails on both** because the simulator uses one global length law (74/14/7/5%); RNA004 has longer (57/22/10/11%) and HiFi shorter (92/5/1/2%) indels. A per-platform length law is the obvious next step.
- **HiFi mismatches:** real FLNC mismatches (0.106%/base) are dominated by HG002 germline variants. The model uses an estimated 0.05% sequencing substitution rate (not VCF-masked), and the default run adds no germline variants, so sim < real here by design.
- **Soft clipping (HiFi):** real FLNC is primer/poly(A)-trimmed (31% of reads unclipped), while the simulator always emits a soft-clipped poly(A).
- **Read length / spliced fraction:** as before, these are dominated by the expression model (no HG002 transcript abundances) and the 5' truncation mixture, which was not refitted (no transcript assignment).
- **Quality:** marginals are close (`D_KS` 0.06–0.09), but `W_1/IQR` fails. Revio's 8-level binned qualities make IQR-normalised W1 hypersensitive (IQR = 0 → range), and the RNA004 copula is slightly too smooth at the read ends.
- **Kinnex artifacts measured (S-reads, `1-Sreads/segmented.bam`):** 4.1% supplementary/primary vs 2.1% in FLNC (now `hifi` `chimera_rate = 0.021`). Internal poly(A) runs (>= 15 nt, > 60 nt from read ends) appear in 21.8% of S-reads vs 11.9% of FLNC. `kinnex_truncation_rate` stays opt-in (0) because no direct measurement separates it from RNA degradation.

### Update: per-platform indel lengths and HiFi poly(A) trimming

The indel-length law is now chosen per platform: RNA004 uses cumulative 57/79/89% for 1/2/3 bp and HiFi uses 92/97/98%; every other mode keeps the global 74/88/95%. About 31% of HiFi reads now carry no poly(A) soft clip, because real Kinnex FLNC is trimmed. Both numbers were measured on the fit half of the same public HG002 runs. The held-out half below is the same sample, so these comparisons are not an independent validation.

Re-run with `scripts/cluster/h4_fit_platforms.sh` (seed 42, 20k simulated reads per mode):

| Mode | Passed before | Passed now | Newly passing |
|---|---:|---:|---|
| `ont-drna` (RNA004) | 2/10 | 3/10 | `indel_length_class` (JSD 0.0001) |
| `hifi` (Kinnex FLNC) | 3/10 | 5/10 | `indel_length_class` (0.0001), `soft_clipped_read` (0.0000) |

Still failing:
- Read length: the simulated median is 599 vs 1041 bp for RNA004 and 767 vs 1856 bp for HiFi. Read length follows the transcript-length and expression mix plus the 5′ truncation model, none of which were refitted.
- Quality distributions.
- Per-read mismatch and indel spread. The simulated median is 0 HiFi mismatches per read, while real reads also carry HG002 germline SNVs and this run had no VCF.
- RNA004 spliced fraction.

Gate: **FAIL**.

### Update: GENCODE-aware isoform weights

The GTF parser now weights isoforms from GENCODE attributes. `Ensembl_canonical` isoforms get 10×, `retained_intron` isoforms 0.3×, and non-poly(A) small-RNA genes (snoRNA, snRNA, miRNA, misc_RNA and similar) 0.01×; those small-RNA genes also have their gene TPM depleted. GTFs without these tags are unchanged. The idea is the top-ranked fix from a Gemini 4 Carbon (High) brainstorm run through the `agy` CLI, recorded in `docs/RESEARCH.md`.

| Mode | Passed before | Passed now | Read-length median (sim / real) | Spliced fraction (sim / real) |
|---|---:|---:|---|---|
| `ont-drna` (RNA004) | 3/10 | **4/10** | 599 → 836 / 1041 bp | 0.54 → 0.60 / 0.73 (now PASS) |
| `hifi` (Kinnex FLNC) | 5/10 | 5/10 | 767 → 1071 / 1856 bp | 0.66 → 0.74 / 0.80 |

Read length still fails on both platforms. The HiFi gap is consistent with Kinnex cDNA size selection, which the simulator does not model. Gate: **FAIL**.

### Update: Kinnex size selection (HiFi)

`hifi` molecules are now drawn with a size-selection weight that is log2-normal in transcript length, centred on 1850 bp with an SD of 0.45 in log2 units. It was fitted on the fit half's read-length histogram (L1 distance 1.07 → 0.27). Real Kinnex FLNC reads fall almost entirely between 0.8 and 5 kb.

| `hifi` metric | Before | After | Real |
|---|---|---|---|
| `read_length_bp` median | 1071 | 1906 | 1856 |
| `read_length_bp` `D_KS` / `W_1/IQR` | 0.58 / 1.11 | 0.10 / 0.21 | — |
| `spliced_read` (unspliced share) | 0.262 | 0.184 | 0.203 |

HiFi still passes 5 of 10; read length misses the strict gate (`D_KS <= 0.10` and `W_1/IQR <= 0.10`) only narrowly. Still failing on HiFi:
- quality distributions (the Revio-binned qualities make `W_1/IQR` very sensitive);
- the per-read mismatch and indel spread;
- the late-cycle quality shape.

Gate: **FAIL**.

### Update: Revio quality bins, measured homopolymer curves, HiFi per-read error spread

Three changes, all using parameters measured on the fit half of the same HG002 runs:
- **Quality bins:** `hifi` qualities snap to the 8 Revio bins (3/10/17/22/27/35/40/50).
- **Homopolymer deletions:** RNA004 and HiFi use their measured deletion-vs-run-length curve instead of the linear ramp. Their insertion rate is already a measured all-base average, so it no longer gets a homopolymer boost.
- **HiFi error spread:** HiFi reads now draw a per-read log-normal error scale (σ 0.9; the measured 0.98 includes HG002 germline variation).

| Metric (`D_KS` / `W_1/IQR`) | Before | After |
|---|---|---|
| RNA004 `indel_rate_per_read` | 0.215 / 0.758 | 0.175 / 0.349 |
| HiFi `indel_rate_per_read` | 0.338 / 0.513 | **0.077 / 0.117** |
| HiFi `mismatch_rate_per_read` | 0.105 / 0.392 | 0.082 / 0.335 |
| HiFi `quality_r1` | 0.086 / 0.192 | 0.038 / 0.181 |

The pass counts are unchanged (RNA004 4/10, HiFi 5/10), but every error-rate metric moved toward the gate. HiFi indel rate per read is now just over it (`W_1/IQR` 0.117 against 0.10).

What still fails:
- quality-score `W_1/IQR` on both platforms (HiFi's binned qualities have a tiny IQR, so the metric is very sensitive);
- HiFi late-cycle quality;
- RNA004 read length (836 vs 1041 bp);
- per-read mismatch spread.

Gate: **FAIL**.

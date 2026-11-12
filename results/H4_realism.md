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
pulsar-sim simulate --mode sr --fasta $D/rnasplice_chrx/X.fa.gz --gtf $D/rnasplice_chrx/genes_chrX.gtf \
  --reads 4000 --read-len 75 --frag-mean 450 --frag-sd 150 --threads 4 --seed 42 --out-dir sim/sr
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

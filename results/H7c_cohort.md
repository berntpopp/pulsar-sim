# H7c — 100-sample rare-disease cohort, 12 event kinds across the expression range (pre-registered in `experiments/HYPOTHESES.md`, commit `7902156`)

**Verdict (PULSAR `bb780c0`): FAIL, 5 of 8 gates pass.**

- Pass: per-sample counts, gene counts, the pseudoexon screen, IR/DoG and expression outliers.
- Fail: junction-level events (exon skip, A5SS, chimera), ASE kinds, and created-junction reads vs STAR.
- PULSAR `v0.18.0` (`3ac6396`) re-scored on the same reads passes 6 of 8: gate 8 flips, with pseudoexon junction reads at 0.583 vs STAR 0.582.

## Run

- **Jobs (bih-hpc, 2026-11-13):**
  - Simulation: `31132038` (6 h 13 min, 32 cores, 7.8 GB peak RSS, 792 GB).
  - PULSAR `bb780c0` alignment: array `31132039` (100 tasks).
  - STAR/HISAT2: array `31132040`.
  - Scoring: `31134332`.
  - v0.18.0 re-score: alignment `31135581`, scoring `31135582`.
- **Software:**
  - pulsar-sim `f5937e1` (`v0.2-maturity`).
  - PULSAR `bb780c0` and `3ac6396` (v0.18.0), each built in its own scratch target dir, run with `--primary-only --low-mem` on the H7 index, no VCF, plus `--out-ir --out-dog`. Cases got a second run with `--vcf HG002` for ASE, an oracle genotype.
  - pulsar-analyses `ca92ce6`.
  - STAR 2.7.11b 2-pass and HISAT2 2.2.1 (H10 commands and indexes, own env).
- **Design:** 100 samples (85 controls, 15 cases), stranded 2x150, 10M fragments, GRCh38 + GENCODE v46 + HG002, seed 42, `de_fraction = 0`.
  - 72 private events: 12 kinds x 6 TPM bins (3-10 ... >= 600), from `events_h7c.toml` (picker seed 47).
  - 4,997 injected expression outliers and 2,304 splicing outliers across all samples.
  - The cohort's baseline TPMs equal the H7b ones (same seed), so the TPM bins hold.
- **Output:** `/data/cephfs-1/scratch/groups/scholl/users/poppb_c/h7c/h7c/scores_{main_bb780c0,v0180}/` (`summary.md`, `events.events.tsv`, `events.json`, `event_junction_reads.tsv`), `analyses_*/outliers.tsv`.

## Gate verdicts

| # | Gate | Threshold | bb780c0 | v0.18.0 | Verdict |
|---|---|---|---|---|---|
| 1 | annotated junction recall; split Pearson (median / min, n = 100) | >= 0.95 | 0.984 / 0.980; 0.977 / 0.974 | identical | PASS |
| 2 | gene-count Pearson log1p, median | >= 0.95 | 0.958 | 0.958 | PASS |
| 3 | pseudoexon screen recall (observable, >= 5 reads on the weaker junction); precision | >= 0.75; >= 0.5 | **11/13 = 0.85** (12 found in all, one below the threshold); 12/12 = 1.00 | same | PASS |
| 4 | junction-caller recall, pooled ES/A5SS/A3SS/chimera (>= 10 reads); per kind >= 0.6; precision >= 0.5 | | **3/15 = 0.20** (ES 0/4, A5SS 0/3, A3SS 2/3, chimera 1/5); precision 0.018 | same | **FAIL** |
| 5 | IR / DoG recall (>= 50 event molecules) | >= 0.5 each | IR 2/4 = 0.50; DoG 6/6 | same | PASS |
| 6 | ASE: monoallelic >= 0.8, AI and PTC >= 0.5 each; precision >= 0.8 | | mono 4/6 = 0.67; AI 3/6 = 0.50; **PTC 0/5**; precision 0.89 | same | **FAIL** |
| 7 | expression outliers vs the same caller on truth counts (recall -0.05, precision -0.05) | | recall 0.490 vs 0.526; precision 0.073 vs 0.075 | same | PASS |
| 8 | pseudoexon junction fragments, pooled (PULSAR >= best of STAR / HISAT2) | | 0.472 vs STAR 0.582 / HISAT2 0.535 | **0.583** vs 0.582 | **FAIL** (bb780c0) / PASS (v0.18.0) |

Gate 7 passes only relative to its ceiling. The simple PCA + robust-z caller has precision 0.07 even on truth counts (t5 residuals at 2M tests). On outliers with a cohort median of at least 100 counts, recall is 0.86 (PULSAR) vs 0.89 (truth counts).

## Recall by event kind and truth support (bb780c0; primary method per kind)

| kind | found / 6 | truth support of the 6 events (found in bold) |
|---|---|---|
| pseudoexon donor-gain | 5 | 0, **2**, **7**, **77**, **77**, **9** |
| pseudoexon acceptor-gain | 4 | **14**, 2, 2, **64**, **7**, **84** |
| pseudoexon homozygous | 3 | **11**, 1177, 142, **188**, 2, **27** |
| exon skip | 0 | 107, 2, 241, 30, 5, 51 |
| A5SS | 1 | 0, 15, **3**, 447, 64, 8 |
| A3SS | 4 | 0, **115**, 147, **47**, **7**, **8** |
| chimera | 1 | 115, 12, 123, **14**, 14, 2 |
| intron retention | 2 | **232**, 249, 262, 27, 3, **3019** |
| DoG readthrough | 6 | all found (103 - 32,341 molecules) |
| monoallelic | 4 | 1826, **186**, **193**, **3114**, 3392, **3734** |
| allelic imbalance | 3 | **14,666**, 2163, 44, 48, **633**, **7694** |
| PTC with NMD escape | 0 | 10, 108, 12,386, 1532, 291, 3593 |

| truth support bin | 0-4 | 5-9 | 10-29 | 30-99 | 100-299 | >= 300 |
|---|---|---|---|---|---|---|
| events | 11 | 7 | 9 | 10 | 17 | 18 |
| recall bb780c0 | 0.18 | 0.71 | 0.44 | 0.50 | 0.41 | 0.56 |
| recall v0.18.0 | 0.18 | 0.86 | 0.44 | 0.50 | 0.41 | 0.56 |

Recall does not rise with depth above about 10 reads. The misses above that are systematic, not depth limits:

1. **Exon skips (0/4 at 30-241 reads):** the skip junction is novel in the carrier (cohort median 0), but its intron Jaccard stays below the pre-registered |delta| >= 0.1. For EXON_SKIP_069 it is 192 split reads over a denominator of 3,078, Jaccard 0.062. pulsar-analyses `Aberrant_ExonSkip` made 4 calls, none at an injected skip.
2. **A5SS (0/3):** PULSAR snaps alternative donors 4-40 bp away onto the annotated donor. It recovers 12 of 537 truth fragments (v0.18.0: 13), where STAR and HISAT2 each recover 517. This is the same defect as in H11 (CMTM2).
3. **Chimera (1/5):** PULSAR recovers 88/280 cross-gene junction fragments (v0.18.0: 139), STAR 170.
4. **ASE kinds:** the pre-registered support (`truth_ase` h1 + h2 reads) is the gene's molecule count by haplotype, not reads over heterozygous SNPs. So "observable" includes genes with no HG002 heterozygous exonic SNP, where PULSAR's `--vcf` allele counts are 0/0 (FCRL4 monoallelic 3,392 molecules; GHDC 1,826; SEC23A AI 2,163). The verdict stands as pre-registered. Three of the six PTC picks have `nmd_targets=0/n`, i.e. no NMD and therefore no allelic effect. The three effective PTCs (allele share 0.73 truth) have only 22-99 allele-informative reads in PULSAR; at 22/38 for PTC_063 the call is not significant.
5. **Pseudoexons:** 11 of 13 observable were found. The two misses:
   - MACROD2 homozygous: 272 kb flanking introns. PULSAR recovers 19 of 148 canonical and 0 of 142 created-junction reads; STAR and HISAT2 recover 0 created.
   - KLHDC8A homozygous: 1,177 created-junction reads.

   Both are reported as `OneSided_DeepIntronic` in the carrier. Counting one-sided evidence too, every observable pseudoexon has a call (13/13).

## Created and novel junction fragments (`event_junction_reads.tsv`, 15 cases)

| kind | truth | PULSAR bb780c0 | PULSAR v0.18.0 | STAR | HISAT2 |
|---|---|---|---|---|---|
| pseudoexon acceptor-gain | 382 | 265 (0.69) | **323 (0.85)** | 255 (0.67) | 220 (0.58) |
| pseudoexon donor-gain | 373 | 280 (0.75) | 321 (0.86) | 320 (0.86) | 272 (0.73) |
| pseudoexon homozygous | 3,167 | 1,307 (0.41) | 1,642 (0.52) | 1,708 (0.54) | 1,607 (0.51) |
| A3SS | 324 | 234 (0.72) | 297 (0.92) | 308 (0.95) | 312 (0.96) |
| A5SS | 537 | **12 (0.02)** | **13 (0.02)** | 517 (0.96) | 517 (0.96) |
| exon skip | 436 | 349 (0.80) | 385 (0.88) | 403 (0.92) | 419 (0.96) |
| chimera | 280 | 88 (0.31) | 139 (0.50) | 170 (0.61) | 139 (0.50) |

v0.18.0's learned-junction rescue lifts every kind except A5SS. On the reference-non-canonical created sites alone, pooled recall is PULSAR bb780c0 405/1,961 (0.21), STAR 439 (0.22), HISAT2 334 (0.17).

The scorer counts only exact intron coordinates. That understates every tool for KLHDC8A: all three report the created junction 2 bp to the left (`chr1:205343791-205350115`: PULSAR 901, STAR 962 fragments) instead of the truth `205343793-205350117`. This is an equivalent placement at the homozygous causal SNV (`chr1:205350116 C>A`). As in H8 for indels, a shift-equivalent junction scorer would credit it. Not fixed here; noted as a scorer issue.

## Alignment (CTRL_01 / CASE_01)

| tool | mapping F1 | jx F1 0 bp | per-read jx recall | CIGAR indel recall |
|---|---|---|---|---|
| PULSAR bb780c0 (v0.18.0 identical to 4 dp) | 0.9857 / 0.9855 | 0.990 / 0.990 | 0.975 / 0.971 | 0.779 / 0.787 |
| STAR 2-pass | 0.9826 / 0.9826 | 0.988 / 0.987 | 0.949 / 0.947 | 0.665 / 0.670 |
| HISAT2 | 0.9810 / 0.9812 | 0.986 / 0.986 | 0.971 / 0.968 | 0.666 / 0.670 |

## Bugs found

- **Simulator (fixed, `f5937e1`):** a homozygous pseudoexon put its causal SNV on one haplotype only. Test: `homozygous_pseudoexon_puts_the_causal_variant_on_both_haplotypes`.
- **Simulator (fixed, `1ae3504`, found in H11):** `truth.bam` aborted on reads with more than 65535 CIGAR ops. These come from ONT simulations of molecules from >200 kb unspliced transcripts:
  - RNA002 `CTRL_09:L124650`: XACT (`ENSG00000241743`), chrX:113,616,300, 307,202 nt, 78,549 ops.
  - cDNA `CTRL_04:L1176851`: `ENSG00000281344`, chr12:102,204,890.

  Fixed with the SAMv1 `CG:B,I` tag. The same gap was in PULSAR's BAM reader (`pulsar-io::bam_min::read_bam_fragments`, used by `pulsar-eval` on long-read BAMs), which decoded the `<qlen>S<rlen>N` placeholder as one read-length intron. Fixed on PULSAR branch `fix/bam-cg-long-cigar` (`2d0ce3d`, worktree `../PULSAR-cigar`, off `3ac6396`), with regression test `decode_uses_cg_tag_instead_of_placeholder_cigar`; `scripts/check.sh` passes. Not merged.
- **PULSAR:** A5SS snapping (above); 2x250 panic and `--out-qc` limit (see `H7c_library_types.md`); long-read pseudoexon junctions (ditto).
- **Picker design flaw (not a tool bug):** the default PTC position can leave every isoform without an NMD trigger. Future picks should require `nmd_targets > 0`.

## Re-score with another PULSAR build (same reads, comparators reused)

```bash
H7C_NO_SIM=1 H7C_NO_CMP=1 H7C_PULSAR=<bin> H7C_TAG=<label> scripts/cluster/h7c_submit.sh h7c
# results: <scratch>/h7c/h7c/scores_<label>/summary.md, events.json
```

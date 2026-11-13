# H11 — Other library types (pre-registered with H7c in `experiments/HYPOTHESES.md`)

**Verdict: FAIL (1 of 3 gates passes).** PULSAR maps every long-read type at least as well as minimap2, so gate 2 passes. Gate 1 fails: SE 1x100 split-count Pearson is 0.945, and PULSAR crashes on half of the 2x250 samples. Gate 3 fails: 16 of 33 observable short-read events are found.

- **Jobs (bih-hpc, 2026-11-13):** submitted with `scripts/cluster/h7c_submit.sh` (sim / align / cmp / score per setup):
  - SE100: `31132042` / `31132043` / `31132044` / `31132071`
  - PE100u: `31132046` / `31132047` / `31132048` / `31132072`
  - PE250: `31132050` / `31132429` / `31132052` / `31134333`
  - dRNA RNA004: `31132054` / `31132055` / `31132056` / `31132074`
  - dRNA RNA002: `31132083` / `31132084` / `31132085` / `31132086`
  - cDNA: `31132079` / `31132080` / `31132081` / `31132082`
  - HiFi: `31132066` / `31132067` / `31132068` / `31132077`
- **Software:**
  - pulsar-sim `v0.2-maturity` `f5937e1` (homozygous-pseudoexon fix). cDNA and RNA002 were re-simulated with `1ae3504` (CG-tag fix, below); that fix changes only reads with more than 65535 CIGAR operations, which the older build could not write.
  - PULSAR `main` `bb780c0` (scratch build), run with the H7 `--primary-only --low-mem` index.
  - pulsar-analyses `ca92ce6`.
  - Comparators: STAR 2.7.11b, HISAT2 2.2.1, minimap2 2.31 and samtools 1.23.1, from the private env `h7c/env`, with the H10 indexes and commands.
- **Design:** 16 samples per type (12 controls, 4 cases), seed 42; 10M fragments (short) or 1M reads (long). Each case carries 3 events: the 12 H7c kinds once each, in genes with baseline TPM 100-600 (`events_h11.toml`, picker seed 48).
- **Raw:** `/data/cephfs-1/scratch/groups/scholl/users/poppb_c/h7c/<setup>/scores_main_bb780c0/` (`summary.md`, `events.events.tsv`, `event_junction_reads.tsv`, per-sample JSON).

## Gate 1 — short reads: junction counts and mapping

| type | annotated jx recall (median / min) | split Pearson (median / min) | gene Pearson | mapping F1 CTRL_01 / CASE_01: PULSAR / STAR / HISAT2 | verdict |
|---|---|---|---|---|---|
| SE 1x100 | 0.961 / 0.954 | **0.945** / 0.939 | 0.945 | 0.9707 / 0.9688 / 0.9676 ; 0.9721 / 0.9702 / 0.9691 | FAIL (Pearson) |
| PE 2x100 unstranded | 0.977 / 0.971 | 0.974 / 0.970 | 0.957 | 0.9804 / 0.9773 / 0.9774 ; 0.9812 / 0.9786 / 0.9785 | PASS |
| PE 2x250 | 0.989 / 0.987 (**8 of 16 samples**) | 0.980 / 0.979 | 0.969 | 0.9810 / 0.9860 / 0.9830 ; **crash** / 0.9865 / 0.9836 | FAIL (crash) |

## Gate 2 — long reads: mapping F1 vs minimap2 (CTRL_01 ; CASE_01)

| type | PULSAR | minimap2 | PULSAR jx F1 0 bp | minimap2 jx F1 0 bp | per-read jx recall PULSAR / mm2 | verdict |
|---|---|---|---|---|---|---|
| ONT dRNA RNA004 | 0.9733 ; 0.9716 | 0.9676 ; 0.9667 | 0.973 | 0.983 | 0.962 / 0.966 | PASS |
| ONT dRNA RNA002 | 0.9160 ; 0.9149 | 0.9098 ; 0.9094 | 0.907 | 0.960 | 0.791 / 0.903 | PASS |
| ONT cDNA | 0.9455 ; 0.9444 | 0.9315 ; 0.9311 | 0.938 | 0.967 | 0.859 / 0.918 | PASS |
| HiFi | 0.9778 ; 0.9778 | 0.9758 ; 0.9748 | 0.965 | 0.982 | 0.956 / 0.973 | PASS |

PULSAR places long reads at least as well as minimap2, and better on cDNA, where H10 had 0.860 vs 0.931. Its spliced junctions are less precise, especially on RNA002.

## Gate 3 — case events found by the H7c primary method (observable events only)

| type | found / observable | missed |
|---|---|---|
| SE 1x100 | 8 / 11 | A5SS (13 reads), exon skip (10), PTC |
| PE 2x100 unstranded | 8 / 11 | A5SS (29), exon skip (23), PTC |
| PE 2x250 | 0 / 11 | pipeline cannot run: `--out-qc` is rejected for reads > 192 bp, so `discover_deep_intronic.py` has no samples, and 8 of 16 samples crash |
| **pooled** | **16 / 33 = 0.48** | **FAIL** (>= 0.75) |

The readthrough chimera was unobservable in every short-read type (6-7 truth reads; the threshold is >= 10).

Across SE100 and PE100u, all 6 pseudoexons (donor-gain, acceptor-gain, homozygous) were found by the pulsar-analyses screen (`two_sided;ref_noncanonical`). IR, DoG, monoallelic expression and allelic imbalance were also found. The PTC gene LIN52 has `nmd_targets=0/2`: the default mid-transcript PTC triggers no NMD in either isoform, so the event has no allelic effect (observed AAF 0.50). It counts as a miss under the pre-registered rule, but it is a design flaw of the pick, not a PULSAR miss.

### Novel-junction fragments recovered (`h7c_count.py`, cases pooled; truth = truth.bam reads)

| kind | SE100 PULSAR / STAR / HISAT2 | PE100u PULSAR / STAR / HISAT2 | PE250 PULSAR (CASE_03/04 only) / STAR / HISAT2 |
|---|---|---|---|
| A5SS (CMTM2, +4 bp) | **0/13** / 10 / 10 | **0/29** / 28 / 28 | no PULSAR BAM / 58/62 / 58 |
| A3SS | 13/25 / 22 / 25 | 28/49 / 45 / 49 | no PULSAR BAM / 123/137 / 124 |
| exon skip | 6/10 / 9 / 9 | 15/23 / 21 / 23 | no PULSAR BAM / 46/50 / 46 |
| pseudoexon donor-gain | 18/22 / 20 / 22 | 24/32 / 29 / 29 | 56/82 / 70 / 76 |
| pseudoexon acceptor-gain | 45/68 / 58 / 67 | 79/117 / 102 / 115 | 218/324 / 285 / 297 |
| pseudoexon homozygous | 62/85 / 65 / 61 | 158/218 / 157 / 182 | 489/617 / 507 / 496 |
| chimera | 3/6 / 6 / 4 | 4/7 / 7 / 5 | no PULSAR BAM / 19/20 / 19 |

| kind | RNA004 PULSAR / mm2 | RNA002 PULSAR / mm2 | cDNA PULSAR / mm2 | HiFi PULSAR / mm2 |
|---|---|---|---|---|
| A5SS | **0/11** / 11 | **0/11** / 6 | **0/12** / 4 | **0/12** / 11 |
| A3SS | 33/34 / 34 | 17/34 / 34 | 23/34 / 32 | 142/146 / 142 |
| exon skip | 5/5 / 5 | 4/5 / 4 | 4/4 / 4 | 51/51 / 51 |
| pseudoexon donor-gain | 10/30 / 29 | 3/30 / 25 | 1/30 / 27 | 69/146 / 148 |
| pseudoexon acceptor-gain | 18/47 / 42 | 4/47 / 34 | 4/50 / 42 | 8/16 / 16 |
| pseudoexon homozygous | **6/124** / 59 | **5/124** / 56 | 15/150 / 70 | **5/579** / 567 |
| chimera | 4/4 / 4 | 3/4 / 4 | 3/3 / 3 | 0/0 / 0 |

Long reads: PULSAR emits no count tracks in `--long` mode (`--out-fraser/--out-counts/...` need `--pair/--single`), so no PULSAR caller can run on long reads. On the BAM, PULSAR loses almost every pseudoexon junction that minimap2 recovers (HiFi homozygous: 5 vs 567 of 579 fragments).

PE250 CASE_01 and CASE_02 have no PULSAR BAM, because PULSAR panicked on both (defect 1 below). Before scoring commit `97bb1f9` ("keep an aligner's column when one case has no BAM"), `h7c_count.py` dropped any tool missing a case BAM, so the PE250 table had no PULSAR column at all. It now reports `NA` per case and pools each tool over the cases it has. That makes the PE250 PULSAR column cover CASE_03 (homozygous and acceptor-gain pseudoexons) and CASE_04 (donor-gain pseudoexon) only.

## PULSAR v0.18.0 (`3ac6396`) re-score of the short-read types (tag `v0180`, same reads)

The per-sample junction and count metrics and the mapping F1 are identical to `bb780c0` to 4 decimals, and so is event detection (gate 3 unchanged). The learned-junction rescue lifts novel-junction recovery:

- SE100: A3SS 13 -> 18/25, pseudoexon acceptor-gain 45 -> 63/68, chimera 3 -> 5/6.
- PE100u: A3SS 28 -> 40/49, exon skip 15 -> 19/23, pseudoexon homozygous 158 -> 188/218.
- A5SS stays 0 in both.

v0.18.0 still panics on the same 8 of 16 PE250 samples (CASE_01, CASE_02, CTRL_04, CTRL_05, CTRL_07-10). Another agent is fixing this on `fix/pe250-panic`, so PE250 was not re-run here.

## PULSAR defects found (repro on bih-hpc, `bb780c0`, scratch paths under `/data/cephfs-1/scratch/groups/scholl/users/poppb_c/h7c/`)

1. **Panic on 2x250 at 10M pairs** in 8/16 samples (with or without `--vcf`): `pulsar-core/src/aligner_verify.rs:115` `bit_at` index out of bounds ("the len is 3 but the index is 3"), i.e. a 192-bit word array indexed past read position 191. Repro: `pulsar align --fasta GRCh38.fa --gtf gencode.v46.gtf --index <h7 lowmem pidx> --primary-only --low-mem --threads 16 --pair h11_pe250/sim/CTRL_04/R1.fq.gz h11_pe250/sim/CTRL_04/R2.fq.gz --out-counts x.tsv` (log: `h11_pe250/align_main_bb780c0/CTRL_04.time.log`).
2. **`--out-qc` rejects reads > 192 bp** ("--out-qc supports reads <= 192 bp only"), so the pulsar-analyses chain (which needs `*.qc.json`) cannot run on 2x250 data.
3. **Small alternative 5' sites are snapped to the annotated donor**: CMTM2 A5SS (+4 bp, canonical GT on the reference) has 13 truth fragments in SE100. PULSAR reports `chr16:66580184-66586996` (the annotated junction) for all of them; STAR reports 10 at the true `66580188`. This happens in every library type, long reads included. Repro: `samtools view h11_se100/align_main_bb780c0/CASE_01.bam chr16:66579000-66580300`.
4. **Long-read mode misses pseudoexon junctions** (above), worst for the homozygous pseudoexon in FLAD1 (created site CT-AG on the reference).

## Simulator bugs found and fixed

- `1ae3504` (merge of `fix/long-cigar-bam`): `truth.bam` writing aborted on reads with more than 65535 CIGAR operations ("read CTRL_04:L1176851 has > 65535 CIGAR ops"; ONT cDNA and RNA002 cohorts). Such CIGARs are now stored in a `CG:B,I` tag behind a `<qlen>S<rlen>N` placeholder (SAMv1 4.2.2), and the decoder restores them, also for minimap2 BAMs. Round-trip test: `bam::tests::cigar_over_65535_ops_round_trips_through_cg_tag`.
- `f5937e1` (merge of `fix/hom-pseudoexon-variant`): a pseudoexon with psi on both haplotypes put its activating SNV on one haplotype only. Test: `homozygous_pseudoexon_puts_the_causal_variant_on_both_haplotypes`.

## Re-score another PULSAR build on the same reads

```bash
H7C_NO_SIM=1 H7C_NO_CMP=1 H7C_PULSAR=<bin> H7C_TAG=<label> scripts/cluster/h7c_submit.sh h11_se100 h11_pe100u h11_ont_drna h11_ont_drna002 h11_ont_cdna h11_hifi
H7C_QC=0 H7C_NO_SIM=1 H7C_NO_CMP=1 H7C_PULSAR=<bin> H7C_TAG=<label> scripts/cluster/h7c_submit.sh h11_pe250   # drop H7C_QC=0 once --out-qc takes long reads
```

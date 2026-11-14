# H11b — Why the short-read event screen misses A5SS, EXON_SKIP, READTHROUGH_CHIMERA and PTC_NMD

Follow-up diagnosis of `H11` (SE 1x100 and unstranded 2x100, 16 samples, one event per kind; PULSAR `bb780c0`), where these four kinds had recall 0. Every miss was followed from simulator truth to reads, PULSAR BAM / FRASER / counts, screen call and scorer match, with STAR 2-pass and HISAT2 BAMs (black-box oracles) as aligner controls. Pre-registered H7c/H11 callers and gates are unchanged.

- **Software.** PULSAR `fix/sr-event-screen` off `main` `3ac6396` (v0.18.0), head `bd884a1`; pulsar-sim `fix/sr-event-truth` off `v0.2-maturity` `78de87b` (simulator `0048e6b`); pulsar-analyses `master` `ca92ce6` (unchanged). Runs under slurm-hpc `$SCR/srscreen` (raw outputs there, not committed).
- **Data.** `H11` reads (`h7c/h11_se100`, `h7c/h11_pe100u`, read only), `H7b` (24 samples, stranded 2x150, 4 deep-intronic pseudoexons) for regression, and a focused cohort (below). Seed 42 throughout.

## Per-event broken link (H11 se100; pe100u the same)

| Event | First broken link | Evidence |
|---|---|---|
| A5SS (CMTM2, donor +4 bp) | aligner | truth 13 junction reads, PULSAR 0, STAR 10, HISAT2 10. 11/13 written as annotated junction + 4-bp insertion (`61M6812N1M4I34M`): a transcript-space insertion cost 1, a novel GT-AG junction 2, and the genomic split search only opens at cost >= 3. Truth intron Jaccard 0.57. |
| EXON_SKIP (ST7) | simulator semantics, then caller limit; aligner lost reads | truth Jaccard 0.053: `psi_h1 0.6` was applied to the canonical isoform only (~1/3 of the exon's reads). PULSAR 6/10 (bb780c0), 7/10 (main): overhangs across the 34.6 kb intron are beyond the 16 kb de novo scan, and annotated sites were never paired (`83M|17M` became `87M6I7M`, NM 9). |
| READTHROUGH_CHIMERA (MYLK2) | caller limit; aligner lost reads | 6 truth reads (below the pre-registered >= 10), truth J 0.136; PULSAR 3/6 (bb780c0), 5/6 (main), J 0.124. With zero control background the caller needs dJ >= 0.15 (z = dJ / SD floor 0.05 >= 3); fraction 0.1 bounds J below 0.1 in expectation. |
| PTC_NMD (LIN52) | simulator | `nmd_targets=0/2`, observed AAF 0.5004 (2496/2500): the default PTC (1/3 of the spliced length) fell in a 2.5 kb last exon of both isoforms, so NMD never acted. |

Two scorer findings, reported, not changed: (1) the junction caller's effective threshold for a junction absent in controls is dJ >= 0.15, not 0.10 (SD floor 0.05 x z 3); (2) ASE "truth support" counts reads over the PTC's own causal SNV, which is not in the HG002 VCF given to the `--vcf` run (focused DCAF8: 3,379 truth reads, 2 HG002 het sites with 1 read; PRRT1: no HG002 het site).

## Changes

| Repo / commit | Change | Regression test |
|---|---|---|
| pulsar-sim `961debf` | default PTC moves into the NMD-eligible part when 1/3 escapes NMD; `truth_jaccard` column (reported) | `default_ptc_avoids_the_nmd_escaping_tail` |
| pulsar-sim `0048e6b` | exon_skip / intron_retention / alt_ss edit every annotated isoform using the edited introns | `skip_retention_and_shift_carry_over_to_isoforms_using_the_same_introns` |
| PULSAR `cdeb15b`, `a8c6fc5` | annotated-site pairing: an overhang at an annotated site is tried against every annotated partner within `max_intron_len` (GTF rescue window, exact below 16 bp) | `far_annotated_site_pair_rescues_short_overhang_skip` (incl. microhomology) |
| PULSAR `18d9b3d`, `09c3b1f` | an insertion next to a junction whose bases continue the exon into the intron onto a canonical motif costs a novel junction; deletions are left alone (`cdeb15b` priced every junction-adjacent indel) | `small_alt_site_shift_is_a_novel_junction_not_an_indel` (both strands), `deletion_ending_at_donor_stays_a_deletion` |
| PULSAR `bc7a465` | `--vcf` gene ASE: unphased `0/1` hets are single-site evidence only, never pooled into phase set 1 as ALT-on-H1 | `unphased_het_does_not_cancel_phased_gene_ase` |
| PULSAR `bd884a1` | a multi-mapped read supports only annotated junctions in the splice tables | `multi_mapped_reads_support_only_annotated_junctions` |

## False junctions (>= 3 reads, not in truth, summed over samples) and screen regression

Counts are summed over all samples of a cohort (`pxrecall/fpj.py`). Base = `main` `3ac6396`. H7b screen = `discover_deep_intronic.py` pseudoexons (4 truth); reads = fragments on the 8 injected pseudoexon junctions (STAR 301, HISAT2 292).

| PULSAR build | H7b false jx all / non-canonical | H11 se100 all / nc | H11 A5SS reads (of 13) / called | H7b screen | H7b pseudoexon reads /348 |
|---|---|---|---|---|---|
| `3ac6396` base | 1391 / 556 | 311 / 134 | 0 / no | 4/4, prec 1.0 | 313 |
| `a8c6fc5` pairing + any junction-adjacent indel priced | 1728 / 586 | 367 / 135 | 8 / yes | 4/4, prec 1.0 | 314 (`cdeb15b`) |
| `99fae0e` pairing only (experiment branch `exp/pair-only`) | 1531 / 556 | 311 / 134 | 0 / no | 4/4, prec 1.0 | 313 |
| `09c3b1f` pairing + shift-signature insertions (option 3) | 1608 / 556 | 340 / 134 | 8 / yes | 4/4, prec 1.0 | 313 |
| **`bd884a1` + multi-mapped reads support only annotated junctions** | **1103 / 556** | **262 / 134** | **8 / yes** | **4/4, prec 1.0** | **313** |

- **Pairing alone** adds no false junction on H11 se100 and +140 on H7b, all joining two annotated sites in paralog loci (1q21 NBPF, HLA, 10q11, 2q13). Traced in CASE_04: the reads come from NBPF14 (truth `614N`) and are multi-mappers (NH 6); the base build also misplaces them, onto an annotated paralog junction that the count cannot see. Pairing only relabels them as novel.
- **Indel pricing.** Pricing every junction-adjacent indel (`a8c6fc5`) turned HG002 germline deletions that end at a donor into recurrent junctions. Option 3 prices only insertions whose bases continue the exon into the intron onto a canonical motif; it costs +77 (H7b) / +29 (H11), all of H11's at one locus: the HG002 13-bp deletion at chr16:1067030, where the truth is `82M13D10580N18M`, base wrote `77M10598N1M5I17M` (another annotated donor + 5I, also wrong) and option 3 writes `82M10593N18M`. Option 1 (skip when a VCF indel explains it) does not apply here: the benchmark aligns without `--vcf`, and the loader keeps SNVs only. Option 2 (keep both candidates) was not built.
- **Multi-mapper rule** (STAR counts unique and multi-mapping reads separately; FRASER counts unique reads by default): removes the pairing artefacts and base paralog junctions alike. Non-canonical counts were already unique-only.
- Per-read truth metrics, H11 se100 CASE_01 (`a8c6fc5` vs base): read-junction precision 0.97051 -> 0.97071, junction F1 0.97892 -> 0.97915, mapping F1 unchanged, CIGAR indel recall 0.7474 -> 0.7465.
- Per-read truth metrics, H7b `bd884a1` vs base (CASE_01 / CTRL_01): mapping F1 0.98696 / 0.98618 unchanged; junction F1 0.98923 -> 0.98926 / 0.98982 -> 0.98984; read-junction precision 0.98245 -> 0.98249 / 0.98337 -> 0.98342; CIGAR indel recall 0.8738 / 0.87277 unchanged.


## Focused cohort

20 samples (12 controls, 8 cases), SE 1x100, 10M reads, events from `h7c_pick_events.py ... 8 7 40-70,40-70,80-150,80-150,250-400,250-400,800-2000,800-2000 a5ss,exon_skip,readthrough_chimera,ptc_nmd` (29 events; 3 genes missing in the top bin). Simulated with this branch (`0048e6b`: sibling-isoform edits, PTC default). Observable = pre-registered (junction kinds >= 10 truth reads, ASE >= 20 het reads). Event caller `h7c_events.py`, gates unchanged.

| Kind | base `3ac6396` observable / all | `bd884a1` observable / all |
|---|---|---|
| A5SS | 2/5, 2/8 | 4/5, 5/8 |
| EXON_SKIP | 1/4, 2/7 | 1/4, 2/7 |
| READTHROUGH_CHIMERA | 0/2, 0/7 | 0/2, 0/7 |
| PTC_NMD | 3/7, 3/7 | 3/7, 3/7 |
| **pooled** | **6/18** | **8/18** |
| junction-caller calls (precision) | 33580 (0.0097) | 33570 (0.0099) |

Remaining misses: A5SS AMY1A (3 identical paralog copies); EXON_SKIP truth J 0.15, 0.15, 0.17 and READTHROUGH_CHIMERA truth J <= 0.13, all at or below the caller's effective dJ 0.15 (`a8c6fc5` caught the 101-read PROX1-like skip at J exactly 0.15, i.e. at the cutoff); PTC_NMD see below. With the old simulator semantics (`f_se100`) the picture was the same (A5SS 2/5 -> 4/5, pooled 6/18 -> 9/18 with `a8c6fc5`); unstranded 2x100 (`f_pe100u`, old semantics) 10/23 -> 13/23, A5SS 3/7 -> 6/7.


## ASE (PTC_NMD, MONOALLELIC, ALLELIC_IMBALANCE)

Genes-only `--vcf HG002` run on all samples (cases and controls). Precision: calls on genes that are `is_skewed` in `truth_ase.tsv` or the sample's own event gene (as `h7c_events.py`).

| Set / build | PTC_NMD called (counted reads, alt fraction) | MONOALLELIC | ALLELIC_IMBALANCE | ASE precision cases / controls (calls) |
|---|---|---|---|---|
| focused, `18d9b3d` (pre-fix) | 3/7; NCBP2 119 @ 0.52 | - | - | 0.842 (6247) / 0.839 (9208) |
| focused, `bc7a465` (unphased fix) | 3/7; NCBP2 72 @ 0.62 (truth 0.63) | - | - | 0.840 (6782) / 0.838 (10017) |
| H11 se100, `18d9b3d` | 0/1 (LIN52: no NMD in truth) | yes, 0.87 | yes, 0.83 | 0.850 (3340) / 0.844 (9224) |
| H11 se100, `bc7a465` | 0/1 | yes, 0.99 | yes, 0.83 | 0.845 (3641) / 0.838 (10062) |

- Bug (fixed): the short-read VCF path stored an unphased `0/1` het like `1|0` and pooled every site into phase set 1. NCBP2 read by read: phased sites h1 47 / h2 28; the unphased site 196935825 (truth: ALT on H2) entered as h1 17 / h2 30, giving 64/58 = PULSAR's 62/57. After the fix the gene uses the phased block (72 reads, 0.62) but 45/72 does not survive gene-wide BH FDR.
- Not a PULSAR bug: DCAF8 counted 1 read vs 3,379 truth "het-SNP reads" and PRRT1 0 vs 1,103, because those truth reads lie on the PTC's own causal SNV, absent from the HG002 VCF. DCAF8 has two HG002 het SNVs (1 read, correctly counted `h2_ref` 1; one uncovered), PRRT1 none. With the HG002 VCF the observable PTC events are 5 of 7 (3 called); PRXL2A (75 reads, 0.65) also fails FDR.
- Remaining: PULSAR still pools phased sites from different HG002 phase sets (PS is not parsed); harmless in the simulation (haplotypes follow GT order), wrong on real data.


## Determinism

`bd884a1`, H11 se100 CASE_01 (11,198,675 BAM records), `--threads 7` vs `16`: identical md5 for `fraser.tsv`, `genes.tsv`, `ir.tsv`, `dog.tsv`, `bedgraph`, `--vcf` `genes.tsv`, and for the BAM records (`samtools view | md5sum`, 4a5f6ab5...). The BAM files differ only in the `@PG` line (command line and config hash record the thread count). Same result for `bc7a465`.


## Commands (slurm-hpc)

```bash
S=$SCR/srscreen   # tools/: submit.sh, h7b_align.sh, h7b_score.sh, ase_all.sh, det.sh, fsum.py, asesum.py, trace.py
python3 -I scripts/cluster/h7c_pick_events.py gencode.v46.gtf h11_se100/sim/cohort/truth_de.tsv GRCh38.fa 8 7 \
  40-70,40-70,80-150,80-150,250-400,250-400,800-2000,800-2000 a5ss,exon_skip,readthrough_chimera,ptc_nmd > $S/events_srscreen.toml
H7C_SIM=$S/target_sim2/release/pulsar-sim TAGS="base_3ac6396 fix_bd884a1" tools/submit.sh f2_se100 sr-se reverse 1 "--single --read-len 100"
TAGS=fix_bd884a1 tools/submit.sh h11_se100 sr-se reverse 0 ""        # H11 reads via symlinks, read only
sbatch --array=1-24%6 tools/h7b_align.sh $S/bin/pulsar_fix_bd884a1 $S/h7b_fix_bd884a1; sbatch tools/h7b_score.sh $S/h7b_fix_bd884a1 <pulsar-analyses ca92ce6>
python3 -I pxrecall/fpj.py <sim> <align_base> <align_variant>    # false junctions
sbatch --array=1-20%4 tools/ase_all.sh $S/f2_se100 <pulsar> <outdir>; python3 -I tools/asesum.py f2_se100 <outdir>...
sbatch tools/det.sh <pulsar> $S/h11_se100 CASE_01 <outdir>      # 7 vs 16 threads
```

## Verdict

- Aligner: A5SS fixed (H11 SE and PE called; focused A5SS 2/5 -> 4/5 observable). Exon-skip / read-through read recovery improved, but those events stay at the caller's effective dJ 0.15.
- Regression: H7b deep-intronic 4/4, precision 1.0, 313/348 pseudoexon reads (unchanged); false junctions with >= 3 reads fall below base (H7b 1391 -> 1103, H11 se100 311 -> 262; non-canonical unchanged).
- Simulator: PTC events now undergo NMD; structural events act on all isoforms using the edited introns.
- ASE: unphased-het orientation bug fixed (precision flat); PTC_NMD stays 3/7 (2 events unobservable with the HG002 VCF, 2 fail FDR).
- Not changed, for the coordinator: the caller's effective dJ 0.15, and ASE truth support counting the causal SNV.

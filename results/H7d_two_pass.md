# H7d — PULSAR two-pass alignment vs one-pass junction learning, STAR and HISAT2 (1- and 2-pass)

**Verdict: two-pass is an opt-in, not the default.** With the learned-junction table fixed before the first read (`pulsar align --two-pass`), PULSAR places 314 of 348 H7b pseudoexon fragments (v0.18.0 one-pass: 313). Every other H7b metric is unchanged to 4 decimals. On H11 it adds 8 (SE100) and 10 (PE100u) novel-junction fragments (+2–3.5%) and 1 on PE250, but no event call changes. It costs 1.4–1.85x the wall time at the same peak RSS. Of the 27 H7b misses, read arrival order explains 1. 19 are overhangs of 1–4 bp, below PULSAR's 5-bp splice-anchor floor. A selective "1.05-pass" replay was therefore not built: its ceiling is the two-pass gain.

- **PULSAR:** `feat/two-pass` `202db29` (off `main` v0.18.0 `3ac6396`). Cluster binary built from that tree before a cosmetic `#[inline]` removal (no behaviour change). Without `--two-pass` its BAM records are byte-identical to v0.18.0 (`samtools view | md5sum`, H7b CASE_01: `3b22d856…` both).
- **Comparators:** STAR 2.7.11b, HISAT2 2.2.1 and samtools 1.23.1 from `h7c/env`, with the H10 indexes. featureCounts comes from `competitor_bench/env`, whose samtools is broken.
- **Data:** H7b cohort (24 x 10M stranded 2x150, 4 donor-gain pseudoexons; simulation seed 42) and H11 SE100 / PE100u / PE250 (16 x 10M), read-only. Raw outputs are in `/data/cephfs-1/scratch/groups/scholl/users/poppb_c/twopass/`.
- **Jobs (bih-hpc, 2026-11-13):**
  - build `31135617`; oracle cases `31135651`; one-pass identity `31135652`; H7b two-pass `31136360`
  - H7b comparators `31136384-7`; oracle split `31136576`; candidate fraction `31136608`; H7b scoring `31138288`
  - H11 PULSAR `31136420-31136431` (align arrays); H11 scoring `31138163-6`, `31138389-90`

## Design

- **Pass 1** (`learn_junctions_first_pass` in `pulsar-eval/src/custom_bench.rs`) streams every FASTQ chunk through the normal aligner, without outputs or accumulators. `JunctionLearner::learn_chunk` runs after each chunk with the v0.18.0 rules: ≥3 unique fragments, one anchor ≥12, learned cost (1, 2), and an exact overhang for non-canonical sites.
- **Pass 2** is the unchanged streaming path, with the table **fixed**. Learning is off in pass 2, because re-counting the same fragments would let 2-fragment junctions reach the 3-fragment threshold.
- **Determinism:** tables change only between chunks, so output does not depend on the thread count. Test `crates/pulsar-eval/tests/two_pass.rs` checks this: two-pass SAM is identical with 1 and 4 threads. The same test checks that a 6-bp-overhang read streamed one chunk before its junction's support reads gets `94M2600N6M` in two-pass mode. One-pass gives `91M5I4M`, a fake insertion into the intron.
- **Size of the change:** about 70 lines, using no new aligner. Core gets `PairedStreamState::align_chunk`, which aligns without recording.
- **Comparison with STAR `--twopassMode Basic`** (manual; STAR is MIT, only ideas used):
  - STAR re-inserts all 1st-pass `SJ.out.tab` junctions that pass `outSJfilter*`. The filters are per motif class:
    - unique reads 3/1/1/1 (non-canonical / GT-AG / GC-AG / AT-AC)
    - overhang 30/12/12/12
    - distance to another junction 10/0/5/10
    - read-dependent maximum intron length
  - Inserted junctions are then aligned like annotation: overhang ≥3 (`alignSJDBoverhangMin`) with a +2 bonus (`sjdbScore`).
  - PULSAR keeps one uniform rule (3 fragments, 12-bp anchor) and charges learned junctions a penalty instead of a bonus.
- **HISAT2 2-pass**, per its manual: pass 1 runs with `--novel-splicesite-outfile` and `-S /dev/null`, pass 2 with `--novel-splicesite-infile`.

## Step 1 — oracle: how much can any two-pass gain on H7b?

Two-pass is the oracle with the final learned table: every read sees it from chunk 0.

| | PULSAR v0.18.0 one-pass | PULSAR two-pass (oracle) |
|---|---|---|
| pseudoexon truth fragments placed (of 348) | 313 | **314** |
| misses fixed by the oracle (arrival order) | — | **1** (a one-end match) |
| misses left with the table fixed from chunk 0 | 27 | 26: 11 aligned through into the intron, 6 one-end match, 4 soft-clipped, 5 mate elsewhere |
| fragments lost | — | 0 |

What the 26 remaining misses are (truth overhang from `truth.bam`):
- **19 have a 1–4 bp overhang**, below PULSAR's 5-bp splice-anchor floor. Examples:
  - CASE_03:R8003915 (4 bp): PULSAR `2S85M4687N63M`; STAR places `4M4685N83M4687N63M` on its inserted junction (3-bp sjdb floor).
  - CASE_02:R4309986 (3 bp): PULSAR and STAR both write `14M1810N134M2S`, with one base matching the intron by chance.
  - STAR places 3 of these 19 and HISAT2 most of them.
- **3 have 5–8 bp overhangs** but are scored as a clip or one-end match. CASE_03:R10821807 has 2 mismatches in the 5-bp overhang (STAR nM 4).
- **4 rows (3 fragments)** have the mate placed elsewhere.

So the gap to HISAT2-style recall is the overhang floor for known junctions, not arrival order. That is a rescue/scoring change in code the long-read agent is also editing, so it is left as a coordinated follow-up (STAR uses 3 bp for database junctions).

**Selective re-align ("1.05-pass"), measured but not built** (one-pass CASE_01, 11.4M fragments, `samtools calmd -e` + `h7d_cand.py`):
- What it would buffer: 3.7% soft-clipped, 0.25% orphan or improper pairs, 32% with any mismatch or indel within 12 bp of a read end. The terminal-mismatch rule alone takes a third of the sample.
- The single oracle-fixed fragment was a soft-clip candidate.
- Its gain cannot exceed the two-pass gain measured here: 1 of 348 on H7b, 8–10 fragments per H11 setup. Building it means deferring candidates out of every streaming output, BAM, counts, coverage and the splice tensor, with an output-order change. That is not worth it at this headroom.

## H7b — all arms

PULSAR-native metrics over 24 samples, from `--out-fraser` and `--out-counts`, median / min:

| metric | PULSAR one-pass (v0.18.0) | PULSAR two-pass |
|---|---|---|
| pseudoexon fragments /348 | 313 | 314 |
| annotated junction recall | 0.9845 / 0.9806 | 0.9845 / 0.9806 |
| junction precision | 0.9957 / 0.9951 | 0.9957 / 0.9951 |
| false junctions ≥3 fragments, 24 samples (all / non-canonical) | 1391 / 556 | 1418 / 569 |
| split-count Pearson log1p | 0.9771 / 0.9741 | 0.9771 / 0.9741 |
| gene-count Pearson log1p | 0.9577 / 0.9569 | 0.9577 / 0.9569 |
| mapping F1 CASE_01 / CTRL_01 | 0.9870 / 0.9862 | 0.9870 / 0.9862 |
| deep-intronic screen recall / precision | 4/4 / 1.0 | 4/4 / 1.0 |

The same counter for every arm (H10 junction counter + featureCounts `-p --countReadPairs -s 2`) on CTRL_01 + CASE_01..04. Wall time and RSS are 16 threads, median of the 5 samples, both PULSAR arms writing a BAM:

| arm | pseudoexon /348 | annotated jx recall | jx precision | false jx ≥3 (5 samples, all / nc) | split Pearson | gene Pearson (fc) | mapping F1 CASE_01 / CTRL_01 | wall s | peak RSS GB |
|---|---|---|---|---|---|---|---|---|---|
| PULSAR one-pass | 313 | 0.9918 | 0.9902 | 345 / 147 | 0.9797 | 0.9419 | 0.9870 / 0.9862 | 282 | 23.6 |
| **PULSAR two-pass** | **314** | 0.9918 | 0.9903 | 345 / 147 | 0.9797 | 0.9419 | 0.9870 / 0.9862 | 446 (1.53x) | 23.6 |
| STAR 2-pass | 301 | 0.9886 | 0.9831 | 4323 / 432 | 0.9831 | 0.9479 | 0.9830 / 0.9821 | 413 | 36.1 |
| STAR 1-pass | 279 | 0.9887 | 0.9859 | 1267 / 415 | 0.9832 | 0.9480 | 0.9833 / 0.9824 | 202 | 30.4 |
| HISAT2 1-pass | 292 | 0.9961 | 0.9554 | 8514 / 983 | 0.9900 | 0.9502 | 0.9827 / 0.9817 | 286 | 6.0 |
| HISAT2 2-pass | 293 | 0.9961 | 0.9555 | 8635 / 966 | 0.9900 | 0.9501 | 0.9826 / 0.9817 | 569 | 6.0 |

STAR's 2-pass gains 22 pseudoexon fragments over its own 1-pass but more than triples its false junctions with ≥3 reads. PULSAR's in-stream learning already captures what a second pass offers. HISAT2's in-run splice-site reuse (Kim 2015) likewise makes its 2-pass nearly a no-op (+1 fragment, 2x time).

## H11 — short-read library types (PULSAR native per-sample metrics are identical between arms)

Novel-junction fragments on the case events (`h7c_count.py`, cases pooled):

| setup | truth | PULSAR one-pass | PULSAR two-pass | STAR 2-pass | STAR 1-pass | HISAT2 1-pass | HISAT2 2-pass |
|---|---|---|---|---|---|---|---|
| SE 1x100 | 229 | 182 | **190** | 190 | 168 | 198 | 201 |
| PE 2x100 unstranded | 475 | 384 | **394** | 389 | 343 | 431 | 434 |
| PE 2x250, the 3 pseudoexon cases PULSAR completes | 1023 | 883 | **884** | 862 | 829 | 869 | 869 |

- **Per kind** (SE100 / PE100u, one-pass → two-pass): A3SS 18→20 / 40→41; exon skip 7→9 / 19→21; PE donor 19→21 / 26→28; PE acceptor 63→64 / 105→109; chimera 5→6 / 6→7.
- **Unchanged:** PE homozygous and A5SS. A5SS stays 0 in both: the known snap-to-annotated-donor defect.
- **Same in both arms:**
  - per-sample annotated recall, precision, split and gene Pearson (to 4 decimals)
  - mapping F1 (CASE_01 0.9721 SE100, 0.9812 PE100u)
  - events found by the H7c methods (SE100 and PE100u identical)
  - pseudoexon screen (SE100 3/3; PE100u 4 calls, 3 true)
- **PE250:** v0.18.0 still panics at `aligner_verify.rs:115` on 8 of 16 samples in both arms (H11 defect 1), so the PULSAR columns cover only the samples that completed. PE250 per-sample metrics (n=8) and CTRL_01 mapping F1 (0.9810) are identical between arms.
- **Wall time** (median, 16 threads; these runs shared a busy cluster, so the timings are noisy):

  | setup | one-pass | two-pass | ratio |
  |---|---|---|---|
  | SE100 | 95 s | 133 s | 1.40x |
  | PE100u | 148 s | 274 s | 1.85x |
  | PE250 | 633 s | 1121 s | 1.77x |

  Peak RSS is identical between arms (22–35 GB).

## Recommendation

- **`--two-pass` stays an option, off by default.**
  - Its gain shows up only for low-depth novel junctions (10–30 fragments) whose early reads arrive before learning. On H7b-depth events it is 1 fragment.
  - It never changed an event call, and it adds 27 false junctions with ≥3 reads over 24 H7b samples (+2%).
  - It costs 1.4–1.85x the wall time. That is on par with STAR 2-pass, still with 35% less RSS.
  - Use it for low-depth targeted junction quantification, where read counts per novel junction matter more than run time.
- **Not built: the selective 1.05-pass.** Its ceiling is the gain above.
- **Next lever for recall (done in Follow-up 2):** let known (annotated or learned) junctions accept 3–4 bp overhangs. STAR uses 3 bp for database junctions. This would address 19 of the 26 remaining H7b misses. It needs a guard against chance matches, such as an exact overhang and the learned penalty. It touches the rescue code, so coordinate it with the long-read work.
- **Junction filtering when learning** (STAR `outSJfilter*` per motif, Portcullis, 2passtools): not changed here. Learning is not where the false junctions come from. Two-pass adds only 27, and the BAM-counted false junctions on the 5 samples are identical between arms. A stricter non-canonical rule, such as STAR's 30-bp overhang, would hit the variant-created TT-AG / CT-AG donors that H7b is about. Test it on its own.

## Follow-up 1 — PE250 panic and `--out-qc` for reads > 192 bp (PULSAR v0.18.1, `main` `0c0b7a1`)

- **Panic** (`aligner_verify.rs:115`, 8 of 16 H11 PE250 samples, CASE_01 among them):
  - Trigger: one pair in 10M in CTRL_04, `CTRL_04:R9726234`. It was found with a diagnostic build that wrapped each pair in `catch_unwind`.
  - Its first 192-bp tile is rescued onto an annotated junction with a 10-bp deletion already inside span 0. The splice-indel bridge assumes that span is ungapped, puts the junction at read position 197 of a 192-bp tile, and indexes past the 3-word error bitplane.
  - On reads ≤ 191 bp the same mistake lands harmlessly on padding.
  - Fix: `best_range_indel_split` rejects a range past the read's bitplanes. The guard cannot fire on reads ≤ 182 bp.
  - A stricter fix (no bridge on any mate with an indel) changed ordinary 2x150 output and was dropped. The off-by-indel bridge position remains as a harmless `ponytail` note.
  - Regression test: the minimised trigger, one 250-bp read on a 600-bp GRCh38 chr1 window with its GENCODE transcript.
- **`--out-qc`:** QC now reads the mate's ASCII sequence when its packed read is empty (> 192 bp), and keeps 256 cycles. The pulsar-analyses chain therefore runs on 2x250.
- **Checks:**
  - H7b CASE_01 (2x150, 11.4M fragments) BAM records are byte-identical to v0.18.0 at 16 and at 7 threads (`3b22d856…`).
  - All 16 H11 PE250 samples complete with QC on.

H11 PE250 with v0.18.1. Per-sample metrics (n=16): annotated recall 0.9888 / 0.9871, precision 0.9964, split Pearson 0.9799, gene Pearson 0.9692.

| | PULSAR v0.18.1 | STAR 2-pass | STAR 1-pass | HISAT2 | HISAT2 2-pass |
|---|---|---|---|---|---|
| mapping F1 CASE_01 / CTRL_01 | 0.9819 / 0.9810 | 0.9865 / 0.9860 | 0.9868 / 0.9864 | 0.9836 / 0.9830 | 0.9835 / 0.9829 |
| exact junction F1 CASE_01 | 0.9880 | 0.9904 | 0.9917 | 0.9866 | 0.9867 |
| novel-junction fragments (of 1292) | 1070 | 1108 | 1069 | 1116 | 1116 |
| A5SS / A3SS / exon skip | 8 / 119 / 46 | 58 / 123 / 46 | 56 / 120 / 46 | 58 / 124 / 46 | 58 / 124 / 46 |
| PE acceptor / donor / homozygous | 282 / 68 / 533 | 285 / 70 / 507 | 272 / 65 / 492 | 297 / 76 / 496 | 297 / 76 / 496 |
| chimera | 14 | 19 | 18 | 19 | 19 |

- **Event recall:** 6 of 12 case events are found by the H7c methods (A3SS, IR, DoG, 3 pseudoexons; the screen's 3 calls are all true). That compares with 0 of 11 when PE250 could not run.
- **Where PULSAR still trails:** mapping F1 (−0.5 points vs STAR), A5SS (the known snap-to-annotated-donor defect) and chimeras.

## Follow-up 2 — 3–4 bp overhangs on learned junctions (PULSAR `feat/known-junction-short-overhang` `64c655b`, off v0.18.1)

- **Where the floor bites:** annotated junctions already take any overhang, because reads on annotated transcripts align through the spliced transcript windows. The 5-bp floor therefore applied only to *learned* junctions, the pseudoexon case.
- **The change:** the known-site rescue (GTF + learned tables) now takes overhangs from 3 bp (STAR's `alignSJDBoverhangMin` idea), under three conditions:
  - the overhang reaches the read end;
  - it matches exactly;
  - the unspliced read has ≥ 1 mismatch there, so an intronic tail that matches the exon by chance stays unspliced (tested).
- **Learned penalty:** an exact short overhang on a learned junction pays one point less (0 canonical, 1 non-canonical). Without the discount it tied with the 1-point soft clip it replaces, and the clip won.
- **Why ≥ 1 mismatch, not ≥ 2:** CASE_03:R8003915 / R9459871 end the exon in `AG` like the intron's acceptor `AG`. So 2 of the 4 overhang bases match the intron and only 1 mismatches.
- **Files touched:** `aligner_rescue.rs` (only the known-site loops of `rescue_{right,left}_overhang`), `junction_learn.rs`, and `tests/it/short_overhang.rs`. `fix/sr-event-screen` also edits `rescue_{right,left}_overhang` (after the de novo calls) and the visibility of a few helpers in `aligner_rescue.rs`. The lines are adjacent but do not overlap.

Iterations on the 4 H7b cases (one-pass; pseudoexon fragments of 348; v0.18.0: 313):

| step | fragments |
|---|---|
| 3-bp floor + exact + ≥ 2 unspliced mismatches | 315 |
| + learned short overhang pays penalty − 1 | 317 |
| + ≥ 1 unspliced mismatch (final) | **319** (6 misses fixed, 0 lost) |

The remaining 21 missed rows break down as follows:
- 12 have 1–2 bp overhangs, which are out of reach; STAR misses most of these too.
- 4 have 5–7 bp overhangs with mismatches or a one-end match.
- 5 rows (4 fragments) have the mate placed elsewhere, including the one remaining 4-bp case.

Full confirmation, compared with v0.18.0 one-pass (no two-pass):

| | v0.18.0 | short overhang |
|---|---|---|
| **H7b** pseudoexon fragments /348 | 313 | **319** |
| H7b annotated recall (median / min, 24) | 0.9845 / 0.9806 | 0.9845 / 0.9806 |
| H7b junction precision | 0.9957 / 0.9951 | 0.9957 / 0.9951 |
| H7b false junctions ≥ 3, 24 samples (all / nc) | 1391 / 556 | 1388 / 557 |
| H7b split / gene Pearson | 0.9771 / 0.9577 | 0.9771 / 0.9577 |
| H7b mapping F1 CASE_01 / CTRL_01 | 0.98696 / 0.98618 | 0.98699 / 0.98621 |
| H7b deep-intronic screen | 4/4, precision 1.0 | 4/4, precision 1.0 |
| **SE100** novel-junction fragments /229 | 182 | **189** |
| SE100 annotated recall / precision (median) | 0.9608 / 0.9927 | 0.9608 / 0.9927 |
| SE100 read junction recall CASE_01 | 0.9656 | 0.9659 |
| **PE100u** novel-junction fragments /475 | 384 | **398** |
| PE100u annotated recall / precision (median) | 0.9766 / 0.9938 | 0.9767 / 0.9939 |
| PE100u read junction recall CASE_01 | 0.9685 | 0.9688 |
| events found (SE100, PE100u) | unchanged | unchanged |

Per-kind gains:
- SE100: A3SS +1, PE acceptor +3, homozygous PE +3.
- PE100u: A3SS +3, PE acceptor +4, homozygous PE +7.

For reference, on the same reads:

| | H7b /348 | SE100 /229 | PE100u /475 |
|---|---|---|---|
| PULSAR two-pass | 314 | 190 | 394 |
| STAR 2-pass | 301 | 190 | 389 |
| HISAT2 | 292 | 198 | 431 |

**Verdict:** worth merging. The short-overhang rule gains more than two-pass (+6 vs +1 on H7b, +14 vs +10 on PE100u), costs no run time, and leaves false junctions and every global metric unchanged. Jobs: H7b `31153059` / `31153157`; H11 `31153062` / `31153064`.

## Literature context (provided by the coordinator; not re-checked here)

- **Veeneman et al. 2016, Bioinformatics (btv642):** two-pass gains come almost entirely from short-overhang reads. This fits the data here: the one oracle-fixed fragment and most remaining misses are short overhangs.
- **HISAT, Kim et al. 2015 (PMID 25751142):** reuses splice sites found earlier in the same run instead of a second pass, the same idea as PULSAR v0.18.0. The HISAT2 2-pass arm above gains 1 fragment.
- **lh3's 2025 blog on minimap2 `splice:sr`:** 2-pass doubled runtime (2983 s vs 1554 s) for no measurable gain once annotation is used. That was a global metric; here novel-junction recall gains a little (+1 to +10 fragments), and global metrics do not move.

## Design notes (not implemented)

- **Cohort mode (DROP/GTEx-style multi-sample 2-pass):** pass 1 per sample writes its learned table (`--junctions-out`). A merge keeps junctions seen in ≥N samples, and pass 2 reads the union (`--junctions-in`), with a hash of the table in `@PG`.
  - For rare-disease outlier calling it is risky. A case's private aberrant junction, pooled into the union, lets 5–12 bp overhangs in controls align onto it. That raises control counts and shrinks the case's FRASER delta-psi / z-score.
  - Keep per-sample learning for outlier detection. Use the cohort union only for quantification, or require the junction in ≥2 samples and exclude it from the case's own statistics.
- **Long-read hook:** `JunctionLearner::learn_chunk` reads only `(chrom, donor, acceptor, strand, min anchor, nh)` from each alignment. It fills `IndexedChrom::{learned_donors, learned_acceptors}`, which the long-read path can read as is.
  - The clean shared hook is a variant of `learn_chunk` that takes an iterator of such junction observations per fragment.
  - The long path would feed its spliced alignments into it and consult the same table. That is left to the long-read agent (`../PULSAR-lrjx`).

## Second opinion (Gemini, `agy --model gemini-4-carbon-high --sandbox`, before implementation)

- **Agreed:**
  - Implement full two-pass first, opt-in, with one-pass as the default.
  - Freeze the table in pass 2, both to avoid double counting and to keep one fixed splice graph.
  - Reject subset pass 1, since low-depth junctions would miss the threshold.
  - Cohort mode leaks into controls and blunts FRASER z-scores.
- **Disagreed / refuted by data:**
  - Gemini estimated an arrival-order gain of about 8–12 H7b fragments; the oracle measured 1.
  - It rejected selective re-align as "a bug factory". We agree it should not be built, but because of its tiny ceiling.
  - Its stricter per-motif thresholds (≥4–5 reads for GC-AG/AT-AC, ≥5 reads and 30 bp for non-canonical, distinct-overhang counting) were not tested.

## Reproduce

```bash
# PULSAR worktree feat/two-pass @ 202db29; cluster scripts in scripts/cluster/h7d_*
sbatch -J tp_h7b -a 0-23 h7d_align.sh tp <twopass>/h7b_tp/align        # one-pass: arm 'op'
for a in star2 star1 hisat2 hisat2_2p; do sbatch -J c7b_$a -a 0,20-23 h7d_compare.sh <h7b>/sim <twopass>/h7b_cmp $a pe RF; done
sbatch h7d_oracle.sh; sbatch h7d_cand.sh; sbatch h7d_score_h7b.sh
python3 -I h7d_table.py <twopass> <learnjx>
# H11: h7c_align.sh with H7C_PULSAR=<pulsar> (one-pass) or a wrapper adding --two-pass, H7C_ASE=0 (PE250: H7C_QC=0);
#      h7d_compare.sh star1 / hisat2_2p on CTRL_01 + cases; h7c_score.sh <setup> sr (h7c_count.py now lists star1/hisat2_2p)
```

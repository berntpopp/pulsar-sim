# H10 — PULSAR vs STAR / HISAT2 / subjunc / Salmon / minimap2 on ground truth

- **Verdict: FAIL (4 / 7 gates pass).** PULSAR has the best short-read mapping F1, per-read junction recall and indel recall on every short-read set, and it is cheaper than STAR. It loses on ONT cDNA (mapping F1 0.860 vs 0.931 for minimap2), on long-read junction precision, on gene counts vs Salmon, and on variant-created junctions: `main` reports 0 of 107 truth fragments where HISAT2 reports 103 and STAR 85. `fix/variant-created-junctions` recovers 51 of 107.
- **Job:** bih-hpc, 2026-11-12, 151 SLURM jobs from `scripts/cluster/competitor_bench.sh submit`. All 66 timed runs used the same CPU model (Xeon E5-2667 v4 @ 3.20 GHz), with 16 threads per tool, `/usr/bin/time -v`, and seed 42.
- **Code:** pulsar-sim `cb2ca0b` (built from `git archive` in scratch); PULSAR `main` `5707f5d` (`~/work/pulsar-v017`), `fix/variant-created-junctions` `8302536` ("vcj") and `fix/long-short-reads` `f5ab8a7` ("lsr"), both snapshotted at the time of the build. Both branches were still in progress, so later commits are not covered.
- **Tools (bioconda):** STAR 2.7.11b, HISAT2 2.2.1, subread 2.1.1 (subjunc + featureCounts), Salmon 1.10.3, minimap2 2.31, samtools 1.23, gffread 0.12.9.
- **Raw:** `results/raw/H10_all.json`, `results/raw/H10_tables.md` (gitignored). Working dir: `/data/cephfs-1/scratch/groups/scholl/users/$USER/competitor_bench/`.

## Inputs and settings

Reference: GRCh38 (195 contigs, no alts) + GENCODE v46. Every tool gets the same FASTA and GTF.

| Dataset | Origin | Size |
|---|---|---|
| `sr_pe`, `sr_se`, `sr_pe250` | `pulsar-sim simulate --mode sr` (dUTP reverse-stranded; SE `--single`; 2x250 `--read-len 250 --frag-mean 500 --frag-sd 80`) + `--vcf HG002 v4.2.1 phased`, `--seed 42` | 200k pairs / reads |
| `ont_drna` (RNA004), `ont_cdna`, `hifi` | same, `--mode ont-drna / ont-cdna / hifi` | 200k reads |
| `CTRL_01`, `CASE_01..04` | H7 cohort (`results/H7_cohort.md`), already simulated | 10M pairs each |

| Tool | Index | Alignment (documented RNA-seq mode) |
|---|---|---|
| PULSAR | `pulsar index --fasta --gtf` (default mode, all contigs; `pulsar_main_vcf` adds `--vcf HG002`) | `align --preset <sr\|ont-drna\|ont-cdna\|hifi> --index --fasta --gtf`; H7 adds `--out-counts --out-fraser`; `--long` SAM piped to BAM inside the timed command |
| STAR | `genomeGenerate --sjdbGTFfile --sjdbOverhang 149` | `--twopassMode Basic --outSAMtype BAM Unsorted --outSAMunmapped Within` |
| HISAT2 | `hisat2-build --ss --exon` (GENCODE splice sites / exons) | `--rna-strandness RF` (SE: `R`) `| samtools view -b` |
| subjunc | `subread-buildindex` | `-a gencode.gtf -F GTF` |
| Salmon | decoy-aware gentrome (gffread transcripts + genome), k31 | `quant -l A --validateMappings`; gene = sum of `NumReads` via tx2gene |
| minimap2 | prebuilt `.mmi` (`-x splice` k15; k14 for dRNA) | dRNA `-ax splice -k14 -uf`, cDNA `-ax splice`, HiFi `-ax splice:hq -uf`; all with `--junc-bed` (`paftools.js gff2bed gencode.v46.gtf`) |

Scoring is the same for every tool:
- `pulsar-sim score` on the BAM gives mapping, CIGAR, junction and indel metrics.
- Gene counts: featureCounts (`-p --countReadPairs -s 2 -t exon -g gene_id`) on every BAM, plus PULSAR's native `--out-counts` and Salmon, all scored with `score-counts` against `cohort/truth_counts.tsv`.
- Junction counts: `h10_tools.py junctions` (fragments per intron from primary alignments) on every BAM, scored with `score-junction-counts`.
- Indel recall by length: `h8_indel_diag.py` on the H8 `CTRL_01` subsample (`samtools view -s 42.047`).

## Short reads, 200k simulated (whole genome)

| `sr_pe` 2x150 | mapping F1 | CIGAR acc. | read jx recall | read jx prec. | jx-set F1 | indel recall | wall | peak RSS GiB |
|---|---|---|---|---|---|---|---|---|
| **PULSAR main** | **0.9835** | 0.9816 | **0.9734** | 0.9814 | **0.9773** | **0.8605** | 108 s | 14.9 |
| PULSAR main + HG002 VCF¹ | 0.9842 | 0.9824 | 0.9743 | 0.9822 | 0.9784 | 0.8637 | 111 s | 17.7 |
| STAR 2-pass | 0.9813 | **0.9822** | 0.9438 | **0.9849** | 0.9627 | 0.7352 | 142 s | 35.9 |
| HISAT2 | 0.9808 | 0.9777 | 0.9700 | 0.9788 | 0.9764 | 0.7370 | 12 s | 5.8 |
| subjunc | 0.9645 | 0.9405 | 0.8913 | 0.9751 | 0.9439 | 0.6515 | 36 s | 6.7 |

| `sr_se` 1x150 | mapping F1 | CIGAR acc. | read jx recall | read jx prec. | jx-set F1 | indel recall |
|---|---|---|---|---|---|---|
| **PULSAR main** | **0.9763** | 0.9723 | **0.9718** | 0.9755 | **0.9706** | **0.8504** |
| STAR | 0.9739 | **0.9744** | 0.9349 | 0.9764 | 0.9499 | 0.7262 |
| HISAT2 | 0.9727 | 0.9679 | 0.9596 | 0.9720 | 0.9638 | 0.7234 |
| subjunc | 0.9557 | 0.9228 | 0.8698 | **0.9780** | 0.9348 | 0.6257 |

| `sr_pe250` 2x250 | mapping F1 | CIGAR acc. | read jx recall | read jx prec. | jx-set F1 | indel recall |
|---|---|---|---|---|---|---|
| PULSAR main / vcj | **error** `ReadTooLong { len: 250, max: 192 }` | | | | | |
| PULSAR lsr | 0.9781 | 0.9742 | 0.9518 | 0.9797 | 0.9696 | **0.8909** |
| STAR | **0.9853** | **0.9849** | 0.9562 | **0.9882** | 0.9753 | 0.8234 |
| HISAT2 | 0.9842 | 0.9802 | **0.9720** | 0.9832 | **0.9810** | 0.8172 |
| subjunc | 0.9723 | 0.9540 | 0.9128 | 0.9809 | 0.9553 | 0.7350 |

¹ `--vcf` is the simulated genotype, so this is an oracle advantage. It is shown for information and is not used in any gate.

PULSAR vcj and lsr match `main` to within 0.002 on `sr_pe` and `sr_se`. At 200k reads, PULSAR's wall time is mostly index load (~90 s); see the 10M-pair runs below for throughput.

## Short reads, H7 cohort (10M pairs, 2x150)

All 5 samples gave the same ranking. The table shows the median over `CTRL_01`, `CASE_01..04`; per-sample tables are in `results/raw/H10_tables.md`.

| tool | mapping F1 | CIGAR acc. | read jx recall | read jx prec. | jx-set F1 | indel recall | wall | peak RSS GiB | CPU-h |
|---|---|---|---|---|---|---|---|---|---|
| **PULSAR main** | **0.9824** | 0.9806 | **0.9730** | 0.9807 | **0.9907** | **0.8703** | 322 s | 27.4 | **0.62** |
| PULSAR vcj | 0.9824 | 0.9806 | 0.9730 | 0.9806 | 0.9906 | 0.8697 | 362 s | 27.4 | 0.69 |
| STAR 2-pass | 0.9804 | **0.9810** | 0.9429 | **0.9837** | 0.9872 | 0.7392 | 439 s | 36.1 | 1.28 |
| HISAT2 | 0.9795 | 0.9764 | 0.9684 | 0.9748 | 0.9871 | 0.7403 | 296 s | **6.0** | 1.22 |
| subjunc | 0.9676 | 0.9413 | 0.9232 | 0.9813 | 0.9623 | 0.6952 | **263 s** | 8.7 | 0.90 |
| Salmon (no BAM) | – | – | – | – | – | – | 168 s | 17.9 | 0.52 |

PULSAR lsr gives the same numbers as `main` on every H7 sample. PULSAR used about 7 of its 16 cores on average (CPU-h x 3600 / wall), so its wall time trails HISAT2 even though it uses half the CPU.

**Junction counts and gene counts** (median over the 5 samples):

| tool | jx recall | jx precision | split-count Pearson log1p | gene Pearson log1p (featureCounts) | gene Pearson log1p (native) |
|---|---|---|---|---|---|
| PULSAR main | 0.9921 | **0.9934** | 0.9784 | 0.9375 | 0.9533 |
| STAR | 0.9892 | 0.9841 | 0.9817 | 0.9445 | – |
| HISAT2 | **0.9961** | 0.9603 | **0.9893** | 0.9471 | – |
| subjunc | 0.9327 | 0.9722 | 0.9538 | 0.9496 | – |
| **Salmon** (tx2gene) | – | – | – | – | **0.9927** |

Salmon's EM assigns multi-mapping and overlapping fragments to genes, and that matches how truth counts are made (fragments by gene of origin). featureCounts drops ambiguous and multi-mapping fragments. PULSAR's native counts beat featureCounts on every aligner's BAM. featureCounts scores PULSAR's BAM lowest, possibly because of how PULSAR tags multimappers for featureCounts' default NH handling (not investigated).

## Variant-created pseudoexon junctions (CASE_01..04)

The H7 truth model is donor-gain: the causal SNV creates the pseudoexon's donor. Counts are fragments per exact intron (`h10_tools.py junctions`), truth counts come from `truth.bam`.

| case | intron | side | ref motif | truth | PULSAR main | PULSAR vcj | STAR | HISAT2 | subjunc |
|---|---|---|---|---|---|---|---|---|---|
| CASE_01 KLHL3 (−) | chr5:137639977-137649008 | **created donor** | TT-AG | 4 | 0 | 4 | 4 | 4 | 0 |
| CASE_01 | chr5:137649102-137658130 | cryptic acceptor | GT-AG | 3 | 2 | 2 | 3 | 2 | 3 |
| CASE_02 TLDC2 (+) | chr20:36884146-36887454 | **created donor** | AT-AG | 101 | 0 | 47 | 81 | 99 | 0 |
| CASE_02 | chr20:36880750-36884065 | cryptic acceptor | GT-AG | 98 | 55 | 55 | 94 | 95 | 79 |
| CASE_03 STARD3NL (+) | chr7:38192977-38207446 | **created donor** | GC-AG | 1 | 0 | 0 | 0 | 0 | 0 |
| CASE_03 | chr7:38178420-38192898 | cryptic acceptor | GT-AG | 2 | 2 | 2 | 2 | 2 | 2 |
| CASE_04 CDH17 (−) | chr8:94130992-94138414 | **created donor** | GG-AG | 1 | 0 | 0 | 0 | 0 | 0 |
| CASE_04 | chr8:94138525-94145927 | cryptic acceptor | GT-AG | 2 | 1 | 1 | 2 | 2 | 1 |
| **pooled created-donor recall** | | | | 107 | **0.000** | 0.477 | 0.794 | **0.963** | 0.000 |
| pooled partner-junction recall | | | | 105 | 0.571 | 0.571 | 0.962 | 0.962 | 0.810 |

STAR (2-pass) and HISAT2 both report the variant-created donors, so this is a PULSAR-specific gap, not something no aligner can do. The vcj fix finds both donors that have support (CASE_01 4/4; CASE_02 47/101) but still under-counts the canonical partner junction (55/98, unchanged). The 1-read CASE_03/CASE_04 donors are found by no tool.

## Long reads (200k, whole genome)

| dataset | tool | mapping F1 | CIGAR acc. | read jx recall | read jx prec. | jx-set F1 | indel recall | wall | peak RSS GiB | CPU-h |
|---|---|---|---|---|---|---|---|---|---|---|
| `ont_drna` | PULSAR main | **0.9671** | 0.9573 | 0.9332 | 0.9172 | 0.9265 | 0.9480 | 160 s | 16.4 | 0.33 |
| `ont_drna` | minimap2 | 0.9666 | **0.9598** | **0.9635** | **0.9892** | **0.9808** | **0.9631** | 154 s | 18.4 | 0.58 |
| `ont_cdna` | PULSAR main | 0.8599 | 0.8177 | 0.7143 | 0.8734 | 0.8497 | 0.7599 | 174 s | 17.6 | 0.35 |
| `ont_cdna` | minimap2 | **0.9309** | **0.8725** | **0.9166** | **0.9861** | **0.9603** | **0.8937** | 184 s | 19.0 | 0.69 |
| `hifi` | PULSAR main | **0.9767** | 0.9687 | 0.9223 | 0.8938 | 0.9038 | **0.9604** | 193 s | 14.9 | 0.38 |
| `hifi` | minimap2 | 0.9731 | **0.9760** | **0.9674** | **0.9867** | **0.9843** | 0.9597 | 180 s | 19.1 | 0.66 |

PULSAR vcj and lsr are identical to `main` on all three long-read sets. PULSAR maps dRNA and HiFi reads to the right place at least as often as minimap2, but its spliced alignments are worse: per-read junction precision is 0.89–0.92 vs 0.99. Unstranded ONT cDNA is a clear loss. This was not diagnosed; a strand-specific failure is a plausible first suspect, given that the stranded presets do fine.

## Indel recall by length (CTRL_01 subsample, 503,681 pairs, 17,382 truth indels)

Recall uses the old ±10 bp rule / plus same-event repeat shifts (the rule that the current `cigar_indel_recall` uses).

| tool | 1 bp (n=9,598) | 2–5 bp (6,296) | 6–15 bp (1,149) | >15 bp (339) |
|---|---|---|---|---|
| PULSAR main | 0.816 / **0.924** | 0.668 / **0.863** | 0.329 / **0.663** | 0.142 / **0.280** |
| STAR | 0.757 / 0.793 | 0.659 / 0.731 | 0.398 / 0.496 | 0.168 / 0.204 |
| HISAT2 | 0.833 / 0.833 | 0.719 / 0.719 | 0.221 / 0.221 | 0.018 / 0.018 |
| subjunc | 0.663 / 0.766 | 0.568 / 0.754 | 0.002 / 0.023 | 0.012 / 0.021 |

Long indels remain hard for every splice-aware short-read aligner. PULSAR is best at >15 bp (0.28), ahead of STAR (0.20); HISAT2 and subjunc are below 0.02. minimap2 `-ax sr` reached 0.50 in H8, but it is not a spliced short-read mode.

## Index build (16 threads)

| index | wall | peak RSS GiB | CPU-h |
|---|---|---|---|
| PULSAR (default) | 104 s | 17.8 | 0.06 |
| minimap2 `.mmi` | 100–106 s | 18.5 | 0.07 |
| subread | 1,069 s | 5.8 | 0.30 |
| STAR + GENCODE sjdb | 1,517 s | 37.9 | 3.49 |
| Salmon gentrome + decoys | 1,763 s | 18.8 | 4.86 |
| HISAT2 `--ss --exon` | 2,962 s | **154.8** | 4.17 |

## Gate verdicts (pre-registered in `experiments/HYPOTHESES.md`, commit `47ec181`)

| # | Gate | Observed | Verdict |
|---|---|---|---|
| 1 | SR mapping F1 >= best competitor − 0.01 (`sr_pe`, `sr_se`, 5 H7 samples) | PULSAR best on all 7 (+0.0022 `sr_pe`, +0.0024 `sr_se`, +0.0014–0.0020 H7 vs STAR) | **PASS** |
| 2 | Long-read mapping F1 >= minimap2 − 0.02 | dRNA +0.0005, HiFi +0.0036, **cDNA −0.0710** | **FAIL** |
| 3 | Created-junction pooled recall >= best competitor | main 0.000, vcj 0.477 vs HISAT2 0.963 | **FAIL** (both builds) |
| 4 | Gene Pearson log1p (native) >= best − 0.01 | 0.9533 vs Salmon 0.9927 (beats every featureCounts BAM, best 0.9496) | **FAIL** |
| 5 | `cigar_indel_recall` >= best − 0.02 (`sr_pe`, CTRL_01) | 0.8605 vs 0.7370; 0.8703 vs 0.7403 | **PASS** |
| 6 | Wall and peak RSS <= STAR on every H7 sample | wall 305–361 s vs 396–466 s; RSS 25.9–28.9 vs 36.1 GiB | **PASS** |
| 7 | lsr completes `sr_pe250` with mapping F1 >= best − 0.01 | 0.9781 vs STAR 0.9853 (−0.0072) | **PASS** (main/vcj still error) |

## Where PULSAR wins and loses

- **Wins:** best short-read mapping F1, per-read junction recall and CIGAR indel recall (STAR has marginally higher base CIGAR accuracy and per-read junction precision) (+0.12–0.13 over STAR/HISAT2 at 10M pairs); best junction-count precision; the lowest CPU-h of any aligner (about half of STAR/HISAT2); a 100 s index build vs 25–50 min; less RAM than STAR; dRNA and HiFi mapping as good as minimap2.
- **Loses:** no reads on variant-created (reference non-canonical) junctions, where STAR and HISAT2 report most of them, and the canonical partner junction is also under-counted (57% vs 96%); ONT cDNA mapping (−7 points); long-read junction precision (0.87–0.92 vs ~0.99); gene counts vs Salmon (−0.04 Pearson); 2x250 fails on `main` (fixed in lsr, which still trails STAR/HISAT2 by 0.6–0.7 points); wall time trails HISAT2 because PULSAR leaves about 9 of its 16 threads idle; higher RSS than HISAT2 or subjunc.
- **Fix branches:** vcj is the first PULSAR build to report variant-created donors (51/107), at a cost of about 10% wall time and no other loss. lsr makes 2x250 work and changes nothing else.

## Caveats

- All data is simulated by one simulator. Aligners that model errors the way pulsar-sim does may be favoured. Tools are judged against truth, not against each other.
- Settings are each tool's documented defaults for RNA-seq. STAR does not use ENCODE `BySJout` filters, and HISAT2 is not given `--dta`. Other settings would shift precision and recall.
- Junction and gene counts on BAMs use one counter for every tool (primary alignments; featureCounts defaults), so PULSAR's native `--out-fraser` is not what is scored in the junction table.
- The GENCODE GTF names unplaced scaffolds `GL000009.2` etc., while the FASTA uses UCSC names. Those few scaffold genes are therefore absent from Salmon's transcriptome and from every count. The effect is the same for every tool.
- The created-junction depth is small except in CASE_02 (101 fragments). The pooled recall is dominated by that one event.
- H7 absolute numbers differ slightly from `results/H7_cohort.md`, which used a `--low-mem --primary-only` index, 32 threads and an older scorer.
- FRASER2 and LeafCutter were not run (time). Splicing-outlier calling is only compared through `score-junction-counts` outlier recall (1.000 for PULSAR, STAR and HISAT2).

## Reproduce

```bash
S=/data/cephfs-1/scratch/groups/scholl/users/$USER/competitor_bench/scripts
cp scripts/cluster/{competitor_bench.sh,h10_tools.py,h8_indel_diag.py} $S/   # sbatch spools the script, helpers are found here
$S/competitor_bench.sh submit           # setup -> indexes + sim -> align -> score / indel -> report
python3 -I $S/h10_tools.py report <bench_dir> <h7>/sim/cohort/truth_sample_events.tsv GRCh38.fa
```

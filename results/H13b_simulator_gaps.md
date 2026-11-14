# H13b — Closing the H13 simulator gaps (fit on training runs, judge on held-out runs)

- **Verdict:** 4 of 5 requested changes kept, in part; 1 rejected.
  - **Kept:**
    - Gap 1, empirical long-read end loss: all three long-read platforms.
    - Gap 2, calibrated splicing noise: all four platforms.
    - Gap 3, pre-mRNA default: short reads and ONT cDNA only.
    - Gap 4, ONT cDNA quality refit.
  - **Rejected** (each lost gate cells or showed no gain on a held-out run):
    - Gap 3 pre-mRNA default for RNA004 and HiFi.
    - Gap 4 RNA004 end-quality refit.
- **Gap 5 (short-read hidden-junction test):** this settles Gemini's question. PULSAR leans on the annotation. With the hidden junctions removed from every aligner's GTF, PULSAR recovers 0.52–0.65 of hidden-junction reads; STAR 2-pass and HISAT2 recover 0.83–0.88 (pulsar-sim, RSEM and Flux reads). PULSAR emits 2–24× fewer false novel junctions.
- **H13 gates after the fixes:**
  - Gate 1 (realism) now **PASSES** with the H4b threshold slack (sr 9, cDNA 6, HEK 7 = NanoSim 7, UHRR 6, HiFi 8). Without slack NanoSim still leads on ONT cDNA (4 vs 3) and HEK (5 vs 4).
  - Gate 2 (speed) still **FAILS**. Same-node timing shows no regression: 2M pairs 74.8 → 73.8 s, 100k cDNA reads 53.6 → 50.3 s.
  - Gates 3 and 4 still **PASS**.
- **Code:** branch `bench/sim-gaps` (off `bench/cross-simulator`), commits:
  - `606c8e3` gap 1;
  - `84c2adb` gap 2;
  - `822c684` gaps 2 (calibration), 3 and 4;
  - the H13b scripts and this file in a final commit.
  - `scripts/check.sh` passes (71 tests); every new model piece has a test.
- **Rule:** fit only on the H13 training runs (ERR188383, SG-NEx Hct116 cDNA, ONT HG002 RNA004 rep1 (+ rep2 for quality), PacBio HG002 Kinnex). Judge only on the held-out runs (ERR188052, SG-NEx HepG2 cDNA, HEK293T, UHRR, PacBio UHRR2024), with the same `realism` metrics and floors as H13. Keep a change only if the held-out run improves: gate cells do not drop, and the targeted metric improves. The expression and count-noise model was not touched.

## Before / after realism (cells within the floor: H4b gate / no threshold)

| Held-out run | pulsar-sim before (`97bb1f9`) | after (`bench/sim-gaps`) | best other simulator |
|---|---|---|---|
| `sr` ERR188052 (11) | 9 / 5 | 9 / 4 | RSEM 7 / 4 |
| `cdna` HepG2 (10) | 6 / 3 | 6 / 3 | NanoSim 5 / **4** |
| `drna` HEK293T (10) | 6 / 3 | **7** / 4 | NanoSim 7 / **5** |
| `drna` UHRR (10) | 5 / 1 | **6** / 1 | NanoSim 4 / 1 |
| `hifi` UHRR2024 (10) | 7 / 4 | **8 / 6** | IsoSeqSim 4 / 3 |

Targeted metrics (held-out; `D_KS / W_1/IQR`, JSD in bits; fractions of primary alignments):

| Metric | Run | Real | Before | After | NanoSim |
|---|---|---|---|---|---|
| gene-body 3'/5' ratio | cDNA | 0.88 | 2.12 | 0.63 | 0.97 |
| | HEK | 0.96 | 2.22 | 0.95 | 0.98 |
| | HiFi | 0.75 | 1.06 | 0.83 | |
| transcript-coverage JSD | cDNA | (floor 0.010) | 0.168 | **0.006** | 0.014 |
| | HEK | (floor 0.017) | 0.116 | 0.028 | 0.012 |
| | HiFi | (floor 0.008) | 0.200 | 0.072 | |
| `read_length_bp` | cDNA | | 0.254 / 1.536 | 0.159 / 0.256 | 0.041 / 0.076 |
| | HEK | | 0.205 / 1.067 | 0.126 / 0.510 | 0.148 / 0.604 |
| | HiFi | | 0.291 / 0.358 | 0.201 / 0.247 | |
| unannotated-junction share | sr / cDNA / HEK / HiFi | 1.9 / 3.2 / 1.8 / 1.6% | 0.2 / 0.1 / 0.1 / 0.2% | 1.7 / 2.5 / 1.5 / 2.2% | — / 0.35 / 1.3% |
| junction-annotation JSD | sr / cDNA / HEK / UHRR / HiFi | | .0063 / .0130 / .0069 / .0032 / .0040 | .0001 / .0004 / .0001 / .0004 / .0004 | — / .0099 / .0003 / .0002 / — |
| intronic share | sr / cDNA | 5.5 / 4.5% | 0.4 / 1.2% | 3.1 / 4.3% | — / 0.3% |
| region-class JSD | sr / cDNA | | 0.025 / 0.011 | **0.008 / 0.003** | — / 0.019 |
| `quality_r1` | cDNA | | 0.127 / 0.199 | **0.067 / 0.119** | 0.071 / 0.126 |
| `quality_last_10pct_cycles` | cDNA | | 0.199 / 0.353 | 0.141 / 0.149 | 0.093 / 0.179 |
| `spliced_read` (JSD) | cDNA / HiFi | | .0129 / .0311 | .0017 / .0241 | .0000 / — |

## What each change is and how it was decided

1. **Empirical long-read end loss** (`read_ends.rs`, `simbench_fit_ends.py`).
   - **Model:** NanoSim-style. Each training run's reads are aligned to the GENCODE transcriptome (minimap2, primary only). Each read gives (5' loss, 3' loss) as a fraction of its transcript. For each of 8 transcript-length bins, 256 pairs are drawn and stored (Random(42)). The simulator samples one pair per molecule, which keeps the joint shape of both ends. This replaces the 3'-anchored truncation for ONT cDNA, RNA004 and HiFi. RNA002 has no training run here and is unchanged. Internal-priming reads keep their priming-site 3' end.
   - **Training fit (median 5' / 3' loss, permille):** cDNA reads lose the 3' end of long transcripts (≥ 3 kb: 3' loss 440–670). RNA004 reads lose both ends only above 4 kb. HiFi reads lose the 3' end above 3 kb.
   - **Held-out result:** the 3'/5' coverage ratio goes from 2.1–2.2 to 0.63–0.95 (real 0.88–0.96). Gate cells: HEK +1, UHRR +1, HiFi +1, cDNA ±0. **Kept.**
2. **Splicing noise** (`splice_noise.rs`, `simbench_fit_noise.py`; Varabyou et al. 2020, PMID 33361112).
   - **Fit:** every unannotated junction in the training BAM is classified as a "shift" (one end annotated) or "other" (mostly skips).
     - For shifts: the per-intron rate by parent-junction coverage bin (low expression carries 5–10× more noise per junction), the donor/acceptor share, the into-intron/into-exon share, the canonical-motif share (0.80–0.94) and 40 distance quantiles.
     - For skips: the skip rate relative to the shift rate.
   - **Simulator:** per molecule, each intron is shifted with the expression-binned rate (using the transcript's expected molecules in the run), onto the nearest canonical dinucleotide within 10 bp with the fitted share; an internal exon is skipped at the skip rate.
     - Noise molecules carry `event_kind = splicing_noise` in `truth_reads.tsv`, and their junctions get `splicing_noise` rows in `truth_junctions.tsv`. They are never events.
     - The flag is `--splice-noise <scale>`. It is on in every `--mode` default and off in the adversarial scenarios and in old TOML configs.
   - **First version (raw training rates):** held-out junction-annotation JSD improved on all runs (cDNA 0.0117 → 0.0037), but the simulated unannotated share stayed low (sr 0.34% vs 1.9%). The per-bin training rates undercount noise whose parent junction is itself unannotated.
   - **Calibration on the training runs:** simulate with the training-run abundance, compare the truth BAM's unannotated share with the training run minus the no-noise aligned baseline, and scale (sr ×13.6, cDNA ×2.33, RNA004 ×3.6, HiFi ×5.0). The held-out junction-annotation JSD fell to 0.0001–0.0004 on every run, with no gate cell lost. **Kept.**
3. **Pre-mRNA default** (`config.rs`, `simbench_premrna_fit.sh`).
   - **Fit:** simulate with the training-run abundance at fractions 0 and 0.05, measure the truth intronic share, and solve linearly for the training run's intronic share minus the aligned no-pre-mRNA baseline. Result: sr 0.0472, cDNA 0.0654, RNA004 0.0516, HiFi 0.2184.
   - **Truth label:** pre-mRNA molecules are now `pre_mrna` (they were `RI`, which conflated them with intron-retention events).
   - **Held-out result:**
     - Region-class JSD improves everywhere (sr 0.022 → 0.007, cDNA 0.012 → 0.003, HEK 0.010 → 0.006, HiFi 0.052 → 0.007).
     - RNA004 UHRR loses a cell: `indel_rate_per_read` `W_1/IQR` 0.227 → 0.231 against a limit of 0.228.
     - HiFi loses a cell: `read_length_bp` `W_1/IQR` 0.247 → 0.555 against a limit of 0.518, because 20 kb pre-mRNA windows give long reads.
   - **Kept for sr and cDNA, rejected for RNA004 and HiFi.** HiFi needs a pre-mRNA length model before its 11–13% intronic reads can be reproduced.
4. **ONT quality** (`quality.rs`, `fit_platform.py`).
   - **cDNA:** the profile was refitted on the training run SG-NEx Hct116 cDNA (5000 reads). The old profile was the v0.1 SG-NEx K562 direct-cDNA fit. Held-out `quality_r1` 0.131/0.191 → 0.067/0.119, now ahead of NanoSim (0.071/0.126); first- and last-cycle quality also improve. Cells unchanged (the floor is 0.045/0.050). **Kept.**
   - **RNA004 read-end quality drop:** the H4c C2 head/tail offsets were refitted on pooled HG002 rep1 + rep2 (UHRR excluded). On HEK, first-cycle `D_KS` 0.458 → 0.438 and last-cycle 0.408 → 0.404. On UHRR, `quality_r1` `W_1` 0.124 → 0.136 and first-cycle 0.255 → 0.280. No net improvement on the held-out runs: **rejected** (as in H4c).
5. **Short-read hidden-junction test** (`simbench.sh novel_sr`): see below.

## Gap 5: short reads with junctions hidden from every aligner's annotation

- **Design:** the SQANTI-SIM reduced GTF hides 500 ISM, 1,000 NIC and 1,000 NNC transcripts. Every aligner gets only the reduced annotation:
  - PULSAR: an index built on it;
  - STAR: 2-pass with it as sjdb (`--sjdbOverhang 74`);
  - HISAT2: a plain GRCh38 index plus its splice sites through `--known-splicesite-infile`.
- **Reads:** 2M pairs from pulsar-sim (H13 default model, `97bb1f9`), RSEM and Flux (76 bp).
- "Novel" = truth junctions absent from the reduced GTF; false novel = aligned junctions in neither the reduced GTF nor the truth.

| Reads | Novel truth junctions | Novel read-jx recall PULSAR / STAR / HISAT2 | Novel set recall PULSAR / STAR / HISAT2 | False novel junctions PULSAR / STAR / HISAT2 | Read-jx recall, all |
|---|---|---|---|---|---|
| pulsar-sim | 122 | 0.612 / 0.866 / **0.872** | 0.787 / 0.893 / **0.902** | **40** / 247 / 960 | **0.976** / 0.910 / 0.946 |
| RSEM | 132 | 0.515 / 0.861 / **0.876** | 0.758 / 0.803 / **0.856** | **51** / 130 / 537 | **0.968** / 0.921 / 0.957 |
| Flux | 127 | 0.649 / 0.827 / **0.834** | 0.740 / 0.724 / **0.827** | **319** / 643 / 6,402 | **0.940** / 0.870 / 0.875 |

- **Conclusion:** PULSAR is the most accurate splicer on annotated junctions (all-junction recall first on every simulator), but it recovers only 52–65% of reads across hidden junctions, against 83–88% for STAR and HISAT2. In exchange it calls 2–24× fewer false novel junctions.
- **This settles the "annotation-leaning" question:** on short and long reads alike, PULSAR's de-novo splice discovery is its weakest component. pulsar-sim reads show the same gap as RSEM reads, so pulsar-sim did not hide it.

## Commands

```bash
B=$SCR/simbench S=$B/scripts
# training-run fits
minimap2 -ax <map-ont|map-hifi> --secondary=no -t 16 txome.fa <train>.fq.gz | samtools view -F 0x904 - \
  | python3 -I $S/simbench_fit_ends.py txome.fa.fai <NAME>          # -> read_ends_tables.rs
samtools view -F 0x904 real/<train>.bam | python3 -I $S/simbench_fit_noise.py gencode.gtf GRCh38.fa 1000000
$S/simbench_premrna_fit.sh <pulsar-sim> <sr|cdna|drna|hifi>         # needs expr_train/ (Salmon / oarfish on the training runs)
samtools view -F 0x904 real/cdna_train.bam | head -n 20000 | python3 -I $S/fit_platform.py GRCh38.fa 20000 5000
# held-out evaluation of a build (sim -> norm -> realism aligner -> realism), and the comparison
SB_ALNS=<star|minimap2> SB_PV_ARGS="<flags>" $S/simbench.sh submit <plat> pv_<tag> <build job>
python3 -I $S/simbench_cmp.py $B pulsar,pv_<tag>,nanosim <plats>
# short-read hidden-junction test
$S/novel_index.sh star|hisat2|pulsar; $S/simbench.sh novel_sr <pulsar|rsem|flux> <pulsar|star|hisat2>
```

Seeds: 42 for every simulation; fits use Random(42). Raw: `$SCR/simbench/{fit,realism,scores_novel}` (scratch).

## Remaining gaps

- **ONT cDNA read length:** `D_KS` 0.159 vs NanoSim 0.041. The end-loss model fixes coverage, but read length also depends on transcript choice under ambiguity. NanoSim learns read length directly. A length-matched sampling step (draw the read length from the training distribution, then the transcript among compatible ones) would close it.
- **RNA004 HEK quality:** NanoSim is still ahead (`quality_r1` 0.436 vs 0.524 `D_KS`). The HEK basecaller differs from the training run's Dorado HAC, so no refit on HG002 transfers.
- **HiFi intronic reads** (11–13% real): need a pre-mRNA read-length model, see gap 3.
- **Speed:** unchanged. The optional memory-mapped reference cache (gap 6) was not done.

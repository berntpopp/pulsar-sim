# H13 — Cross-simulator benchmark: realism, features, speed, and the PULSAR anti-overfitting check

- **Verdict: FAIL (2 / 4 pre-registered gates pass).**
  - Gate 1 (realism) **FAIL**: pulsar-sim has the most cells within the real-vs-real floor on `sr`, `cdna` and `hifi`, but Trans-NanoSim beats it on RNA004 HEK293T (7 vs 6). With no threshold slack, NanoSim also leads on `cdna` (4 vs 3).
  - Gate 2 (speed) **FAIL**: ART and RSEM (42 s) and PBSIM3 (18–35 s) are faster than pulsar-sim (53–74 s, of which 46 s is loading GRCh38 + GENCODE).
  - Gate 3 (features) **PASS**: pulsar-sim is the only simulator with verified truth for all 9 feature classes.
  - Gate 4 (anti-overfitting) **PASS with one finding**: PULSAR's wins on pulsar-sim data hold on the other simulators. Where PULSAR loses (long-read junctions, novel long-read junctions, long-overhang short-read junctions) it loses on pulsar-sim data too, so pulsar-sim does not hide PULSAR's weaknesses. The finding: PULSAR's long-read mapping-F1 *margin* over minimap2 is 2–9× larger on pulsar-sim reads than on NanoSim reads (minimap2 places 3.3% of pulsar-sim cDNA reads on another chromosome, 0.8% of NanoSim reads).
- **Code:** pulsar-sim `v0.2-maturity` `97bb1f9` (this branch adds `de33f3c`, a `learn-profile` fix found here); PULSAR `main` `3ac6396` (v0.18.0). Both built from source in `$SCR/simbench`.
- **Run:** bih-hpc, 2026-11-13, CPU Xeon E5-2667 v4, 16 cores offered to every tool; seed 42 wherever a tool takes one.
- **Raw:** `results/raw/H13_tables.md`, `results/raw/H13_all.json` (gitignored). Scripts: `scripts/cluster/simbench.sh` and `simbench_{truth,score,metrics,expr,table,art,beers}.py`, `simbench_polyester.R`.
- **Pre-registration:** `experiments/HYPOTHESES.md` H13 (`cadd2a3`), committed before any simulation.

## Design

| Platform | Training run (pulsar-sim models fitted here; others trained here) | Held-out test run (never fitted) | Scale |
|---|---|---|---|
| `sr` Illumina 2×75 unstranded | Geuvadis ERR188383 | Geuvadis ERR188052 (NA20541) | first 2M pairs, whole genome |
| `cdna` ONT PCR cDNA | SG-NEx Hct116 cDNA rep1 run6 | SG-NEx HepG2 cDNA rep1 run4 | first 100k reads |
| `drna` ONT RNA004 | ONT HG002 RNA004 rep1 | ENA ERR13726215 HEK293T (other lab); ONT UHRR (pooled into pulsar-sim's defaults, so in-sample for pulsar-sim only) | first 100k reads |
| `hifi` PacBio Kinnex FLNC | PacBio Revio HG002 | PacBio Revio UHRR2024 `flnc-1` | first 100k reads |

- **Reference:** GRCh38 (195 contigs, no alts) + GENCODE v46, the same for every tool.
- **Abundance:** one table per platform, estimated on the **test** run, so the realism comparison measures reads, not cell-type expression (Gemini design review). Salmon 1.10.3 for `sr`; minimap2 transcriptome alignment + oarfish 0.12.0 for long reads (molecule fractions). Each simulator receives it in its own format (`simbench_expr.py`).
- **Realism:** simulated and real reads are aligned with the same command (STAR 2-pass for `sr`; the H10 minimap2 presets for long reads). They are compared with `pulsar-sim realism` (the H4 extractor, first 200k primary records; reads are shuffled first) and with `simbench_metrics.py` (region class, annotated-junction share, junction overhang, read GC, gene-body coverage, transcript coverage fraction; JSD). Floor = the training run vs the test run.
- **Aligners:** PULSAR, STAR 2-pass, HISAT2 2.2.1, minimap2 2.31 `-ax splice:sr` for `sr`; PULSAR and minimap2 (H10 presets, `--junc-bed`) for long reads. Every simulator's truth is projected to genome coordinates with `simbench_truth.py` and checked: at least 95% of 500 sampled reads match their projected locus (15-mers for short reads, 11-mers for long reads). One scorer for all, `simbench_score.py`: a read is correct when it maps to the truth chromosome and its aligned bases overlap the truth blocks by ≥ 50%; junction metrics are exact.

### Simulators and how each was run

| Simulator (version) | Platforms here | Training / fitting | Abundance input |
|---|---|---|---|
| pulsar-sim `pulsar` (`97bb1f9`) | all 4 | committed models (fitted on the training runs, H4–H4d) | `--expression-tsv` |
| pulsar-sim `pulsar_fit` | all 4 | `learn-profile` on the training BAM (`--profile`) | same |
| RSEM 1.3.3 `rsem-simulate-reads` | `sr` | `rsem-calculate-expression --bowtie2` on ERR188383 (model + θ0 = 0.090) | TPM column replaced by the test TPM |
| Polyester 1.38.0 | `sr` | none (illumina5 error model) | exact counts (`simulate_experiment_countmat`) |
| ART 2016.06.05 | `sr` | none (HS20 profile) | per-transcript `-c`, run once per count group |
| Flux Simulator 1.2.1 | `sr` | none (built-in 76 bp error model) | `.pro` molecule columns replaced after `-x` |
| BEERS2 2.0 (tag v1.0) | `sr` | CAMPAREE-style sample dir from GENCODE + test TPM | gene/isoform quantifications |
| Trans-NanoSim 3.2.3 | `cdna`, `drna` | `read_analysis.py transcriptome --fastq` on the training run | expression profile |
| PBSIM3 3.0.5 | `cdna`, `drna`, `hifi` | ONT: QSHMM with the training run's accuracy and sub:ins:del ratio; HiFi: ERRHMM-SEQUEL, 10 passes, `ccs` 6.4.0 | transcript file counts |
| IsoSeqSim 0.2 (`da91c9b`) | `hifi` | training-run sub/ins/del rates; Sequel 5'/3' completeness | gpd count column |
| SQANTI-SIM 0.3.1 | `cdna` | its bundled NanoSim and default NA12878 cDNA model (our NanoSim 3.2.3 model does not load in its scikit-learn 1.2) | `design sample --expr_file` (bootstrapped) |

## 1. Realism vs the held-out run

Cells within the floor (H4b gate: `d <= max(threshold, floor)`, thresholds 0.10 for `D_KS` and `W_1/IQR`, 0.02 bits for `JSD`) / cells at or below the floor with no threshold. Full per-metric tables are in `results/raw/H13_tables.md`.

| Test run | pulsar | pulsar_fit | RSEM | ART | Flux | Polyester | NanoSim | PBSIM3 | IsoSeqSim | SQANTI-SIM |
|---|---|---|---|---|---|---|---|---|---|---|
| `sr` ERR188052 (11 metrics) | **9** / **5** | 9 / 6 | 7 / 4 | 6 / 4 | 5 / 2 | 4 / 1 | | | | |
| `cdna` HepG2 (10) | **6** / 3 | 4 / 0 | | | | | 5 / **4** | 1 / 0 | | 4 / 2 |
| `drna` HEK293T (10) | 6 / 3 | 6 / 3 | | | | | **7** / **5** | 2 / 0 | | |
| `drna` UHRR (10, in-sample for pulsar-sim) | **5** / 1 | 4 / 1 | | | | | 4 / 1 | 1 / 0 | | |
| `hifi` UHRR2024 (10) | **7** / **4** | 5 / 3 | | | | | | 3 / 1 | 4 / 3 | |

Polyester and IsoSeqSim write FASTA; their reads get a constant Q40, so their quality cells say nothing about their models.

Selected distances (`D_KS / W_1/IQR`; medians simulated vs real):

| Metric | Floor | pulsar | Best other | Note |
|---|---|---|---|---|
| `sr` `quality_r1` | 0.049 / 0.152 | **0.008 / 0.024** | RSEM 0.021 / 0.051 | |
| `sr` `quality_first_10pct_cycles` | 0.047 / 0.079 | 0.054 / 0.168 | ART 0.069 / 0.278 | nobody passes |
| `sr` `unspliced_tlen_bp` | 0.251 / 0.318 | 0.268 / 0.315 (median 171) | ART 0.151 / 0.182 (203) | test median 201 vs training 167: a different individual, not a model error |
| `sr` `indel_length_class` (JSD) | 0.0014 | **0.0081** | ART 0.1332 | RSEM / Polyester: no indels |
| `cdna` `read_length_bp` | 0.044 / 0.119 | 0.254 / 1.536 (median 1040) | **NanoSim 0.041 / 0.076 (772)** | real 751 |
| `cdna` `quality_r1` | 0.045 / 0.050 | 0.127 / 0.199 | **NanoSim 0.071 / 0.126** | |
| `cdna` `indel_rate_per_read` | 0.238 / 0.312 | **0.111 / 0.195** | PBSIM3 0.281 / 0.310 | |
| `drna` HEK `read_length_bp` | 0.259 / 1.061 | 0.205 / 1.067 (922) | **NanoSim 0.148 / 0.604 (843)** | real 665 |
| `drna` HEK `quality_last_10pct_cycles` | 0.376 / 0.272 | 0.405 / 0.315 | **NanoSim 0.278 / 0.264** | |
| `hifi` `quality_r1` | 0.316 / 0.097 | **0.041 / 0.062** | IsoSeqSim (FASTA) | |
| `hifi` `indel_rate_per_read` | 0.229 / 0.740 | **0.225 / 0.423** | IsoSeqSim 0.693 / 1.578 | |

Extra metrics (`simbench_metrics.py`, JSD bits; fractions are of primary alignments):

| Platform | Metric | Real (test) | pulsar | Best other |
|---|---|---|---|---|
| `sr` | intronic / unannotated-junction share | 5.5% / 1.9% | 0.4% / 0.2% | Flux 1.1% / 0.4% |
| `cdna` | transcript-coverage JSD | (floor 0.010) | 0.168 | **NanoSim 0.014**, SQANTI-SIM 0.028 |
| `cdna` | gene-body 3'/5' ratio | 0.88 | 2.12 | NanoSim 0.97, SQANTI-SIM 0.60 |
| `drna` HEK | transcript-coverage JSD | (floor 0.017) | 0.116 | **NanoSim 0.012** |
| `drna` HEK | gene-body 3'/5' ratio | 0.96 | 2.22 | NanoSim 0.98, PBSIM3 1.28 |
| `drna` HEK | unannotated-junction share | 1.7% | 0.1% | **NanoSim 1.3%** |
| `hifi` | intronic share | 10.9% | 0.0% | none (IsoSeqSim 0.0%) |
| `hifi` | transcript-coverage JSD | (floor 0.008) | 0.200 | **PBSIM3 0.045** (full-length transcripts), IsoSeqSim 0.351 |
| `hifi` | gene-body 3'/5' ratio | 0.75 | 1.06 | IsoSeqSim 1.00 |

All simulators miss intronic reads (real test runs 2.4–10.9%, simulated 0–1.2%). pulsar-sim's long reads are too long and too 3'-heavy on ONT: the gene-body ratio (coverage in the last quarter over the first quarter of the transcript) is 2.1–2.2 against 0.88–1.06 in the real test runs, so the reads cover the 3' ends of transcripts far more than real reads do. Trans-NanoSim learns read length and coverage from the training run and gets both right.

## 2. Features (verified by running)

`run` = produced by a run in this benchmark (`simbench.sh features` or the main runs), with the truth file named. `doc` = documented but not verified here. `—` = not offered.

| Feature (ground truth) | pulsar-sim | Polyester | RSEM | ART | Flux | BEERS2 | NanoSim | PBSIM3 | IsoSeqSim | SQANTI-SIM |
|---|---|---|---|---|---|---|---|---|---|---|
| Novel / unannotated junctions | run (`truth_junctions.tsv`: alt_ss, pseudoexon, exon skip) | — | — | — | — | doc (from CAMPAREE) | — | — | doc (fusion junctions) | **run** (ISM / NIC / NNC; 1,445 hidden junctions + reduced GTF) |
| Pseudoexons | run (`truth_events.tsv`) | — | — | — | — | — | — | — | — | — |
| Intron retention | run (`truth_events.tsv`) | — | — | — | — | doc (intron quantifications) | doc (IR model trained; not marked in names) | — | — | — |
| Read-through (DoG, chimera) | run (`truth_dog.tsv`, chimera junctions) | — | — | — | — | — | — | — | run (fusion mode: 51 reads, 5 gpd rows) | doc (fusion category) |
| ASE from a VCF | run (`truth_ase.tsv`, HG002 VCF) | — | — | — | — | doc (CAMPAREE haplotypes) | — | — | doc (ase mode) | — |
| DE / outliers | run (`cohort/truth_de.tsv`, expression + splicing outliers) | run (DE: `sim_tx_info.txt`) | — | — | — | — | — | — | — | — |
| Cohorts / replicates | run (4-sample cohort) | run (2 × 2 replicates) | — | — | — | doc (multi-sample) | — | — | — | — |
| APA / alternative TSS | — | — | — | — | — | — | — | — | run (apa 6,676 / ats 6,731 reads) | — |
| Platforms with truth | run: Illumina PE/SE, ONT cDNA, ONT dRNA, PacBio HiFi | Illumina | Illumina | Illumina | Illumina | Illumina | ONT | PacBio, ONT | PacBio | ONT, PacBio (+ Illumina, CAGE: doc) |
| Truth in genome coordinates | run (`truth.bam`) | names, transcript coords | names, transcript coords | SAM, transcript coords | run (BED12, genome) | doc (SAM, genome) | names, transcript coords | MAF, transcript coords | transcript id only | read→isoform table |

## 3. Speed and memory (`/usr/bin/time -v`, 16 cores offered)

| Platform | Simulator | Wall | Peak RSS | CPU |
|---|---|---|---|---|
| `sr` 2M pairs | ART (count groups run 16 at a time) | **42 s** | 0.26 GiB | 1201% |
| | RSEM (single-threaded) | **42 s** | 0.72 GiB | 99% |
| | pulsar-sim | 74 s (46 s of it loading GRCh38 + GENCODE) | 6.7 GiB | 401% |
| | Polyester | 458 s | 3.8 GiB | 99% |
| | Flux Simulator | 2,576 s | 8.3 GiB | 103% |
| | BEERS2 | did not finish 5,000 molecules in > 1 h | | |
| `cdna` 100k | PBSIM3 | **35 s** | 0.02 GiB | 233% |
| | pulsar-sim | 55 s | 7.5 GiB | 234% |
| | NanoSim | 214 s | 1.4 GiB | 982% |
| | SQANTI-SIM (sim step; classif 3 min and design 2 min not counted) | 489 s | 1.6 GiB | 99% |
| `drna` 100k | PBSIM3 | **18 s** | 0.02 GiB | 245% |
| | pulsar-sim | 53 s | 7.1 GiB | 217% |
| | NanoSim | 164 s | 1.4 GiB | 776% |
| `hifi` 100k | pulsar-sim | **55 s** | 7.1 GiB | 251% |
| | IsoSeqSim | 697 s | 3.1 GiB | 1313% |
| | PBSIM3 + ccs | ≈ 31 min (subreads 65 min for ~573k ZMWs, about 11 min per 100k; `ccs` 20 min for 95k ZMWs) | 1.0 GiB (ccs) | single-threaded PBSIM3, ccs 16 threads |

pulsar-sim's own sampling is fast (about 8 s for 100k long reads, 28 s for 2M pairs on top of the 46 s load), but its fixed start-up cost and 7 GiB footprint lose to the transcriptome-only tools at this scale. NanoSim training (13 min per run) and RSEM fitting are not counted.

## 4. Aligners on every simulator's truth (the anti-overfitting check)

PULSAR's rank among the aligners per simulator (map F1 / read junction recall / read junction precision / junction-set F1):

| Simulator | `sr` (of 4) | `cdna` (of 2) | `drna` (of 2) | `hifi` (of 2) |
|---|---|---|---|---|
| pulsar-sim | 1 / 1 / 3 / 1 | 1 / 2 / 2 / 2 | 1 / 2 / 2 / 2 | 2 / 2 / 2 / 2 |
| pulsar_fit | 1 / 1 / 3 / 1 | 1 / 2 / 2 / 2 | 1 / 2 / 2 / 2 | 1 / 2 / 2 / 2 |
| RSEM | 1 / 2 / 3 / 1 | | | |
| ART | 1 / 1 / 3 / 1 | | | |
| Flux | 1 / 1 / 3 / 1 | | | |
| Polyester | 1 / 2 / 3 / 2 | | | |
| NanoSim | | 1 / 2 / 2 / 2 | 1 / 2 / 2 / **1** | |
| PBSIM3 | | 1 / 2 / 2 / 2 | 1 / 2 / 2 / 2 | 1 / 2 / 2 / 2 |
| SQANTI-SIM | | 1 / 2 / 2 / 2 | | |
| IsoSeqSim | | | | tie / — / 2 / — |

Short reads, PULSAR vs the best other aligner:

| Simulator | map F1 PULSAR / best other | read jx recall PULSAR / best other | jx recall, overhang ≤ 5 bp PULSAR / HISAT2 | > 20 bp PULSAR / HISAT2 |
|---|---|---|---|---|
| pulsar-sim | 0.9705 / 0.9504 (HISAT2) | 0.9766 / 0.9674 | 0.945 / 0.942 | 0.988 / **0.992** |
| ART | 0.9748 / 0.9608 | 0.9822 / 0.9786 | 0.952 / 0.938 | 0.988 / **0.991** |
| Flux | 0.9516 / 0.9160 (STAR) | 0.9398 / 0.8935 | | |
| RSEM | 0.9687 / 0.9585 | 0.9686 / **0.9765** | 0.952 / 0.944 | 0.985 / **0.992** |
| Polyester | 0.9727 / 0.9609 | 0.9846 / **0.9869** | 0.961 / 0.954 | 0.989 / **0.994** |

Long-read novel junctions: the aligners are given the SQANTI-SIM reduced GTF (500 ISM / 1,000 NIC / 1,000 NNC transcripts hidden), PULSAR with an index built on it and minimap2 with its junction BED.

| Reads from | Novel truth junctions | Novel read-jx recall PULSAR / minimap2 | Novel set recall PULSAR / minimap2 | False novel junctions PULSAR / minimap2 |
|---|---|---|---|---|
| SQANTI-SIM | 1,445 | 0.532 / **0.842** | 0.693 / **0.909** | 3,817 / 536 |
| pulsar-sim | 140 | 0.487 / **0.854** | 0.479 / **0.871** | 11,338 / 373 |
| NanoSim | 39 | 0.616 / **0.865** | 0.667 / **0.949** | 3,553 / 621 |
| PBSIM3 | 87 | 0.524 / **0.934** | 0.563 / **0.908** | 9,909 / 209 |

What this says:
1. **Short-read mapping F1:** PULSAR is first on all 5 independent short-read simulators, so the H10 lead is not a pulsar-sim artefact. The margin is 1.0–3.6 points, largest on Flux, the hardest data set.
2. **Short-read junction recall:** PULSAR's lead comes entirely from junctions with ≤ 5 bp overhang. At > 20 bp HISAT2 is better on every simulator, pulsar-sim included (0.988 vs 0.992). On RSEM and Polyester, where short overhangs carry less weight, HISAT2 is first overall. pulsar-sim shows the same weakness, so it does not mask it. Read junction precision is third of four everywhere (minimap2 and STAR are first and second).
3. **Long reads:** PULSAR wins mapping F1 on every ONT simulator. minimap2 wins every junction metric on every simulator, pulsar-sim included, except NanoSim dRNA junction-set F1, where PULSAR is first (0.968 vs 0.962). The novel-junction gap is the largest weakness found: minimap2 recalls 0.84–0.95 of hidden junctions, PULSAR 0.48–0.69, with 6–47× more false novel junctions. It reproduces on all four simulators.
4. **Red-flag investigation, long-read mapping-F1 margin:** PULSAR's lead over minimap2 is 3.6 points on pulsar-sim cDNA but 0.8 on NanoSim and 1.8 on PBSIM3; on dRNA it is 3.0 against 0.4 and 1.0. On pulsar-sim cDNA, minimap2 places 3,332 reads (3.3%) on another chromosome where PULSAR is right; on NanoSim it is 660 (0.8%). In both, minimap2 aligns ≥ 90% of the read there. That is the retrocopy / paralog choice of `-ax splice`, not a truth error, and it is amplified by pulsar-sim's longer, more spliced reads (median 1,040 vs 772 bp). The ranking holds; the size of the lead on pulsar-sim long reads is inflated by the read-length gap (gap 1 below).

## 5. Where another simulator beats pulsar-sim: top 5 gaps and proposed fixes

1. **Long-read length and transcript coverage (ONT cDNA and dRNA).** NanoSim: cDNA `read_length_bp` 0.041 vs 0.254 `D_KS`; transcript-coverage JSD 0.014 vs 0.168; HEK dRNA 0.148 vs 0.205. pulsar-sim reads are too long (median 1,040 vs 751 real) and too 3'-heavy (gene-body ratio 2.1–2.2 vs 0.88–1.06).
   - **Fix:** fit an empirical joint model of (transcript length → aligned fraction, head/tail clip) from the training BAM, as NanoSim's `aligned_region` / `ht_ratio` KDEs do. Sample the 5' and 3' end positions from it instead of the current single truncation law; for cDNA allow 5' and 3' loss.
   - HiFi has the same problem in a milder form: PBSIM3, whose reads are whole transcripts, has transcript-coverage JSD 0.045 vs 0.200 for pulsar-sim.
   - Note: H4c's parametric survival truncation (C1) failed leave-one-out; this would be an empirical, length-conditioned quantile table.
2. **Unannotated junctions (splicing noise).** NanoSim reaches 1.3% unannotated junctions on dRNA (real 1.7%; junction-annotation JSD 0.0003 vs pulsar-sim 0.0069). pulsar-sim has 0.1–0.2% on every platform; the real test runs have 1.0–3.2%.
   - **Fix:** the planned low-rate per-intron noise junctions (RESEARCH.md §7, Varabyou 2020): cryptic GT-AG sites within about 100 bp of annotated sites, at a rate calibrated to the training run's unannotated-junction share, with truth rows. Also helps the PULSAR false-novel-junction evaluation.
3. **Intronic / pre-mRNA reads.** Real runs have 3.1–5.5% (`sr`), 4.5% (cDNA), 2.4–3.2% (dRNA) and 10.9% (Kinnex) intronic reads. Flux has 1.1% on `sr`, pulsar-sim 0.4% (`sr`) and 0–1.2% (long). No simulator is close, but Flux is nearer on `sr`.
   - **Fix:** a per-platform default `pre_mrna_fraction` plus retained-intron noise, fitted on the training run's intronic share (it is 0 by default today).
4. **ONT base quality.** NanoSim, which learns qualities from the training FASTQ, beats pulsar-sim on cDNA `quality_r1` (0.071 vs 0.127), first-cycle quality (0.136 vs 0.167) and last-cycle quality (0.093 vs 0.199), and on HEK dRNA last-cycle quality (0.278 vs 0.405; NanoSim passes, pulsar-sim fails).
   - **Fix:** refit the `ont-cdna` quality model on a current SG-NEx cDNA run. It still comes from the v0.1 summary statistics. Also add the RNA004 read-end quality drop (H4c C2 reproduced the end profile but failed leave-one-out on UHRR; fit it on pooled runs).
5. **Start-up time and memory.** ART, RSEM and PBSIM3 finish 2M pairs or 100k long reads in 18–42 s with 0.02–0.7 GiB; pulsar-sim needs 46 s and 7 GiB just to load GRCh38 + GENCODE.
   - **Fix:** a serialized reference cache (parsed FASTA + annotation in one memory-mapped file, as PULSAR's `.pidx` does), and build only the transcripts with non-zero abundance.

Also found:
- **pulsar-sim bug (fixed here, `de33f3c`):** `learn-profile` set the fragment length to the 1000 bp clamp on a STAR BAM, because TLEN spans introns. It now uses unspliced pairs and a log-normal fitted to the lower half of the distribution: ERR188383 gives 202 / 90 bp (H4d fit: 185 / 90).
- **`learn-profile` makes long reads less realistic:** `pulsar_fit` passes fewer cells than the committed models on `cdna` (4 vs 6), UHRR (4 vs 5) and `hifi` (5 vs 7); HiFi indel `W_1/IQR` goes from 0.42 to 4.65. Its flat error rates include the sample's germline variants. Do not use it for long reads; the committed per-platform models are better.

## 6. Failed or partial runs

| Tool | What happened |
|---|---|
| RSEM 1.3.3 (bioconda) | `rsem-simulate-reads` ignores the model type: it reads it inside `assert(fscanf(...))`, which `-DNDEBUG` compiles out, so it always writes single-end FASTA noise reads of fragment length. RSEM 1.3.3 built from the GitHub tag works and was used. |
| BEERS2 2.0 | Installs only with conda `pysam` and `pip --no-deps`, because pip cannot build the pinned pysam 0.20.0. Without CAMPAREE, the input was a CAMPAREE-format sample directory built from GENCODE. The molecule maker ran > 1 h CPU-bound on packet 0 (5,000 molecules) without writing a molecule, so there are no BEERS2 reads in any table. Stopped at the 1 h budget. |
| SQANTI-SIM 0.3.1 | Its conda YAML lists `defaults` / `anaconda` (403); installed after removing them. Our NanoSim 3.2.3 model pickles do not load in its scikit-learn 1.2, so its default NA12878 cDNA model was used. |
| NanoSim 3.2.3 (bioconda) | Needs numpy < 1.24 and scikit-learn 0.23 (`np.float`); the env was pinned. |
| Polyester 1.38 | The normal fragment model with sd 90 draws negative lengths and crashes, so a custom log-normal density was used. In unstranded mode it reverse-complements half the fragments without renaming them, so R1/R2 truth was resolved from the read sequence. |
| Flux Simulator 1.2.1 | Needs Java 8 (current Java gives module-access errors). Its error model is 76 bp, so `read_length_bp` is off by one cycle. |
| PBSIM3 3.0.5 HiFi | In multi-pass transcript mode it emitted 6,342 ZMWs for 100k requested molecules. With counts scaled by 10 it emitted far more (about 573k ZMWs written when it was stopped at 65 min; the BAM and MAF are truncated). `ccs` ran on ZMWs with id % 6 == 0 (95,480; 90,006 passed), so the HiFi PBSIM3 set covers the transcripts simulated in those 65 min (GENCODE id order), not the full abundance table. |
| Badread | Installed, not run: it simulates random DNA fragments of a reference, with no transcript or expression model. |

## 7. Gemini 4 Carbon second opinion

- **Design** (before any run; `agy --model gemini-4-carbon-high`, empty directory). The critical points, and what was done:
  1. Expression shift between cell types: abundances are now estimated on the test run.
  2. Transcriptome-only tools cannot produce intronic reads: reported as a gap for all of them.
  3. A weak overfitting rule and unequal annotation flags: minimap2 always gets `--junc-bed`; a novel-junction test with a reduced GTF was added.
  4. Truth projection without walking the CIGAR, and a start/span locus rule that fails on spliced reads: the locus rule is now ≥ 50% aligned-base overlap with the truth blocks, noise reads are excluded, and projection uses each simulator's transcript span (ART / PBSIM3 from their alignments).
  5. Shallow depth and PBSIM3 ≠ Kinnex: noted.
- **Results.** Gemini agrees that PULSAR's short-read mapping lead and its long-read junction weakness are not pulsar-sim artefacts, and calls the novel long-read junction result the main red flag. It disagrees with or sharpens four points, all adopted above:
  1. The H4b threshold slack inflates pass counts. Without slack, NanoSim leads on `cdna` and HEK; this is now reported next to the gate counts.
  2. Coverage metrics should not be left out of the realism totals. The extra-metrics table is now part of the summary.
  3. Wall time hides that pulsar-sim uses about 7× the CPU-seconds of RSEM and 9–350× the memory.
  4. PULSAR's long-read mapping-F1 margin is inflated on pulsar-sim reads. This was investigated (section 4, item 4): minimap2 picks paralogs or retrocopies for long, spliced reads, so the margin depends on the read-length gap.
  - It also reads the short-read pattern (best only at ≤ 5 bp overhangs, third in junction precision everywhere) as GTF-anchored splicing that is stronger than PULSAR's de-novo spliced seeding. Suggested follow-up: a short-read reduced-GTF test, which was not run here.

## Exact commands

```bash
B=/data/cephfs-1/scratch/groups/scholl/users/$USER/simbench; S=$B/scripts   # copy of scripts/cluster/simbench*
export SB_SCRIPTS=$S
sbatch -c 16 --mem 64G $S/simbench.sh prep          # PULSAR v0.18 index, RSEM reference
sbatch -c 16 --mem 64G $S/simbench.sh real          # STAR / minimap2 on the real runs, RSEM fit, learn-profile, error rates
sbatch -c 16 --mem 64G $S/simbench.sh expr          # Salmon / oarfish on the test runs -> per-simulator abundance files
sbatch -c 16 --mem 64G $S/simbench.sh nanosim_train cdna   # and drna
sbatch -c 16 --mem 96G $S/simbench.sh sqsim run     # classif -> design -> sim
for x in "sr pulsar" "sr pulsar_fit" "sr rsem" "sr polyester" "sr art" "sr flux" "cdna pulsar" "cdna nanosim" \
         "cdna pbsim" "drna pulsar" "drna nanosim" "drna pbsim" "hifi pulsar" "hifi pbsim" "hifi isoseqsim"; do
  $S/simbench.sh submit $x                          # sim -> norm -> align x aligners -> score; realism
done
$S/simbench.sh submit cdna sqsim - skip_sim
$S/simbench.sh realism <plat> real_<run>            # floors: training and test runs
$S/simbench.sh novel cdna <sqsim|pulsar|nanosim|pbsim>
$S/simbench.sh features
python3 -I $S/simbench_table.py $B                  # -> $B/report/tables.md, all.json
```

Real-data SHA-256 (first N reads) are in `$B/real/manifest.txt`; sources are in `data_manifest.toml` (Geuvadis, ONT open data, ENA, PacBio) plus SG-NEx `SGNex_Hct116_cDNA_replicate1_run6`, `SGNex_HepG2_cDNA_replicate1_run4`, PacBio `DATA-Revio-UHRR2024/2-FLNC/flnc-1.bam` and Geuvadis ERR188052.

## Limitations

- One seed. One training/test pair per platform; RNA004 has two test runs.
- Realism uses alignment-derived statistics, so aligner behaviour on simulated reads enters both sides equally, but not identically to truth-based statistics.
- Truth projection uses each simulator's transcript span. For NanoSim the span is approximated from the aligned read length, and Flux / IsoSeqSim truth is coarser (IsoSeqSim: transcript only, junction recall not scored).
- SQANTI-SIM uses its own NanoSim model, not one trained on our cDNA run, so its realism is that of NA12878 cDNA.
- The short-read data are 2013 HiSeq 2×75. No modern NovaSeq 2×150 train/test pair was tested.

## Kept on scratch

`$SCR/simbench` keeps (20 GB): the real subsets and their alignments (`real/`), the normalised truth tables (`norm/*/*/truth.tsv`), the fits (`fit/`), the abundance tables (`expr/`), all score and realism JSON (`scores*/`, `realism/`), the report (`report/`) and the conda envs (`env/`). Removed: simulated FASTQs, simulator outputs, aligned BAMs, PULSAR / RSEM indexes, the per-chromosome Flux genome and the package cache. Rerunning `submit` regenerates them.

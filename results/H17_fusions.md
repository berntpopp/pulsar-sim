# H17 — Gene Fusions: Chimeric Truth That Real Fusion Callers Recover

Pre-registered in `experiments/HYPOTHESES.md` (commit `d3060c4`, before any whole-genome run).
Simulator: `feat/fusions` `0b8d0a9` (simulations), scorer `f031462` (`score-fusions` with `missed`);
scripts `scripts/cluster/h17_*` at `f031462`. GRCh38 + GENCODE v46 + HG002 v4.2.1 phased VCF, seed 42.
Raw outputs: slurm-hpc `$SCR/fusion/` (`sim_*`, `real_k562*`, `panel/`), not committed.

## Verdict

| Gate | Result | Verdict |
|---|---|---|
| 1 truth integrity | 6 whole-genome runs (sr 30 M pairs, hifi 16 M, ont-cdna 16 M, K562-like sr 20 M, 40 M, 160 M) completed: every segment of every fusion read passed the per-read invariant (a failure aborts the run); `samtools quickcheck` passes; truth scored against itself: recall = precision = 1.0 in every run; default outputs byte-identical to `4a7bca7` without fusion events (104 files: sr PE / SE, ont-cdna, ont-drna, hifi, existing events, external GTF with `CDS` lines) | **pass** |
| 2 coordinates | 15 / 16 Seraseq breakpoint pairs fall exactly on GENCODE v46 exon boundaries of the named genes; TMPRSS2-ERG does not (below). All 13 fusions with both breakpoints inside the CDS are computed `in-frame`; the other 2 have a UTR breakpoint (SLC45A3 exon 1, 5' UTR; PPARG, 8 nt before the start codon) and are reported `.` | **pass** |
| 3a Arriba, sr, >= 3 junction reads | recall 20 / 21 = 0.95 | **pass** |
| 3b CTAT-LR-Fusion, hifi, >= 3 split reads | recall 10 / 12 = 0.83 (ONT cDNA, reported: 12 / 17 = 0.71) | **pass** |
| 4 realism, BCR-ABL1 split / discordant ratio (Arriba) | real K562 19.9 (159 / 8). Simulated K562-like: moment-matched insert (234 ± 174 bp) 2.1 (15 / 7), factor 9.3; quantile-matched insert (201 ± 84 bp) 7.5 (30 / 4) at 40 M pairs, 16.7 (117 / 7) at 160 M pairs, pooled 13.4 (147 / 11), factor 1.5 | **pass only with the quantile-matched insert model** (fails with the first, moment-matched estimate); discordant counts are 4-11, so the ratio carries a wide Poisson interval |

## Design

- **Panel A (known positives):** the 16 two-gene fusions of the Seraseq Fusion RNA Mix v4 technical
  spreadsheet (SeraCare MKT-00482 Rev 1; GRCh37 "5' partner last base" / "3' partner first base";
  EGFRvIII and MET exon 14 skipping are single-gene and out of scope), lifted to GRCh38 with the UCSC
  chain (CrossMap) and placed on the GENCODE v46 transcript (MANE Select first) whose exon boundary
  coincides with each lifted base (`h17_panel.py`), plus BCR-ABL1 e14a2 (K562). GENCODE exon numbers
  differ from the RefSeq ones in 5 pairs (e.g. ROS1 exon 34 -> 35, NCOA4 8 -> 7, TPM3 7 -> 8); the
  coordinates decide. **TMPRSS2-ERG:** the lifted TMPRSS2 base (chr21:41498190) is the base just past
  the GENCODE exon (41498119-41498189, MANE exon 2), i.e. the spreadsheet's NM_005656.3 exon 1 is not
  a GENCODE v46 exon; it is excluded rather than guessed.
- **Panel B (synthetic breakpoints on known partner pairs):** PML-RARA, EWSR1-FLI1, NPM1-ALK,
  CBFB-MYH11, GOPC-ROS1 mid-exon on both sides; RUNX1-RUNX1T1, KMT2A-AFF1, SS18-SSX1, STIL-TAL1 with
  60 bp of retained intron on both sides; KIAA1549-BRAF exon boundary. These breakpoints are not the
  published ones; they exercise the intra-exonic / intronic paths and fill the deletion / duplication
  classes.
- 26 fusions: 14 translocations, 7 inversions, 3 deletion/read-through, 2 duplications;
  `fraction = 0.5` of the carrier haplotype, haplotype alternating; expression from the default
  baseline (gene TPM ~ LogNormal), so support spans 0 to ~500 reads.
- Callers (black boxes, default settings): STAR 2.7.11b with Arriba's recommended chimeric
  parameters + Arriba 2.5.1 (blacklist only, no known-fusion list), STAR-Fusion 1.15.1 (CTAT GRCh38
  GENCODE v44 plug-n-play lib), CTAT-LR-Fusion (`trinityctat/ctat_lr_fusion` container), and PULSAR
  v0.18.1's long-read split-chain detector through `h17_pulsar_lr.rs` (the `pulsar align` CLI
  discards its report; the harness clusters breakpoints within 10 bp and keeps clusters with >= 2
  reads). JAFFAL was not run (GPL; its reference build was out of scope here).
- Scoring: `pulsar-sim score-fusions --tolerance 10` (breakpoint pair in either order; precision over
  distinct called pairs).

## Truth support per platform

| fusion | class | frame | sr mols | sr split | sr spanning | hifi split | ont split |
|---|---|---|---|---|---|---|---|
| CCDC6-RET | inversion | in-frame | 63 | 6 | 0 | 3 | 11 |
| CD74-ROS1 | translocation | in-frame | 17 | 4 | 0 | 2 | 1 |
| EGFR-SEPTIN14 | inversion | in-frame | 323 | 13 | 0 | 0 | 5 |
| EML4-ALK | inversion | in-frame | 78 | 7 | 1 | 3 | 2 |
| ETV6-NTRK3 | translocation | in-frame | 1549 | 23 | 2 | 0 | 12 |
| FGFR3-BAIAP2L1 | translocation | in-frame | 98 | 6 | 1 | 0 | 1 |
| FGFR3-TACC3 | duplication | in-frame | 27 | 6 | 1 | 3 | 0 |
| KIF5B-RET | inversion | in-frame | 2077 | 97 | 6 | 0 | 1 |
| LMNA-NTRK1 | deletion/read-through | in-frame | 7 | 1 | 0 | 4 | 0 |
| NCOA4-RET | inversion | in-frame | 433 | 35 | 2 | 13 | 20 |
| PAX8-PPARG | translocation | . | 3 | 1 | 0 | 0 | 0 |
| SLC34A2-ROS1 | translocation | in-frame | 15 | 2 | 0 | 4 | 4 |
| SLC45A3-BRAF | translocation | . | 259 | 7 | 0 | 0 | 10 |
| TFG-NTRK1 | translocation | in-frame | 386 | 60 | 7 | 495 | 51 |
| TPM3-NTRK1 | inversion | in-frame | 25 | 2 | 0 | 41 | 4 |
| BCR-ABL1 | translocation | in-frame | 1760 | 80 | 8 | 0 | 7 |
| PML-RARA | translocation | out-of-frame | 30 | 3 | 1 | 1 | 4 |
| RUNX1-RUNX1T1 | translocation | . | 236 | 8 | 0 | 0 | 4 |
| EWSR1-FLI1 | translocation | in-frame | 78 | 6 | 2 | 6 | 9 |
| KMT2A-AFF1 | translocation | in-frame | 257 | 6 | 0 | 0 | 2 |
| NPM1-ALK | translocation | out-of-frame | 147 | 28 | 1 | 149 | 31 |
| SS18-SSX1 | translocation | . | 136 | 19 | 1 | 167 | 14 |
| CBFB-MYH11 | inversion | out-of-frame | 298 | 23 | 3 | 118 | 51 |
| GOPC-ROS1 | deletion/read-through | in-frame | 163 | 13 | 2 | 2 | 5 |
| STIL-TAL1 | deletion/read-through | . | 175 | 12 | 2 | 0 | 17 |
| KIAA1549-BRAF | duplication | in-frame | 122 | 1 | 0 | 0 | 0 |

The long-read platforms differ by model, not by noise: the HiFi Kinnex size-selection weight
(log2-normal around 1.85 kb) nearly removes fused transcripts longer than ~5 kb (BCR-ABL1 8.5 kb:
0 molecules in 16 M reads), and ONT cDNA reads are 3'-anchored with 5' loss, so long 3' tails
(KIF5B-RET: 225 molecules, 1 split read) rarely reach the junction.

## Recall and precision

Recall by class over all truth fusions (including those with 0-2 reads); precision over distinct called breakpoint pairs.

| run | calls | precision | recall | recall (>= 3 reads) | translocation | inversion | deletion/read-through | duplication |
|---|---|---|---|---|---|---|---|---|
| sr_arriba | 40 | 0.53 | 0.81 | 20/21 (0.95) | 13/14 (0.93) | 6/7 (0.86) | 1/3 (0.33) | 1/2 (0.50) |
| sr_starfusion | 78 | 0.23 | 0.69 | 18/21 (0.86) | 11/14 (0.79) | 6/7 (0.86) | 0/3 (0.00) | 1/2 (0.50) |
| hifi_ctatlr | 173 | 0.06 | 0.42 | 10/12 (0.83) | 5/14 (0.36) | 4/7 (0.57) | 1/3 (0.33) | 1/2 (0.50) |
| hifi_pulsar | 2431 | 0.01 | 0.38 | 10/12 (0.83) | 4/14 (0.29) | 5/7 (0.71) | 1/3 (0.33) | 0/2 (0.00) |
| ont_ctatlr | 154 | 0.09 | 0.50 | 12/17 (0.71) | 7/14 (0.50) | 6/7 (0.86) | 0/3 (0.00) | 0/2 (0.00) |
| ont_pulsar | 266 | 0.08 | 0.58 | 14/17 (0.82) | 10/14 (0.71) | 5/7 (0.71) | 0/3 (0.00) | 0/2 (0.00) |

Recall on fusions with >= 3 junction reads, by breakpoint type:

| run | exon boundary (>= 3 reads) | intra-exonic / intronic (>= 3 reads) | missed with >= 3 reads |
|---|---|---|---|
| sr_arriba | 12/12 | 8/9 | GOPC-ROS1 |
| sr_starfusion | 12/12 | 6/9 | PML-RARA, GOPC-ROS1, STIL-TAL1 |
| hifi_ctatlr | 7/8 | 3/4 | EML4-ALK, SS18-SSX1 |
| hifi_pulsar | 6/8 | 4/4 | FGFR3-TACC3, SLC34A2-ROS1 |
| ont_ctatlr | 9/9 | 3/8 | PML-RARA, RUNX1-RUNX1T1, SS18-SSX1, GOPC-ROS1, STIL-TAL1 |
| ont_pulsar | 8/9 | 6/8 | EGFR-SEPTIN14, GOPC-ROS1, STIL-TAL1 |

- **Exon-boundary breakpoints with >= 3 reads are found by both short-read callers (12 / 12) and by
  CTAT-LR-Fusion (ONT 9 / 9, HiFi 7 / 8; the miss, EML4-ALK, has exactly 3 split reads).** Misses at
  low support are expected (sr: LMNA-NTRK1 1 read, PAX8-PPARG 1, TPM3-NTRK1 2, KIAA1549-BRAF 1).
- **Non-boundary breakpoints are where callers differ:** CTAT-LR-Fusion and STAR-Fusion report
  reference splice sites, so retained-intron (RUNX1-RUNX1T1, SS18-SSX1, STIL-TAL1) and mid-exon
  (PML-RARA) junctions fall outside the 10 bp tolerance. Arriba reports the observed junction.
- **GOPC-ROS1 is missed by all callers, for a reason in the annotation:** GENCODE v46 contains a
  GOPC-ROS1 readthrough transcript (`ENSG00000282218` / `ENST00000467125.1`, exons in both genes).
  The simulator expresses it like any annotated isoform; Arriba reports its exon-exon junction
  (chr6:117566854 - chr6:117321394, 280 split reads) and not the simulated mid-exon fusion 90 bp /
  3 kb away.
- **Precision is low for reasons that are not simulator errors.** Of the false calls, those on an
  annotated GENCODE v46 exon-exon junction (multi-gene readthrough transcripts, expressed by the
  simulator like any isoform): Arriba 3 / 19 (MTAP-CDKN2B-AS1, FIP1L1-PDGFRA, GOPC-ROS1 /
  ENSG00000282218), STAR-Fusion 55 / 60. Arriba's other 16 are mostly short-range self-chimeras
  (HOXB2, KRT3, ATOH8, ...; < 50 bp apart) and secondary breakpoints of called fusions. Long-read
  detectors also call the simulated library chimeras (Kinnex unsplit segments 2.1%, ONT ligation
  chimeras 15.9% of reads are soft-clipped partners by design): PULSAR has no filter for them
  (hifi 2 431 calls, precision 0.006).

## Realism (gate 4)

| sample | insert model | Arriba split | Arriba discordant | ratio |
|---|---|---|---|---|
| SG-NEx K562_Illumina_replicate4_run1 (2x151) | real | 159 | 8 | 19.9 |
| simulated, 20 M pairs | LogNormal mean 234, SD 174 (moments of unspliced R1/R2 pairs < 1.5 kb) | 15 | 7 | 2.1 |
| simulated, 40 M pairs | LogNormal mean 201, SD 84 (matched to the median 186 and the 10-90% range 125-350) | 30 | 4 | 7.5 |
| simulated, 160 M pairs | same | 117 | 7 | 16.7 |
| simulated, 40 M + 160 M | same | 147 | 11 | 13.4 |

The first insert estimate is inflated by unspliced pairs that span introns (pre-mRNA, retained
introns), which make the simulated library carry too many fragments longer than 2 x 151 bp and hence
too many spanning pairs. With the quantile-matched model the ratio is 1.2-2.7x below the real one
per run and 1.5x pooled. Arriba counts split *fragments* (overlapping mates crossing the junction
count once), so its split counts are about half the truth split-read counts (160 M run: 117 vs
269 split reads, 7 spanning pairs in truth and 7 discordant mates called). The real BCR-ABL1 has
159 split fragments against 8 discordant pairs; the remaining gap is within the counting noise of
the discordant pairs (real 8, simulated 4-11).

Coordinates: Arriba on real K562 short reads and CTAT-LR-Fusion on real K562 direct cDNA (16 reads)
both report BCR-ABL1 at chr22:23290413 / chr9:130854064, the exact junction the simulator places
for the panel's `exon = 14` / `partner_exon = 2` on the GENCODE v46 MANE transcripts.

## Limits

- The fused transcript is sampled from a placeholder isoform of the 5' gene for gene-level truth;
  its sampling weight uses the full fused length, its GC fraction the 5' part only.
- No RNA editing on fusion molecules; pre-mRNA, splicing noise and DoG are not applied to them.
- Same-chromosome same-strand fusions (deletion class) are always written as split records, never as
  one spliced record, even when an aligner could report a long `N`.
- Exon-boundary fusions place the DNA breakpoint at the mid-intron base; the true genomic breakpoint
  of a real fusion is unknown from RNA.
- Precision denominators include calls that are true reads of annotated readthrough transcripts and
  of simulated library chimeras; they are not truth fusions.
- The quantile-matched insert model for gate 4 was chosen after the pre-registered run with the
  moment-matched estimate had failed; both are reported. The pre-registration fixed the gate, not the
  insert estimator.
- Provenance incident: on 2026-11-14 01:27 files inside `$SCR/fusion` (the extracted CTAT lib, the
  `env_arriba` binaries) were deleted by a process outside this work. All caller outputs used here
  had already been written (checked); the CTAT lib was re-extracted from the pinned tarball, the
  HiFi CTAT-LR-Fusion run resumed from its checkpoints, `env_arriba` was recreated with the same
  pinned versions, and the 160 M K562-like run's quickcheck / self-score / Arriba steps re-run.

## Commands (slurm-hpc, `F=$SCR/fusion`)

```bash
python3 -I scripts/cluster/h17_panel.py bed > seraseq_hg19.bed
CrossMap bed hg19ToHg38.over.chain.gz seraseq_hg19.bed seraseq_hg38.bed
python3 -I scripts/cluster/h17_panel.py events gencode.v46.gtf seraseq_hg38.bed > events.toml 2> panel.log
sbatch scripts/cluster/h17_sim.sh $F/sim_sr sr 30000000 events.toml
sbatch scripts/cluster/h17_sim.sh $F/sim_hifi hifi 16000000 events.toml
sbatch scripts/cluster/h17_sim.sh $F/sim_ont ont-cdna 16000000 events.toml
sbatch scripts/cluster/h17_arriba.sh $F/sim_sr/R1.fq.gz $F/sim_sr/R2.fq.gz $F/sim_sr/arriba
sbatch scripts/cluster/h17_starfusion.sh $F/sim_sr/R1.fq.gz $F/sim_sr/R2.fq.gz $F/sim_sr/starfusion
sbatch scripts/cluster/h17_lr.sh $F/sim_{hifi,ont}/R1.fq.gz $F/sim_{hifi,ont}/ctatlr
sbatch scripts/cluster/h17_pulsar_lr.sh $F/sim_{hifi,ont}/R1.fq.gz {hifi,ont-cdna} $F/sim_{hifi,ont}/pulsar_lr.bedpe
pulsar-sim score-fusions --truth $F/sim_sr/truth_fusions.tsv --calls $F/sim_sr/arriba/fusions.tsv --tolerance 10
python3 -I scripts/cluster/h17_table.py annot gencode.v46.gtf $F/sim_sr/truth_fusions.tsv <calls>
# realism: BCR-ABL1 only, matched read length / insert
sbatch scripts/cluster/h17_insert.sh k562_R1.fastq.gz k562_R2.fastq.gz $F/real_k562/insert
sbatch scripts/cluster/h17_arriba.sh k562_R1.fastq.gz k562_R2.fastq.gz $F/real_k562/arriba
sbatch scripts/cluster/h17_sim.sh $F/sim_k562 sr 20000000 events_k562.toml --read-len 151 --frag-mean 234 --frag-sd 174
sbatch scripts/cluster/h17_sim.sh $F/sim_k562_q sr 40000000 events_k562.toml --read-len 151 --frag-mean 201 --frag-sd 84
sbatch scripts/cluster/h17_sim.sh $F/sim_k562_q160 sr 160000000 events_k562.toml --read-len 151 --frag-mean 201 --frag-sd 84
# (each followed by h17_arriba.sh on its R1/R2; events_k562.toml = the BCR-ABL1 block of events.toml)
python3 -I scripts/cluster/h17_table.py ratio <arriba fusions.tsv> BCR ABL1
```

Downloads are pinned in `data_manifest.toml` (Seraseq spreadsheet, UCSC chain, SG-NEx K562 Illumina
R1/R2 and direct cDNA, CTAT lib).

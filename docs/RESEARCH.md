# Literature review

[Documentation index](README.md)

This page compares published RNA-seq simulators and lists the literature behind the pulsar-sim models. Citations,
repositories, and licenses were last checked in December 2026.

## 1. Existing simulators

"Genome truth" means spliced alignments in genome coordinates, with introns as `N` in the CIGAR.

### Short-read simulators

| Tool | Reference | Repository, license | Genome truth | Sequencing errors | Alleles | Splicing | RNA editing |
| --- | --- | --- | --- | --- | --- | --- | --- |
| **BEERS2** | Brooks 2024, `10.1093/bib/bbae164` | `itmat/BEERS2`, GPL-3.0 | Yes | Substitutions, indels | Diploid input from CAMPAREE; no `HP` tag | From input transcripts | No |
| **CAMPAREE** | Lahens 2021, `10.1186/s12864-021-07934-2` | `itmat/CAMPAREE`, GPL-3.0 | Parental genomes | Yes | Parental genomes, allele-specific expression | Annotated isoforms | No |
| **Polyester** | Frazee 2015, `10.1093/bioinformatics/btv272` | `alyssafrazee/polyester`, Artistic-2.0 | No | Substitutions only | No | Through a custom FASTA | No |
| **RSEM** | Li 2011, `10.1186/1471-2105-12-323` | `deweylab/RSEM`, GPL-3.0 | No; transcript in read name | Substitutions, indels | Allele-specific transcripts | Annotated isoforms | No |
| **ASimulatoR** | Manz 2021, `10.1093/bioinformatics/btab142` | `daisybio/ASimulatoR`, LGPL-3.0 | No; uses Polyester | Substitutions only | No | Exon skipping, alternative sites, retention, exclusive exons | No |
| **Flux Simulator** | Griebel 2012, `10.1093/nar/gks666` | Not verified | BED intervals only | Yes; no CIGAR | No | Annotated isoforms | No |
| **Mason2** | Holtgrewe 2010, technical report TR-B-10-06 | `seqan/seqan`, BSD-3-Clause | Unspliced only | Substitutions, indels | Haplotypes; no spliced coordinates | No | No |
| **NEAT** | Allen 2026, `10.21105/joss.09056` | `ncsa/NEAT`, BSD-3-Clause | Unspliced only | Substitutions, indels | Ploidy-aware VCF | No | No |
| **ART** | Huang 2012, `10.1093/bioinformatics/btr708` | Reimplemented by art_modern | Transcript coordinates | Substitutions, indels | No | No | No |
| **art_modern** | Yu 2026, `10.64898/2026.02.20.707060` | `YU-Zhejian/art_modern`, GPL-3.0 | Transcript coordinates | Substitutions, indels | No | No | No |
| **splice_sim** | Popitsch 2024, `10.1186/s13059-024-03313-8` | `popitsch/splice_sim`, GPL-3.0 | **Yes** | From ART | SNVs and indels; no `HP` tag | Isoform ratios, retention | Configurable conversions, without ADAR or APOBEC motifs |
| **scReadSim** | Yan 2023, `10.1038/s41467-023-43162-w` | `JSB-UCLA/scReadSim`, MIT | Resampled from a BAM | Yes | No | No | No |

### Long-read simulators

| Tool | Reference | Repository, license | Genome truth | Error model | RNA features |
| --- | --- | --- | --- | --- | --- |
| **NanoSim (Trans-NanoSim)** | Hafezqorani 2020, `10.1093/gigascience/giaa061` | `BirolLab/NanoSim`, GPL-3.0 | No; origin in read name | Learned profile | Truncation, poly(A), uracil, intron retention |
| **PBSIM3** | Ono 2022, `10.1093/nargab/lqac092` | `yukiteruono/pbsim3`, GPL-2.0 | No; transcript coordinates | Markov quality and error model | Full-length transcripts |
| **Badread** | Wick 2019, `10.21105/joss.01316` | `rrwick/Badread`, GPL-3.0 | No; origin in read name | k-mer model, chimeras, glitches | None |
| **IsoSeqSim** | No publication found | `yunhaowang/IsoSeqSim`, Apache-2.0 | No; transcript table | Uniform rates | 5' and 3' completeness, allele-specific counts |
| **SQANTI-SIM** | Mestre-Tomás 2023, `10.1186/s13059-023-03127-0` | `ConesaLab/SQANTI-SIM`, GPL-3.0 | No; isoform index | From NanoSim or PBSIM3 | Isoform novelty classes |
| **TKSM** | Karaoğlanoğlu 2024, `10.1093/bioinformatics/btae051` | `vpc-ccg/tksm`, MIT | Molecule intervals | From Badread | Truncation, poly(A), PCR, strand flips |
| **Squigulator** | Gamaarachchi 2024, `10.1101/gr.278730.123` | `hasindu2008/squigulator`, MIT | Input coordinates | Raw signal | RNA004 signal |
| **seq2squiggle** | Beslic 2024, `10.1093/bioinformatics/btae744` | `ZKI-PH-ImageAnalysis/seq2squiggle`, MIT | No | Raw signal | RNA004 signal |
| **YASIM** | Su 2024, `10.1038/s41467-024-48117-3` | `WanluLiuLab/yasim`, MIT-0 | No | From ART, PBSIM, or Badread | Alternative splicing, depth tables |
| **AsaruSim** | Hamraoui 2025, `10.1093/bioinformatics/btaf087` | `GenomiqueENS/AsaruSim`, GPL-3.0 | No | From Badread | Single-cell barcodes and UMIs |

## 2. What was missing

- **Long reads:** none of the RNA simulators above writes a spliced, genome-coordinate BAM that combines introns,
  haplotype variants, and sequencing errors. Benchmarks therefore often align the simulated reads with minimap2 to
  create a reference answer, which makes the aligner part of the truth.
- **Short reads:** splice_sim is the closest match. It covers short reads only and has no phasing tags,
  allele-specific junctions, editing motifs, or cohort outliers.
- **Cohorts:** we found no simulator that puts expression and splicing outliers into the reads themselves for tools
  such as OUTRIDER and FRASER.

## 3. Biological models

Published values guide the models, but some built-in defaults are deliberately stronger so that small simulations
contain enough signal.

| Topic | Published evidence | pulsar-sim |
| --- | --- | --- |
| **Allelic expression** | Best practice for allelic counts: Castel 2015, `10.1186/s13059-015-0762-6`. eQTL effect sizes: Mohammadi 2017, `10.1101/gr.216747.116` | Most genes draw from Beta(50, 50). By default, 30% are skewed, from Beta(8, 3) or Beta(3, 8), and one gene is monoallelic |
| **Haplotype genomes** | AlleleSeq: Rozowsky 2011, `10.1038/msb.2011.54`. HG002 benchmark variants: Wagner 2022, `10.1016/j.xgen.2022.100128` | Reads come from two haplotypes built from a phased VCF, and are mapped back to the reference |
| **Splicing QTLs** | GTEx 2020, `10.1126/science.aaz1776`; Glinos 2022, `10.1038/s41586-022-05035-y` | `sqtl` events with one inclusion level per haplotype. For cohorts with real genotypes, 80% of effects are 0.05–0.20 and 20% are larger |
| **A-to-I editing (ADAR)** | Sequence preference: Eggington 2011, `10.1038/ncomms1324`. Editing levels: Tan 2017, `10.1038/nature24041` | `UAG` sites; editing levels from Beta(2.5, 4), limited to 0.15–0.85. No clustering in *Alu* repeats |
| **C-to-U editing (APOBEC)** | Blanc 2014, `10.1186/gb-2014-15-6-r79` | `UCA` sites; editing levels from Beta(2, 5), limited to 0.15–0.85 |
| **NAGNAG acceptors** | Bradley 2012, `10.1371/journal.pbio.1001229` | Acceptor shifts of 3 bp |
| **Micro-exons** | Irimia 2014, `10.1016/j.cell.2014.11.035` | Exons of 6–27 bp |
| **Nonsense-mediated decay** | Lindeboom 2016, `10.1038/ng.3664` | Triggered more than 55 nt upstream of the last exon junction; 25% of transcripts survive by default ([formulas](cli-guide.md#nonsense-mediated-decay)) |
| **Splicing outliers** | FRASER: Mertes 2021, `10.1038/s41467-020-20573-7`. FRASER 2.0: Scheller 2023, `10.1016/j.ajhg.2023.10.014` | Inclusion changes of 0.2–0.8, balanced across competing junctions |
| **Gene fusions** | Arriba: Uhrig 2021, `10.1101/gr.257246.119` | Deletion, duplication, inversion, and translocation classes |
| **Read-through** | — | Coverage falls exponentially past the gene end; decay length from LogNormal(ln 10 kb, 0.8), at least 4 kb |

RNA editing sites are listed in `truth_editing.tsv` and left out of the VCF, so that variant callers are penalized for
reporting them as SNVs.

### Example: *TIMMDC1*

The deep-intronic *TIMMDC1* variant from Kremer 2017 (`10.1038/ncomms15824`) appears in the literature as both
`c.597-1340A>G` and `c.596+2146A>G`. Both mean `chr3:119515865 A>G` on GRCh38 (ClinVar VCV000429020). It lies inside
an 80 bp pseudoexon (119515860–119515939) whose `AG` and `GT` splice sites already exist in the reference. The variant
therefore strengthens an existing cryptic exon rather than creating a splice site.

## 4. Design decisions

### Measuring realism

With 100,000 reads, significance tests reject even two replicates of the same library: the Kolmogorov–Smirnov
critical value at α = 0.05 is only about 0.006. Milhaven 2022 (`10.1038/s41437-022-00577-3`) and Crowell 2023
(`10.1186/s13059-023-02904-1`) discuss how to evaluate simulators. pulsar-sim uses effect sizes with fixed tolerances:

| Measure | Used for | Tolerance |
| --- | --- | --- |
| Kolmogorov–Smirnov distance | Continuous values | 0.10 |
| Wasserstein distance divided by the interquartile range | Continuous values | 0.10 |
| Jensen–Shannon divergence | Categories, such as splice motifs and CIGAR operations | 0.02 bits |

### Reads and truth

- **Truth by construction:** each read is sampled from a haplotype transcript and converted to reference coordinates.
  No aligner is involved.
- **Self-check:** before writing, pulsar-sim replays each CIGAR against the reference and compares the read sequence
  and `NM` tag. A mismatch stops the run.
- **Reproducibility:** every task has its own random stream derived from the seed, so thread count does not matter.
- **Outliers in reads:** expression and splicing outliers change the simulated molecules, and the truth tables are
  written from what was simulated.

### Avoiding misleading benchmarks

- **Matching assumptions:** if a simulator uses the same statistical model as a caller, the caller looks too good.
  Heavier-tailed residuals (`residuals = "t5"`) help to test this.
- **Complete annotation:** giving aligners every simulated isoform hides discovery errors. Use
  [`aligner.gtf`](cli-guide.md#aligner-annotation).
- **Equivalent alignments:** indels in repeats can be placed in several correct ways, so scoring normalizes their
  position.

### Models from other work

| Topic | Source |
| --- | --- |
| Fold changes of 1.5 + Exp(1) | compcodeR: Soneson 2014, `10.1093/bioinformatics/btu324` |
| Batch effects in count data | ComBat-seq: Zhang 2020, `10.1093/nargab/lqaa078` |
| Checking simulated counts | countsimQC: Soneson 2018, `10.1093/bioinformatics/btx631`; SimBench: Cao 2021, `10.1038/s41467-021-27130-w` |
| Count simulation from real data | seqgendiff: Gerard 2020, `10.1186/s12859-020-3450-9`; SPsimSeq: Assefa 2020, `10.1093/bioinformatics/btaa105` |
| Quality scores per cycle | InSilicoSeq: Gourlé 2019, `10.1093/bioinformatics/bty630` |
| PCR errors and UMIs | Tresor: Sun 2025, `10.1101/2025.03.15.643015` |
| Chimeras in direct RNA | DeepChopper: Li 2026, `10.1038/s41467-026-68571-5`; foldback artifacts: Heinz 2025, `10.1101/2025.07.15.664946` |
| Concatenated PacBio libraries | MAS-seq: Al'Khafaji 2024, `10.1038/s41587-023-01815-7` |
| Matched data across platforms | LongBench: You 2025, `10.1101/2025.09.11.675724` |
| Outlier detection | saseR: Segers 2026, `10.1186/s13059-026-03973-8` |

## 5. Clean-room policy

pulsar-sim is written from published papers and equations. No source code was copied, ported, or translated from GPL
or LGPL tools, and it shares no code with pulsar or any other aligner under test. `cargo deny check` allows only
permissively licensed dependencies.

## 6. Related project: tralala-sim

`tralala-sim`, by the same author, simulates DNA reads from tandem-repeat loci and can run external read simulators.
pulsar-sim covers RNA and uses only its own read models. Repeat expansions are not modelled in pulsar-sim.

## 7. Recent literature

| Paper | Relevance to pulsar-sim |
| --- | --- |
| Varabyou 2020, `10.1101/gr.266213.120` | Simulations without splicing noise and intronic reads overstate accuracy. pulsar-sim models both (`--splice-noise`, `--pre-mrna`) |
| Kozlova 2026 (TNRSim), `10.3389/fbinf.2026.1694068` | Truncation of ONT direct RNA reads, which pulsar-sim also models |
| Su 2024, `10.1038/s41467-024-48117-3` | Benchmarks isoform detection with simulated, spike-in, and real data |
| Tang 2025, `10.1172/jci.insight.188014` | *SCN1A* poison exon 20N, available as a [preset](scoring-and-scenarios.md#preset-files) |
| Misceo 2026, `10.3390/genes17040378` | Homozygous deep-intronic *SNX14* variant that activates a pseudoexon; a possible future preset |
| Xie 2026 (NanoSimFormer), `10.1093/bioinformatics/btag402` | Raw nanopore signal; out of scope |
| Calvo-Roitberg 2025 (SPARK), `10.1101/2025.11.06.687082` | Nascent RNA sequencing; out of scope |

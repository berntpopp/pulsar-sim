//! Diploid haplotype builder, strand-aware RNA editing, ASE/ASJ priors, and cohort outliers.

use rand::Rng;
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;
use serde::{Deserialize, Serialize};

use crate::cigar::{TruthAlignment, extract_cigar_introns};
use crate::config::{ScenarioPreset, SimConfig, derive_rng_seed};
use crate::genome::{ReferenceData, SpliceEventKind, Strand, Transcript};
use crate::math::{sample_beta, usize_to_f64};

/// Parental haplotype identifier (`H1` maternal = 1, `H2` paternal = 2).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum Haplotype {
    /// Maternal haplotype (`HP:i:1`).
    H1,
    /// Paternal haplotype (`HP:i:2`).
    H2,
}

impl Haplotype {
    /// Return the integer `HP:i` SAM tag value (`1` or `2`).
    #[must_use]
    pub const fn hp_tag(self) -> u8 {
        match self {
            Self::H1 => 1,
            Self::H2 => 2,
        }
    }
}

/// Phased germline variant (`SNV` or short `indel`) in 0-based reference coordinates.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct PhasedVariant {
    /// Chromosome name.
    pub chrom: String,
    /// 0-based start coordinate on reference chromosome.
    pub pos_0b: usize,
    /// Reference allele ASCII sequence (`>= 1` base).
    pub ref_bases: Vec<u8>,
    /// Alternate allele ASCII sequence (`>= 1` base).
    pub alt_bases: Vec<u8>,
    /// Whether maternal `H1` carries the alternate allele.
    pub h1_alt: bool,
    /// Whether paternal `H2` carries the alternate allele.
    pub h2_alt: bool,
    /// Phase block identifier (`PS:i` tag).
    pub phase_set: u32,
}

impl PhasedVariant {
    /// True if this variant is a single-nucleotide substitution (`len == 1`).
    #[must_use]
    pub fn is_snv(&self) -> bool {
        self.ref_bases.len() == 1 && self.alt_bases.len() == 1
    }

    /// Reference span consumed by this variant.
    #[must_use]
    pub fn ref_len(&self) -> usize {
        self.ref_bases.len()
    }

    /// Return whether the specified haplotype carries the alternate allele.
    #[must_use]
    pub const fn carries_alt(&self, hap: Haplotype) -> bool {
        match hap {
            Haplotype::H1 => self.h1_alt,
            Haplotype::H2 => self.h2_alt,
        }
    }
}

/// RNA editing enzyme class (`ADAR` A-to-I or `APOBEC` C-to-U).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum EditingEnzyme {
    /// ADAR deaminase (`A->G` on `+` strand, `T->C` on `-` strand, enriched in `5'-UAG-3'`).
    Adar,
    /// APOBEC deaminase (`C->T` on `+` strand, `G->A` on `-` strand, enriched in `5'-UCA-3'`).
    Apobec,
}

impl EditingEnzyme {
    /// Canonical uppercase name for TSV output.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Adar => "ADAR",
            Self::Apobec => "APOBEC",
        }
    }
}

/// Strand-aware RNA editing site (excluded from `truth_variants.vcf`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RnaEditingSite {
    /// Chromosome name.
    pub chrom: String,
    /// 0-based genomic position.
    pub pos_0b: usize,
    /// Transcript strand determining the genomic base conversion.
    pub strand: Strand,
    /// Enzyme class (`ADAR` or `APOBEC`).
    pub enzyme: EditingEnzyme,
    /// Local 3-mer RNA motif (e.g. `UAG` or `UCA`).
    pub motif: String,
    /// Reference genomic nucleotide (`A`, `T`, `C`, or `G`).
    pub ref_base: u8,
    /// Edited genomic nucleotide (`G`, `C`, `T`, or `A`).
    pub edited_base: u8,
    /// Ground-truth per-site editing level `phi_e` in `[0.0, 1.0]`.
    pub phi_truth: f64,
    /// Observed count of edited reads overlapping this locus.
    pub edited_reads: usize,
    /// Observed total count of reads overlapping this locus.
    pub total_reads: usize,
}

/// Single nucleotide of a haplotype-resolved spliced transcript molecule.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct TxBase {
    /// 0-based genomic coordinate if this base maps to a reference position, or `None` if inserted.
    pub ref_pos_0b: Option<usize>,
    /// Genomic-strand nucleotide on this haplotype (`A`, `C`, `G`, `T`).
    pub base: u8,
    /// Optional index into `editing_sites` if this position is an editable RNA site.
    pub editing_site_idx: Option<usize>,
}

/// Ground-truth per-gene Allele-Specific Expression (`ASE`) record.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct GeneAseTruth {
    /// Gene identifier.
    pub gene_id: String,
    /// Chromosome name.
    pub chrom: String,
    /// True maternal allelic expression ratio `pi_g = mu_1 / (mu_1 + mu_2)`.
    pub pi_truth: f64,
    /// Simulated reads drawn from maternal `H1`.
    pub h1_reads: usize,
    /// Simulated reads drawn from paternal `H2`.
    pub h2_reads: usize,
    /// Whether this gene belongs to the cis-eQTL / imprinted skewed component.
    pub is_skewed: bool,
}

/// Ground-truth per-junction Allele-Specific Splicing (`ASJ`) record.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct AsjTruth {
    /// Junction identifier (`chrom:start-end:strand`).
    pub junction_id: String,
    /// Gene identifier.
    pub gene_id: String,
    /// Chromosome name.
    pub chrom: String,
    /// 0-based inclusive intron start.
    pub intron_start_0b: usize,
    /// 0-based exclusive intron end.
    pub intron_end_0b: usize,
    /// Transcription strand.
    pub strand: Strand,
    /// Maternal `H1` inclusion level `Psi_H1`.
    pub psi_h1: f64,
    /// Paternal `H2` inclusion level `Psi_H2`.
    pub psi_h2: f64,
    /// True allelic junction shift `Delta_Psi = Psi_H1 - Psi_H2`.
    pub delta_psi: f64,
    /// Simulated spliced reads supporting this junction on `H1`.
    pub h1_reads: usize,
    /// Simulated spliced reads supporting this junction on `H2`.
    pub h2_reads: usize,
}

/// Ground-truth splice junction summary row (`truth_junctions.tsv`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct JunctionTruth {
    /// Junction identifier.
    pub junction_id: String,
    /// Gene identifier.
    pub gene_id: String,
    /// Representative transcript identifier.
    pub tx_id: String,
    /// Chromosome name.
    pub chrom: String,
    /// 0-based inclusive intron start.
    pub intron_start_0b: usize,
    /// 0-based exclusive intron end.
    pub intron_end_0b: usize,
    /// Strand.
    pub strand: Strand,
    /// Splice site dinucleotide motif (e.g. `GT-AG`, `GC-AG`).
    pub motif: String,
    /// Splicing event category.
    pub event_kind: SpliceEventKind,
    /// Whether the junction is present in the reference GTF.
    pub is_annotated: bool,
    /// Baseline inclusion fraction `Psi`.
    pub psi_truth: f64,
    /// Total simulated spliced reads spanning this intron.
    pub read_count: usize,
}

/// Ground-truth `FRASER 2.0`-style cohort splicing outlier row (`truth_outliers.tsv`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SpliceOutlierTruth {
    /// Cohort sample identifier.
    pub sample_id: String,
    /// Gene identifier.
    pub gene_id: String,
    /// Junction identifier.
    pub junction_id: String,
    /// Chromosome name.
    pub chrom: String,
    /// 0-based intron start.
    pub intron_start_0b: usize,
    /// 0-based intron end.
    pub intron_end_0b: usize,
    /// Baseline cohort `Psi`.
    pub baseline_psi: f64,
    /// Sample-specific `Psi` after zero-sum outlier injection.
    pub sample_psi: f64,
    /// Effect size `Delta_Psi = sample_psi - baseline_psi`.
    pub delta_psi: f64,
    /// Nonsense-mediated decay (`NMD`) attenuation factor in `(0.0, 1.0]`.
    pub nmd_attenuation: f64,
    /// True if this `(sample_id, junction_id)` pair is an injected outlier.
    pub is_outlier: bool,
}

/// Synthesize deterministic phased SNVs and short indels inside transcript exons.
#[must_use]
pub fn synthesize_phased_variants(
    cfg: &SimConfig,
    reference: &ReferenceData,
) -> Vec<PhasedVariant> {
    let mut rng = ChaCha8Rng::from_seed(derive_rng_seed(cfg.seed, "variants", &cfg.sample_id, 0));
    let mut candidates = collect_safe_exonic_positions(reference);
    if candidates.is_empty() {
        return Vec::new();
    }
    let total_needed = cfg.synthetic_snp_count + cfg.synthetic_indel_count;
    let step = (candidates.len().div_euclid(total_needed.max(1))).max(1);
    let mut variants = Vec::new();
    let mut last_end = 0usize;
    let mut last_chrom = String::new();
    let (mut snps_left, mut indels_left) = (cfg.synthetic_snp_count, cfg.synthetic_indel_count);

    for (idx, (chrom, pos_0b, phase_set)) in candidates.drain(..).step_by(step).enumerate() {
        if snps_left == 0 && indels_left == 0 {
            break;
        }
        if chrom == last_chrom && pos_0b < last_end + 8 {
            continue;
        }
        let Some(seq) = reference.chrom_seq(&chrom) else {
            continue;
        };
        let make_indel = indels_left > 0 && (idx % 3 == 1 || snps_left == 0);
        if let Some(v) =
            build_single_variant(&mut rng, seq, (&chrom, pos_0b, phase_set, make_indel))
        {
            last_chrom.clone_from(&v.chrom);
            last_end = v.pos_0b + v.ref_len();
            if make_indel {
                indels_left = indels_left.saturating_sub(1);
            } else {
                snps_left = snps_left.saturating_sub(1);
            }
            variants.push(v);
        }
    }
    variants
}

fn collect_safe_exonic_positions(reference: &ReferenceData) -> Vec<(String, usize, u32)> {
    let mut positions = Vec::new();
    for (tx_idx, tx) in reference.transcripts.iter().enumerate() {
        let phase_set = u32::try_from(tx_idx.div_euclid(2) + 1).unwrap_or(1);
        for exon in &tx.exons {
            if exon.len() > 24 {
                for p in (exon.start_0b + 10)..(exon.end_0b - 10) {
                    positions.push((tx.chrom.clone(), p, phase_set));
                }
            }
        }
    }
    positions.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
    positions.dedup_by(|a, b| a.0 == b.0 && a.1 == b.1);
    positions
}

fn build_single_variant<R: Rng + ?Sized>(
    rng: &mut R,
    seq: &[u8],
    spec: (&str, usize, u32, bool),
) -> Option<PhasedVariant> {
    let (chrom, pos_0b, phase_set, make_indel) = spec;
    if pos_0b + 6 >= seq.len() {
        return None;
    }
    let ref_b = seq[pos_0b];
    let (h1_alt, h2_alt) = if rng.gen_bool(0.5) {
        (true, false)
    } else {
        (false, true)
    };
    if !make_indel {
        let alt_b = match ref_b {
            b'A' => b'G',
            b'G' => b'A',
            b'C' => b'T',
            _ => b'C',
        };
        return Some(PhasedVariant {
            chrom: String::from(chrom),
            pos_0b,
            ref_bases: vec![ref_b],
            alt_bases: vec![alt_b],
            h1_alt,
            h2_alt,
            phase_set,
        });
    }
    let indel_len = rng.gen_range(1..=4usize);
    if rng.gen_bool(0.5) {
        let mut alt = vec![ref_b];
        for _ in 0..indel_len {
            alt.push(b"ACGT"[rng.gen_range(0..4)]);
        }
        Some(PhasedVariant {
            chrom: String::from(chrom),
            pos_0b,
            ref_bases: vec![ref_b],
            alt_bases: alt,
            h1_alt,
            h2_alt,
            phase_set,
        })
    } else {
        Some(PhasedVariant {
            chrom: String::from(chrom),
            pos_0b,
            ref_bases: seq[pos_0b..=pos_0b + indel_len].to_vec(),
            alt_bases: vec![ref_b],
            h1_alt,
            h2_alt,
            phase_set,
        })
    }
}

/// Synthesize strand-aware `ADAR` and `APOBEC` RNA editing sites disjoint from `variants`.
#[must_use]
pub fn synthesize_editing_sites(
    cfg: &SimConfig,
    reference: &ReferenceData,
    variants: &[PhasedVariant],
) -> Vec<RnaEditingSite> {
    if cfg.adar_atoi_rate <= 0.0 && cfg.apobec_ctou_rate <= 0.0 {
        return Vec::new();
    }
    let mut rng = ChaCha8Rng::from_seed(derive_rng_seed(cfg.seed, "editing", &cfg.sample_id, 0));
    let mut sites = Vec::new();
    for tx in &reference.transcripts {
        if tx.event_kind != SpliceEventKind::Annotated {
            continue;
        }
        let Some(seq) = reference.chrom_seq(&tx.chrom) else {
            continue;
        };
        scan_transcript_editing_motifs(&mut rng, cfg, (tx, seq, variants), &mut sites);
    }
    sites
}

fn scan_transcript_editing_motifs<R: Rng + ?Sized>(
    rng: &mut R,
    cfg: &SimConfig,
    ctx: (&Transcript, &[u8], &[PhasedVariant]),
    out: &mut Vec<RnaEditingSite>,
) {
    let (tx, seq, variants) = ctx;
    let exon = &tx.exons[0];
    for pos in (exon.start_0b + 2)..(exon.end_0b.saturating_sub(2)) {
        if variants
            .iter()
            .any(|v| v.chrom == tx.chrom && pos >= v.pos_0b && pos < v.pos_0b + v.ref_len())
        {
            continue;
        }
        let window = &seq[pos - 1..=pos + 1];
        let matched = match tx.strand {
            Strand::Plus if window == b"TAG" && cfg.adar_atoi_rate > 0.0 => Some((
                EditingEnzyme::Adar,
                "UAG",
                b'A',
                b'G',
                sample_beta(rng, 2.5, 4.0),
            )),
            Strand::Minus if window == b"CTA" && cfg.adar_atoi_rate > 0.0 => Some((
                EditingEnzyme::Adar,
                "UAG",
                b'T',
                b'C',
                sample_beta(rng, 2.5, 4.0),
            )),
            Strand::Plus if window == b"TCA" && cfg.apobec_ctou_rate > 0.0 => Some((
                EditingEnzyme::Apobec,
                "UCA",
                b'C',
                b'T',
                sample_beta(rng, 2.0, 5.0),
            )),
            Strand::Minus if window == b"TGA" && cfg.apobec_ctou_rate > 0.0 => Some((
                EditingEnzyme::Apobec,
                "UCA",
                b'G',
                b'A',
                sample_beta(rng, 2.0, 5.0),
            )),
            _ => None,
        };
        if let Some((enzyme, motif, ref_base, edited_base, phi)) = matched {
            out.push(RnaEditingSite {
                chrom: tx.chrom.clone(),
                pos_0b: pos,
                strand: tx.strand,
                enzyme,
                motif: String::from(motif),
                ref_base,
                edited_base,
                phi_truth: phi.clamp(0.15, 0.85),
                edited_reads: 0,
                total_reads: 0,
            });
            if out.len() >= 16 {
                break;
            }
        }
    }
}

/// Build the haplotype-specific spliced transcript nucleotide trace (`Vec<TxBase>`).
#[must_use]
pub fn build_haplotype_transcript(
    tx: &Transcript,
    chrom_seq: &[u8],
    hap: Haplotype,
    variants: &[PhasedVariant],
    editing_sites: &[RnaEditingSite],
) -> Vec<TxBase> {
    let mut trace = Vec::with_capacity(tx.spliced_len() + 16);
    for exon in &tx.exons {
        let mut pos = exon.start_0b;
        while pos < exon.end_0b && pos < chrom_seq.len() {
            if let Some(var) = variants.iter().find(|v| {
                v.chrom == tx.chrom
                    && v.pos_0b == pos
                    && v.carries_alt(hap)
                    && pos + v.ref_len() <= exon.end_0b
            }) {
                append_variant_bases(&mut trace, var);
                pos += var.ref_len();
                continue;
            }
            let ed_idx = editing_sites
                .iter()
                .position(|e| e.chrom == tx.chrom && e.pos_0b == pos && e.strand == tx.strand);
            trace.push(TxBase {
                ref_pos_0b: Some(pos),
                base: chrom_seq[pos],
                editing_site_idx: ed_idx,
            });
            pos += 1;
        }
    }
    trace
}

fn append_variant_bases(trace: &mut Vec<TxBase>, var: &PhasedVariant) {
    for (idx, &b) in var.alt_bases.iter().enumerate() {
        trace.push(TxBase {
            ref_pos_0b: if idx == 0 { Some(var.pos_0b) } else { None },
            base: b,
            editing_site_idx: None,
        });
    }
}

/// Draw per-gene ASE truth (`pi_g`) across all genes in `reference`.
#[must_use]
pub fn build_gene_ase_priors(cfg: &SimConfig, reference: &ReferenceData) -> Vec<GeneAseTruth> {
    let mut rng = ChaCha8Rng::from_seed(derive_rng_seed(cfg.seed, "ase", &cfg.sample_id, 0));
    let mut genes: Vec<(String, String)> = reference
        .transcripts
        .iter()
        .map(|t| (t.gene_id.clone(), t.chrom.clone()))
        .collect();
    genes.sort();
    genes.dedup();

    genes
        .into_iter()
        .enumerate()
        .map(|(idx, (gene_id, chrom))| {
            let force_null = cfg.scenario == Some(ScenarioPreset::AseFdrNull);
            let is_skewed = !force_null
                && (idx == 0 || rng.gen_range(0.0..1.0) < cfg.ase_skew_fraction.clamp(0.0, 1.0));
            let pi_truth = if !is_skewed {
                sample_beta(&mut rng, 50.0, 50.0)
            } else if idx % 2 == 0 {
                sample_beta(&mut rng, 8.0, 3.0)
            } else {
                sample_beta(&mut rng, 3.0, 8.0)
            };
            GeneAseTruth {
                gene_id,
                chrom,
                pi_truth: pi_truth.clamp(0.05, 0.95),
                h1_reads: 0,
                h2_reads: 0,
                is_skewed,
            }
        })
        .collect()
}

/// Build `FRASER 2.0`-style zero-sum splicing outlier cohort records.
#[must_use]
pub fn build_cohort_outliers(
    cfg: &SimConfig,
    junctions: &[JunctionTruth],
) -> Vec<SpliceOutlierTruth> {
    let mut rng = ChaCha8Rng::from_seed(derive_rng_seed(cfg.seed, "outliers", &cfg.sample_id, 0));
    let mut rows = Vec::new();
    let n_samples = cfg.cohort_samples.max(1);
    let mut outlier_budget = cfg.cohort_outlier_count;

    for s_idx in 0..n_samples {
        let sample_id = if s_idx == 0 {
            cfg.sample_id.clone()
        } else {
            format!("{}_COHORT_{:02}", cfg.sample_id, s_idx + 1)
        };
        for (j_idx, j) in junctions.iter().take(6).enumerate() {
            let is_outlier = outlier_budget > 0 && s_idx == 0 && j_idx < cfg.cohort_outlier_count;
            if is_outlier {
                outlier_budget = outlier_budget.saturating_sub(1);
            }
            let delta = if is_outlier {
                let mag = 0.35 + 0.10 * usize_to_f64(j_idx % 3);
                if j.psi_truth > 0.5 { -mag } else { mag }
            } else {
                (sample_beta(&mut rng, 30.0, 30.0) - 0.5) * 0.06
            };
            let sample_psi = (j.psi_truth + delta).clamp(0.01, 0.99);
            let nmd = if is_outlier {
                sample_beta(&mut rng, 3.0, 7.0).clamp(0.15, 0.75)
            } else {
                1.0
            };
            rows.push(SpliceOutlierTruth {
                sample_id: sample_id.clone(),
                gene_id: j.gene_id.clone(),
                junction_id: j.junction_id.clone(),
                chrom: j.chrom.clone(),
                intron_start_0b: j.intron_start_0b,
                intron_end_0b: j.intron_end_0b,
                baseline_psi: j.psi_truth,
                sample_psi,
                delta_psi: sample_psi - j.psi_truth,
                nmd_attenuation: nmd,
                is_outlier,
            });
        }
    }
    rows
}

/// Build `JunctionTruth` and `AsjTruth` tables from simulated reference-coordinate alignments.
#[must_use]
pub fn build_junction_and_asj_tables(
    reference: &ReferenceData,
    alignments: &[TruthAlignment],
) -> (Vec<JunctionTruth>, Vec<AsjTruth>) {
    let mut j_rows = Vec::new();
    let mut asj_rows = Vec::new();

    for tx in &reference.transcripts {
        let Some(seq) = reference.chrom_seq(&tx.chrom) else {
            continue;
        };
        for (intron_start, intron_end) in tx.introns() {
            let j_id = format!(
                "{}:{}-{}:{}",
                tx.chrom,
                intron_start,
                intron_end,
                tx.strand.as_char()
            );
            if j_rows.iter().any(|r: &JunctionTruth| r.junction_id == j_id) {
                continue;
            }
            let (h1_cnt, h2_cnt) =
                count_junction_haplotype_reads(alignments, &tx.chrom, intron_start, intron_end);
            let motif = extract_intron_motif(seq, intron_start, intron_end, tx.strand);
            j_rows.push(JunctionTruth {
                junction_id: j_id.clone(),
                gene_id: tx.gene_id.clone(),
                tx_id: tx.tx_id.clone(),
                chrom: tx.chrom.clone(),
                intron_start_0b: intron_start,
                intron_end_0b: intron_end,
                strand: tx.strand,
                motif,
                event_kind: tx.event_kind,
                is_annotated: tx.is_annotated,
                psi_truth: tx.baseline_psi,
                read_count: h1_cnt + h2_cnt,
            });
            let total = (h1_cnt + h2_cnt).max(1);
            let psi_h1 = usize_to_f64(h1_cnt) / usize_to_f64(total);
            let psi_h2 = usize_to_f64(h2_cnt) / usize_to_f64(total);
            asj_rows.push(AsjTruth {
                junction_id: j_id,
                gene_id: tx.gene_id.clone(),
                chrom: tx.chrom.clone(),
                intron_start_0b: intron_start,
                intron_end_0b: intron_end,
                strand: tx.strand,
                psi_h1,
                psi_h2,
                delta_psi: psi_h1 - psi_h2,
                h1_reads: h1_cnt,
                h2_reads: h2_cnt,
            });
        }
    }
    (j_rows, asj_rows)
}

fn count_junction_haplotype_reads(
    alignments: &[TruthAlignment],
    chrom: &str,
    intron_start: usize,
    intron_end: usize,
) -> (usize, usize) {
    let (mut h1_cnt, mut h2_cnt) = (0usize, 0usize);
    for aln in alignments {
        if aln.chrom == chrom
            && extract_cigar_introns(aln.pos_0b, &aln.cigar).contains(&(intron_start, intron_end))
        {
            if aln.hp == 1 {
                h1_cnt += 1;
            } else {
                h2_cnt += 1;
            }
        }
    }
    (h1_cnt, h2_cnt)
}

fn extract_intron_motif(seq: &[u8], start_0b: usize, end_0b: usize, strand: Strand) -> String {
    if end_0b <= start_0b + 4 || end_0b > seq.len() {
        return String::from("NN-NN");
    }
    match strand {
        Strand::Plus => format!(
            "{}{}-{}{}",
            char::from(seq[start_0b]),
            char::from(seq[start_0b + 1]),
            char::from(seq[end_0b - 2]),
            char::from(seq[end_0b - 1])
        ),
        Strand::Minus => {
            let rc = |b: u8| match b {
                b'A' => 'T',
                b'T' => 'A',
                b'C' => 'G',
                b'G' => 'C',
                _ => 'N',
            };
            format!(
                "{}{}-{}{}",
                rc(seq[end_0b - 1]),
                rc(seq[end_0b - 2]),
                rc(seq[start_0b + 1]),
                rc(seq[start_0b])
            )
        }
    }
}

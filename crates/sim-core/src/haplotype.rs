//! Diploid haplotype builder, strand-aware RNA editing, and ASE/ASJ/DE truth structures.

use std::collections::{HashMap, HashSet};

use rand::Rng;
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::config::{SimConfig, derive_rng_seed};
use crate::genome::{Exon, ReferenceData, SpliceEventKind, Strand, Transcript};
use crate::math::{sample_beta, sample_empirical_indel_len};
use crate::sites::SiteIndex;

pub use crate::cohort::{build_de_truth, build_gene_ase_priors};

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

/// Cis-regulatory allelic expression regime for a gene.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum AllelicRegime {
    /// Balanced biallelic expression (`Beta(50, 50)`).
    #[default]
    Balanced,
    /// Common cis-eQTL allelic skew (`Beta(8, 3)` or `Beta(3, 8)`).
    CisEqtl,
    /// Parental imprinting / monoallelic expression (`pi` in `0.96..=0.99` or `0.01..=0.04`).
    Monoallelic,
    /// Post-transcriptional allelic depletion via `H1` toxic pseudoexon / PTC + NMD.
    NmdDepleted,
    /// Allelic ratio from the sample's genotype at cohort eQTLs (`cohort/truth_qtl.tsv`).
    GenotypeEqtl,
}

impl AllelicRegime {
    /// Canonical `snake_case` label for TSV serialization.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Balanced => "balanced",
            Self::CisEqtl => "cis_eqtl",
            Self::Monoallelic => "monoallelic",
            Self::NmdDepleted => "nmd_depleted",
            Self::GenotypeEqtl => "genotype_eqtl",
        }
    }

    /// Parse a regime identifier from TSV text.
    #[must_use]
    pub fn parse_str(raw: &str) -> Self {
        match raw.trim() {
            "cis_eqtl" => Self::CisEqtl,
            "monoallelic" => Self::Monoallelic,
            "nmd_depleted" => Self::NmdDepleted,
            "genotype_eqtl" => Self::GenotypeEqtl,
            _ => Self::Balanced,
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
    /// Biological event that this causal variant implements (VCF `ID` / `INFO/EVENT`).
    #[serde(default)]
    pub event_id: Option<String>,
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
    /// Cis-regulatory allelic expression regime.
    #[serde(default)]
    pub regime: AllelicRegime,
    /// True maternal allelic expression ratio `pi_g = mu_1 / (mu_1 + mu_2)`.
    pub pi_truth: f64,
    /// Simulated reads drawn from maternal `H1`.
    pub h1_reads: usize,
    /// Simulated reads drawn from paternal `H2`.
    pub h2_reads: usize,
    /// Whether this gene belongs to the cis-eQTL / imprinted / NMD skewed component.
    pub is_skewed: bool,
}

/// Ground-truth per-gene Differential Expression (`DE`) and NMD record (`truth_de.tsv`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DifferentialGeneTruth {
    /// Gene identifier.
    pub gene_id: String,
    /// Chromosome name.
    pub chrom: String,
    /// Cis-regulatory allelic expression regime.
    pub regime: AllelicRegime,
    /// Baseline control expression in Transcripts Per Million (`TPM`).
    pub control_tpm: f64,
    /// Case expression in Transcripts Per Million (`TPM`) after DE / NMD.
    pub case_tpm: f64,
    /// Log2 fold-change `log2(case_tpm / control_tpm)`.
    pub log2_fc: f64,
    /// Post-transcriptional NMD survival fraction on `H1` for the toxic isoform.
    pub nmd_survival_h1: f64,
    /// Whether this gene carries a variant-activated toxic `CrypticPseudoexon` on `H1`.
    pub has_toxic_exon: bool,
    /// 0-based coordinate of the causal `H1` splice-site variant activating the toxic exon.
    pub causal_variant_pos_0b: Option<usize>,
    /// True if this gene is differentially expressed between cases and controls.
    pub is_de: bool,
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

/// Synthesize deterministic phased SNVs, short indels, and causal `H1` cryptic splice variants.
///
/// Candidates are evenly strided positions over the merged exonic intervals (`O(exons)` memory).
#[must_use]
pub fn synthesize_phased_variants(
    cfg: &SimConfig,
    reference: &ReferenceData,
) -> Vec<PhasedVariant> {
    let mut rng = ChaCha8Rng::from_seed(derive_rng_seed(cfg.seed, "variants", &cfg.sample_id, 0));
    let intervals = safe_exonic_intervals(reference);
    let n_positions: usize = intervals.iter().map(|iv| iv.2 - iv.1).sum();
    if n_positions == 0 {
        return Vec::new();
    }
    let total_needed = cfg.synthetic_snp_count + cfg.synthetic_indel_count;
    let step = (n_positions.div_euclid(total_needed.max(1))).max(1);
    let mut variants = Vec::new();
    let mut last_end = 0usize;
    let mut last_chrom = "";
    let (mut snps_left, mut indels_left) = (cfg.synthetic_snp_count, cfg.synthetic_indel_count);

    for (idx, (chrom, pos_0b, phase_set)) in strided_positions(&intervals, step).enumerate() {
        if snps_left == 0 && indels_left == 0 {
            break;
        }
        if chrom == last_chrom && pos_0b < last_end + 8 {
            continue;
        }
        let Some(seq) = reference.chrom_seq(chrom) else {
            continue;
        };
        let make_indel = indels_left > 0 && (idx % 3 == 1 || snps_left == 0);
        if let Some(v) = build_single_variant(&mut rng, seq, (chrom, pos_0b, phase_set, make_indel))
        {
            last_chrom = chrom;
            last_end = v.pos_0b + v.ref_len();
            if make_indel {
                indels_left = indels_left.saturating_sub(1);
            } else {
                snps_left = snps_left.saturating_sub(1);
            }
            variants.push(v);
        }
    }
    append_causal_cryptic_variants(reference, &mut variants);
    variants.sort_by(|a, b| a.chrom.cmp(&b.chrom).then_with(|| a.pos_0b.cmp(&b.pos_0b)));
    variants.dedup_by(|a, b| a.chrom == b.chrom && a.pos_0b == b.pos_0b);
    variants
}

fn append_causal_cryptic_variants(reference: &ReferenceData, variants: &mut Vec<PhasedVariant>) {
    for tx in &reference.transcripts {
        if tx.event_kind != SpliceEventKind::CrypticPseudoexon || tx.exons.len() < 3 {
            continue;
        }
        let Some(seq) = reference.chrom_seq(&tx.chrom) else {
            continue;
        };
        let pos_0b = tx.exons[2].start_0b.saturating_sub(2);
        if pos_0b >= seq.len() {
            continue;
        }
        let ref_b = seq[pos_0b];
        let alt_b = match ref_b {
            b'A' => b'G',
            b'G' => b'A',
            b'C' => b'T',
            _ => b'C',
        };
        let g_idx = reference
            .transcripts
            .iter()
            .position(|t| t.gene_id == tx.gene_id)
            .unwrap_or(0);
        let phase_set = u32::try_from(g_idx.div_euclid(2) + 1).unwrap_or(1);
        variants.push(PhasedVariant {
            chrom: tx.chrom.clone(),
            pos_0b,
            ref_bases: vec![ref_b],
            alt_bases: vec![alt_b],
            h1_alt: true,
            h2_alt: false,
            phase_set,
            event_id: None,
        });
    }
}

/// Merged `(chrom, start, end, phase_set)` exon interiors (10 bp from exon edges) usable for variants.
fn safe_exonic_intervals(reference: &ReferenceData) -> Vec<(&str, usize, usize, u32)> {
    let mut iv: Vec<(&str, usize, usize, u32)> = reference
        .transcripts
        .iter()
        .enumerate()
        .flat_map(|(tx_idx, tx)| {
            let ps = u32::try_from(tx_idx.div_euclid(2) + 1).unwrap_or(1);
            tx.exons
                .iter()
                .filter(|e| e.len() > 24)
                .map(move |e| (tx.chrom.as_str(), e.start_0b + 10, e.end_0b - 10, ps))
        })
        .collect();
    iv.sort_unstable_by(|a, b| a.0.cmp(b.0).then(a.1.cmp(&b.1)).then(a.3.cmp(&b.3)));
    let mut merged: Vec<(&str, usize, usize, u32)> = Vec::new();
    for cur in iv {
        match merged.last_mut() {
            Some(m) if m.0 == cur.0 && cur.1 <= m.2 => m.2 = m.2.max(cur.2),
            _ => merged.push(cur),
        }
    }
    merged
}

/// Every `step`-th position across the concatenated intervals, without materialising them.
fn strided_positions<'a>(
    intervals: &'a [(&'a str, usize, usize, u32)],
    step: usize,
) -> impl Iterator<Item = (&'a str, usize, u32)> + 'a {
    intervals
        .iter()
        .scan(0usize, move |base, &(chrom, start, end, ps)| {
            let first = (step - *base % step) % step;
            *base += end - start;
            Some(
                (start + first..end)
                    .step_by(step)
                    .map(move |p| (chrom, p, ps)),
            )
        })
        .flatten()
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
            event_id: None,
        });
    }
    let indel_len = sample_empirical_indel_len(rng);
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
            event_id: None,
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
            event_id: None,
        })
    }
}

/// Synthesize strand-aware `ADAR` and `APOBEC` RNA editing sites disjoint from `variants`.
///
/// Every exonic motif occurrence (`UAG` / `UCA`) of an annotated transcript becomes a site with
/// probability `min(1, 64 * rate)`, i.e. an expected density of ~`rate` sites per base in random
/// sequence; each transcript draws from its own seeded stream, so cost is `O(exonic bases)`.
#[must_use]
pub fn synthesize_editing_sites(
    cfg: &SimConfig,
    reference: &ReferenceData,
    variants: &[PhasedVariant],
) -> Vec<RnaEditingSite> {
    if cfg.adar_atoi_rate <= 0.0 && cfg.apobec_ctou_rate <= 0.0 {
        return Vec::new();
    }
    let mut blocked: HashMap<&str, HashSet<usize>> = HashMap::new();
    for v in variants {
        blocked
            .entry(v.chrom.as_str())
            .or_default()
            .extend(v.pos_0b..v.pos_0b + v.ref_len());
    }
    // Per-transcript RNG streams and an order-preserving collect: identical to a serial scan.
    let mut sites: Vec<RnaEditingSite> = reference
        .transcripts
        .par_iter()
        .enumerate()
        .filter(|(_, tx)| tx.event_kind == SpliceEventKind::Annotated)
        .filter_map(|(i, tx)| Some((i, tx, reference.chrom_seq(&tx.chrom)?)))
        .flat_map_iter(|(i, tx, seq)| scan_transcript_editing_motifs(cfg, i, (tx, seq, &blocked)))
        .collect();
    sites.sort_by(|a, b| a.chrom.cmp(&b.chrom).then(a.pos_0b.cmp(&b.pos_0b)));
    sites.dedup_by(|a, b| a.chrom == b.chrom && a.pos_0b == b.pos_0b);
    sites
}

type EditingMotif = (EditingEnzyme, &'static str, u8, u8, (f64, f64));

fn match_editing_motif(window: &[u8], strand: Strand) -> Option<EditingMotif> {
    match (strand, window) {
        (Strand::Plus, b"TAG") => Some((EditingEnzyme::Adar, "UAG", b'A', b'G', (2.5, 4.0))),
        (Strand::Minus, b"CTA") => Some((EditingEnzyme::Adar, "UAG", b'T', b'C', (2.5, 4.0))),
        (Strand::Plus, b"TCA") => Some((EditingEnzyme::Apobec, "UCA", b'C', b'T', (2.0, 5.0))),
        (Strand::Minus, b"TGA") => Some((EditingEnzyme::Apobec, "UCA", b'G', b'A', (2.0, 5.0))),
        _ => None,
    }
}

fn scan_transcript_editing_motifs(
    cfg: &SimConfig,
    tx_idx: usize,
    ctx: (&Transcript, &[u8], &HashMap<&str, HashSet<usize>>),
) -> Vec<RnaEditingSite> {
    let (tx, seq, blocked) = ctx;
    let blocked = blocked.get(tx.chrom.as_str());
    let mut rng = ChaCha8Rng::from_seed(derive_rng_seed(
        cfg.seed,
        "editing",
        &cfg.sample_id,
        tx_idx as u64,
    ));
    let p_adar = (64.0 * cfg.adar_atoi_rate).min(1.0);
    let p_apobec = (64.0 * cfg.apobec_ctou_rate).min(1.0);
    let mut out = Vec::new();
    for exon in &tx.exons {
        let end = exon
            .end_0b
            .saturating_sub(2)
            .min(seq.len().saturating_sub(1));
        for pos in (exon.start_0b + 2)..end {
            let Some((enzyme, motif, ref_base, edited_base, (a, b))) =
                match_editing_motif(&seq[pos - 1..=pos + 1], tx.strand)
            else {
                continue;
            };
            let p = if enzyme == EditingEnzyme::Adar {
                p_adar
            } else {
                p_apobec
            };
            if p <= 0.0 || !rng.gen_bool(p) || blocked.is_some_and(|s| s.contains(&pos)) {
                continue;
            }
            out.push(RnaEditingSite {
                chrom: tx.chrom.clone(),
                pos_0b: pos,
                strand: tx.strand,
                enzyme,
                motif: String::from(motif),
                ref_base,
                edited_base,
                phi_truth: sample_beta(&mut rng, a, b).clamp(0.15, 0.85),
                edited_reads: 0,
                total_reads: 0,
            });
        }
    }
    out
}

/// Variant / editing-site lookup tables used to build haplotype traces.
pub type TraceSites<'a> = (&'a [PhasedVariant], &'a [RnaEditingSite], &'a SiteIndex);

/// Build the haplotype-specific spliced transcript nucleotide trace (`Vec<TxBase>`).
#[must_use]
pub fn build_haplotype_transcript(
    tx: &Transcript,
    chrom_seq: &[u8],
    hap: Haplotype,
    sites: TraceSites<'_>,
) -> Vec<TxBase> {
    let mut trace = Vec::with_capacity(tx.spliced_len() + 16);
    for exon in &tx.exons {
        push_exon_trace(&mut trace, (tx, exon), chrom_seq, hap, sites);
    }
    trace
}

/// Haplotype-carried variants inside `exon`, in position order (the ones a trace may apply).
pub(crate) fn exon_variants<'a>(
    (tx, exon): (&'a Transcript, &'a Exon),
    end: usize,
    hap: Haplotype,
    sites: TraceSites<'a>,
) -> impl Iterator<Item = &'a PhasedVariant> + 'a {
    let (variants, _, index) = sites;
    index
        .variants_in(&tx.chrom, exon.start_0b, end)
        .map(|(_, i)| &variants[i])
        .filter(move |v| v.carries_alt(hap) && v.pos_0b + v.ref_len() <= exon.end_0b)
}

/// Append the trace bases of one exon of `tx` (see [`build_haplotype_transcript`]).
pub(crate) fn push_exon_trace(
    trace: &mut Vec<TxBase>,
    (tx, exon): (&Transcript, &Exon),
    chrom_seq: &[u8],
    hap: Haplotype,
    sites: TraceSites<'_>,
) {
    let (_, editing_sites, index) = sites;
    let end = exon.end_0b.min(chrom_seq.len());
    let mut pos = exon.start_0b;
    let mut vars = exon_variants((tx, exon), end, hap, sites).peekable();
    let mut edits = index
        .editing_in(&tx.chrom, exon.start_0b, end)
        .filter(|&(_, i)| editing_sites[i].strand == tx.strand)
        .peekable();
    while pos < end {
        while vars.next_if(|v| v.pos_0b < pos).is_some() {}
        if let Some(var) = vars.next_if(|v| v.pos_0b == pos) {
            append_variant_bases(trace, var);
            pos += var.ref_len();
            continue;
        }
        while edits.next_if(|&(p, _)| p < pos).is_some() {}
        trace.push(TxBase {
            ref_pos_0b: Some(pos),
            base: chrom_seq[pos],
            editing_site_idx: edits.next_if(|&(p, _)| p == pos).map(|(_, i)| i),
        });
        pos += 1;
    }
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

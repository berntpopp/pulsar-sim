//! Shared read/truth record types and per-read sequencing helpers (errors, quality, poly(A)).

use rand::Rng;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::cigar::{AlignmentMeta, ReadBaseStep, TruthAlignment, format_cigar};
use crate::config::{DrnaChemistry, ReadMode, SimConfig, SimError};
use crate::engine::{RunPlan, RunTruth};
use crate::events::{DogTruth, EventTruth};
use crate::genome::{ReferenceData, SpliceEventKind, Strand, Transcript};
use crate::haplotype::{
    AsjTruth, DifferentialGeneTruth, GeneAseTruth, Haplotype, JunctionTruth, PhasedVariant,
    RnaEditingSite, SpliceOutlierTruth, TxBase, build_haplotype_transcript,
};
use crate::math::{sample_indel_len, sample_polya_len, sample_std_normal};
use crate::molecules::trace_gc_fraction;
use crate::quality::{phred_error_prob, sample_quality_track};
use crate::sites::SiteIndex;

/// Single FASTQ read record.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct FastqRecord {
    /// Read identifier (without leading `@`).
    pub name: String,
    /// Nucleotide sequence (`A/C/G/T` or `A/C/G/U` when `uracil_alphabet` is active).
    pub seq: Vec<u8>,
    /// Phred+33 ASCII quality string.
    pub qual: Vec<u8>,
}

/// Per-molecule ground-truth summary row written to `truth_reads.tsv`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct TruthReadRow {
    pub qname: String,
    pub sample_id: String,
    pub gene_id: String,
    pub tx_id: String,
    pub chrom: String,
    pub strand: Strand,
    pub haplotype: u8,
    pub phase_set: u32,
    pub r1_pos_0b: usize,
    pub r1_cigar: String,
    pub r1_nm: u32,
    pub r2_pos_0b: Option<usize>,
    pub r2_cigar: String,
    pub r2_nm: u32,
    pub event_kind: SpliceEventKind,
    pub edited_loci_count: usize,
    pub trunc_permille: u16,
    /// Library/sequencing artifact injected into this molecule (`none` if clean).
    pub artifact: ReadArtifact,
}

/// Library-prep / sequencing artifact recorded per molecule in `truth_reads.tsv`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum ReadArtifact {
    /// Clean molecule.
    #[default]
    None,
    /// Illumina insert shorter than the read: adapter (+ poly-G) soft-clipped at the 3' end.
    AdapterReadthrough,
    /// dUTP second-strand leakage: a reverse-stranded library fragment read sense.
    Antisense,
    /// Oligo-dT internal priming: read 3' end placed at an A-rich transcript stretch.
    InternalPriming,
    /// Ligation chimera / dRNA internal adapter / Kinnex unsplit segment (soft-clipped partner).
    Chimera,
    /// Kinnex/MAS-seq truncated array: segment lost its 3' end and poly(A).
    KinnexTruncated,
}

impl ReadArtifact {
    /// Canonical `snake_case` label.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::None => "none",
            Self::AdapterReadthrough => "adapter_readthrough",
            Self::Antisense => "antisense",
            Self::InternalPriming => "internal_priming",
            Self::Chimera => "chimera",
            Self::KinnexTruncated => "kinnex_truncated",
        }
    }
}

/// Complete output bundle produced by a `pulsar-sim` simulation run.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SimRunOutput {
    pub reference: ReferenceData,
    pub r1_fastq: Vec<FastqRecord>,
    pub r2_fastq: Vec<FastqRecord>,
    pub alignments: Vec<TruthAlignment>,
    pub truth_reads: Vec<TruthReadRow>,
    pub variants: Vec<PhasedVariant>,
    pub editing_sites: Vec<RnaEditingSite>,
    pub ase_truth: Vec<GeneAseTruth>,
    pub asj_truth: Vec<AsjTruth>,
    pub junction_truth: Vec<JunctionTruth>,
    pub outlier_truth: Vec<SpliceOutlierTruth>,
    pub de_truth: Vec<DifferentialGeneTruth>,
    pub event_truth: Vec<EventTruth>,
    pub dog_truth: Vec<DogTruth>,
}

impl SimRunOutput {
    /// Truth-only output (no read records) for streamed runs.
    #[must_use]
    pub fn from_truth(plan: &RunPlan, truth: RunTruth) -> Self {
        let mut out = Self::empty(plan);
        out.set_truth(truth);
        out
    }

    pub(crate) fn empty(plan: &RunPlan) -> Self {
        Self {
            reference: plan.reference.clone(),
            r1_fastq: Vec::new(),
            r2_fastq: Vec::new(),
            alignments: Vec::new(),
            truth_reads: Vec::new(),
            variants: plan.variants.clone(),
            editing_sites: Vec::new(),
            ase_truth: Vec::new(),
            asj_truth: Vec::new(),
            junction_truth: Vec::new(),
            outlier_truth: Vec::new(),
            de_truth: plan.de_truth.clone(),
            event_truth: Vec::new(),
            dog_truth: Vec::new(),
        }
    }

    pub(crate) fn extend_from_chunk(&mut self, chunk: &[MoleculeResult]) {
        for mol in chunk {
            self.r1_fastq.push(mol.r1_fq.clone());
            self.r2_fastq.extend(mol.r2_fq.clone());
            self.alignments.extend(mol.alns.iter().cloned());
            self.truth_reads.push(mol.row.clone());
        }
    }

    pub(crate) fn set_truth(&mut self, truth: RunTruth) {
        self.editing_sites = truth.editing_sites;
        self.ase_truth = truth.ase_truth;
        self.asj_truth = truth.asj_truth;
        self.junction_truth = truth.junction_truth;
        self.outlier_truth = truth.outlier_truth;
        self.event_truth = truth.event_truth;
        self.dog_truth = truth.dog_truth;
    }
}

/// Expressible transcript with its haplotype sampling probability (traces are built per molecule).
#[derive(Debug, Clone)]
pub struct PreparedTx {
    /// Transcript model.
    pub tx: Transcript,
    /// Probability that a molecule of this transcript originates from `H1`.
    pub hap_prob_h1: f64,
    /// Phase set identifier.
    pub phase_set: u32,
    /// GC fraction of the `H1` spliced sequence (`GC` bias).
    pub gc_frac: f64,
    /// Exponential decay length `L` of a downstream-of-gene readthrough transcript.
    pub dog_decay_len: Option<f64>,
}

/// All records emitted for one simulated molecule.
#[derive(Debug, Clone)]
pub struct MoleculeResult {
    /// R1 (or the single long read) FASTQ record in sequencing orientation.
    pub r1_fq: FastqRecord,
    /// R2 FASTQ record for paired-end runs.
    pub r2_fq: Option<FastqRecord>,
    /// Truth alignments (`[R1, R2]` for pairs).
    pub alns: Vec<TruthAlignment>,
    /// Truth summary row.
    pub row: TruthReadRow,
    /// `(editing_site_idx, edited)` observations.
    pub edited_site_hits: Vec<(usize, bool)>,
}

/// Prepare `reference.transcripts[idx]` (`None` when either haplotype is shorter than 40 bp).
pub(crate) fn prepare_one(
    reference: &ReferenceData,
    idx: usize,
    sites: (&[PhasedVariant], &[RnaEditingSite], &SiteIndex),
) -> Option<PreparedTx> {
    let tx = reference.transcripts.get(idx)?;
    let seq = reference.chrom_seq(&tx.chrom)?;
    let h1 = build_haplotype_transcript(tx, seq, Haplotype::H1, sites);
    let h2_len = build_haplotype_transcript(tx, seq, Haplotype::H2, sites).len();
    (h1.len() >= 40 && h2_len >= 40).then(|| PreparedTx {
        tx: tx.clone(),
        hap_prob_h1: 0.5,
        phase_set: u32::try_from(idx.div_euclid(2) + 1).unwrap_or(1),
        gc_frac: trace_gc_fraction(&h1),
        dog_decay_len: None,
    })
}

pub(crate) fn prepare_transcripts(
    reference: &ReferenceData,
    sites: (&[PhasedVariant], &[RnaEditingSite], &SiteIndex),
) -> Result<Vec<PreparedTx>, SimError> {
    let prepared: Vec<Option<PreparedTx>> = reference
        .transcripts
        .par_iter()
        .enumerate()
        .map(|(idx, _)| prepare_one(reference, idx, sites))
        .collect();
    let out: Vec<PreparedTx> = prepared.into_iter().flatten().collect();
    if out.is_empty() {
        return Err(SimError::InvalidInput(String::from(
            "no valid transcripts with length >= 40 bp",
        )));
    }
    Ok(out)
}

pub(crate) fn make_aln_meta(
    qname: &str,
    p_tx: &PreparedTx,
    hap: Haplotype,
    mate_spec: (u16, &str, Option<usize>, i32),
) -> AlignmentMeta {
    let (flag, rnext, pnext_0b, tlen) = mate_spec;
    AlignmentMeta {
        qname: String::from(qname),
        flag,
        chrom: p_tx.tx.chrom.clone(),
        rnext: String::from(rnext),
        pnext_0b,
        tlen,
        xs_strand: p_tx.tx.strand,
        hp: hap.hp_tag(),
        ps: p_tx.phase_set,
        tx_id: p_tx.tx.tx_id.clone(),
        gene_id: p_tx.tx.gene_id.clone(),
    }
}

pub(crate) fn build_pair_truth_row(
    qname: &str,
    cfg: &SimConfig,
    p_tx: &PreparedTx,
    mate_pair: (&TruthAlignment, Option<&TruthAlignment>),
    meta: (Haplotype, usize, u16, ReadArtifact),
) -> TruthReadRow {
    let (first_aln, second_aln) = mate_pair;
    let (hap, edited_loci_count, trunc_permille, artifact) = meta;
    TruthReadRow {
        qname: String::from(qname),
        sample_id: cfg.sample_id.clone(),
        gene_id: p_tx.tx.gene_id.clone(),
        tx_id: p_tx.tx.tx_id.clone(),
        chrom: p_tx.tx.chrom.clone(),
        strand: p_tx.tx.strand,
        haplotype: hap.hp_tag(),
        phase_set: p_tx.phase_set,
        r1_pos_0b: first_aln.pos_0b,
        r1_cigar: format_cigar(&first_aln.cigar),
        r1_nm: first_aln.nm,
        r2_pos_0b: second_aln.map(|a| a.pos_0b),
        r2_cigar: second_aln.map_or_else(|| String::from("*"), |a| format_cigar(&a.cigar)),
        r2_nm: second_aln.map_or(0, |a| a.nm),
        event_kind: p_tx.tx.event_kind,
        edited_loci_count,
        trunc_permille,
        artifact,
    }
}

/// ONT direct RNA with RNA004 chemistry (the H4c read-structure model applies).
pub(crate) fn is_rna004(cfg: &SimConfig) -> bool {
    cfg.read_mode == ReadMode::OntDrna && cfg.drna_chemistry == DrnaChemistry::Rna004
}

/// Cumulative percent of 1/2/3 bp read-error indels (rest >= 4 bp), per platform. RNA004 and `HiFi`
/// from the `fit_platforms` minimap2 alignments of public HG002 reads (germline indels not masked).
const fn indel_len_cdf(cfg: &SimConfig) -> [u8; 3] {
    match (cfg.read_mode, cfg.drna_chemistry) {
        (ReadMode::OntDrna, DrnaChemistry::Rna004) => [57, 79, 89],
        (ReadMode::Hifi, _) => [92, 97, 98],
        _ => [74, 88, 95],
    }
}

/// Fraction of `HiFi` (Kinnex FLNC) reads with no residual poly(A) soft clip.
const HIFI_UNCLIPPED_FRACTION: f64 = 0.31;

pub(crate) fn append_polya_soft_clip<R: Rng + ?Sized>(
    rng: &mut R,
    steps: &mut Vec<ReadBaseStep>,
    strand: Strand,
    mode: ReadMode,
) {
    // Kinnex FLNC is poly(A)-trimmed: 31% of real Revio HG002 FLNC reads align with no soft clip.
    if mode == ReadMode::Hifi && rng.gen_bool(HIFI_UNCLIPPED_FRACTION) {
        return;
    }
    let polya_len = sample_polya_len(rng).min(24);
    let qual = match mode {
        ReadMode::OntDrna | ReadMode::OntCdna => b'5',
        ReadMode::Sr => b'I',
        ReadMode::Hifi => b'~',
    };
    let tail_step = |base: u8| ReadBaseStep {
        ref_pos_0b: None,
        base,
        qual,
        is_soft_clip: true,
    };
    match strand {
        Strand::Plus => steps.extend(std::iter::repeat_n(tail_step(b'A'), polya_len)),
        Strand::Minus => {
            let mut prefix: Vec<ReadBaseStep> =
                std::iter::repeat_n(tail_step(b'T'), polya_len).collect();
            prefix.append(steps);
            *steps = prefix;
        }
    }
}

/// Apply per-base sequencing errors to a haplotype slice; returns genome-ordered read steps.
///
/// `read = (slice, reverse, mate2, read_z)`: `reverse` reads right-to-left in genome order (cycle 0
/// is the last base); `mate2` selects the R2 quality profile. In `sr` mode substitutions are drawn
/// from the emitted quality (`p = 10^(-Q/10)`), so the quality string is calibrated by construction.
/// `read_z` (RNA004): the read's quality latent; the caller draws the qualities of the whole read
/// with [`crate::quality::requalify_read`] after the soft clips, so placeholders are emitted here.
pub(crate) fn mutate_slice_to_steps<R: Rng + ?Sized>(
    rng: &mut R,
    cfg: &SimConfig,
    read: (&[TxBase], bool, bool, Option<f64>),
    editing_sites: &[RnaEditingSite],
    ed_hits: &mut Vec<(usize, bool)>,
) -> Vec<ReadBaseStep> {
    let (slice, reverse, mate2, read_z) = read;
    let total = slice.len();
    let track = match read_z {
        Some(_) => vec![b'!'; total],
        None => sample_quality_track(rng, cfg, mate2, total),
    };
    let (scale, indel_scale) = per_read_error_scales(rng, cfg, read_z);
    let (del_rate, ins_rate) = (cfg.del_rate * indel_scale, cfg.ins_rate * indel_scale);
    let len_cdf = indel_len_cdf(cfg);
    let mut out = Vec::with_capacity(total + 8);
    let mut skip_del = 0usize;
    for (idx, item) in slice.iter().enumerate() {
        if skip_del > 0 && idx + 3 < total && item.ref_pos_0b.is_some() {
            skip_del -= 1;
            continue;
        }
        let at_end = idx < 4 || idx + 6 >= total;
        let (del_mult, ins_mult) = homopolymer_mults(cfg, homopolymer_len(slice, idx));
        if !at_end && item.ref_pos_0b.is_some() && rng.gen_range(0.0..1.0) < del_rate * del_mult {
            skip_del = sample_indel_len(rng, len_cdf) - 1;
            continue;
        }
        let qual = track[if reverse { total - 1 - idx } else { idx }];
        let base = emit_base(
            rng,
            (cfg, scale),
            item,
            qual,
            (editing_sites, &mut *ed_hits),
        );
        let step = |ref_pos_0b| ReadBaseStep {
            ref_pos_0b,
            base,
            qual,
            is_soft_clip: false,
        };
        out.push(step(item.ref_pos_0b));
        if !at_end && rng.gen_range(0.0..1.0) < ins_rate * ins_mult {
            out.extend(std::iter::repeat_n(
                step(None),
                sample_indel_len(rng, len_cdf),
            ));
        }
    }
    if out.iter().all(|s| s.ref_pos_0b.is_none()) && !slice.is_empty() {
        out.push(ReadBaseStep {
            ref_pos_0b: slice[0].ref_pos_0b,
            base: slice[0].base,
            qual: b'I',
            is_soft_clip: false,
        });
    }
    out
}

/// RNA editing then a sequencing substitution (quality-calibrated in `sr`, flat rate otherwise).
fn emit_base<R: Rng + ?Sized>(
    rng: &mut R,
    rate: (&SimConfig, f64),
    item: &TxBase,
    qual: u8,
    editing: (&[RnaEditingSite], &mut Vec<(usize, bool)>),
) -> u8 {
    let (editing_sites, ed_hits) = editing;
    let (cfg, scale) = rate;
    let mut base = item.base;
    if let Some(ed_idx) = item.editing_site_idx {
        let edited = rng.gen_range(0.0..1.0) < editing_sites[ed_idx].phi_truth;
        if edited {
            base = editing_sites[ed_idx].edited_base;
        }
        ed_hits.push((ed_idx, edited));
    }
    let p_sub = if cfg.read_mode == ReadMode::Sr {
        phred_error_prob(qual)
    } else {
        (cfg.sub_rate * scale).min(1.0)
    };
    if rng.gen_range(0.0..1.0) < p_sub {
        base = substitute_base(base, rng.gen_range(0..3));
    }
    base
}

/// RNA004 per-read log-normal SDs of the (substitution, indel) error scales, fitted by Monte Carlo
/// on the per-read counts of the pooled same-lab HAC runs (`h4c_err_fit.py`, H4c `C3b`): real
/// per-read indel rates are much narrower than mismatch rates.
const RNA004_ERR_SIGMA: (f64, f64) = (0.7, 0.45);

/// Correlation of the RNA004 error latent with the quality read latent (H4c `C3a`): low-quality
/// reads carry more errors. `cov(log mismatch rate, read-mean latent quality) / sd(...)` = -0.272
/// on the pooled runs (`fit_platform.py ... 40`), divided by the substitution SD 0.7.
const RNA004_ERR_RHO: f64 = -0.389;

/// Mean-one `(substitution, indel)` per-read error-rate multipliers. RNA004 (`read_z` given): two
/// log-normals with their own SD driven by one shared latent, correlated with the quality read
/// latent `read_z`; other modes: one shared multiplier.
fn per_read_error_scales<R: Rng + ?Sized>(
    rng: &mut R,
    cfg: &SimConfig,
    read_z: Option<f64>,
) -> (f64, f64) {
    let Some(z) = read_z else {
        let s = per_read_error_scale(rng, cfg);
        return (s, s);
    };
    let (sub, indel) = RNA004_ERR_SIGMA;
    let rho = RNA004_ERR_RHO;
    let e = rho * z + (1.0 - rho * rho).sqrt() * sample_std_normal(rng);
    let scale = |sigma: f64| (sigma * e - 0.5 * sigma * sigma).exp();
    (scale(sub), scale(indel))
}

/// Mean-one log-normal per-read error-rate multiplier (read-to-read accuracy heterogeneity).
///
/// `sigma` = observed per-read log-SD of mismatch rate minus binomial noise: SG-NEx
/// `K562_directRNA_replicate6` 0.47 -> 0.43, `K562_directcDNA_replicate4` 0.61 -> 0.58.
fn per_read_error_scale<R: Rng + ?Sized>(rng: &mut R, cfg: &SimConfig) -> f64 {
    let sigma: f64 = match cfg.read_mode {
        ReadMode::OntDrna => 0.43,
        ReadMode::OntCdna => 0.58,
        // Kinnex FLNC per-read log mismatch SD is 0.98 (`fit_platforms`); `ponytail:` that includes
        // HG002 germline-SNV variation, so 0.9 is used for sequencing error alone (not separated).
        ReadMode::Hifi => 0.9,
        ReadMode::Sr => return 1.0,
    };
    crate::math::sample_lognormal(rng, -0.5 * sigma * sigma, sigma)
}

/// Length (capped at 8) of the homopolymer run containing `slice[idx]`.
fn homopolymer_len(slice: &[TxBase], idx: usize) -> usize {
    let b = slice[idx].base;
    let right = slice[idx + 1..]
        .iter()
        .take(7)
        .take_while(|t| t.base == b)
        .count();
    let left = slice[..idx]
        .iter()
        .rev()
        .take(7)
        .take_while(|t| t.base == b)
        .count();
    (1 + left + right).min(8)
}

/// Indel multiplier growing linearly from `1` at run length 1 to `max_mult` at run length >= 6.
/// Measured deletion probability at homopolymer length 1..=6+ relative to length 1
/// (`fit_platform.py` `p_del_by_hp_1_to_6plus`). RNA004: HG002 (a pooled same-lab fit lost in
/// H4b leave-one-out); `HiFi`: mean of the HG002, SCRI heart and UHRR Kinnex Revio runs.
const RNA004_HP_DEL: [f64; 6] = [1.0, 1.13, 1.6, 2.6, 4.05, 7.75];
const HIFI_HP_DEL: [f64; 6] = [1.0, 5.11, 10.57, 18.0, 26.69, 51.58];

/// `(deletion, insertion)` rate multipliers for a base in a homopolymer run of `run_len`.
///
/// RNA004 and `HiFi` use their measured deletion curve, and their insertion rate is already the
/// measured all-base average (no boost). Other modes keep the linear `homopolymer_indel_multiplier`
/// ramp on both. `ponytail:` the measured curves ignore a user `homopolymer_indel_multiplier`.
fn homopolymer_mults(cfg: &SimConfig, run_len: usize) -> (f64, f64) {
    let curve = match (cfg.read_mode, cfg.drna_chemistry) {
        (ReadMode::OntDrna, DrnaChemistry::Rna004) => Some(&RNA004_HP_DEL),
        (ReadMode::Hifi, _) => Some(&HIFI_HP_DEL),
        _ => None,
    };
    curve.map_or_else(
        || {
            let m = homopolymer_multiplier(cfg.homopolymer_indel_multiplier, run_len);
            (m, m)
        },
        |c| (c[run_len.clamp(1, 6) - 1], 1.0),
    )
}

fn homopolymer_multiplier(max_mult: f64, run_len: usize) -> f64 {
    let steps = crate::math::usize_to_f64(run_len.saturating_sub(1).min(5));
    1.0 + (max_mult - 1.0) * steps / 5.0
}

const fn substitute_base(base: u8, choice: u8) -> u8 {
    match (base, choice % 3) {
        (b'A', 0) | (b'G' | b'T', 1) => b'C',
        (b'A', 1) | (b'C', 0) | (b'T', 2) => b'G',
        (b'A' | b'C', _) | (b'G', 2) => b'T',
        _ => b'A',
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;

    fn trace_of(seq: &[u8]) -> Vec<TxBase> {
        seq.iter()
            .enumerate()
            .map(|(i, &base)| TxBase {
                ref_pos_0b: Some(i),
                base,
                editing_site_idx: None,
            })
            .collect()
    }

    #[test]
    fn sr_substitutions_are_calibrated_to_emitted_quality() {
        let mut cfg = SimConfig::for_mode(ReadMode::Sr);
        cfg.quality_binning = true;
        cfg.ins_rate = 0.0;
        cfg.del_rate = 0.0;
        let trace = trace_of(&b"ACGTTGCAAGCT".repeat(20));
        let mut rng = ChaCha8Rng::seed_from_u64(11);
        let (mut observed, mut expected) = (0.0, 0.0);
        for i in 0..600 {
            let steps = mutate_slice_to_steps(
                &mut rng,
                &cfg,
                (&trace, i % 2 == 0, i % 3 == 0, None),
                &[],
                &mut Vec::new(),
            );
            for (s, t) in steps.iter().zip(&trace) {
                observed += f64::from(u8::from(s.base != t.base));
                expected += phred_error_prob(s.qual);
            }
        }
        let rel = (observed - expected).abs() / expected;
        assert!(rel < 0.08, "observed {observed} vs expected {expected}");
    }

    #[test]
    fn measured_hp_curves_apply_to_rna004_and_hifi_deletions_only() {
        let hifi = SimConfig::for_mode(ReadMode::Hifi);
        assert_eq!(homopolymer_mults(&hifi, 9), (51.58, 1.0));
        assert_eq!(homopolymer_mults(&hifi, 1), (1.0, 1.0));
        let sr = SimConfig::for_mode(ReadMode::Sr);
        let (d, i) = homopolymer_mults(&sr, 6);
        assert!((d - sr.homopolymer_indel_multiplier).abs() < 1e-12 && (d - i).abs() < 1e-12);
    }

    #[test]
    fn rna004_indel_scale_is_narrower_than_substitution_scale() {
        let cfg = SimConfig::for_mode(ReadMode::OntDrna);
        let mut rng = ChaCha8Rng::seed_from_u64(2);
        let draws: Vec<(f64, f64)> = (0..4000)
            .map(|_| {
                let z = sample_std_normal(&mut rng);
                per_read_error_scales(&mut rng, &cfg, Some(z))
            })
            .collect();
        let log_sd = |f: fn(&(f64, f64)) -> f64| {
            let v: Vec<f64> = draws.iter().map(|d| f(d).ln()).collect();
            let m = v.iter().sum::<f64>() / 4000.0;
            (v.iter().map(|x| (x - m).powi(2)).sum::<f64>() / 4000.0).sqrt()
        };
        assert!((log_sd(|d| d.0) - RNA004_ERR_SIGMA.0).abs() < 0.03);
        assert!((log_sd(|d| d.1) - RNA004_ERR_SIGMA.1).abs() < 0.03);
        // Low-quality reads (negative quality latent) carry more errors.
        let mean_sub = |z: f64| {
            let mut r = ChaCha8Rng::seed_from_u64(4);
            (0..4000)
                .map(|_| per_read_error_scales(&mut r, &cfg, Some(z)).0)
                .sum::<f64>()
        };
        assert!(mean_sub(-1.5) > 1.5 * mean_sub(1.5));
    }

    #[test]
    fn deletions_grow_with_homopolymer_length() {
        let m: Vec<f64> = (1..=8).map(|h| homopolymer_multiplier(2.75, h)).collect();
        assert!(m.windows(2).all(|w| w[1] >= w[0]));
        assert!((m[0] - 1.0).abs() < 1e-12 && (m[5] - 2.75).abs() < 1e-12);
        let trace = trace_of(b"ACGAAAAAAAACGT");
        assert_eq!(homopolymer_len(&trace, 5), 8);
        assert_eq!(homopolymer_len(&trace, 1), 1);
    }

    #[test]
    fn indel_lengths_follow_platform_cdf() {
        let mut rng = ChaCha8Rng::seed_from_u64(7);
        let hifi = SimConfig::for_mode(ReadMode::Hifi);
        let draws: Vec<usize> = (0..20_000)
            .map(|_| sample_indel_len(&mut rng, indel_len_cdf(&hifi)))
            .collect();
        let one_bp = draws.iter().filter(|&&l| l == 1).count();
        assert!((17_900..18_900).contains(&one_bp), "{one_bp}");
        assert!(draws.iter().all(|l| (1..=4).contains(l)));
    }
}

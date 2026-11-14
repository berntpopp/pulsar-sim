//! Biological molecule sampling (multinomial over transcripts), unspliced pre-mRNA windows
//! (`CAMPAREE`/`BEERS2`), GC bias, PCR duplicates, and cDNA ligation chimeras (`Badread`/`TKSM`).

use rand::Rng;
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;
use serde::{Deserialize, Serialize};

use crate::cigar::ReadBaseStep;
use crate::config::{ReadMode, SimConfig, derive_rng_seed};
use crate::genome::{Exon, SpliceEventKind, Strand, Transcript};
use crate::haplotype::{Haplotype, TxBase};
use crate::math::{f64_to_usize, usize_to_f64};
use crate::read_gen::{FastqRecord, PreparedTx};

/// A single biological RNA molecule sampled prior to platform-specific library prep and sequencing.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct SampledMolecule {
    /// Zero-based molecule index (`0..read_count`).
    pub mol_idx: usize,
    /// Index into the prepared transcript table.
    pub tx_idx: usize,
    /// Parental haplotype of origin (`H1` or `H2`).
    pub haplotype: Haplotype,
    /// True if this molecule is unspliced nascent pre-mRNA spanning introns (`CAMPAREE`).
    pub is_pre_mrna: bool,
    /// True if this fragment is a PCR duplicate of read `origin_idx` (`BEERS2`/`TKSM`).
    pub is_pcr_duplicate: bool,
    /// Read index whose biological molecule and fragment this read copies (`mol_idx` if original).
    pub origin_idx: usize,
    /// True if this molecule underwent in-vitro cDNA ligation chimerism (`Badread`/`TKSM`).
    pub is_chimera: bool,
    /// Optional partner transcript index for chimeric molecules.
    pub chimera_partner_tx_idx: Option<usize>,
    /// Shared 5' start position quantile in permille (`0..=1000`) for PCR duplicate & multi-platform reuse.
    pub rel_start_permille: u16,
    /// Locus hot-spot fragment (`[[loci]]` `theta`; `None` = drawn as usual).
    pub hotspot: Option<u32>,
}

/// Compute GC fraction in `[0.0, 1.0]` for a transcript trace.
#[must_use]
pub fn trace_gc_fraction(trace: &[TxBase]) -> f64 {
    if trace.is_empty() {
        return 0.50;
    }
    let gc = trace
        .iter()
        .filter(|t| matches!(t.base, b'G' | b'C' | b'g' | b'c'))
        .count();
    usize_to_f64(gc) / usize_to_f64(trace.len())
}

/// Compute the quadratic GC survival multiplier `exp(-strength * (gc - 0.50)^2)`.
#[must_use]
pub fn gc_survival_multiplier(gc_frac: f64, gc_bias_strength: f64) -> f64 {
    if gc_bias_strength <= 0.0 {
        return 1.0;
    }
    let dev = gc_frac - 0.50;
    (-gc_bias_strength * dev * dev).exp().clamp(0.05, 1.0)
}

/// Draw read `idx.0`, a copy of read `idx.1`'s biological molecule (a pure function of
/// `(seed, sample_id, idx)` and the sampling table); `idx.1 != idx.0` marks a PCR duplicate
/// (origins come from [`crate::libprep::PcrFamilies::origins`]).
#[must_use]
pub fn sample_molecule(
    cfg: &SimConfig,
    cdf: &[f64],
    prepared: &[PreparedTx],
    idx: (usize, usize),
) -> SampledMolecule {
    let (mol_idx, origin_idx) = idx;
    let mut mol = draw_biological(cfg, cdf, prepared, origin_idx);
    mol.mol_idx = mol_idx;
    mol.origin_idx = origin_idx;
    mol.is_pcr_duplicate = origin_idx != mol_idx;
    mol
}

fn mol_rng(cfg: &SimConfig, mol_idx: usize) -> ChaCha8Rng {
    ChaCha8Rng::from_seed(derive_rng_seed(
        cfg.seed,
        "molecule",
        &cfg.sample_id,
        mol_idx as u64,
    ))
}

fn draw_tx(rng: &mut ChaCha8Rng, cdf: &[f64]) -> usize {
    let u: f64 = rng.gen_range(0.0..1.0);
    cdf.partition_point(|&cum| cum <= u)
        .min(cdf.len().saturating_sub(1))
}

fn draw_biological(
    cfg: &SimConfig,
    cdf: &[f64],
    prepared: &[PreparedTx],
    mol_idx: usize,
) -> SampledMolecule {
    let mut rng = mol_rng(cfg, mol_idx);
    let tx_idx = draw_tx(&mut rng, cdf);
    let p_h1 = prepared.get(tx_idx).map_or(0.5, |p| p.hap_prob_h1);
    let haplotype = if rng.gen_bool(p_h1.clamp(0.0, 1.0)) {
        Haplotype::H1
    } else {
        Haplotype::H2
    };
    let rel_start_permille = rng.gen_range(0..=1000u16);
    let is_pre_mrna = cfg.pre_mrna_fraction > 0.0 && rng.gen_bool(cfg.pre_mrna_fraction);
    let is_chimera = cfg.chimera_rate > 0.0 && rng.gen_bool(cfg.chimera_rate);
    let chimera_partner_tx_idx = is_chimera.then(|| draw_tx(&mut rng, cdf));
    let rel_start_permille = match (cfg.degradation_per_kb, prepared.get(tx_idx)) {
        (Some(k), Some(p)) if k > 0.0 && !is_pre_mrna && cfg.read_mode == ReadMode::Sr => {
            degraded_start(rel_start_permille, k, &p.tx, cfg.frag_len_mean)
        }
        _ => rel_start_permille,
    };
    SampledMolecule {
        mol_idx,
        tx_idx,
        haplotype,
        is_pre_mrna,
        is_pcr_duplicate: false,
        origin_idx: mol_idx,
        is_chimera,
        chimera_partner_tx_idx,
        rel_start_permille,
        hotspot: None,
    }
}

/// Map a uniform fragment-start quantile to the degraded-RNA start density `exp(-k d)` (`d` = kb of
/// the start-position span from the transcript 3' end; `cohort_technical`): inverse CDF of the truncated
/// exponential, then flipped to the genomic-order trace (3' end = high index on `+`, low on `-`).
pub(crate) fn degraded_start(u_permille: u16, per_kb: f64, tx: &Transcript, frag_mean: f64) -> u16 {
    let len: usize = tx.exons.iter().map(|e| e.end_0b - e.start_0b).sum();
    let a = per_kb * (usize_to_f64(len) - frag_mean).max(1.0) / 1000.0;
    let u = f64::from(u_permille) / 1000.0;
    let x = -(u * (-a).exp_m1()).ln_1p() / a;
    let p = if tx.strand == Strand::Plus {
        1.0 - x
    } else {
        x
    };
    u16::try_from(f64_to_usize((p.clamp(0.0, 1.0) * 1000.0).round())).unwrap_or(1000)
}

/// Unspliced window length: `4 x frag_len_mean` for short reads, `20 kb` for long reads.
fn window_len(cfg: &SimConfig) -> usize {
    if cfg.read_mode == ReadMode::Sr {
        f64_to_usize(4.0 * cfg.frag_len_mean).max(cfg.read_len * 2 + 20)
    } else {
        20_000
    }
}

/// Build a bounded unspliced pre-mRNA window over the gene body (`CAMPAREE` nascent RNA model).
///
/// The window keeps per-molecule cost independent of gene length.
#[must_use]
pub fn build_pre_mrna_window(
    cfg: &SimConfig,
    base: &PreparedTx,
    mol: &SampledMolecule,
    chrom_len: usize,
) -> PreparedTx {
    let body_start = base.tx.exons.first().map_or(0, |e| e.start_0b);
    let body_end = base
        .tx
        .exons
        .last()
        .map_or(chrom_len, |e| e.end_0b)
        .min(chrom_len);
    let span = body_end.saturating_sub(body_start);
    let win = window_len(cfg).min(span);
    let slack = span - win;
    let start = body_start + (slack * usize::from(mol.rel_start_permille)).div_euclid(1000);
    let mut pre = base.clone();
    pre.tx.tx_id = format!("{}_PRE", base.tx.tx_id);
    pre.tx.exons = vec![Exon {
        start_0b: start,
        end_0b: start + win,
    }];
    pre.tx.event_kind = SpliceEventKind::PreMrna;
    pre.tx.is_annotated = false;
    pre
}

/// Place a downstream-of-gene (`DoG`) window at distance `d` past the TES, with `d` drawn from
/// the exponential `exp(-d / L)` truncated to the readthrough region, so coverage decays as
/// `c(d) = c_TES * exp(-d / L)` (Vilborg et al. 2015 *Mol Cell* 59:449).
#[must_use]
pub fn build_dog_window(
    cfg: &SimConfig,
    base: &PreparedTx,
    mol: &SampledMolecule,
    decay_len: f64,
) -> PreparedTx {
    let region = base.tx.exons.first().copied().unwrap_or(Exon {
        start_0b: 0,
        end_0b: 0,
    });
    let win = window_len(cfg).min(region.len());
    let slack = region.len() - win;
    let u = (f64::from(mol.rel_start_permille) + 0.5) / 1001.0;
    let tail = 1.0 - (-usize_to_f64(slack) / decay_len).exp();
    let d = f64_to_usize(-decay_len * (1.0 - u * tail).ln()).min(slack);
    let start = match base.tx.strand {
        Strand::Plus => region.start_0b + d,
        Strand::Minus => region.end_0b - d - win,
    };
    let mut dog = base.clone();
    dog.tx.exons = vec![Exon {
        start_0b: start,
        end_0b: start + win,
    }];
    dog
}

/// Append a platform adapter + chimeric partner as soft-clipped bases (`Badread`/`TKSM` model):
/// cDNA ligation chimera (`ont-cdna`/`sr`), dRNA internal adapter, or Kinnex unsplit segment.
pub fn append_chimera_soft_clip<R: Rng + ?Sized>(
    rng: &mut R,
    steps: &mut Vec<ReadBaseStep>,
    partner_trace: &[TxBase],
    strand: Strand,
    mode: ReadMode,
) {
    // `ponytail:` placeholder adapter sequences; partner length caps are hand-set per platform.
    let (adapter, partner_cap, qual): (&[u8], usize, u8) = match mode {
        ReadMode::Sr | ReadMode::OntCdna => (b"AAGCAGTGGTATCAACGCAGAGTAC", 20, b'5'),
        ReadMode::OntDrna => (b"GGCTTCTTCTTGCTCTTAGGTAGTAGGTTC", 300, b'5'),
        ReadMode::Hifi => (b"AGCTTACTTGTGAAGA", 4000, b'~'),
    };
    let partner_take = partner_trace.len().min(partner_cap);
    let mut clip = Vec::with_capacity(adapter.len() + partner_take);
    let clip_step = |base| ReadBaseStep {
        ref_pos_0b: None,
        base,
        qual,
        is_soft_clip: true,
    };
    clip.extend(adapter.iter().map(|&b| clip_step(b)));
    for item in partner_trace.iter().take(partner_take) {
        let base = if rng.gen_bool(0.02) { b'A' } else { item.base };
        clip.push(clip_step(base));
    }
    match strand {
        Strand::Plus => steps.extend(clip),
        Strand::Minus => {
            clip.append(steps);
            *steps = clip;
        }
    }
}

pub(crate) fn to_fastq_record(
    qname: &str,
    sam_seq: &[u8],
    sam_qual: &[u8],
    rev_comp: bool,
    uracil_alphabet: bool,
) -> FastqRecord {
    let mut seq = if rev_comp {
        sam_seq
            .iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'T' => b'A',
                b'C' => b'G',
                b'G' => b'C',
                other => other,
            })
            .collect()
    } else {
        sam_seq.to_vec()
    };
    if uracil_alphabet {
        for b in &mut seq {
            if *b == b'T' {
                *b = b'U';
            }
        }
    }
    let qual = if rev_comp {
        sam_qual.iter().copied().rev().collect()
    } else {
        sam_qual.to_vec()
    };
    FastqRecord {
        name: String::from(qname),
        seq,
        qual,
    }
}

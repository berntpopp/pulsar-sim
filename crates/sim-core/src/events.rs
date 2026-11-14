//! Spec-driven biological events (`[[event]]`) applied to any annotation (synthetic or GTF).
//!
//! Events rewrite the transcript model before sampling (new isoforms, haplotype-specific `Psi`,
//! allele-specific NMD survival, readthrough transcripts, causal variants); the truth rows they
//! emit are completed with the molecule counts observed in the streamed tally.

use std::collections::HashMap;

use serde::{Deserialize, Serialize};

use crate::config::SimError;
use crate::event_ops::bad;
use crate::fusion::FusionModel;
use crate::genome::Strand;
use crate::haplotype::{AllelicRegime, GeneAseTruth, PhasedVariant};
use crate::read_gen::PreparedTx;

pub use crate::event_apply::apply_events;

/// Event category of an `[[event]]` entry.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum EventKind {
    /// Cassette exon skipping (`exon`, `psi`).
    #[default]
    ExonSkip,
    /// Retained intron (`intron`, `psi`).
    IntronRetention,
    /// Alternative 5'/3' splice site (`intron`, `site`, `shift`, `psi`).
    AltSs,
    /// Variant-activated deep-intronic pseudoexon (`start`, `end`, `haplotype`, `psi`, `nmd_escape`).
    Pseudoexon,
    /// Splicing QTL: haplotype-specific isoform usage (`tx`, `psi_h1`, `psi_h2`).
    Sqtl,
    /// Premature termination codon on one haplotype with NMD escape `r` (`pos`, `nmd_escape`).
    PtcNmd,
    /// Gene-level allelic imbalance (`aaf` of `haplotype`).
    AllelicImbalance,
    /// Monoallelic expression: `haplotype` silenced with leak `~Beta(0.5, 25)`.
    Monoallelic,
    /// Downstream-of-gene readthrough (`fraction`, `decay_len`).
    ReadthroughDog,
    /// Readthrough chimera into the next same-strand gene (`fraction`, `downstream_gene`).
    ReadthroughChimera,
    /// NMD-triggering cassette exon (`exon` or `start`/`end`, `psi`, `nmd_escape`, `pos?`).
    PoisonExon,
    /// Gene fusion: `gene`/`tx` head (`exon` | `pos`) joined to `partner_*` tail on `haplotype`.
    Fusion,
}

impl EventKind {
    /// Canonical `snake_case` label.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::ExonSkip => "exon_skip",
            Self::IntronRetention => "intron_retention",
            Self::AltSs => "alt_ss",
            Self::Pseudoexon => "pseudoexon",
            Self::Sqtl => "sqtl",
            Self::PtcNmd => "ptc_nmd",
            Self::AllelicImbalance => "allelic_imbalance",
            Self::Monoallelic => "monoallelic",
            Self::ReadthroughDog => "readthrough_dog",
            Self::ReadthroughChimera => "readthrough_chimera",
            Self::PoisonExon => "poison_exon",
            Self::Fusion => "fusion",
        }
    }
}

/// Which splice site an `alt_ss` event moves.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum AltSite {
    /// Alternative 5' (donor) site of the intron.
    A5ss,
    /// Alternative 3' (acceptor) site of the intron.
    A3ss,
}

/// One `[[event]]` entry. Exon / intron numbers are 1-based in transcript (5'->3') order;
/// genomic `start` / `end` / `pos` are 1-based inclusive (GTF / VCF convention).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
#[serde(deny_unknown_fields)]
pub struct EventSpec {
    /// Unique event identifier (`[A-Za-z0-9_.:-]+`), used in tx ids, VCF `ID` and truth tables.
    pub id: String,
    /// Event category.
    pub kind: EventKind,
    /// Target gene id (the longest annotated isoform is used when `tx` is absent).
    pub gene: Option<String>,
    /// Target transcript id.
    pub tx: Option<String>,
    /// Cassette exon number (`exon_skip`, `poison_exon`).
    pub exon: Option<usize>,
    /// Intron number (`intron_retention`, `alt_ss`).
    pub intron: Option<usize>,
    /// Moved splice site (`alt_ss`).
    pub site: Option<AltSite>,
    /// Splice-site shift in bp; `> 0` extends the exon into the intron (`alt_ss`).
    pub shift: Option<i64>,
    /// Pseudoexon first base (1-based).
    pub start: Option<usize>,
    /// Pseudoexon last base (1-based, inclusive).
    pub end: Option<usize>,
    /// Event haplotype (`1`/`2`): variant carrier, imbalance target, or silenced allele.
    pub haplotype: Option<u8>,
    /// Event inclusion fraction on both haplotypes.
    pub psi: Option<f64>,
    /// `H1` inclusion fraction (overrides `psi`).
    pub psi_h1: Option<f64>,
    /// `H2` inclusion fraction (overrides `psi`).
    pub psi_h2: Option<f64>,
    /// Causal / PTC variant position (1-based).
    pub pos: Option<usize>,
    /// Causal / PTC variant alternate base (default: transition, or the canonical splice base).
    pub alt: Option<String>,
    /// NMD escape (survival) fraction `r` in `[0, 1]`.
    pub nmd_escape: Option<f64>,
    /// Target alternate-allele (event haplotype) fraction for `allelic_imbalance`.
    pub aaf: Option<f64>,
    /// Expression leak of the silenced allele (`monoallelic`; default `~Beta(0.5, 25)`).
    pub leak: Option<f64>,
    /// Fraction of gene molecules from the readthrough transcript.
    pub fraction: Option<f64>,
    /// `DoG` exponential decay length `L` in bp (default `~LogNormal(ln 10 kb, 0.8)`, `>= 4 kb`).
    pub decay_len: Option<f64>,
    /// Downstream partner gene for `readthrough_chimera` (default: nearest same-strand gene).
    pub downstream_gene: Option<String>,
    /// `fusion` 3' partner gene (its longest annotated isoform when `partner_tx` is absent).
    pub partner_gene: Option<String>,
    /// `fusion` 3' partner transcript id.
    pub partner_tx: Option<String>,
    /// `fusion` 3' partner first retained exon (1-based transcript order, `>= 2`).
    pub partner_exon: Option<usize>,
    /// `fusion` 3' partner first retained base (1-based genomic; exonic or intronic).
    pub partner_pos: Option<usize>,
    /// `fusion`: also express the reciprocal product (3' partner head + 5' partner tail).
    pub reciprocal: Option<bool>,
}

#[derive(Deserialize)]
struct EventFile {
    #[serde(default)]
    event: Vec<EventSpec>,
}

/// Parse an events TOML document (`[[event]]` array).
pub fn parse_events_toml(raw: &str) -> Result<Vec<EventSpec>, SimError> {
    let file: EventFile =
        toml::from_str(raw).map_err(|e| SimError::Serialization(e.to_string()))?;
    validate_specs(&file.event)?;
    Ok(file.event)
}

/// Validate event ids (unique, safe charset) and value ranges.
pub fn validate_specs(specs: &[EventSpec]) -> Result<(), SimError> {
    let mut seen = std::collections::HashSet::new();
    for s in specs {
        let safe = !s.id.is_empty()
            && s.id
                .bytes()
                .all(|b| b.is_ascii_alphanumeric() || b"_.:-".contains(&b));
        if !safe || !seen.insert(s.id.as_str()) {
            return Err(bad(s, "id must be unique and match [A-Za-z0-9_.:-]+"));
        }
        let unit = [s.psi, s.psi_h1, s.psi_h2, s.nmd_escape, s.aaf, s.leak];
        if unit
            .into_iter()
            .flatten()
            .any(|v| !(0.0..=1.0).contains(&v))
        {
            return Err(bad(s, "psi / nmd_escape / aaf / leak must be in [0, 1]"));
        }
        if s.fraction.is_some_and(|f| !(f > 0.0 && f < 1.0)) {
            return Err(bad(s, "fraction must be in (0, 1)"));
        }
        if s.haplotype.is_some_and(|h| h != 1 && h != 2) {
            return Err(bad(s, "haplotype must be 1 or 2"));
        }
    }
    Ok(())
}

fn cat<T: Clone>(a: &[T], b: Vec<T>) -> Vec<T> {
    a.iter().cloned().chain(b).collect()
}

/// Ground-truth row of `truth_events.tsv`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct EventTruth {
    /// Event identifier.
    pub event_id: String,
    /// Event category.
    pub kind: EventKind,
    /// Target gene.
    pub gene_id: String,
    /// Target / parent transcript.
    pub tx_id: String,
    /// Transcripts whose molecules carry the event (empty = whole gene).
    pub event_tx_ids: Vec<String>,
    /// Chromosome.
    pub chrom: String,
    /// Event feature start (0-based).
    pub start_0b: usize,
    /// Event feature end (0-based, exclusive).
    pub end_0b: usize,
    /// Gene strand.
    pub strand: Strand,
    /// Event haplotype (`0` = both).
    pub haplotype: u8,
    /// `key=value;...` parameters as simulated (after defaults and random draws).
    pub params: String,
    /// Configured event inclusion `(Psi_H1, Psi_H2)` where applicable.
    pub expected_psi: Option<(f64, f64)>,
    /// Model-expected fraction of in-scope molecules from the event haplotype (`H1` if `0`).
    pub expected_aaf: Option<f64>,
    /// Model-expected share of the gene's sampled units (short-read fragments or long-read
    /// molecules) drawn from in-scope isoforms; compare with `obs_mols / gene_mols`, not with the
    /// molecule-level `expected_psi` (short-read fragments scale with isoform length).
    pub expected_obs_share: Option<f64>,
    /// Observed in-scope molecules `(H1, H2)`.
    pub obs_mols: (usize, usize),
    /// Observed gene molecules `(H1, H2)`.
    pub gene_mols: (usize, usize),
}

/// Ground-truth row of `truth_dog.tsv`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DogTruth {
    /// Event identifier.
    pub event_id: String,
    /// Gene id.
    pub gene_id: String,
    /// Readthrough transcript id.
    pub tx_id: String,
    /// Chromosome.
    pub chrom: String,
    /// Gene strand.
    pub strand: Strand,
    /// Transcript end site (0-based; first downstream base on `+`, exclusive end on `-`).
    pub tes_0b: usize,
    /// Exponential coverage decay length `L` (bp).
    pub decay_len: f64,
    /// Simulated readthrough extension (bp, `<= 5 L`, chromosome-bounded).
    pub extension_len: usize,
    /// Configured fraction of gene molecules.
    pub fraction: f64,
    /// Observed readthrough molecules `(H1, H2)`.
    pub molecules: (usize, usize),
}

/// Everything event application contributes to a run plan.
#[derive(Debug, Default)]
pub struct EventOutcome {
    /// Truth rows (observed counts filled at finalisation).
    pub truth: Vec<EventTruth>,
    /// `DoG` truth rows.
    pub dog: Vec<DogTruth>,
    /// Causal variants to stamp on haplotypes.
    pub causal: Vec<PhasedVariant>,
    /// Gene allelic-expression overrides `(gene, pi_h1, regime)`.
    pub ase: Vec<(String, f64, AllelicRegime)>,
    /// Gene fusion models (virtual contig + truth row).
    pub fusions: Vec<FusionModel>,
}

impl EventOutcome {
    /// `self` followed by `other` (shared events, then a sample's private events).
    pub(crate) fn extended(&self, other: Self) -> Self {
        Self {
            truth: cat(&self.truth, other.truth),
            dog: cat(&self.dog, other.dog),
            causal: cat(&self.causal, other.causal),
            ase: cat(&self.ase, other.ase),
            fusions: cat(&self.fusions, other.fusions),
        }
    }

    /// Apply gene `pi` overrides to the drawn ASE priors.
    pub(crate) fn override_ase(&self, ase: &mut [GeneAseTruth]) {
        for (gene, pi, regime) in &self.ase {
            if let Some(g) = ase.iter_mut().find(|g| &g.gene_id == gene) {
                g.pi_truth = *pi;
                g.regime = *regime;
                g.is_skewed = (pi - 0.5).abs() > 0.08;
            }
        }
    }

    /// Fill `expected_aaf` from the sampling weights; refresh overridden genes' `pi_truth`.
    pub(crate) fn set_expectations(
        &mut self,
        prepared: &[PreparedTx],
        cdf: &[f64],
        ase: &mut [GeneAseTruth],
    ) {
        for row in &mut self.truth {
            row.expected_aaf = h1_fraction(prepared, cdf, |t| in_scope(row, t))
                .map(|f1| if row.haplotype == 2 { 1.0 - f1 } else { f1 });
            let gene_mass = cdf_mass(prepared, cdf, |t| t.gene_id == row.gene_id);
            row.expected_obs_share = (gene_mass > 0.0)
                .then(|| cdf_mass(prepared, cdf, |t| in_scope(row, t)) / gene_mass);
        }
        for (gene, _, _) in &self.ase {
            if let (Some(f1), Some(g)) = (
                h1_fraction(prepared, cdf, |t| &t.gene_id == gene),
                ase.iter_mut().find(|g| &g.gene_id == gene),
            ) {
                g.pi_truth = f1;
            }
        }
    }

    /// Fusion model whose fused transcript is `tx_id`, if any.
    pub(crate) fn fusion(&self, tx_id: &str) -> Option<&FusionModel> {
        self.fusions.iter().find(|f| f.truth.tx_id == tx_id)
    }

    /// `DoG` decay length of a readthrough transcript, if any.
    pub(crate) fn dog_decay(&self, tx_id: &str) -> Option<f64> {
        self.dog
            .iter()
            .find(|d| d.tx_id == tx_id)
            .map(|d| d.decay_len)
    }
}

fn in_scope(row: &EventTruth, tx: &crate::genome::Transcript) -> bool {
    if row.event_tx_ids.is_empty() {
        tx.gene_id == row.gene_id
    } else {
        row.event_tx_ids.contains(&tx.tx_id)
    }
}

/// Sampling probability mass of transcripts matching `pred`.
fn cdf_mass(
    prepared: &[PreparedTx],
    cdf: &[f64],
    pred: impl Fn(&crate::genome::Transcript) -> bool,
) -> f64 {
    let mut last = 0.0_f64;
    let mut mass = 0.0_f64;
    for (p, &c) in prepared.iter().zip(cdf) {
        if pred(&p.tx) {
            mass += c - last;
        }
        last = c;
    }
    mass
}

/// Expected `H1` fraction of molecules drawn from transcripts matching `pred`.
fn h1_fraction(
    prepared: &[PreparedTx],
    cdf: &[f64],
    pred: impl Fn(&crate::genome::Transcript) -> bool,
) -> Option<f64> {
    let (mut total, mut carrier, mut last_cdf) = (0.0_f64, 0.0_f64, 0.0_f64);
    for (p, &c) in prepared.iter().zip(cdf) {
        let step = c - last_cdf;
        last_cdf = c;
        if pred(&p.tx) {
            total += step;
            carrier += step * p.hap_prob_h1;
        }
    }
    (total > 0.0).then(|| carrier / total)
}

/// Complete event / `DoG` truth with observed per-transcript and per-gene haplotype counts.
pub(crate) fn finalize_events(
    outcome: &EventOutcome,
    tx_hap: &HashMap<String, (usize, usize)>,
    gene_hap: &HashMap<String, (usize, usize)>,
) -> (Vec<EventTruth>, Vec<DogTruth>) {
    let get = |m: &HashMap<String, (usize, usize)>, k: &str| m.get(k).copied().unwrap_or((0, 0));
    let events = outcome
        .truth
        .iter()
        .map(|row| {
            let gene_mols = get(gene_hap, &row.gene_id);
            let obs_mols = if row.event_tx_ids.is_empty() {
                gene_mols
            } else {
                row.event_tx_ids.iter().fold((0, 0), |acc, t| {
                    let c = get(tx_hap, t);
                    (acc.0 + c.0, acc.1 + c.1)
                })
            };
            EventTruth {
                obs_mols,
                gene_mols,
                ..row.clone()
            }
        })
        .collect();
    let dog = outcome
        .dog
        .iter()
        .map(|d| DogTruth {
            molecules: get(tx_hap, &d.tx_id),
            ..d.clone()
        })
        .collect();
    (events, dog)
}

/// Merge causal event variants into the germline set (causal variants win any overlap).
#[must_use]
pub fn merge_causal_variants(
    mut variants: Vec<PhasedVariant>,
    causal: &[PhasedVariant],
) -> Vec<PhasedVariant> {
    if causal.is_empty() {
        return variants;
    }
    variants.retain(|v| {
        !causal.iter().any(|c| {
            c.chrom == v.chrom
                && c.pos_0b < v.pos_0b + v.ref_len()
                && v.pos_0b < c.pos_0b + c.ref_len()
        })
    });
    variants.extend_from_slice(causal);
    variants.sort_by(|a, b| a.chrom.cmp(&b.chrom).then(a.pos_0b.cmp(&b.pos_0b)));
    variants
}

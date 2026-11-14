//! Opt-in locus contamination and fragment hot spots (`[[loci]]` in the `--libprep` table), `sr` only.
//!
//! - `share`: that fraction of the library's molecules are unspliced genomic fragments of the locus
//!   `[start, end)` (residual rRNA at rDNA-like loci; read on the `+` strand).
//! - `theta`: the fragments of molecules in the locus (its own and those of every transcript overlapping
//!   it) are draws from a Dirichlet process with concentration `theta` and the uniform fragment law as
//!   base measure, so a few hot-spot fragments recur and positional duplicate sets emerge at highly
//!   covered loci; `n` molecules then hold `E[K] = theta ln(1 + n / theta)` distinct fragments
//!   (Ewens 1972 Theor Popul Biol 3:87; Antoniak 1974 Ann Stat 2:1152). The process is realised by
//!   truncated stick-breaking weights (Sethuraman 1994 Stat Sinica 4:639); the left-over mass draws a
//!   fresh fragment. `theta` is split among the locus' transcripts in proportion to their expected
//!   molecules, which keeps the locus-level law.
//! - `loci_share_sdlog`: per-sample log-normal factor on every `share` (`exp(sd z)`, `z` from the
//!   sample id), the between-library spread of contamination.

use std::collections::HashMap;

use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
use serde::{Deserialize, Serialize};

use crate::config::{SimConfig, SimError, derive_rng_seed};
use crate::engine::RunPlan;
use crate::genome::{Exon, ReferenceData, SpliceEventKind, Strand, Transcript};
use crate::library::draw_frag_len;
use crate::molecules::SampledMolecule;
use crate::read_gen::PreparedTx;

/// One `[[loci]]` row (0-based half-open interval).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Locus {
    /// Reference sequence name.
    pub chrom: String,
    /// 0-based start.
    pub start: usize,
    /// 0-based exclusive end.
    pub end: usize,
    /// Library share of genomic fragments from the locus (`0` = none).
    #[serde(default)]
    pub share: f64,
    /// Dirichlet-process concentration of the locus' fragments (`0` = uniform, no hot spots).
    #[serde(default)]
    pub theta: f64,
}

/// Stick-breaking stops once the left-over mass is below this (it draws fresh fragments).
const STICK_TAIL: f64 = 1e-3;
/// A sample's summed locus shares are capped here (`loci_share_sdlog` can push them up).
const MAX_SHARE: f64 = 0.95;
/// At most this many hot spots per transcript.
const MAX_STICKS: usize = 1 << 22;

/// Check the `[[loci]]` rows (called from [`crate::libprep::LibPrep::validate`]).
pub(crate) fn validate(loci: &[Locus], share_sdlog: f64) -> Result<(), String> {
    let ok = |l: &Locus| {
        l.start < l.end && (0.0..1.0).contains(&l.share) && (0.0..f64::INFINITY).contains(&l.theta)
    };
    if !loci.iter().all(ok) || !(0.0..f64::INFINITY).contains(&share_sdlog) {
        return Err(String::from(
            "loci need start < end, share in [0, 1), theta >= 0; loci_share_sdlog >= 0",
        ));
    }
    if loci.iter().map(|l| l.share).sum::<f64>() >= 1.0 {
        return Err(String::from("loci shares must sum to < 1"));
    }
    Ok(())
}

/// Per-sample locus state of a [`RunPlan`].
#[derive(Debug, Clone, Default)]
pub struct LociPlan {
    /// Contamination pseudo-transcripts (sampling indices `prepared.len()..`), then their locus index.
    ptx: Vec<(PreparedTx, usize)>,
    /// Hot-spot stick-breaking CDF per sampling index.
    sticks: HashMap<usize, Vec<f64>>,
}

impl LociPlan {
    /// One unspliced pseudo-transcript per locus with a share; such a locus must start on a reference
    /// sequence (a preset fitted on another genome fails here, not mid-run) and is clipped to its end.
    pub fn new(cfg: &SimConfig, reference: &ReferenceData) -> Result<Self, SimError> {
        let mut ptx = Vec::new();
        for (i, l) in cfg
            .libprep
            .loci
            .iter()
            .enumerate()
            .filter(|(_, l)| l.share > 0.0)
        {
            let len = reference.chrom_seq(&l.chrom).map_or(0, <[u8]>::len);
            if l.start >= len {
                return Err(SimError::InvalidInput(format!(
                    "libprep locus {}:{}-{} is not on the reference",
                    l.chrom, l.start, l.end
                )));
            }
            let end = l.end.min(len); // 1-kb fitted windows may run past a contig end (chrM)
            ptx.push((locus_tx(&Locus { end, ..l.clone() }), i));
        }
        Ok(Self {
            ptx,
            sticks: HashMap::new(),
        })
    }

    /// Copy for a forked plan (hot spots are rebuilt by its `set_expression`).
    #[must_use]
    pub fn fork(&self) -> Self {
        Self {
            ptx: self.ptx.clone(),
            sticks: HashMap::new(),
        }
    }

    /// Append the locus shares to the transcript `cdf` (transcripts keep `1 - sum share`), then build
    /// each hot-spot table from the expected molecules.
    pub(crate) fn apply(&mut self, cfg: &SimConfig, prepared: &[PreparedTx], cdf: &mut Vec<f64>) {
        let loci = &cfg.libprep.loci;
        if loci.is_empty() {
            return;
        }
        let scale =
            crate::libprep::sample_exponent(cfg, "loci_share", cfg.libprep.loci_share_sdlog);
        let shares: Vec<f64> = self
            .ptx
            .iter()
            .map(|&(_, i)| loci[i].share * scale)
            .collect();
        let sum: f64 = shares.iter().sum();
        let fit = if sum > MAX_SHARE {
            MAX_SHARE / sum
        } else {
            1.0
        };
        let mut acc = 1.0 - sum * fit;
        for c in cdf.iter_mut() {
            *c *= acc;
        }
        for s in shares {
            acc += s * fit;
            cdf.push(acc.min(1.0));
        }
        if let (Some(last), false) = (cdf.last_mut(), self.ptx.is_empty()) {
            *last = 1.0;
        }
        self.sticks = self.hot_spots(cfg, prepared, cdf);
    }

    fn hot_spots(
        &self,
        cfg: &SimConfig,
        prepared: &[PreparedTx],
        cdf: &[f64],
    ) -> HashMap<usize, Vec<f64>> {
        let at = |i: usize| cdf.get(i).copied().unwrap_or(0.0);
        let mass = |i: usize| at(i) - i.checked_sub(1).map_or(0.0, at);
        let mut out = HashMap::new();
        for (li, l) in cfg
            .libprep
            .loci
            .iter()
            .enumerate()
            .filter(|(_, l)| l.theta > 0.0)
        {
            let own = self.ptx.iter().enumerate().filter(|(_, p)| p.1 == li);
            let members: Vec<(usize, &str)> = prepared
                .iter()
                .enumerate()
                .filter(|(_, p)| overlaps(&p.tx, l))
                .map(|(i, p)| (i, p.tx.tx_id.as_str()))
                .chain(own.map(|(j, p)| (prepared.len() + j, p.0.tx.tx_id.as_str())))
                .collect();
            let total: f64 = members.iter().map(|&(i, _)| mass(i)).sum();
            for (i, id) in members.into_iter().filter(|&(i, _)| mass(i) > 0.0) {
                out.insert(i, stick_cdf(cfg, id, l.theta * mass(i) / total));
            }
        }
        out
    }

    /// Hot spot of `mol` (`None` = a fresh fragment): a pure function of its origin read, so a PCR
    /// duplicate keeps its original's. Nascent pre-mRNA of a transcript has no hot spot.
    #[must_use]
    pub fn hotspot(
        &self,
        cfg: &SimConfig,
        mol: &SampledMolecule,
        n_prepared: usize,
    ) -> Option<u32> {
        let cdf = self.sticks.get(&mol.tx_idx)?;
        if mol.is_pre_mrna && mol.tx_idx < n_prepared {
            return None;
        }
        let src = crate::libprep::rng_source(cfg, mol) as u64;
        let mut rng = ChaCha8Rng::from_seed(derive_rng_seed(
            cfg.seed,
            "locus_hotspot",
            &cfg.sample_id,
            src,
        ));
        let u: f64 = rng.gen_range(0.0..1.0);
        let k = cdf.partition_point(|&c| c <= u);
        u32::try_from(k).ok().filter(|_| k < cdf.len())
    }
}

fn overlaps(tx: &Transcript, l: &Locus) -> bool {
    let (s, e) = (
        tx.exons.first().map_or(0, |x| x.start_0b),
        tx.exons.last().map_or(0, |x| x.end_0b),
    );
    tx.chrom == l.chrom && s < l.end && l.start < e
}

fn locus_tx(l: &Locus) -> PreparedTx {
    let id = format!("locus_{}_{}_{}", l.chrom, l.start, l.end);
    PreparedTx {
        tx: Transcript {
            tx_id: id.clone(),
            gene_id: id,
            chrom: l.chrom.clone(),
            strand: Strand::Plus,
            exons: vec![Exon {
                start_0b: l.start,
                end_0b: l.end,
            }],
            event_kind: SpliceEventKind::Contamination,
            baseline_psi: 1.0,
            psi_h1: 1.0,
            psi_h2: 1.0,
            nmd_survival: 1.0,
            hap_survival: (1.0, 1.0),
            is_annotated: false,
        },
        hap_prob_h1: 0.5,
        phase_set: 0,
        gc_frac: 0.5,
        dog_decay_len: None,
    }
}

/// Cumulative stick-breaking weights `w_k = v_k prod_{j<k} (1 - v_j)`, `v ~ Beta(1, theta)`, seeded by
/// the transcript (hot spots are shared by the samples of a cohort).
fn stick_cdf(cfg: &SimConfig, tx_id: &str, theta: f64) -> Vec<f64> {
    let mut rng = ChaCha8Rng::from_seed(derive_rng_seed(cfg.seed, "locus_sticks", tx_id, 0));
    let (mut rest, mut out) = (1.0_f64, Vec::new());
    while rest > STICK_TAIL && out.len() < MAX_STICKS {
        let u: f64 = rng.gen_range(f64::MIN_POSITIVE..1.0);
        rest *= u.powf(1.0 / theta); // 1 - v, v ~ Beta(1, theta)
        out.push(1.0 - rest);
    }
    out
}

/// Fragment `(start, len)` of hot spot `k` on a trace of `trace_len` bases (seeded by the transcript).
pub(crate) fn hotspot_fragment(
    cfg: &SimConfig,
    tx_id: &str,
    trace_len: usize,
    k: u32,
) -> (usize, usize) {
    let mut rng = ChaCha8Rng::from_seed(derive_rng_seed(
        cfg.seed,
        "locus_fragment",
        tx_id,
        u64::from(k),
    ));
    let len = draw_frag_len(&mut rng, cfg, trace_len);
    (rng.gen_range(0..=trace_len.saturating_sub(len)), len)
}

impl RunPlan {
    /// Prepared transcript of sampling index `idx` (contamination loci follow the transcripts).
    pub(crate) fn ptx(&self, idx: usize) -> &PreparedTx {
        let n = self.prepared.len();
        idx.checked_sub(n)
            .and_then(|j| self.loci.ptx.get(j))
            .map_or(&self.prepared[idx.min(n.saturating_sub(1))], |p| &p.0)
    }

    /// `mol` with its hot spot set.
    pub(crate) fn with_hotspot(
        &self,
        cfg: &SimConfig,
        mut mol: SampledMolecule,
    ) -> SampledMolecule {
        mol.hotspot = self.loci.hotspot(cfg, &mol, self.prepared.len());
        mol
    }
}

#[cfg(test)]
#[path = "loci_tests.rs"]
mod tests;

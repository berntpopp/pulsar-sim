//! Opt-in short-read library-prep artefacts (`[libprep]`, `--libprep <toml>`): random-hexamer
//! priming start bias (Hansen et al. 2010, PMID 20395217), a fragment GC curve (alpine, Love et
//! al. 2016, PMID 27669167), branching-process PCR duplicates and UMIs. All unset = no-op.

use std::ops::Range;

use rand::Rng;
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;
use serde::{Deserialize, Serialize};

use crate::config::{ReadMode, SimConfig, SimError, derive_rng_seed};
use crate::haplotype::TxBase;
use crate::library::draw_frag_len;
use crate::math::{sample_std_normal, usize_to_f64};
use crate::trace_window::TraceView;

/// Where an `sr` read carries its observed UMI.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "kebab-case")]
pub enum UmiLocation {
    /// Appended to the read name as `_<UMI>` (`umi_tools extract` style), in FASTQ, BAM and truth.
    #[default]
    Name,
    /// FASTQ header comment `RX:Z:<UMI>` (read name unchanged).
    Comment,
}

/// Library-prep model; the default (everything empty / zero) changes no output byte.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
#[serde(deny_unknown_fields, default)]
pub struct LibPrep {
    /// R1 read-start weights per position (`[A, C, G, T]`, observed / background composition).
    pub start_bias_r1: Vec<[f64; 4]>,
    /// R2 read-start weights per position (paired-end only).
    pub start_bias_r2: Vec<[f64; 4]>,
    /// Fragment-GC weights at evenly spaced GC fractions `0..=1`, linearly interpolated.
    pub frag_gc_curve: Vec<f64>,
    /// SD of the per-sample log exponent `a` in `w(gc)^a` (`a = exp(sd z)`, `z` from the sample id).
    pub frag_gc_sample_sd: f64,
    /// PCR cycles of the branching-process duplicate model (`0` = off).
    pub pcr_cycles: u32,
    /// Per-cycle probability that a molecule is copied.
    pub pcr_efficiency: f64,
    /// Unique template molecules entering PCR (library complexity).
    pub pcr_library_size: f64,
    /// Concentration `c` of the per-molecule efficiency `Beta(c mu, c (1 - mu))` (`0` = one efficiency).
    #[serde(skip_serializing_if = "is_zero")]
    pub pcr_efficiency_concentration: f64,
    /// SD of the per-sample log exponent on the read-start weights (`w^exp(sd z)`, `z` from the sample id).
    #[serde(skip_serializing_if = "is_zero")]
    pub start_bias_sample_sd: f64,
    /// UMI length in bases (`0` = no UMIs).
    pub umi_len: usize,
    /// Per-base UMI substitution rate of each read.
    pub umi_error_rate: f64,
    /// Read name suffix or FASTQ comment.
    pub umi_location: UmiLocation,
    /// Contamination loci and fragment hot spots (`[[loci]]`, [`crate::loci`]).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub loci: Vec<crate::loci::Locus>,
    /// Log SD of the per-sample factor on every locus share.
    #[serde(skip_serializing_if = "is_zero")]
    pub loci_share_sdlog: f64,
}

/// Keys added after H20 stay out of saved configs while unset (config sidecars unchanged).
#[expect(
    clippy::trivially_copy_pass_by_ref,
    reason = "serde skip_serializing_if signature"
)]
fn is_zero(v: &f64) -> bool {
    *v == 0.0
}

/// Candidate fragments drawn per molecule for importance resampling of start / GC bias.
const BIAS_CANDIDATES: usize = 32;
/// Read indices per PCR family block; a family never spans blocks.
const FAMILY_BLOCK: usize = 1024;
/// Molecules simulated to tabulate the amplified copy-number distribution.
const PCR_MC_MOLECULES: usize = 4096;
/// Cycles simulated copy by copy; later cycles scale the copy number by `1 + efficiency`.
const PCR_EXACT_CYCLES: u32 = 10;

impl LibPrep {
    /// True when every key is unset.
    #[must_use]
    pub fn is_off(&self) -> bool {
        *self == Self::default()
    }

    /// Parse a `[libprep]`-style TOML table (bare keys).
    pub fn from_toml_str(raw: &str) -> Result<Self, SimError> {
        toml::from_str(raw).map_err(|e| SimError::Serialization(e.to_string()))
    }

    /// True when fragment placement is resampled (start bias or GC curve).
    #[must_use]
    pub fn biases_fragments(&self) -> bool {
        !(self.start_bias_r1.is_empty()
            && self.start_bias_r2.is_empty()
            && self.frag_gc_curve.is_empty())
    }

    /// Validate ranges; UMIs and fragment biases are `sr`-only.
    pub fn validate(&self, cfg: &SimConfig) -> Result<(), SimError> {
        let bad = |m: &str| Err(SimError::InvalidInput(format!("libprep: {m}")));
        let weights = self
            .start_bias_r1
            .iter()
            .chain(&self.start_bias_r2)
            .flatten();
        if weights
            .chain(&self.frag_gc_curve)
            .any(|w| !w.is_finite() || *w < 0.0)
        {
            return bad("bias weights must be finite and >= 0");
        }
        let sds = [
            self.frag_gc_sample_sd,
            self.start_bias_sample_sd,
            self.pcr_efficiency_concentration,
        ];
        if self.frag_gc_curve.len() == 1 || sds.iter().any(|v| !v.is_finite() || *v < 0.0) {
            return bad(
                "frag_gc_curve needs >= 2 points; sample SDs and efficiency concentration >= 0",
            );
        }
        if self.pcr_cycles > 0 {
            let ok = (0.0..=1.0).contains(&self.pcr_efficiency) && self.pcr_library_size >= 1.0;
            if !ok || self.pcr_cycles > 40 || cfg.pcr_dup_rate > 0.0 {
                return bad(
                    "pcr_cycles needs efficiency in [0, 1], library size >= 1, cycles <= 40 and pcr_dup_rate = 0",
                );
            }
        }
        if !(0.0..=1.0).contains(&self.umi_error_rate) || self.umi_len > 64 {
            return bad("umi_error_rate must be in [0, 1] and umi_len <= 64");
        }
        crate::loci::validate(&self.loci, self.loci_share_sdlog).or_else(|m| bad(&m))?;
        let sr_only = self.umi_len > 0 || self.biases_fragments() || !self.loci.is_empty();
        if sr_only && cfg.read_mode != ReadMode::Sr {
            return bad("UMIs, fragment biases and loci need --mode sr");
        }
        Ok(())
    }
}

/// PCR family layout: which read index each read copies (its own index for an original).
#[derive(Debug, Clone, Default)]
pub struct PcrFamilies {
    /// CDF of the read-family size `k >= 1` (empty = branching model off).
    size_cdf: Vec<f64>,
}

impl PcrFamilies {
    /// Tabulate the family-size law: copies `N` after the branching process (Galton-Watson, one
    /// Bernoulli(efficiency) copy per molecule per cycle), reads `k ~ Poisson(N R / (L E[N]))`,
    /// conditioned on `k >= 1` (a molecule never read is not in the data).
    #[must_use]
    pub fn new(cfg: &SimConfig) -> Self {
        let lp = &cfg.libprep;
        if lp.pcr_cycles == 0 {
            return Self::default();
        }
        let mut rng =
            ChaCha8Rng::from_seed(derive_rng_seed(cfg.seed, "pcr_copies", &cfg.sample_id, 0));
        let copies: Vec<f64> = (0..PCR_MC_MOLECULES)
            .map(|_| molecule_copies(&mut rng, lp))
            .collect();
        let mean_copies = if lp.pcr_efficiency_concentration > 0.0 {
            copies.iter().sum::<f64>() / usize_to_f64(copies.len())
        } else {
            (1.0 + lp.pcr_efficiency).powi(i32::try_from(lp.pcr_cycles).unwrap_or(0))
        };
        let lambda = usize_to_f64(cfg.read_count) / (lp.pcr_library_size * mean_copies);
        Self {
            size_cdf: family_size_cdf(&copies, lambda),
        }
    }

    /// Origin read index of every read in `range` (PCR duplicates copy their family's first read).
    #[must_use]
    pub fn origins(&self, cfg: &SimConfig, range: Range<usize>) -> Vec<usize> {
        if self.size_cdf.is_empty() {
            return range.map(|i| legacy_origin(cfg, i)).collect();
        }
        let mut out = Vec::with_capacity(range.len());
        let mut block = range.start.div_euclid(FAMILY_BLOCK);
        while out.len() < range.len() {
            let layout = self.block_layout(cfg, block);
            let base = block * FAMILY_BLOCK;
            let lo = range.start.max(base) - base;
            let hi = range.end.min(base + FAMILY_BLOCK) - base;
            out.extend(layout[lo..hi].iter().map(|&o| base + o));
            block += 1;
        }
        out
    }

    /// Offsets (within the block) of each read's family start.
    fn block_layout(&self, cfg: &SimConfig, block: usize) -> Vec<usize> {
        let mut rng = ChaCha8Rng::from_seed(derive_rng_seed(
            cfg.seed,
            "pcr_family",
            &cfg.sample_id,
            block as u64,
        ));
        let mut layout = Vec::with_capacity(FAMILY_BLOCK);
        while layout.len() < FAMILY_BLOCK {
            let u: f64 = rng.gen_range(0.0..1.0);
            let k = self.size_cdf.partition_point(|&c| c <= u) + 1;
            let start = layout.len();
            layout.extend(std::iter::repeat_n(start, k.min(FAMILY_BLOCK - start)));
        }
        layout
    }
}

/// Copies of one template after `pcr_cycles`: its efficiency (fixed, or Beta-distributed per molecule:
/// Best et al. 2015, Kebschull & Zador 2015), one Bernoulli copy per molecule per cycle for the first
/// `PCR_EXACT_CYCLES`, then growth by `1 + e` per cycle.
fn molecule_copies(rng: &mut ChaCha8Rng, lp: &LibPrep) -> f64 {
    let (mu, c) = (lp.pcr_efficiency, lp.pcr_efficiency_concentration);
    let eff = if c > 0.0 {
        crate::math::sample_beta(rng, c * mu, c * (1.0 - mu))
    } else {
        mu
    };
    let exact = lp.pcr_cycles.min(PCR_EXACT_CYCLES);
    let n = (0..exact).fold(1usize, |n, _| {
        n + (0..n).filter(|_| rng.gen_bool(eff)).count()
    });
    usize_to_f64(n) * (1.0 + eff).powi(i32::try_from(lp.pcr_cycles - exact).unwrap_or(0))
}

/// Zero-truncated Poisson-mixture CDF over family sizes `1..=FAMILY_BLOCK`.
fn family_size_cdf(copies: &[f64], lambda: f64) -> Vec<f64> {
    let mut pmf = vec![0.0; FAMILY_BLOCK];
    for &n in copies {
        let mu = (lambda * n).max(f64::MIN_POSITIVE);
        let mut log_p = -mu; // log Poisson(0; mu)
        for (k, slot) in pmf.iter_mut().enumerate() {
            log_p += mu.ln() - usize_to_f64(k + 1).ln();
            *slot += log_p.exp();
        }
    }
    let total: f64 = pmf.iter().sum();
    let mut acc = 0.0;
    pmf.iter()
        .map(|p| {
            acc += if total > 0.0 { p / total } else { 0.0 };
            acc
        })
        .collect()
}

/// `pcr_dup_rate` model: a read is a duplicate with that probability; it copies the nearest
/// preceding non-duplicate read.
fn legacy_origin(cfg: &SimConfig, idx: usize) -> usize {
    if cfg.pcr_dup_rate <= 0.0 {
        return idx;
    }
    let is_dup = |i: usize| {
        let mut rng = ChaCha8Rng::from_seed(derive_rng_seed(
            cfg.seed,
            "pcr_dup_legacy",
            &cfg.sample_id,
            i as u64,
        ));
        rng.gen_bool(cfg.pcr_dup_rate.clamp(0.0, 1.0))
    };
    let mut j = idx;
    while j > 0 && is_dup(j) {
        j -= 1;
    }
    j
}

/// `sr` read name of read `mol_idx`, with the read UMI appended in `name` mode.
#[must_use]
pub fn sr_qname(cfg: &SimConfig, mol_idx: usize, umi_read: Option<&str>) -> String {
    let base = format!("{}:R{:06}", cfg.sample_id, mol_idx + 1);
    match umi_read {
        Some(u) if cfg.libprep.umi_location == UmiLocation::Name => format!("{base}_{u}"),
        _ => base,
    }
}

/// Read index whose stream draws this read's molecule and fragment: an `sr` PCR duplicate replays
/// its original's (long-read duplicates keep their own, as before).
#[must_use]
pub fn rng_source(cfg: &SimConfig, mol: &crate::molecules::SampledMolecule) -> usize {
    if cfg.read_mode == ReadMode::Sr {
        mol.origin_idx
    } else {
        mol.mol_idx
    }
}

/// Sequencing randomness of a PCR duplicate (its fragment replays the original's stream).
#[must_use]
pub fn dup_seq_rng(cfg: &SimConfig, mol_idx: usize) -> ChaCha8Rng {
    ChaCha8Rng::from_seed(derive_rng_seed(
        cfg.seed,
        "pcr_dup_seq",
        &cfg.sample_id,
        mol_idx as u64,
    ))
}

/// `(true UMI of the family, UMI as read)` for read `mol_idx` of family `origin`.
#[must_use]
pub fn read_umi(cfg: &SimConfig, origin: usize, mol_idx: usize) -> Option<(String, String)> {
    let lp = &cfg.libprep;
    if lp.umi_len == 0 {
        return None;
    }
    let mut fam = ChaCha8Rng::from_seed(derive_rng_seed(
        cfg.seed,
        "umi",
        &cfg.sample_id,
        origin as u64,
    ));
    let truth: Vec<u8> = (0..lp.umi_len)
        .map(|_| b"ACGT"[fam.gen_range(0..4)])
        .collect();
    let mut err = ChaCha8Rng::from_seed(derive_rng_seed(
        cfg.seed,
        "umi_err",
        &cfg.sample_id,
        mol_idx as u64,
    ));
    let read: Vec<u8> = truth
        .iter()
        .map(|&b| {
            if lp.umi_error_rate > 0.0 && err.gen_bool(lp.umi_error_rate) {
                // A substitution to one of the three other bases.
                let others: Vec<u8> = b"ACGT".iter().copied().filter(|&o| o != b).collect();
                others[err.gen_range(0..3)]
            } else {
                b
            }
        })
        .collect();
    Some((
        String::from_utf8_lossy(&truth).into_owned(),
        String::from_utf8_lossy(&read).into_owned(),
    ))
}

/// Pick one fragment `(start, len)` from `BIAS_CANDIDATES` draws with probability proportional to
/// the read-start x fragment-GC weight (sampling-importance-resampling). `first` is the unbiased
/// draw; `r1_left` says which fragment end R1 reads from.
pub(crate) fn resample_fragment<R: Rng + ?Sized, T: TraceView + ?Sized>(
    rng: &mut R,
    cfg: &SimConfig,
    trace: &T,
    first: (usize, usize),
    r1_left: bool,
) -> (usize, usize) {
    let n = trace.trace_len();
    let mut cands = vec![first];
    for _ in 1..BIAS_CANDIDATES {
        let len = draw_frag_len(rng, cfg, n);
        cands.push((rng.gen_range(0..=n - len), len));
    }
    let lo = cands.iter().map(|c| c.0).min().unwrap_or(0);
    let hi = cands.iter().map(|c| c.0 + c.1).max().unwrap_or(0);
    let window = trace.bases(lo..hi);
    let lp = &cfg.libprep;
    let exps = (
        sample_exponent(cfg, "gc_curve", lp.frag_gc_sample_sd),
        sample_exponent(cfg, "start_bias", lp.start_bias_sample_sd),
    );
    let weights: Vec<f64> = cands
        .iter()
        .map(|&(s, l)| fragment_weight(cfg, &window[s - lo..s - lo + l], r1_left, exps))
        .collect();
    let total: f64 = weights.iter().sum();
    if !(total.is_finite() && total > 0.0) {
        return first;
    }
    let mut u = rng.gen_range(0.0..total);
    for (c, w) in cands.iter().zip(&weights) {
        if u < *w {
            return *c;
        }
        u -= w;
    }
    first
}

/// `exps` = per-sample exponents `(GC curve, read-start weights)`.
fn fragment_weight(cfg: &SimConfig, frag: &[TxBase], r1_left: bool, exps: (f64, f64)) -> f64 {
    let (gc_exp, start_exp) = exps;
    let lp = &cfg.libprep;
    let left = |prof: &[[f64; 4]]| start_weight(prof, frag.iter().map(|t| t.base));
    let right = |prof: &[[f64; 4]]| {
        start_weight(
            prof,
            frag.iter()
                .rev()
                .map(|t| crate::library::complement(t.base)),
        )
    };
    let (r1, r2) = if r1_left {
        (left(&lp.start_bias_r1), right(&lp.start_bias_r2))
    } else {
        (right(&lp.start_bias_r1), left(&lp.start_bias_r2))
    };
    let r2 = if cfg.paired { r2 } else { 1.0 };
    let start = if lp.start_bias_sample_sd > 0.0 {
        (r1 * r2).powf(start_exp)
    } else {
        r1 * r2
    };
    start * gc_weight(&lp.frag_gc_curve, frag).powf(gc_exp)
}

/// Product of per-position weights over the read's first bases (non-ACGT bases weigh 1).
fn start_weight(prof: &[[f64; 4]], read: impl Iterator<Item = u8>) -> f64 {
    prof.iter()
        .zip(read)
        .map(|(w, b)| match b.to_ascii_uppercase() {
            b'A' => w[0],
            b'C' => w[1],
            b'G' => w[2],
            b'T' => w[3],
            _ => 1.0,
        })
        .product()
}

fn gc_weight(curve: &[f64], frag: &[TxBase]) -> f64 {
    if curve.len() < 2 || frag.is_empty() {
        return 1.0;
    }
    let gc = frag
        .iter()
        .filter(|t| matches!(t.base, b'G' | b'C' | b'g' | b'c'))
        .count();
    let x = usize_to_f64(gc) / usize_to_f64(frag.len()) * usize_to_f64(curve.len() - 1);
    let i = crate::math::f64_to_usize(x.floor()).min(curve.len() - 2);
    let t = x - usize_to_f64(i);
    curve[i] * (1.0 - t) + curve[i + 1] * t
}

/// Per-sample exponent `exp(sd z)` (`1` when `sd` is 0); `z` from `(seed, stage, sample_id)`.
pub(crate) fn sample_exponent(cfg: &SimConfig, stage: &str, sd: f64) -> f64 {
    if sd <= 0.0 {
        return 1.0;
    }
    let mut rng = ChaCha8Rng::from_seed(derive_rng_seed(cfg.seed, stage, &cfg.sample_id, 0));
    (sd * sample_std_normal(&mut rng)).exp()
}

#[cfg(test)]
#[path = "libprep_tests.rs"]
mod tests;

//! Per-cycle base-quality model: a latent Gaussian first-order Markov (AR(1)) chain over cycles,
//! mapped through a platform's fitted marginal quality quantiles (Gaussian copula).
//!
//! `z_t = offset(cycle / len) + sqrt(read_var) * u_read + w_t`, `w_t = lag1 * w_{t-1} + innovation`,
//! `Q_t = F^{-1}(Phi(z_t))`. Because `F^{-1}` is monotone, `Q_t` given `Q_{t-1}` and the cycle is a
//! first-order Markov chain over quality values whose marginal matches the fitted dataset.
//! `sr` uses one marginal per cycle anchor instead (`Q_t = F_t^{-1}(Phi(z_t))`, no offset).

use std::sync::OnceLock;

use rand::Rng;

use crate::config::{DrnaChemistry, HifiQualityBins, ReadMode, SimConfig};
use crate::math::{f64_to_usize, sample_std_normal, usize_to_f64};

/// Fitted quality profile (21 marginal quantiles at `QUANTILE_GRID`, 21 latent cycle offsets at `k/20`).
#[derive(Debug, Clone, Copy)]
pub(crate) struct QualityProfile {
    quantiles: [u8; 21],
    offset: [f64; 21],
    read_var: f64,
    lag1: f64,
}

/// `sr` profile: one marginal quantile table per cycle anchor `k/20` (rows) with the same latent
/// AR(1) copula. Illumina calibration tables are per cycle, so the marginal changes shape along
/// the read (`HiSeq` cycles 1-3 top out at Q34, later ones at Q41, the last ones carry Q2 tails),
/// which a location offset on one shared marginal cannot represent (H4d).
#[derive(Debug, Clone, Copy)]
pub(crate) struct CycleProfile {
    quantiles: [[u8; 21]; 21],
    read_var: f64,
    lag1: f64,
}

// Fitted on the first 4000 R1 reads of each of four Geuvadis HiSeq 2000 2x75 runs, equal weight
// (`ERR188383`, `ERR188428`, `ERR188454`, `ERR204916`; `scripts/cluster/h4d_sr.py quality`).
const ILLUMINA_R1: CycleProfile = CycleProfile {
    quantiles: [
        [
            2, 2, 2, 2, 2, 2, 16, 25, 27, 30, 30, 31, 31, 31, 31, 34, 34, 34, 34, 34, 34,
        ],
        [
            2, 2, 2, 10, 10, 16, 16, 23, 28, 30, 31, 32, 34, 35, 35, 37, 37, 37, 37, 37, 37,
        ],
        [
            2, 10, 15, 17, 17, 26, 29, 30, 32, 33, 35, 35, 37, 37, 37, 37, 39, 39, 39, 39, 39,
        ],
        [
            2, 2, 2, 2, 10, 17, 23, 27, 31, 33, 35, 35, 37, 39, 39, 39, 39, 39, 39, 39, 39,
        ],
        [
            2, 10, 11, 17, 23, 26, 29, 31, 32, 33, 36, 37, 38, 40, 40, 41, 41, 41, 41, 41, 41,
        ],
        [
            2, 10, 11, 17, 22, 26, 29, 31, 32, 34, 36, 37, 38, 40, 40, 41, 41, 41, 41, 41, 41,
        ],
        [
            2, 8, 10, 10, 17, 23, 27, 29, 31, 33, 35, 37, 38, 39, 40, 40, 41, 41, 41, 41, 41,
        ],
        [
            2, 6, 8, 10, 16, 24, 27, 30, 31, 33, 35, 36, 38, 39, 40, 40, 41, 41, 41, 41, 41,
        ],
        [
            2, 2, 8, 9, 15, 23, 26, 29, 31, 33, 35, 36, 38, 39, 40, 40, 41, 41, 41, 41, 41,
        ],
        [
            2, 2, 2, 8, 9, 19, 25, 27, 30, 32, 34, 36, 38, 39, 40, 40, 41, 41, 41, 41, 41,
        ],
        [
            2, 2, 2, 2, 2, 14, 23, 25, 30, 31, 34, 35, 37, 38, 40, 40, 40, 41, 41, 41, 41,
        ],
        [
            2, 2, 2, 2, 8, 15, 21, 24, 28, 30, 33, 34, 37, 38, 39, 40, 40, 41, 41, 41, 41,
        ],
        [
            2, 2, 2, 2, 8, 15, 23, 26, 29, 31, 33, 35, 37, 38, 39, 40, 40, 41, 41, 41, 41,
        ],
        [
            2, 2, 2, 2, 7, 13, 22, 25, 28, 30, 33, 34, 36, 38, 39, 40, 40, 41, 41, 41, 41,
        ],
        [
            2, 2, 2, 2, 2, 12, 22, 25, 28, 30, 33, 34, 36, 37, 38, 40, 40, 41, 41, 41, 41,
        ],
        [
            2, 2, 2, 2, 2, 8, 20, 24, 28, 29, 32, 34, 35, 37, 38, 39, 40, 41, 41, 41, 41,
        ],
        [
            2, 2, 2, 2, 2, 7, 18, 23, 26, 28, 31, 33, 35, 36, 37, 38, 40, 40, 41, 41, 41,
        ],
        [
            2, 2, 2, 2, 2, 2, 15, 22, 26, 28, 31, 32, 34, 35, 36, 38, 39, 40, 41, 41, 41,
        ],
        [
            2, 2, 2, 2, 2, 2, 12, 20, 25, 27, 30, 32, 34, 35, 35, 36, 38, 39, 40, 41, 41,
        ],
        [
            2, 2, 2, 2, 2, 2, 7, 18, 24, 26, 29, 31, 33, 34, 35, 35, 37, 38, 40, 41, 41,
        ],
        [
            2, 2, 2, 2, 2, 2, 6, 15, 22, 26, 29, 30, 33, 34, 35, 35, 36, 37, 39, 40, 41,
        ],
    ],
    read_var: 0.515,
    lag1: 0.486,
};

// The R2 mates of the same reads.
const ILLUMINA_R2: CycleProfile = CycleProfile {
    quantiles: [
        [
            2, 10, 10, 10, 16, 23, 26, 26, 28, 30, 31, 31, 31, 31, 33, 34, 34, 34, 34, 34, 34,
        ],
        [
            2, 8, 10, 10, 16, 23, 26, 28, 30, 31, 31, 33, 34, 35, 36, 37, 37, 37, 37, 37, 37,
        ],
        [
            2, 8, 10, 10, 17, 23, 27, 30, 32, 33, 35, 35, 37, 37, 37, 37, 39, 39, 39, 39, 39,
        ],
        [
            2, 8, 10, 10, 17, 23, 27, 29, 32, 33, 35, 35, 37, 39, 39, 39, 39, 39, 39, 39, 39,
        ],
        [
            2, 8, 10, 10, 16, 22, 27, 29, 32, 33, 35, 37, 38, 39, 40, 41, 41, 41, 41, 41, 41,
        ],
        [
            2, 2, 8, 10, 11, 19, 26, 27, 31, 33, 35, 37, 38, 39, 40, 41, 41, 41, 41, 41, 41,
        ],
        [
            2, 2, 8, 9, 10, 18, 25, 27, 31, 32, 35, 36, 38, 39, 40, 40, 41, 41, 41, 41, 41,
        ],
        [
            2, 2, 6, 8, 10, 18, 25, 27, 30, 32, 35, 36, 38, 39, 40, 40, 41, 41, 41, 41, 41,
        ],
        [
            2, 2, 2, 8, 9, 17, 24, 27, 30, 32, 34, 36, 38, 39, 40, 40, 41, 41, 41, 41, 41,
        ],
        [
            2, 2, 2, 6, 9, 16, 24, 26, 30, 31, 34, 36, 38, 39, 40, 40, 41, 41, 41, 41, 41,
        ],
        [
            2, 2, 2, 2, 8, 15, 23, 25, 29, 31, 33, 35, 38, 38, 40, 40, 41, 41, 41, 41, 41,
        ],
        [
            2, 2, 2, 2, 7, 12, 21, 24, 28, 30, 33, 35, 37, 38, 39, 40, 40, 41, 41, 41, 41,
        ],
        [
            2, 2, 2, 2, 2, 9, 20, 24, 27, 30, 33, 34, 37, 38, 39, 40, 40, 41, 41, 41, 41,
        ],
        [
            2, 2, 2, 2, 2, 9, 19, 23, 27, 30, 32, 34, 36, 38, 39, 40, 40, 41, 41, 41, 41,
        ],
        [
            2, 2, 2, 2, 2, 8, 18, 22, 26, 28, 31, 33, 35, 37, 38, 39, 40, 40, 41, 41, 41,
        ],
        [
            2, 2, 2, 2, 2, 7, 18, 22, 26, 28, 31, 33, 35, 37, 38, 39, 40, 41, 41, 41, 41,
        ],
        [
            2, 2, 2, 2, 2, 5, 17, 22, 26, 28, 31, 33, 35, 36, 37, 39, 40, 41, 41, 41, 41,
        ],
        [
            2, 2, 2, 2, 2, 2, 14, 21, 26, 28, 31, 33, 35, 35, 36, 38, 39, 40, 41, 41, 41,
        ],
        [
            2, 2, 2, 2, 2, 2, 10, 20, 25, 28, 31, 32, 34, 35, 35, 37, 38, 39, 41, 41, 41,
        ],
        [
            2, 2, 2, 2, 2, 2, 7, 18, 24, 26, 30, 31, 34, 35, 35, 36, 37, 39, 40, 41, 41,
        ],
        [
            2, 2, 2, 2, 2, 2, 2, 15, 23, 26, 29, 31, 33, 34, 35, 35, 36, 37, 39, 40, 41,
        ],
    ],
    read_var: 0.55,
    lag1: 0.459,
};

// Fitted on SG-NEx `K562_directRNA_replicate6.bam` (RNA002 chemistry, 567 primary reads).
const ONT_DRNA_RNA002: QualityProfile = QualityProfile {
    quantiles: [
        1, 1, 1, 1, 2, 2, 2, 3, 3, 4, 5, 6, 9, 12, 16, 19, 22, 25, 30, 33, 62,
    ],
    offset: [
        -0.057, 0.095, 0.116, 0.087, 0.094, 0.085, 0.101, 0.107, 0.091, 0.065, 0.081, 0.101, 0.051,
        0.015, 0.043, 0.035, -0.009, -0.083, -0.182, -0.436, -0.754,
    ],
    read_var: 0.082,
    lag1: 0.633,
};

// Fitted on ONT open data `UHRR_HG002_2026.06` `HG002_RNA004_PolyA_1` (RNA004, Dorado HAC;
// 5000 primary reads of the minimap2 fit half, `scripts/cluster/fit_platform.py`).
const ONT_DRNA_RNA004: QualityProfile = QualityProfile {
    quantiles: [
        1, 1, 2, 3, 4, 5, 7, 9, 12, 15, 19, 21, 24, 25, 27, 28, 29, 30, 32, 34, 50,
    ],
    offset: [
        -0.475, -0.216, -0.126, -0.069, -0.041, -0.014, 0.015, 0.022, 0.041, 0.045, 0.051, 0.072,
        0.08, 0.1, 0.088, 0.088, 0.112, 0.104, 0.096, 0.04, -0.499,
    ],
    read_var: 0.156,
    lag1: 0.828,
};

// Fitted on the H13 training run SG-NEx `SGNex_Hct116_cDNA_replicate1_run6` (R9.4.1 PCR cDNA; 5000
// primary reads, `fit_platform.py`); replaces the v0.1 `K562_directcDNA_replicate4` fit. H13 gap 4:
// held-out HepG2 `quality_r1` 0.131 / 0.191 -> 0.067 / 0.119, last-cycle 0.212 / 0.302 -> 0.141 / 0.149.
const ONT_CDNA: QualityProfile = QualityProfile {
    quantiles: [
        1, 1, 2, 2, 2, 3, 3, 4, 4, 5, 6, 7, 10, 13, 16, 20, 23, 26, 29, 31, 90,
    ],
    offset: [
        -0.866, -0.5, 0.034, 0.083, 0.062, 0.047, 0.045, 0.054, 0.052, 0.05, 0.048, 0.053, 0.066,
        0.058, 0.067, 0.076, 0.075, 0.074, 0.055, 0.05, -0.198,
    ],
    read_var: 0.164,
    lag1: 0.854,
};

// Fitted on PacBio Kinnex full-length RNA, Revio HG002 `2-FLNC/flnc.bam` (Revio-binned
// Q3..Q50; 5000 primary reads of the minimap2 fit half, `scripts/cluster/fit_platform.py`).
const HIFI_Q50: QualityProfile = QualityProfile {
    quantiles: [
        3, 3, 3, 10, 10, 17, 17, 22, 27, 35, 35, 40, 40, 40, 40, 40, 50, 50, 50, 50, 50,
    ],
    offset: [
        -0.063, -0.047, -0.036, -0.031, -0.027, -0.028, -0.028, -0.028, -0.027, -0.027, -0.026,
        -0.029, -0.027, -0.028, -0.027, -0.027, -0.025, -0.026, -0.026, -0.026, -0.024,
    ],
    read_var: 0.442,
    lag1: -0.057,
};

// Fitted on the pooled Q40-binned Kinnex Revio runs, SCRI heart control `flnc.bam` + UHRR
// `flnc-1.bam` (5000 primary reads each, `scripts/cluster/h4b_loo.sh`). H4b leave-one-out: a
// held-out Q40 run is 0.03 `D_KS` from a profile fitted on the other one, the HG002 Q50 fit 0.36.
const HIFI_Q40: QualityProfile = QualityProfile {
    quantiles: [
        3, 3, 3, 10, 10, 17, 17, 22, 27, 35, 35, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40,
    ],
    offset: [
        -0.098, -0.086, -0.08, -0.074, -0.072, -0.073, -0.072, -0.072, -0.069, -0.07, -0.071,
        -0.071, -0.071, -0.071, -0.071, -0.071, -0.072, -0.073, -0.073, -0.071, -0.069,
    ],
    read_var: 0.268,
    lag1: -0.009,
};

/// Tail-dense probability grid of the marginal quantile tables (keeps low-Q mass calibrated).
const QUANTILE_GRID: [f64; 21] = [
    0.0, 0.001, 0.0025, 0.005, 0.01, 0.02, 0.035, 0.05, 0.075, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6,
    0.7, 0.8, 0.9, 0.95, 1.0,
];

/// A platform's marginal: one shared table plus cycle offsets, or one table per cycle anchor.
#[derive(Clone, Copy)]
enum Profile {
    Shared(&'static QualityProfile),
    PerCycle(&'static CycleProfile),
}

impl Profile {
    /// `(read_var, lag1)` of the latent copula.
    const fn copula(self) -> (f64, f64) {
        match self {
            Self::Shared(p) => (p.read_var, p.lag1),
            Self::PerCycle(p) => (p.read_var, p.lag1),
        }
    }

    /// Phred score at relative cycle position `rel` for latent residual `z` (read effect + AR term).
    fn phred(self, rel: f64, z: f64) -> u8 {
        match self {
            Self::Shared(p) => quantile_phred(
                &p.quantiles,
                std_normal_cdf(interp_offset(&p.offset, rel) + z),
            ),
            Self::PerCycle(p) => {
                let row = f64_to_usize((rel.clamp(0.0, 1.0) * 20.0).round()).min(20);
                quantile_phred(&p.quantiles[row], std_normal_cdf(z))
            }
        }
    }
}

const fn profile_for(cfg: &SimConfig, mate2: bool) -> Profile {
    match (cfg.read_mode, mate2) {
        (ReadMode::Sr, false) => Profile::PerCycle(&ILLUMINA_R1),
        (ReadMode::Sr, true) => Profile::PerCycle(&ILLUMINA_R2),
        (ReadMode::OntDrna, _) => Profile::Shared(match cfg.drna_chemistry {
            DrnaChemistry::Rna002 => &ONT_DRNA_RNA002,
            DrnaChemistry::Rna004 => &ONT_DRNA_RNA004,
        }),
        (ReadMode::OntCdna, _) => Profile::Shared(&ONT_CDNA),
        (ReadMode::Hifi, _) => Profile::Shared(match cfg.hifi_quality_bins {
            HifiQualityBins::RevioQ40 => &HIFI_Q40,
            HifiQualityBins::RevioQ50 => &HIFI_Q50,
        }),
    }
}

/// Standard normal CDF via the Abramowitz-Stegun 7.1.26 `erf` approximation (`|err| < 1.5e-7`).
fn std_normal_cdf(z: f64) -> f64 {
    let x = z.abs() / std::f64::consts::SQRT_2;
    let t = 1.0 / (1.0 + 0.327_591_1 * x);
    let poly = t
        * (0.254_829_592
            + t * (-0.284_496_736
                + t * (1.421_413_741 + t * (-1.453_152_027 + t * 1.061_405_429))));
    let erf = 1.0 - poly * (-x * x).exp();
    f64::midpoint(1.0, if z >= 0.0 { erf } else { -erf })
}

fn interp_offset(offset: &[f64; 21], rel: f64) -> f64 {
    let pos = rel.clamp(0.0, 1.0) * 20.0;
    let idx = f64_to_usize(pos).min(19);
    let frac = pos - usize_to_f64(idx);
    offset[idx] * (1.0 - frac) + offset[idx + 1] * frac
}

fn quantile_phred(quantiles: &[u8; 21], u: f64) -> u8 {
    let u = u.clamp(0.0, 1.0);
    let idx = QUANTILE_GRID.partition_point(|&g| g <= u).clamp(1, 20) - 1;
    let frac = (u - QUANTILE_GRID[idx]) / (QUANTILE_GRID[idx + 1] - QUANTILE_GRID[idx]);
    let q = f64::from(quantiles[idx]) * (1.0 - frac) + f64::from(quantiles[idx + 1]) * frac;
    u8::try_from(f64_to_usize(q.round()).min(93)).unwrap_or(93)
}

/// Illumina `RTA3` (`NovaSeq`) 4-level binning to `Q2/Q12/Q23/Q37`.
const fn rta3_bin(q: u8) -> u8 {
    match q {
        0..=2 => 2,
        3..=17 => 12,
        18..=29 => 23,
        _ => 37,
    }
}

/// `PacBio` Revio quality bins observed in the Kinnex FLNC fit data (`fit_platform.py`).
const REVIO_BINS: [u8; 8] = [3, 10, 17, 22, 27, 35, 40, 50];

/// Snap a Phred score to the nearest Revio bin of `regime` (ties go to the lower bin).
fn revio_bin(q: u8, regime: HifiQualityBins) -> u8 {
    let top = usize::from(regime == HifiQualityBins::RevioQ50);
    REVIO_BINS[..7 + top]
        .iter()
        .copied()
        .min_by_key(|&b| (b.abs_diff(q), b))
        .unwrap_or(q)
}

/// Sample a Phred+33 quality track of `len` cycles in sequencing order.
pub(crate) fn sample_quality_track<R: Rng + ?Sized>(
    rng: &mut R,
    cfg: &SimConfig,
    mate2: bool,
    len: usize,
) -> Vec<u8> {
    let p = profile_for(cfg, mate2);
    let (read_var, lag1) = p.copula();
    let binned = cfg.quality_binning && cfg.read_mode == ReadMode::Sr;
    let read_effect = read_var.sqrt() * sample_std_normal(rng);
    let within_sd = (1.0 - read_var).max(0.0).sqrt();
    let innov_sd = within_sd * (1.0 - lag1 * lag1).max(0.0).sqrt();
    let mut w = within_sd * sample_std_normal(rng);
    let denom = usize_to_f64(len.saturating_sub(1).max(1));
    (0..len)
        .map(|cycle| {
            if cycle > 0 {
                w = lag1 * w + innov_sd * sample_std_normal(rng);
            }
            let q = p.phred(usize_to_f64(cycle) / denom, read_effect + w);
            let q = match cfg.read_mode {
                ReadMode::Sr if binned => rta3_bin(q),
                ReadMode::Hifi => revio_bin(q, cfg.hifi_quality_bins),
                _ => q,
            };
            q + 33
        })
        .collect()
}

/// Base-call error probability `10^(-Q/10)` of a Phred+33 quality byte.
#[must_use]
pub fn phred_error_prob(qual_ascii: u8) -> f64 {
    static LUT: OnceLock<[f64; 256]> = OnceLock::new();
    let table = LUT.get_or_init(|| {
        std::array::from_fn(|b| {
            let q = u8::try_from(b.saturating_sub(33)).unwrap_or(222);
            10f64.powf(-f64::from(q) / 10.0)
        })
    });
    table[usize::from(qual_ascii)]
}

/// Trapezoidal mean of `min(10^(-Q/10), 0.5)` over a platform's marginal quantile table.
fn marginal_mean_err(quantiles: &[u8; 21]) -> f64 {
    let mut sum = 0.0;
    for i in 0..20 {
        let width = QUANTILE_GRID[i + 1] - QUANTILE_GRID[i];
        let e0 = phred_error_prob(quantiles[i].saturating_add(33)).min(0.5);
        let e1 = phred_error_prob(quantiles[i + 1].saturating_add(33)).min(0.5);
        sum += width * f64::midpoint(e0, e1);
    }
    sum.max(1e-6)
}

/// Mean-one per-base error multiplier `P(err | Q) / E[P(err | Q)]` for long-read QUAL coupling.
///
/// Strictly decreasing in `qual_ascii` across `Q >= 3` (`Q<10 > Q10-14 > Q15-19 > Q>=20`) while
/// preserving the platform's marginal error rate. Returns `1.0` for `sr` (which uses `sr_sub_prob`).
pub(crate) fn qual_error_weight(cfg: &SimConfig, qual_ascii: u8) -> f64 {
    match profile_for(cfg, false) {
        Profile::Shared(p) => {
            let p_q = phred_error_prob(qual_ascii).min(0.5);
            p_q / marginal_mean_err(&p.quantiles)
        }
        Profile::PerCycle(_) => 1.0,
    }
}

/// Depress emitted Phred+33 quality of a base flanking (or inserted at) a homopolymer indel.
///
/// Drops `10..=18` Phred points with homopolymer run length (`hp_run_len >= 2`), floored at `Q3`
/// without ever raising an already-lower quality byte.
pub(crate) fn depress_hp_flank_qual(qual_ascii: u8, hp_run_len: usize) -> u8 {
    let q = qual_ascii.saturating_sub(33);
    let drop_q = u8::try_from(6 + hp_run_len.clamp(2, 6) * 2).unwrap_or(18);
    let depressed = q.saturating_sub(drop_q).max(3).min(q);
    depressed + 33
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;

    #[test]
    fn normal_cdf_matches_known_values() {
        assert!((std_normal_cdf(0.0) - 0.5).abs() < 1e-7);
        assert!((std_normal_cdf(1.96) - 0.975).abs() < 1e-3);
        assert!((std_normal_cdf(-1.0) - 0.158_655).abs() < 1e-4);
    }

    #[test]
    fn quality_track_is_autocorrelated_and_binnable() {
        let mut rng = ChaCha8Rng::seed_from_u64(7);
        let mut cfg = SimConfig::for_mode(ReadMode::Sr);
        let track = sample_quality_track(&mut rng, &cfg, false, 75);
        assert_eq!(track.len(), 75);
        assert!(track.iter().all(|&q| (35..=74).contains(&q)));
        cfg.quality_binning = true;
        let binned = sample_quality_track(&mut rng, &cfg, true, 250);
        assert!(binned.iter().all(|q| [35, 45, 56, 70].contains(q)));
        assert!((phred_error_prob(b'+') - 0.1).abs() < 1e-12);
    }

    #[test]
    fn cdna_quality_matches_the_training_run_median() {
        let cfg = SimConfig::for_mode(ReadMode::OntCdna);
        let mut rng = ChaCha8Rng::seed_from_u64(3);
        let mut q: Vec<u8> = (0..200)
            .flat_map(|_| sample_quality_track(&mut rng, &cfg, false, 500))
            .map(|b| b - 33)
            .collect();
        q.sort_unstable();
        let median = q[q.len().div_euclid(2)];
        assert!(
            (13..=19).contains(&median),
            "median Q{median}, Hct116 training run Q16"
        );
    }

    #[test]
    fn drna_chemistry_selects_quality_profile() {
        let mean_q = |chem| {
            let mut cfg = SimConfig::for_mode(ReadMode::OntDrna);
            cfg.set_drna_chemistry(chem);
            let mut rng = ChaCha8Rng::seed_from_u64(11);
            let qs: Vec<f64> = (0..200)
                .flat_map(|_| sample_quality_track(&mut rng, &cfg, false, 500))
                .map(|q| f64::from(q - 33))
                .collect();
            qs.iter().sum::<f64>() / usize_to_f64(qs.len())
        };
        // RNA004 HAC (median Q27) is markedly better than RNA002 (median Q16).
        assert!(mean_q(DrnaChemistry::Rna004) > mean_q(DrnaChemistry::Rna002) + 5.0);
    }

    #[test]
    fn hifi_qualities_land_on_revio_bins_of_the_chosen_regime() {
        let top_q = |regime| {
            let mut cfg = SimConfig::for_mode(ReadMode::Hifi);
            cfg.hifi_quality_bins = regime;
            let mut rng = ChaCha8Rng::seed_from_u64(3);
            let track = sample_quality_track(&mut rng, &cfg, false, 20_000);
            assert!(track.iter().all(|q| REVIO_BINS.contains(&(q - 33))));
            track.iter().map(|q| q - 33).max().unwrap_or(0)
        };
        assert_eq!(
            SimConfig::for_mode(ReadMode::Hifi).hifi_quality_bins,
            HifiQualityBins::RevioQ40
        );
        assert_eq!(top_q(HifiQualityBins::RevioQ40), 40);
        assert_eq!(top_q(HifiQualityBins::RevioQ50), 50);
        assert_eq!(revio_bin(37, HifiQualityBins::RevioQ50), 35);
        assert_eq!(revio_bin(45, HifiQualityBins::RevioQ50), 40);
        assert_eq!(revio_bin(50, HifiQualityBins::RevioQ40), 40);
        assert!(HifiQualityBins::parse_str("revio-q50").is_ok());
        assert!(HifiQualityBins::parse_str("q50").is_err());
    }

    #[test]
    fn qual_error_weight_is_strictly_monotone_and_flank_depression_lowers_q() {
        let cfg = SimConfig::for_mode(ReadMode::OntDrna);
        let weights: Vec<f64> = [5u8, 12, 17, 25]
            .into_iter()
            .map(|q| qual_error_weight(&cfg, q + 33))
            .collect();
        assert!(weights.windows(2).all(|w| w[0] > w[1]), "{weights:?}");
        assert!(depress_hp_flank_qual(27 + 33, 5) < 27 + 33);
        assert_eq!(depress_hp_flank_qual(2 + 33, 6), 2 + 33);
    }
}

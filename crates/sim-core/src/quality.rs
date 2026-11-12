//! Per-cycle base-quality model: a latent Gaussian first-order Markov (AR(1)) chain over cycles,
//! mapped through a platform's fitted marginal quality quantiles (Gaussian copula).
//!
//! `z_t = offset(cycle / len) + sqrt(read_var) * u_read + w_t`, `w_t = lag1 * w_{t-1} + innovation`,
//! `Q_t = F^{-1}(Phi(z_t))`. Because `F^{-1}` is monotone, `Q_t` given `Q_{t-1}` and the cycle is a
//! first-order Markov chain over quality values whose marginal matches the fitted dataset.

use rand::Rng;

use crate::cigar::ReadBaseStep;
use crate::config::{DrnaChemistry, HifiQualityBins, ReadMode, SimConfig};
use crate::math::{f64_to_usize, sample_std_normal, usize_to_f64};

/// Fitted quality profile (21 marginal quantiles at `QUANTILE_GRID`, 21 latent cycle offsets at `k/20`,
/// optional latent offsets at absolute distance `0..EDGE` from the read start and end).
#[derive(Debug, Clone, Copy)]
pub(crate) struct QualityProfile {
    quantiles: [u8; 21],
    offset: [f64; 21],
    read_var: f64,
    lag1: f64,
    edge: Option<&'static [[f64; EDGE]; 2]>,
}

/// Absolute head/tail cycles with their own latent offset (RNA004 3'/5' end effects reach ~35 nt).
const EDGE: usize = 40;

// Fitted on `ERR188383.Aligned.out.bam` (Geuvadis, HiSeq 2000 2x75, STAR; 4000 primary R1 reads).
const ILLUMINA_R1: QualityProfile = QualityProfile {
    quantiles: [
        2, 2, 7, 9, 15, 20, 25, 27, 30, 31, 33, 34, 35, 37, 38, 39, 40, 41, 41, 41, 41,
    ],
    offset: [
        -1.057, -0.574, -0.188, -0.246, 0.411, 0.528, 0.501, 0.463, 0.409, 0.334, 0.245, 0.172,
        0.069, -0.113, -0.076, -0.023, -0.135, -0.284, -0.418, -0.592, -0.685,
    ],
    read_var: 0.348,
    lag1: 0.519,
    edge: None,
};

// Fitted on `ERR188383.Aligned.out.bam` R2 mates (4000 primary reads).
const ILLUMINA_R2: QualityProfile = QualityProfile {
    quantiles: [
        2, 7, 8, 9, 15, 21, 25, 27, 30, 31, 33, 34, 35, 37, 38, 39, 40, 41, 41, 41, 41,
    ],
    offset: [
        -1.081, -0.584, -0.244, -0.074, 0.478, 0.464, 0.44, 0.405, 0.366, 0.316, 0.255, 0.181,
        0.111, 0.019, -0.095, -0.13, -0.182, -0.289, -0.396, -0.569, -0.657,
    ],
    read_var: 0.376,
    lag1: 0.506,
    edge: None,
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
    edge: None,
};

// Fitted on the pooled same-lab ONT open data `UHRR_HG002_2026.06` RNA004 Dorado HAC runs
// (`HG002_RNA004_PolyA_1` fit half, `HG002_RNA004_PolyA_2`, `UHRR_RNA004_PolyA_1`; 5000 primary
// reads each, `scripts/cluster/h4c_loo.sh`). Relative offsets come from interior cycles only;
// `RNA004_EDGE` holds the absolute 5'/3' end effects (H4c `C2`).
const ONT_DRNA_RNA004: QualityProfile = QualityProfile {
    quantiles: [
        1, 1, 2, 3, 4, 6, 7, 9, 12, 15, 19, 21, 24, 25, 27, 28, 29, 31, 32, 34, 50,
    ],
    offset: [
        -0.227, -0.197, -0.123, -0.068, -0.031, -0.003, 0.023, 0.025, 0.035, 0.051, 0.059, 0.069,
        0.086, 0.097, 0.096, 0.103, 0.112, 0.102, 0.097, 0.073, 0.099,
    ],
    read_var: 0.135,
    lag1: 0.826,
    edge: Some(&RNA004_EDGE),
};

/// RNA004 latent offsets at absolute distance `0..EDGE` from the read start (`[0]`) and end (`[1]`),
/// sequencing-file orientation; the end includes the soft-clipped 3' adapter/poly(A) remnant.
const RNA004_EDGE: [[f64; EDGE]; 2] = [
    [
        -1.986, -1.52, -1.073, -0.78, -0.601, -0.499, -0.429, -0.371, -0.331, -0.292, -0.266,
        -0.24, -0.214, -0.204, -0.194, -0.187, -0.188, -0.188, -0.197, -0.201, -0.198, -0.193,
        -0.185, -0.177, -0.171, -0.166, -0.167, -0.163, -0.158, -0.162, -0.166, -0.164, -0.172,
        -0.177, -0.183, -0.182, -0.176, -0.17, -0.162, -0.16,
    ],
    [
        -1.771, -1.744, -1.791, -1.786, -1.745, -1.812, -1.77, -1.62, -1.41, -1.209, -1.076,
        -1.015, -1.009, -1.032, -1.052, -1.054, -1.032, -0.981, -0.91, -0.822, -0.707, -0.582,
        -0.462, -0.352, -0.263, -0.201, -0.144, -0.105, -0.068, -0.032, -0.009, 0.017, 0.046, 0.07,
        0.097, 0.114, 0.12, 0.134, 0.127, 0.12,
    ],
];

// Fitted on SG-NEx `K562_directcDNA_replicate4.bam` (1015 primary reads).
const ONT_CDNA: QualityProfile = QualityProfile {
    quantiles: [
        1, 1, 1, 1, 1, 1, 1, 2, 3, 3, 4, 6, 8, 10, 12, 15, 17, 21, 25, 27, 30,
    ],
    offset: [
        -0.162, 0.173, 0.164, 0.154, 0.149, 0.153, 0.135, 0.127, 0.11, 0.09, 0.095, 0.099, 0.044,
        -0.049, -0.119, -0.154, -0.19, -0.216, -0.216, -0.191, -0.434,
    ],
    read_var: 0.075,
    lag1: 0.682,
    edge: None,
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
    edge: None,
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
    edge: None,
};

/// Tail-dense probability grid of the marginal quantile tables (keeps low-Q mass calibrated).
const QUANTILE_GRID: [f64; 21] = [
    0.0, 0.001, 0.0025, 0.005, 0.01, 0.02, 0.035, 0.05, 0.075, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6,
    0.7, 0.8, 0.9, 0.95, 1.0,
];

const fn profile_for(cfg: &SimConfig, mate2: bool) -> &'static QualityProfile {
    match (cfg.read_mode, mate2) {
        (ReadMode::Sr, false) => &ILLUMINA_R1,
        (ReadMode::Sr, true) => &ILLUMINA_R2,
        (ReadMode::OntDrna, _) => match cfg.drna_chemistry {
            DrnaChemistry::Rna002 => &ONT_DRNA_RNA002,
            DrnaChemistry::Rna004 => &ONT_DRNA_RNA004,
        },
        (ReadMode::OntCdna, _) => &ONT_CDNA,
        (ReadMode::Hifi, _) => match cfg.hifi_quality_bins {
            HifiQualityBins::RevioQ40 => &HIFI_Q40,
            HifiQualityBins::RevioQ50 => &HIFI_Q50,
        },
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
    let read_z = sample_std_normal(rng);
    sample_quality_track_from(rng, cfg, mate2, len, read_z)
}

/// Latent offset of the profile's absolute head/tail edges at `cycle` of a `len`-cycle read.
fn edge_offset(p: &QualityProfile, cycle: usize, len: usize) -> f64 {
    p.edge.map_or(0.0, |[head, tail]| {
        let from_end = len - 1 - cycle;
        head.get(cycle).copied().unwrap_or(0.0) + tail.get(from_end).copied().unwrap_or(0.0)
    })
}

/// [`sample_quality_track`] with a given standard-normal read effect `read_z`.
pub(crate) fn sample_quality_track_from<R: Rng + ?Sized>(
    rng: &mut R,
    cfg: &SimConfig,
    mate2: bool,
    len: usize,
    read_z: f64,
) -> Vec<u8> {
    let p = profile_for(cfg, mate2);
    let binned = cfg.quality_binning && cfg.read_mode == ReadMode::Sr;
    let read_effect = p.read_var.sqrt() * read_z;
    let within_sd = (1.0 - p.read_var).max(0.0).sqrt();
    let innov_sd = within_sd * (1.0 - p.lag1 * p.lag1).max(0.0).sqrt();
    let mut w = within_sd * sample_std_normal(rng);
    let denom = usize_to_f64(len.saturating_sub(1).max(1));
    (0..len)
        .map(|cycle| {
            if cycle > 0 {
                w = p.lag1 * w + innov_sd * sample_std_normal(rng);
            }
            let z = interp_offset(&p.offset, usize_to_f64(cycle) / denom)
                + edge_offset(p, cycle, len)
                + read_effect
                + w;
            let q = quantile_phred(&p.quantiles, std_normal_cdf(z));
            let q = match cfg.read_mode {
                ReadMode::Sr if binned => rta3_bin(q),
                ReadMode::Hifi => revio_bin(q, cfg.hifi_quality_bins),
                _ => q,
            };
            q + 33
        })
        .collect()
}

/// Overwrite the qualities of a whole genome-ordered read (soft clips included) with one track in
/// sequencing order (`reverse`: sequencing starts at the last step), so end effects land on the
/// emitted read ends.
pub(crate) fn requalify_read<R: Rng + ?Sized>(
    rng: &mut R,
    cfg: &SimConfig,
    steps: &mut [ReadBaseStep],
    reverse: bool,
    read_z: f64,
) {
    let mut track = sample_quality_track_from(rng, cfg, false, steps.len(), read_z);
    if reverse {
        track.reverse();
    }
    for (step, q) in steps.iter_mut().zip(track) {
        step.qual = q;
    }
}

/// Base-call error probability `10^(-Q/10)` of a Phred+33 quality byte.
#[must_use]
pub fn phred_error_prob(qual_ascii: u8) -> f64 {
    10f64.powf(-f64::from(qual_ascii.saturating_sub(33)) / 10.0)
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
    fn rna004_read_ends_carry_low_quality_in_sequencing_order() {
        let cfg = SimConfig::for_mode(ReadMode::OntDrna);
        let mut rng = ChaCha8Rng::seed_from_u64(5);
        let step = ReadBaseStep {
            ref_pos_0b: None,
            base: b'A',
            qual: b'!',
            is_soft_clip: false,
        };
        let (mut first, mut last, mut mid) = (0.0, 0.0, 0.0);
        for _ in 0..200 {
            let mut steps = vec![step; 1000];
            let z = sample_std_normal(&mut rng);
            requalify_read(&mut rng, &cfg, &mut steps, true, z);
            // reverse: sequencing starts at the last genome-ordered step
            first += f64::from(steps[999].qual - 33);
            last += f64::from(steps[0].qual - 33);
            mid += f64::from(steps[500].qual - 33);
        }
        assert!(mid > last + 200.0 * 8.0, "mid {mid} last {last}");
        assert!(mid > first + 200.0 * 8.0, "mid {mid} first {first}");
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
}

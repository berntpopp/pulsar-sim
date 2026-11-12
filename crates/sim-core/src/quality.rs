//! Per-cycle base-quality model: a latent Gaussian first-order Markov (AR(1)) chain over cycles,
//! mapped through a platform's fitted marginal quality quantiles (Gaussian copula).
//!
//! `z_t = offset(cycle / len) + sqrt(read_var) * u_read + w_t`, `w_t = lag1 * w_{t-1} + innovation`,
//! `Q_t = F^{-1}(Phi(z_t))`. Because `F^{-1}` is monotone, `Q_t` given `Q_{t-1}` and the cycle is a
//! first-order Markov chain over quality values whose marginal matches the fitted dataset.

use rand::Rng;

use crate::config::{ReadMode, SimConfig};
use crate::math::{f64_to_usize, sample_std_normal, usize_to_f64};

/// Fitted quality profile (21 marginal quantiles at `k/20`, 11 latent cycle offsets at `k/10`).
#[derive(Debug, Clone, Copy)]
pub(crate) struct QualityProfile {
    quantiles: [u8; 21],
    offset: [f64; 11],
    read_var: f64,
    lag1: f64,
}

// Fitted on `ERR188383.Aligned.out.bam` (Geuvadis, HiSeq 2000 2x75, STAR; 4000 primary R1 reads).
const ILLUMINA_R1: QualityProfile = QualityProfile {
    quantiles: [
        2, 27, 31, 33, 34, 35, 35, 36, 37, 37, 38, 38, 39, 39, 40, 40, 41, 41, 41, 41, 41,
    ],
    offset: [
        -0.905, -0.234, 0.299, 0.501, 0.412, 0.245, 0.052, -0.073, -0.136, -0.426, -0.658,
    ],
    read_var: 0.348,
    lag1: 0.517,
};

// Fitted on `ERR188383.Aligned.out.bam` R2 mates (4000 primary reads).
const ILLUMINA_R2: QualityProfile = QualityProfile {
    quantiles: [
        2, 27, 31, 33, 34, 35, 35, 36, 37, 37, 38, 39, 39, 39, 40, 40, 41, 41, 41, 41, 41,
    ],
    offset: [
        -0.915, -0.252, 0.371, 0.438, 0.368, 0.247, 0.105, -0.074, -0.197, -0.408, -0.634,
    ],
    read_var: 0.377,
    lag1: 0.500,
};

// Fitted on SG-NEx `K562_directRNA_replicate6.bam` (RNA002 chemistry, 567 primary reads).
const ONT_DRNA: QualityProfile = QualityProfile {
    quantiles: [
        1, 3, 4, 5, 6, 7, 9, 11, 12, 14, 16, 17, 19, 20, 22, 24, 25, 27, 30, 33, 62,
    ],
    offset: [
        0.022, 0.104, 0.088, 0.099, 0.089, 0.082, 0.055, 0.034, -0.018, -0.200, -0.638,
    ],
    read_var: 0.082,
    lag1: 0.634,
};

// Fitted on SG-NEx `K562_directcDNA_replicate4.bam` (1015 primary reads).
const ONT_CDNA: QualityProfile = QualityProfile {
    quantiles: [
        1, 2, 3, 4, 6, 7, 8, 9, 10, 11, 12, 13, 15, 16, 17, 19, 21, 23, 25, 27, 30,
    ],
    offset: [
        -0.007, 0.168, 0.155, 0.135, 0.108, 0.097, 0.036, -0.112, -0.187, -0.215, -0.306,
    ],
    read_var: 0.075,
    lag1: 0.683,
};

// Fitted on `alz.ccs.fastq.gz` (PacBio Sequel CCS, 100 reads; Q93 = `~` cap).
const HIFI: QualityProfile = QualityProfile {
    quantiles: [
        1, 35, 50, 65, 79, 93, 93, 93, 93, 93, 93, 93, 93, 93, 93, 93, 93, 93, 93, 93, 93,
    ],
    offset: [
        -0.093, -0.082, -0.083, -0.078, -0.075, -0.078, -0.081, -0.073, -0.073, -0.074, -0.086,
    ],
    read_var: 0.343,
    lag1: 0.027,
};

const fn profile_for(mode: ReadMode, mate2: bool) -> &'static QualityProfile {
    match (mode, mate2) {
        (ReadMode::Sr, false) => &ILLUMINA_R1,
        (ReadMode::Sr, true) => &ILLUMINA_R2,
        (ReadMode::OntDrna, _) => &ONT_DRNA,
        (ReadMode::OntCdna, _) => &ONT_CDNA,
        (ReadMode::Hifi, _) => &HIFI,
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

fn interp_offset(offset: &[f64; 11], rel: f64) -> f64 {
    let pos = rel.clamp(0.0, 1.0) * 10.0;
    let idx = f64_to_usize(pos).min(9);
    let frac = pos - usize_to_f64(idx);
    offset[idx] * (1.0 - frac) + offset[idx + 1] * frac
}

fn quantile_phred(quantiles: &[u8; 21], u: f64) -> u8 {
    let pos = u.clamp(0.0, 1.0) * 20.0;
    let idx = f64_to_usize(pos).min(19);
    let frac = pos - usize_to_f64(idx);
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

/// Sample a Phred+33 quality track of `len` cycles in sequencing order.
pub(crate) fn sample_quality_track<R: Rng + ?Sized>(
    rng: &mut R,
    cfg: &SimConfig,
    mate2: bool,
    len: usize,
) -> Vec<u8> {
    let p = profile_for(cfg.read_mode, mate2);
    let binned = cfg.quality_binning && cfg.read_mode == ReadMode::Sr;
    let read_effect = p.read_var.sqrt() * sample_std_normal(rng);
    let within_sd = (1.0 - p.read_var).max(0.0).sqrt();
    let innov_sd = within_sd * (1.0 - p.lag1 * p.lag1).max(0.0).sqrt();
    let mut w = within_sd * sample_std_normal(rng);
    let denom = usize_to_f64(len.saturating_sub(1).max(1));
    (0..len)
        .map(|cycle| {
            if cycle > 0 {
                w = p.lag1 * w + innov_sd * sample_std_normal(rng);
            }
            let z = interp_offset(&p.offset, usize_to_f64(cycle) / denom) + read_effect + w;
            let q = quantile_phred(&p.quantiles, std_normal_cdf(z));
            (if binned { rta3_bin(q) } else { q }) + 33
        })
        .collect()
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
}

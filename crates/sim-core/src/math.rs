//! Pure analytical probability distributions and realism/scoring metrics.

use std::cmp::Ordering;

use rand::Rng;

use crate::config::ReadMode;

/// Convert a bounded `usize` count or coordinate to `f64`.
#[must_use]
#[allow(
    clippy::cast_precision_loss,
    reason = "simulation counts and coordinates fit well within 53-bit f64 mantissa"
)]
pub const fn usize_to_f64(n: usize) -> f64 {
    n as f64
}

/// Convert a non-negative bounded `f64` to `usize` via saturating floor.
#[must_use]
#[allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "clamped non-negative simulation lengths and counts"
)]
pub fn f64_to_usize(x: f64) -> usize {
    if !x.is_finite() || x <= 0.0 {
        0
    } else {
        x.floor() as usize
    }
}

/// Sample a standard normal `N(0, 1)` variate via Box-Muller transform.
pub fn sample_std_normal<R: Rng + ?Sized>(rng: &mut R) -> f64 {
    let u1 = rng.gen_range(1e-12_f64..1.0_f64);
    let u2 = rng.gen_range(0.0_f64..std::f64::consts::TAU);
    (-2.0 * u1.ln()).sqrt() * u2.cos()
}

/// Sample a normal `N(mean, sd)` variate.
pub fn sample_normal<R: Rng + ?Sized>(rng: &mut R, mean: f64, sd: f64) -> f64 {
    mean + sd.max(0.0) * sample_std_normal(rng)
}

/// Sample a log-normal variate with log-space parameters `(mu_log, sigma_log)`.
pub fn sample_lognormal<R: Rng + ?Sized>(rng: &mut R, mu_log: f64, sigma_log: f64) -> f64 {
    sample_normal(rng, mu_log, sigma_log).exp()
}

/// Sample a `Gamma(shape, scale)` variate using Marsaglia and Tsang's method.
pub fn sample_gamma<R: Rng + ?Sized>(rng: &mut R, shape: f64, scale: f64) -> f64 {
    let alpha = shape.max(0.05);
    if alpha < 1.0 {
        let unif: f64 = rng.gen_range(1e-12_f64..1.0_f64);
        return sample_gamma(rng, alpha + 1.0, scale) * unif.powf(1.0 / alpha);
    }
    let delta = alpha - 1.0 / 3.0;
    let coeff = 1.0 / (9.0 * delta).sqrt();
    for _ in 0..64 {
        let norm_z = sample_std_normal(rng);
        let cube_v = (1.0 + coeff * norm_z).powi(3);
        if cube_v <= 0.0 {
            continue;
        }
        let unif: f64 = rng.gen_range(1e-12_f64..1.0_f64);
        if unif < 1.0 - 0.0331 * norm_z.powi(4)
            || unif.ln() < 0.5 * norm_z * norm_z + delta * (1.0 - cube_v + cube_v.ln())
        {
            return delta * cube_v * scale.max(1e-9);
        }
    }
    alpha * scale.max(1e-9)
}

/// Sample a `Beta(alpha, beta)` variate from two independent Gamma draws.
pub fn sample_beta<R: Rng + ?Sized>(rng: &mut R, alpha: f64, beta: f64) -> f64 {
    let x = sample_gamma(rng, alpha.max(0.05), 1.0);
    let y = sample_gamma(rng, beta.max(0.05), 1.0);
    let denom = x + y;
    if denom <= 0.0 {
        0.5
    } else {
        (x / denom).clamp(0.0, 1.0)
    }
}

/// Sample a Negative Binomial count with `mean` and dispersion `r` via Gamma-Poisson mixture.
pub fn sample_neg_binomial<R: Rng + ?Sized>(rng: &mut R, mean: f64, dispersion_r: f64) -> usize {
    let r = dispersion_r.max(0.5);
    let lambda = sample_gamma(rng, r, mean.max(0.1) / r);
    sample_poisson(rng, lambda)
}

/// Sample a Poisson variate with rate `lambda`.
pub fn sample_poisson<R: Rng + ?Sized>(rng: &mut R, lambda: f64) -> usize {
    if lambda <= 0.0 {
        return 0;
    }
    if lambda > 30.0 {
        let approx = sample_normal(rng, lambda, lambda.sqrt()).round();
        return f64_to_usize(approx);
    }
    let l = (-lambda).exp();
    let mut k = 0usize;
    let mut p = 1.0_f64;
    loop {
        k += 1;
        p *= rng.gen_range(1e-12_f64..1.0_f64);
        if p <= l || k > 5000 {
            return k - 1;
        }
    }
}

/// Sample a Beta-Binomial allele count for `n` trials with mean ratio `pi` and overdispersion `rho`.
pub fn sample_beta_binomial<R: Rng + ?Sized>(rng: &mut R, n: usize, pi: f64, rho: f64) -> usize {
    let p_clamped = pi.clamp(0.001, 0.999);
    let rho_clamped = rho.clamp(0.001, 0.25);
    let total_conc = (1.0 - rho_clamped) / rho_clamped;
    let alpha = p_clamped * total_conc;
    let beta = (1.0 - p_clamped) * total_conc;
    let theta = sample_beta(rng, alpha, beta);
    let mut hits = 0usize;
    for _ in 0..n {
        if rng.gen_bool(theta.clamp(0.0, 1.0)) {
            hits += 1;
        }
    }
    hits
}

/// Sample ONT direct RNA (`dRNA`) 3'->5' truncation fraction in `[0.0, 0.85]`.
///
/// Models a two-component mixture: 45% near-full-length transcripts (`Beta(1.2, 8.5)`)
/// and 55% 3'-anchored pore/degradation truncations (`Beta(2.2, 2.8)`).
pub fn sample_drna_truncation_fraction<R: Rng + ?Sized>(rng: &mut R) -> f64 {
    if rng.gen_bool(0.45) {
        sample_beta(rng, 1.2, 8.5).clamp(0.0, 0.85)
    } else {
        sample_beta(rng, 2.2, 2.8).clamp(0.0, 0.85)
    }
}

/// Sample poly(A) tail length (Gamma mixture with mean ~45 nt for mRNA).
pub fn sample_polya_len<R: Rng + ?Sized>(rng: &mut R) -> usize {
    f64_to_usize(sample_gamma(rng, 4.5, 8.0)).clamp(8, 120)
}

/// Sample an empirical short-indel length (`1..=4 bp`: 74%, 14%, 7%, 5%).
pub fn sample_empirical_indel_len<R: Rng + ?Sized>(rng: &mut R) -> usize {
    let roll: u8 = rng.gen_range(0..100);
    if roll < 74 {
        1
    } else if roll < 88 {
        2
    } else if roll < 95 {
        3
    } else {
        4
    }
}

/// Sample a Phred+33 ASCII quality byte (`'!'..='J'`) conditioned on `ReadMode` and cycle position.
pub fn sample_phred_ascii<R: Rng + ?Sized>(
    rng: &mut R,
    mode: ReadMode,
    pos: usize,
    len: usize,
) -> u8 {
    let rel = usize_to_f64(pos) / usize_to_f64(len.max(1));
    let q_float = match mode {
        ReadMode::Sr => sample_normal(rng, 35.5 - 3.5 * rel * rel, 2.2),
        ReadMode::OntDrna => sample_normal(rng, 18.5, 3.1),
        ReadMode::OntCdna => sample_normal(rng, 19.5, 3.0),
        ReadMode::Hifi => sample_normal(rng, 38.0, 1.5),
    };
    let q = u8::try_from(f64_to_usize(q_float.round()).clamp(8, 41)).unwrap_or(35);
    q + 33
}

/// Compute the two-sample Kolmogorov-Smirnov distance `D_KS = sup_x |F_sim(x) - F_real(x)|`.
#[must_use]
pub fn ks_two_sample(sim: &[f64], real: &[f64]) -> f64 {
    if sim.is_empty() || real.is_empty() {
        return 1.0;
    }
    let mut sim_sorted = sim.to_vec();
    let mut real_sorted = real.to_vec();
    sim_sorted.sort_by(f64::total_cmp);
    real_sorted.sort_by(f64::total_cmp);
    let (mut idx_a, mut idx_b, mut max_d) = (0usize, 0usize, 0.0_f64);
    let (len_a, len_b) = (
        usize_to_f64(sim_sorted.len()),
        usize_to_f64(real_sorted.len()),
    );
    while idx_a < sim_sorted.len() && idx_b < real_sorted.len() {
        let val = sim_sorted[idx_a].min(real_sorted[idx_b]);
        while idx_a < sim_sorted.len() && sim_sorted[idx_a].total_cmp(&val) != Ordering::Greater {
            idx_a += 1;
        }
        while idx_b < real_sorted.len() && real_sorted[idx_b].total_cmp(&val) != Ordering::Greater {
            idx_b += 1;
        }
        let diff = (usize_to_f64(idx_a) / len_a - usize_to_f64(idx_b) / len_b).abs();
        if diff > max_d {
            max_d = diff;
        }
    }
    max_d
}

/// Compute IQR-normalized 1-Wasserstein distance `W_1(sim, real) / IQR(real)`.
#[must_use]
pub fn wasserstein_iqr_norm(sim: &[f64], real: &[f64]) -> f64 {
    if sim.is_empty() || real.is_empty() {
        return 1.0;
    }
    let mut a = sim.to_vec();
    let mut b = real.to_vec();
    a.sort_by(f64::total_cmp);
    b.sort_by(f64::total_cmp);
    let steps = 200usize;
    let mut w1_sum = 0.0_f64;
    for k in 0..steps {
        let q = (usize_to_f64(k) + 0.5) / usize_to_f64(steps);
        let qa = quantile_sorted(&a, q);
        let qb = quantile_sorted(&b, q);
        w1_sum += (qa - qb).abs();
    }
    let w1 = w1_sum / usize_to_f64(steps);
    let iqr = (quantile_sorted(&b, 0.75) - quantile_sorted(&b, 0.25)).max(1e-6);
    w1 / iqr
}

fn quantile_sorted(sorted: &[f64], q: f64) -> f64 {
    if sorted.is_empty() {
        return 0.0;
    }
    let pos = q.clamp(0.0, 1.0) * usize_to_f64(sorted.len() - 1);
    let idx = f64_to_usize(pos).min(sorted.len() - 1);
    let frac = pos - usize_to_f64(idx);
    if idx + 1 < sorted.len() {
        sorted[idx] * (1.0 - frac) + sorted[idx + 1] * frac
    } else {
        sorted[idx]
    }
}

/// Compute base-2 Jensen-Shannon divergence `JSD(P || Q)` in bits between two discrete distributions.
#[must_use]
pub fn jsd_bits(p: &[f64], q: &[f64]) -> f64 {
    if p.len() != q.len() || p.is_empty() {
        return 1.0;
    }
    let sum_p = p.iter().copied().sum::<f64>().max(1e-12);
    let sum_q = q.iter().copied().sum::<f64>().max(1e-12);
    let mut jsd = 0.0_f64;
    for (&pi_raw, &qi_raw) in p.iter().zip(q.iter()) {
        let pi = (pi_raw / sum_p).max(0.0);
        let qi = (qi_raw / sum_q).max(0.0);
        let mi = f64::midpoint(pi, qi);
        if pi > 1e-15 && mi > 1e-15 {
            jsd += 0.5 * pi * (pi / mi).log2();
        }
        if qi > 1e-15 && mi > 1e-15 {
            jsd += 0.5 * qi * (qi / mi).log2();
        }
    }
    jsd.max(0.0)
}

/// Compute Spearman rank correlation `r` between equal-length slices `x` and `y`.
#[must_use]
pub fn spearman_rho(x: &[f64], y: &[f64]) -> f64 {
    if x.len() != y.len() || x.len() < 2 {
        return 0.0;
    }
    let rx = ranks(x);
    let ry = ranks(y);
    let n = usize_to_f64(x.len());
    let mean_x = rx.iter().sum::<f64>() / n;
    let mean_y = ry.iter().sum::<f64>() / n;
    let (mut cov, mut vx, mut vy) = (0.0, 0.0, 0.0);
    for (a, b) in rx.iter().zip(ry.iter()) {
        let dx = *a - mean_x;
        let dy = *b - mean_y;
        cov += dx * dy;
        vx += dx * dx;
        vy += dy * dy;
    }
    let denom = (vx * vy).sqrt();
    if denom <= 1e-12 {
        if (vx - vy).abs() <= 1e-12 && (x[0] - y[0]).abs() <= 1e-6 {
            1.0
        } else {
            0.0
        }
    } else {
        (cov / denom).clamp(-1.0, 1.0)
    }
}

fn ranks(vals: &[f64]) -> Vec<f64> {
    let mut indexed: Vec<(usize, f64)> = vals.iter().copied().enumerate().collect();
    indexed.sort_by(|a, b| a.1.total_cmp(&b.1));
    let mut out = vec![0.0; vals.len()];
    let mut i = 0usize;
    while i < indexed.len() {
        let mut j = i + 1;
        while j < indexed.len() && (indexed[j].1 - indexed[i].1).abs() <= 1e-12 {
            j += 1;
        }
        let avg_rank = f64::midpoint(usize_to_f64(i + 1), usize_to_f64(j));
        for &(orig_idx, _) in &indexed[i..j] {
            out[orig_idx] = avg_rank;
        }
        i = j;
    }
    out
}

/// Compute Area Under the Precision-Recall Curve (AUPRC) for `(score, is_positive)` pairs.
#[must_use]
pub fn auprc(pairs: &[(f64, bool)]) -> f64 {
    let total_pos = pairs.iter().filter(|(_, p)| *p).count();
    if total_pos == 0 || pairs.is_empty() {
        return 0.0;
    }
    let mut sorted = pairs.to_vec();
    sorted.sort_by(|a, b| b.0.total_cmp(&a.0));
    let (mut tp, mut fp, mut prev_recall, mut area, mut i) = (0usize, 0usize, 0.0_f64, 0.0_f64, 0);
    while i < sorted.len() {
        let mut j = i + 1;
        while j < sorted.len() && (sorted[j].0 - sorted[i].0).abs() <= 1e-12 {
            j += 1;
        }
        for &(_, is_pos) in &sorted[i..j] {
            if is_pos {
                tp += 1;
            } else {
                fp += 1;
            }
        }
        let recall = usize_to_f64(tp) / usize_to_f64(total_pos);
        let precision = usize_to_f64(tp) / usize_to_f64(tp + fp);
        area += (recall - prev_recall) * precision;
        prev_recall = recall;
        i = j;
    }
    area.clamp(0.0, 1.0)
}

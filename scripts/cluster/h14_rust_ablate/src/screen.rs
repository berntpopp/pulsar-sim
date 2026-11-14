// loc-allow: vendored ablation copy of PULSAR splicing_cohort.rs; kept line-for-line comparable with the original
//! H14 ablation copy of PULSAR integration/v0.19 e9d5372 `pulsar-core/src/splicing_cohort.rs` (vendored, same
//! licence/owner); switches in `Ablate` (defaults reproduce the original). Not used by PULSAR.
#![allow(dead_code, clippy::all)]
//! `FRASER 2.0`-style Intron-Jaccard leave-one-out (`LOO`) Beta-Binomial cohort outlier screen
//! (one implementation for `pulsar-core` and `pulsar-eval`, `#339`): CSR cohort gather, logit-SVD
//! latent confounder basis (`q <= 4`), per-junction overdispersion `rho` (grid MLE, most extreme
//! sample dropped, log-normal prior at `rho_dispersion`), exact two-sided Beta-Binomial `p`, BH FDR.

use rayon::prelude::*;

use pulsar_core::splicing::{
    Fraser2JaccardRow, Fraser2OutlierConfig, PackedJunctionKey, exact_beta_binomial_two_sided_p,
    ln_gamma, logistic, logit_clamped, power_iter_svd_vec, solve_ridge_qxq,
};

use crate::ablate::{Ablate, Cell, extreme_pos, mle1_junction};

#[inline]
const fn pack_splice_site(chrom_id: u8, pos: u32) -> u64 {
    ((chrom_id as u64) << 32) | (pos as u64)
}

struct CsrTable<K, V> {
    keys: Vec<K>,
    offsets: Vec<usize>,
    postings: Vec<V>,
}

impl<K: Ord, V> CsrTable<K, V> {
    #[inline]
    fn slice_at(&self, idx: usize) -> &[V] {
        &self.postings[self.offsets[idx]..self.offsets[idx + 1]]
    }

    #[inline]
    fn slice_for_key(&self, key: &K) -> &[V] {
        self.keys
            .binary_search(key)
            .map_or(&[], |idx| self.slice_at(idx))
    }
}

struct CohortSpliceCsr {
    junctions: CsrTable<PackedJunctionKey, (u32, u32)>,
    donors: CsrTable<u64, (u32, u32, u32)>,
    acceptors: CsrTable<u64, (u32, u32, u32)>,
}

fn assemble_csr<K: Copy + Ord + Send + Sync, V: Copy + Send + Sync>(
    mut pairs: Vec<(K, V)>,
    sidx: fn(&V) -> u32,
) -> CsrTable<K, V> {
    pairs.par_sort_unstable_by_key(|&(k, ref v)| (k, sidx(v)));
    let (mut keys, mut offsets, mut postings) =
        (Vec::new(), Vec::new(), Vec::with_capacity(pairs.len()));
    for (idx, (k, v)) in pairs.into_iter().enumerate() {
        if keys.last().copied() != Some(k) {
            keys.push(k);
            offsets.push(idx);
        }
        postings.push(v);
    }
    offsets.push(postings.len());
    CsrTable {
        keys,
        offsets,
        postings,
    }
}

#[expect(
    clippy::cast_possible_truncation,
    reason = "sample and row indices fit in u32"
)]
fn build_table_csr<K, V, F>(
    cohort_rows: &[Vec<Fraser2JaccardRow>],
    extract: F,
    sidx: fn(&V) -> u32,
) -> CsrTable<K, V>
where
    K: Copy + Ord + Send + Sync,
    V: Copy + Send + Sync,
    F: Fn(u32, u32, &Fraser2JaccardRow) -> (K, V) + Sync,
{
    let per_sample: Vec<Vec<(K, V)>> = cohort_rows
        .par_iter()
        .enumerate()
        .map(|(s_idx, rows)| {
            let s_u32 = s_idx as u32;
            let mut v: Vec<(K, V)> = rows
                .iter()
                .enumerate()
                .map(|(r_idx, r)| extract(s_u32, r_idx as u32, r))
                .collect();
            v.sort_unstable_by_key(|&(k, _)| k);
            v.dedup_by_key(|(k, _)| *k);
            v
        })
        .collect();
    let total_len: usize = per_sample.iter().map(Vec::len).sum();
    let mut all_pairs = Vec::with_capacity(total_len);
    for mut v in per_sample {
        all_pairs.append(&mut v);
    }
    assemble_csr(all_pairs, sidx)
}

// shortcut: zero-split reconstruction uses only splice-site coverage from observed junctions in that sample
fn build_cohort_csr(cohort_rows: &[Vec<Fraser2JaccardRow>]) -> CohortSpliceCsr {
    let junctions = build_table_csr(cohort_rows, |s, r_idx, r| (r.key, (s, r_idx)), |v| v.0);
    let donors = build_table_csr(
        cohort_rows,
        |s, _, r| {
            (
                pack_splice_site(r.key.chrom_id(), r.key.donor_pos()),
                (s, r.donor_split_sum, r.unsplit_donor),
            )
        },
        |v| v.0,
    );
    let acceptors = build_table_csr(
        cohort_rows,
        |s, _, r| {
            (
                pack_splice_site(r.key.chrom_id(), r.key.acceptor_pos()),
                (s, r.acceptor_split_sum, r.unsplit_acceptor),
            )
        },
        |v| v.0,
    );
    CohortSpliceCsr {
        junctions,
        donors,
        acceptors,
    }
}

#[inline]
fn pop_site_posting(slice: &mut &[(u32, u32, u32)], target: u32) -> (u32, u32) {
    if let Some(&(s, sum, unsplit)) = slice.first()
        && s == target
    {
        *slice = &slice[1..];
        (sum, unsplit)
    } else {
        (0, 0)
    }
}

/// Deduplicated Intron-Jaccard denominator `k + (d_sum - k) + (a_sum - k) + u_d + u_a` (`#292`).
#[inline]
#[must_use]
pub const fn intron_jaccard_denom(r: &Fraser2JaccardRow) -> u32 {
    r.split_count
        .saturating_add(r.donor_split_sum.saturating_sub(r.split_count))
        .saturating_add(r.acceptor_split_sum.saturating_sub(r.split_count))
        .saturating_add(r.unsplit_donor)
        .saturating_add(r.unsplit_acceptor)
}

#[inline]
fn zero_split_row(
    key: PackedJunctionKey,
    (d_sum, u_d): (u32, u32),
    (a_sum, u_a): (u32, u32),
    pseudocount: f64,
) -> (Fraser2JaccardRow, u32) {
    let denom = d_sum + a_sum + u_d + u_a;
    let jaccard = if denom > 0 {
        pseudocount / (f64::from(denom) + 2.0 * pseudocount)
    } else {
        0.0
    };
    (
        Fraser2JaccardRow {
            key,
            split_count: 0,
            h1_alt_count: 0,
            h2_ref_count: 0,
            donor_split_sum: d_sum,
            acceptor_split_sum: a_sum,
            unsplit_donor: u_d,
            unsplit_acceptor: u_a,
            jaccard,
        },
        denom,
    )
}

fn collect_active_samples_for_junction(
    cohort_rows: &[Vec<Fraser2JaccardRow>],
    csr: &CohortSpliceCsr,
    k_idx: usize,
    cfg: &Fraser2OutlierConfig,
    obs: &mut Vec<(usize, Fraser2JaccardRow, u32)>,
) -> f64 {
    obs.clear();
    let key = csr.junctions.keys[k_idx];
    let d_k = pack_splice_site(key.chrom_id(), key.donor_pos());
    let a_k = pack_splice_site(key.chrom_id(), key.acceptor_pos());
    let mut j_s = csr.junctions.slice_at(k_idx);
    let (mut d_s, mut a_s) = (
        csr.donors.slice_for_key(&d_k),
        csr.acceptors.slice_for_key(&a_k),
    );
    let mut j_sum = 0.0_f64;
    while !j_s.is_empty() || !d_s.is_empty() || !a_s.is_empty() {
        let s_j = j_s.first().map_or(u32::MAX, |p| p.0);
        let s_d = d_s.first().map_or(u32::MAX, |p| p.0);
        let s_a = a_s.first().map_or(u32::MAX, |p| p.0);
        let s_u32 = s_j.min(s_d).min(s_a);
        let d_pair = pop_site_posting(&mut d_s, s_u32);
        let a_pair = pop_site_posting(&mut a_s, s_u32);
        let (row, denom) = if s_j == s_u32 {
            let (sample_idx, row_idx) = j_s[0];
            let r = cohort_rows[sample_idx as usize][row_idx as usize];
            j_s = &j_s[1..];
            (r, intron_jaccard_denom(&r))
        } else {
            zero_split_row(key, d_pair, a_pair, cfg.pseudocount)
        };
        if denom >= cfg.min_coverage {
            j_sum += row.jaccard;
            obs.push((s_u32 as usize, row, denom));
        }
    }
    j_sum
}

#[expect(clippy::cast_precision_loss, reason = "cohort counts fit in f64")]
fn estimate_mle_rho(obs: &[(usize, Fraser2JaccardRow, u32)], j_sum: f64, prior_rho: f64) -> f64 {
    const RHO_GRID: [f64; 12] = [
        1e-5, 5e-5, 2e-4, 1e-3, 3e-3, 1e-2, 2.5e-2, 5e-2, 0.10, 0.20, 0.40, 0.70,
    ];
    if obs.len() < 4 {
        return prior_rho;
    }
    let mu_all = j_sum / (obs.len() as f64);
    let (mut max_idx, mut max_dev) = (0usize, -1.0_f64);
    for (idx, &(_, row, _)) in obs.iter().enumerate() {
        let dev = (row.jaccard - mu_all).abs();
        if dev > max_dev {
            (max_idx, max_dev) = (idx, dev);
        }
    }
    let mu_bg =
        ((j_sum - obs[max_idx].1.jaccard) / ((obs.len() - 1) as f64)).clamp(1e-5, 1.0 - 1e-5);
    let (mut best_rho, mut best_ll) = (prior_rho, f64::NEG_INFINITY);
    for &rho in &RHO_GRID {
        let theta = (1.0 - rho) / rho;
        let (a, b) = (mu_bg * theta, (1.0 - mu_bg) * theta);
        let base_c = ln_gamma(theta) - ln_gamma(a) - ln_gamma(b);
        let mut ll = -0.5 * ((rho.ln() - prior_rho.ln()).powi(2));
        for (idx, &(_, row, denom)) in obs.iter().enumerate() {
            if idx != max_idx {
                let k = f64::from(row.split_count.min(denom));
                let n = f64::from(denom);
                ll += base_c + ln_gamma(k + a) + ln_gamma(n - k + b) - ln_gamma(n + theta);
            }
        }
        if ll > best_ll {
            (best_rho, best_ll) = (rho, ll);
        }
    }
    best_rho
}

#[expect(clippy::cast_precision_loss, reason = "cohort size fits in f64")]
fn fill_centered_logit_row(obs: &[(usize, Fraser2JaccardRow, u32)], row: &mut [f64]) -> bool {
    if obs.len() < 6 {
        return false;
    }
    let mut logits: Vec<f64> = obs
        .iter()
        .map(|&(_, r, _)| logit_clamped(r.jaccard))
        .collect();
    logits.sort_by(f64::total_cmp);
    if logits.last().copied().unwrap_or(0.0) - logits[0] < 0.20 {
        return false;
    }
    let mid = logits.len() >> 1;
    let med = if logits.len().is_multiple_of(2) {
        f64::midpoint(logits[mid - 1], logits[mid])
    } else {
        logits[mid]
    };
    row.fill(0.0);
    for &(s_idx, r, _) in obs {
        row[s_idx] = (logit_clamped(r.jaccard) - med).clamp(-2.5, 2.5);
    }
    let mean = row.iter().sum::<f64>() / (row.len() as f64);
    for v in row.iter_mut() {
        *v -= mean;
    }
    true
}

#[expect(clippy::cast_precision_loss, reason = "matrix dimensions fit in f64")]
fn extract_csr_confounder_basis(
    cohort_rows: &[Vec<Fraser2JaccardRow>],
    csr: &CohortSpliceCsr,
    cfg: &Fraser2OutlierConfig,
    max_rank: usize,
    frac_gate: f64,
) -> Vec<Vec<f64>> {
    let n_samples = cohort_rows.len();
    let n_keys = csr.junctions.keys.len();
    if n_samples < 6 || n_keys < 6 {
        return Vec::new();
    }
    let eligible: Vec<usize> = (0..n_keys)
        .filter(|&k| csr.junctions.offsets[k + 1] - csr.junctions.offsets[k] >= 6)
        .collect();
    if eligible.len() < 6 {
        return Vec::new();
    }
    let step = eligible.len().div_ceil(2_048).max(1);
    let (mut gram, mut row, mut obs, mut j_used) = (
        vec![0.0_f64; n_samples * n_samples],
        vec![0.0_f64; n_samples],
        Vec::with_capacity(n_samples),
        0usize,
    );
    for &k_idx in eligible.iter().step_by(step) {
        collect_active_samples_for_junction(cohort_rows, csr, k_idx, cfg, &mut obs);
        if !fill_centered_logit_row(&obs, &mut row) {
            continue;
        }
        j_used += 1;
        for r in 0..n_samples {
            let yr = row[r];
            for (dst, &yc) in gram[r * n_samples..(r + 1) * n_samples]
                .iter_mut()
                .zip(&row)
            {
                *dst += yr * yc;
            }
        }
    }
    let trace: f64 = (0..n_samples).map(|i| gram[i * n_samples + i]).sum();
    if j_used < 6 || trace <= 1e-9 {
        return Vec::new();
    }
    let (n_f, j_f) = (n_samples as f64, j_used as f64);
    let mp_edge = (trace / n_f) * (1.0 + (n_f / j_f).sqrt()).powi(2);
    let mut basis = Vec::new();
    for _ in 0..(n_samples >> 2).clamp(1, 4).min(max_rank) {
        let (lambda, vec) = power_iter_svd_vec(&mut gram, n_samples, &basis);
        let max_w2 = vec.iter().map(|&x| x * x).fold(0.0_f64, f64::max);
        eprintln!("basis_candidate lambda/trace={:.4} lambda/mp_edge={:.3} max_w2={:.3} junctions={j_used}",
            lambda / trace, lambda / mp_edge, max_w2);
        if lambda > 1.15 * mp_edge && (lambda / trace) >= frac_gate && max_w2 <= 0.45 {
            basis.push(vec);
        } else {
            break;
        }
    }
    basis
}

struct JunctionSvdStats(
    f64,
    f64,
    Vec<f64>,
    [f64; 4],
    [f64; 4],
    [[f64; 4]; 4],
    Vec<f64>,
);

impl JunctionSvdStats {
    fn build(obs: &[(usize, Fraser2JaccardRow, u32)], basis: &[Vec<f64>]) -> Self {
        let logits: Vec<f64> = obs
            .iter()
            .map(|&(_, r, _)| logit_clamped(r.jaccard))
            .collect();
        let mut sorted = logits.clone();
        sorted.sort_by(f64::total_cmp);
        let mid = sorted.len() >> 1;
        let med = if sorted.len().is_multiple_of(2) {
            f64::midpoint(sorted[mid - 1], sorted[mid])
        } else {
            sorted[mid]
        };
        let y_win: Vec<f64> = logits.iter().map(|&x| (x - med).clamp(-2.5, 2.5)).collect();
        let (sum_y, q) = (y_win.iter().sum(), basis.len().min(4));
        let (mut sv, mut svy, mut svv) = ([0.0_f64; 4], [0.0_f64; 4], [[0.0_f64; 4]; 4]);
        for (&(s, _, _), &y) in obs.iter().zip(&y_win) {
            for i in 0..q {
                let vi = basis[i][s];
                (sv[i], svy[i]) = (sv[i] + vi, svy[i] + vi * y);
                for j in 0..q {
                    svv[i][j] += vi * basis[j][s];
                }
            }
        }
        Self(med, sum_y, y_win, sv, svy, svv, logits)
    }

    fn loo_med(&self, target_pos: usize) -> f64 {
        if self.6.len() > 64 || self.6.len() <= 2 {
            return self.0;
        }
        let mut bg: Vec<f64> = self
            .6
            .iter()
            .enumerate()
            .filter_map(|(i, &v)| (i != target_pos).then_some(v))
            .collect();
        bg.sort_by(f64::total_cmp);
        let mid = bg.len() >> 1;
        if bg.len().is_multiple_of(2) {
            f64::midpoint(bg[mid - 1], bg[mid])
        } else {
            bg[mid]
        }
    }

    #[expect(clippy::cast_precision_loss, reason = "cohort counts fit in f64")]
    fn loo_base_int(&self, target_pos: usize) -> f64 {
        let bg_n = (self.2.len() - 1) as f64;
        if self.6.len() > 64 || self.6.len() <= 2 {
            return self.0 + (self.1 - self.2[target_pos]) / bg_n;
        }
        let med = self.loo_med(target_pos);
        let sum_y: f64 = self
            .6
            .iter()
            .enumerate()
            .filter(|&(i, _)| i != target_pos)
            .map(|(_, &x)| (x - med).clamp(-2.5, 2.5))
            .sum();
        med + sum_y / bg_n
    }

    fn fit_slopes(
        &self,
        bg_n: f64,
        y_mean: f64,
        drop: Option<(usize, f64)>,
        basis: &[Vec<f64>],
    ) -> ([f64; 4], [f64; 4]) {
        let q = basis.len().min(4);
        let (mut v_means, mut rhs, mut mat) = ([0.0_f64; 4], [0.0_f64; 4], [[0.0_f64; 4]; 4]);
        let y_p = drop.map_or(0.0, |(_, yp)| yp);
        for i in 0..q {
            let vp_i = drop.map_or(0.0, |(s, _)| basis[i][s]);
            v_means[i] = (self.3[i] - vp_i) / bg_n;
            rhs[i] = (self.4[i] - vp_i * y_p) - bg_n * v_means[i] * y_mean;
        }
        for i in 0..q {
            let vp_i = drop.map_or(0.0, |(s, _)| basis[i][s]);
            for j in 0..q {
                let vp_j = drop.map_or(0.0, |(s, _)| basis[j][s]);
                let cov = (self.5[i][j] - vp_i * vp_j) - bg_n * v_means[i] * v_means[j];
                mat[i][j] = if i == j { (0.05 + cov).max(0.05) } else { cov };
            }
        }
        (solve_ridge_qxq(mat, rhs, q), v_means)
    }

    #[expect(clippy::cast_precision_loss, reason = "cohort counts fit in f64")]
    fn eval_loo(&self, s_target: usize, target_pos: usize, basis: &[Vec<f64>]) -> f64 {
        self.eval_pred(s_target, (s_target, target_pos), basis)
    }

    /// Prediction for `s_target` from the fit without the cell `(s_drop, drop_pos)` (H14: `noloo`).
    fn eval_pred(&self, s_target: usize, (s_drop, drop_pos): (usize, usize), basis: &[Vec<f64>]) -> f64 {
        let (bg_n, y_p) = ((self.2.len() - 1) as f64, self.2[drop_pos]);
        let y_mean = (self.1 - y_p) / bg_n;
        let mut pred_t = self.loo_base_int(drop_pos);
        let (slopes, v_means) = self.fit_slopes(bg_n, y_mean, Some((s_drop, y_p)), basis);
        for (i, comp) in basis.iter().enumerate() {
            pred_t += slopes[i] * (comp[s_target] - v_means[i]);
        }
        logistic(pred_t).clamp(1e-5, 1.0 - 1e-5)
    }

    #[expect(
        clippy::cast_precision_loss,
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "cohort counts fit in f64 and 0..=d fits in u32"
    )]
    fn adjusted_rho(
        &self,
        obs: &[(usize, Fraser2JaccardRow, u32)],
        drop: Option<(usize, usize)>,
        basis: &[Vec<f64>],
        prior_rho: f64,
    ) -> f64 {
        let (adj_obs, adj_sum) = self.adjusted_obs(obs, drop, basis);
        estimate_mle_rho(&adj_obs, adj_sum, prior_rho)
    }

    fn adjusted_obs(
        &self,
        obs: &[(usize, Fraser2JaccardRow, u32)],
        drop: Option<(usize, usize)>,
        basis: &[Vec<f64>],
    ) -> (Vec<(usize, Fraser2JaccardRow, u32)>, f64) {
        let (bg_n, y_mean, base_int, drop_arg) = if let Some((s_t, pos)) = drop {
            let n = (obs.len() - 1) as f64;
            let yp = self.2[pos];
            (
                n,
                (self.1 - yp) / n,
                self.loo_base_int(pos),
                Some((s_t, yp)),
            )
        } else {
            let n = obs.len() as f64;
            let ym = self.1 / n;
            (n, ym, self.0 + ym, None)
        };
        let (slopes, v_means) = self.fit_slopes(bg_n, y_mean, drop_arg, basis);
        let (mut adj_obs, mut adj_sum) = (Vec::with_capacity(obs.len()), 0.0_f64);
        for (idx, &(s, mut r, d)) in obs.iter().enumerate() {
            if drop.is_some_and(|(_, pos)| idx == pos) {
                continue;
            }
            let p_s: f64 = base_int
                + basis
                    .iter()
                    .enumerate()
                    .map(|(i, c)| slopes[i] * (c[s] - v_means[i]))
                    .sum::<f64>();
            r.jaccard = logistic(base_int + (logit_clamped(r.jaccard) - p_s));
            r.split_count = (r.jaccard * f64::from(d)).round().clamp(0.0, f64::from(d)) as u32;
            adj_sum += r.jaccard;
            adj_obs.push((s, r, d));
        }
        (adj_obs, adj_sum)
    }
}


/// Output of one ablation screen run.
pub struct ScreenOut {
    pub unique: usize,
    pub tested_per_sample: Vec<u64>,
    pub cells: Vec<Cell>,
    pub basis_rank: usize,
}

/// Confounder basis of a cohort (rank capped at `max_rank`).
pub fn cohort_basis(
    cohort_rows: &[Vec<Fraser2JaccardRow>],
    cfg: &Fraser2OutlierConfig,
    max_rank: usize,
    frac_gate: f64,
) -> Vec<Vec<f64>> {
    extract_csr_confounder_basis(cohort_rows, &build_cohort_csr(cohort_rows), cfg, max_rank, frac_gate)
}

/// H14 ablation screen: every tested cell with `p <= keep_p`. `basis`: precomputed basis (leakage check).
pub fn screen(
    cohort_rows: &[Vec<Fraser2JaccardRow>],
    cfg: &Fraser2OutlierConfig,
    ab: &Ablate,
    basis: Option<Vec<Vec<f64>>>,
    keep_p: f64,
) -> ScreenOut {
    let n_samples = cohort_rows.len();
    let csr = build_cohort_csr(cohort_rows);
    let basis = basis
        .unwrap_or_else(|| extract_csr_confounder_basis(cohort_rows, &csr, cfg, ab.max_rank, ab.frac_gate));
    let n_keys = csr.junctions.keys.len();
    let chunks = n_keys.div_ceil(2_048);
    let range = |c: usize| (c * 2_048)..((c + 1) * 2_048).min(n_keys);
    let rho_m: Option<(Vec<f64>, Vec<[u32; 3]>)> = ab.rho_m.then(|| {
        let per: Vec<Vec<(f64, f64, f64, [u32; 3])>> = (0..chunks)
            .into_par_iter()
            .map(|c| {
                let mut obs = Vec::with_capacity(n_samples);
                range(c)
                    .map(|k| {
                        collect_active_samples_for_junction(cohort_rows, &csr, k, cfg, &mut obs);
                        if obs.len() >= 4 && !basis.is_empty() {
                            let st = JunctionSvdStats::build(&obs, &basis);
                            mle1_junction(&st.adjusted_obs(&obs, None, &basis).0, ab.mask)
                        } else {
                            mle1_junction(&obs, ab.mask)
                        }
                    })
                    .collect()
            })
            .collect();
        let flat: Vec<(f64, f64, f64, [u32; 3])> = per.into_iter().flatten().collect();
        let rho = crate::ablate::shrink_to_trend(&flat);
        (rho, flat.iter().map(|x| x.3).collect())
    });
    let outs: Vec<(Vec<u64>, Vec<Cell>)> = (0..chunks)
        .into_par_iter()
        .map(|c| eval_chunk(range(c), cohort_rows, &csr, &basis, (cfg, ab, keep_p), rho_m.as_ref()))
        .collect();
    let mut tested_per_sample = vec![0u64; n_samples];
    let mut cells = Vec::new();
    for (t, mut v) in outs {
        for (a, b) in tested_per_sample.iter_mut().zip(t) {
            *a += b;
        }
        cells.append(&mut v);
    }
    ScreenOut { unique: n_keys, tested_per_sample, cells, basis_rank: basis.len() }
}

#[allow(clippy::too_many_lines)]
fn eval_chunk(
    k_range: std::ops::Range<usize>,
    cohort_rows: &[Vec<Fraser2JaccardRow>],
    csr: &CohortSpliceCsr,
    basis: &[Vec<f64>],
    (cfg, ab, keep_p): (&Fraser2OutlierConfig, &Ablate, f64),
    rho_m: Option<&(Vec<f64>, Vec<[u32; 3]>)>,
) -> (Vec<u64>, Vec<Cell>) {
    let prior_rho = cfg.rho_dispersion.clamp(1e-5, 0.99);
    let (mut tested, mut cells, mut obs) =
        (vec![0u64; cohort_rows.len()], Vec::new(), Vec::with_capacity(cohort_rows.len()));
    for k_idx in k_range {
        let j_sum = collect_active_samples_for_junction(cohort_rows, csr, k_idx, cfg, &mut obs);
        if obs.len() < 3 {
            continue;
        }
        let svd_stats =
            (!basis.is_empty() && obs.len() >= 4).then(|| JunctionSvdStats::build(&obs, basis));
        let x_pos = extreme_pos(&obs, j_sum);
        // samples excluded from μ besides the target: mask set (rhoM + mask) or the extreme cell (noloo)
        let masked: Vec<usize> = match rho_m {
            Some((_, m)) if ab.mask => m[k_idx].iter().filter(|&&s| s != u32::MAX).map(|&s| s as usize).collect(),
            _ if !ab.loo => vec![obs[x_pos].0],
            _ => Vec::new(),
        };
        let (sk, sn): (f64, f64) = obs
            .iter()
            .map(|&(_, r, d)| (f64::from(r.split_count.min(d)), f64::from(d)))
            .fold((0.0, 0.0), |a, b| (a.0 + b.0, a.1 + b.1));
        let mut cached_rho: Option<f64> = None;
        for (pos, &(sample_idx, row, total_denom)) in obs.iter().enumerate() {
            tested[sample_idx] += 1;
            let mu = if let Some(st) = &svd_stats {
                if ab.loo {
                    st.eval_loo(sample_idx, pos, basis)
                } else {
                    st.eval_pred(sample_idx, (obs[x_pos].0, x_pos), basis)
                }
            } else {
                let excl = |s: usize| (ab.loo && s == sample_idx) || masked.contains(&s);
                let (mut ek, mut en, mut ej, mut ec) = (0.0, 0.0, 0.0, 0.0_f64);
                for &(s, r, d) in obs.iter() {
                    if excl(s) {
                        ek += f64::from(r.split_count.min(d));
                        en += f64::from(d);
                        ej += r.jaccard;
                        ec += 1.0;
                    }
                }
                let n_bg = obs.len() as f64 - ec;
                if ab.mu_pooled {
                    ((sk - ek + 0.5) / (sn - en + 1.0)).clamp(1e-5, 1.0 - 1e-5)
                } else {
                    ((j_sum - ej) / n_bg.max(1.0)).clamp(1e-5, 1.0 - 1e-5)
                }
            };
            let delta = row.jaccard - mu;
            let rho = if let Some((r, _)) = rho_m {
                r[k_idx]
            } else if let Some(st) = &svd_stats {
                if ab.loo {
                    st.adjusted_rho(&obs, Some((sample_idx, pos)), basis, prior_rho)
                } else {
                    *cached_rho.get_or_insert_with(|| st.adjusted_rho(&obs, None, basis, prior_rho))
                }
            } else {
                *cached_rho.get_or_insert_with(|| estimate_mle_rho(&obs, j_sum, prior_rho))
            };
            let d_f = f64::from(total_denom);
            let var_bb = mu * (1.0 - mu) * (1.0 + (d_f - 1.0) * rho) / d_f;
            let z_score = delta / var_bb.sqrt().max(1e-9);
            let p_value = if delta.abs() < cfg.min_delta_jaccard && z_score.abs() < 2.0 {
                1.0
            } else {
                exact_beta_binomial_two_sided_p(row.split_count, total_denom, mu, rho)
            };
            if p_value <= keep_p {
                cells.push(Cell {
                    si: sample_idx as u32,
                    key: row.key,
                    k: row.split_count,
                    denom: total_denom,
                    j: row.jaccard as f32,
                    mu: mu as f32,
                    delta: delta as f32,
                    rho: rho as f32,
                    p: p_value,
                });
            }
        }
    }
    (tested, cells)
}

//! H14 ablation switches and the mle1-style ρ estimator (h14_jcal.py `mle1`, Amendments 3-4b) in Rust.
use pulsar_core::splicing::{Fraser2JaccardRow, PackedJunctionKey, exact_beta_binomial_two_sided_p, ln_gamma};

/// Switches; `Ablate::default()` is the PULSAR screen as shipped.
#[derive(Clone, Copy, Debug)]
pub struct Ablate {
    pub max_rank: usize,
    pub loo: bool,
    pub rho_m: bool,
    pub mu_pooled: bool,
    pub mask: bool,
    pub frac_gate: f64,
}

impl Default for Ablate {
    fn default() -> Self {
        Self { max_rank: 4, loo: true, rho_m: false, mu_pooled: false, mask: false, frac_gate: 0.15 }
    }
}

/// One tested `(sample, junction)` cell.
#[derive(Clone, Copy, Debug)]
pub struct Cell {
    pub si: u32,
    pub key: PackedJunctionKey,
    pub k: u32,
    pub denom: u32,
    pub j: f32,
    pub mu: f32,
    pub delta: f32,
    pub rho: f32,
    pub p: f64,
}

type Obs = (usize, Fraser2JaccardRow, u32);

/// Position of the cell farthest from the mean J (as `estimate_mle_rho`).
pub fn extreme_pos(obs: &[Obs], j_sum: f64) -> usize {
    let mu = j_sum / obs.len() as f64;
    let mut best = (0usize, -1.0_f64);
    for (i, o) in obs.iter().enumerate() {
        let d = (o.1.jaccard - mu).abs();
        if d > best.1 {
            best = (i, d);
        }
    }
    best.0
}

fn grid() -> [f64; 48] {
    let mut g = [0.0; 48];
    let (lo, hi) = (1e-4_f64.ln(), 0.5_f64.ln());
    for (i, v) in g.iter_mut().enumerate() {
        *v = (lo + (hi - lo) * i as f64 / 47.0).exp();
    }
    g
}

/// μ-fixed beta-binomial ML ρ over `cells` (k, N): 48-point log grid in [1e-4, 0.5] + parabola in log ρ.
fn ml_rho(cells: &[(f64, f64)], mu: f64) -> f64 {
    let g = grid();
    let ll: Vec<f64> = g
        .iter()
        .map(|&rho| {
            let (a, b) = (mu * (1.0 - rho) / rho, (1.0 - mu) * (1.0 - rho) / rho);
            let c = ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b);
            cells.iter().map(|&(k, n)| c + ln_gamma(k + a) + ln_gamma(n - k + b) - ln_gamma(n + a + b)).sum()
        })
        .collect();
    let am = (0..48).fold(0, |m, i| if ll[i] > ll[m] { i } else { m });
    let gi = am.clamp(1, 46);
    let (lo, mid, hi) = (ll[gi - 1], ll[gi], ll[gi + 1]);
    let curv = lo - 2.0 * mid + hi;
    let step = if curv < 0.0 { (0.5 * (lo - hi) / curv).clamp(-1.0, 1.0) } else { 0.0 };
    let dl = g[1].ln() - g[0].ln();
    let best = if am == gi { g[gi].ln() + step * dl } else { g[am].ln() };
    best.exp().clamp(g[0], g[47])
}

fn fit(obs: &[Obs], drop: &[usize]) -> (f64, Vec<(f64, f64)>) {
    let kept: Vec<(f64, f64)> = obs
        .iter()
        .enumerate()
        .filter(|(i, _)| !drop.contains(i))
        .map(|(_, &(_, r, d))| (f64::from(r.split_count.min(d)), f64::from(d)))
        .collect();
    let (sk, sn) = kept.iter().fold((0.0, 0.0), |a, b| (a.0 + b.0, a.1 + b.1));
    ((sk + 0.5) / (sn + 1.0), kept)
}

/// mle1 per junction: drop the cell farthest from the median J (with `mask`, up to 2 more while the next one has
/// two-sided BB p < 1e-3 under the fit without the dropped cells); returns (raw ρ or NaN when < 3 kept cells have
/// k > 0, mean N of kept cells, kept cells, masked sample indices).
pub fn mle1_junction(obs: &[Obs], mask: bool) -> (f64, f64, f64, [u32; 3]) {
    let none = [u32::MAX; 3];
    if obs.len() < 2 {
        return (f64::NAN, 0.0, 0.0, none);
    }
    let mut js: Vec<f64> = obs.iter().map(|o| o.1.jaccard).collect();
    js.sort_by(f64::total_cmp);
    let m = js.len() / 2;
    let med = if js.len() % 2 == 0 { 0.5 * (js[m - 1] + js[m]) } else { js[m] };
    let mut order: Vec<usize> = (0..obs.len()).collect();
    order.sort_by(|&a, &b| (obs[b].1.jaccard - med).abs().total_cmp(&(obs[a].1.jaccard - med).abs()));
    let mut drop = vec![order[0]];
    if mask {
        for &x in order.iter().skip(1).take(2) {
            let (mu, kept) = fit(obs, &drop);
            if kept.len() < 3 || kept.iter().filter(|c| c.0 > 0.0).count() == 0 {
                break;
            }
            let (_, r, d) = obs[x];
            if exact_beta_binomial_two_sided_p(r.split_count.min(d), d, mu, ml_rho(&kept, mu)) < 1e-3 {
                drop.push(x);
            } else {
                break;
            }
        }
    }
    let (mu, kept) = fit(obs, &drop);
    let mean_n = kept.iter().map(|c| c.1).sum::<f64>() / kept.len().max(1) as f64;
    let rho = if kept.iter().filter(|c| c.0 > 0.0).count() >= 3 { ml_rho(&kept, mu) } else { f64::NAN };
    let mut ms = none;
    for (i, &x) in drop.iter().enumerate() {
        ms[i] = obs[x].0 as u32;
    }
    (rho, mean_n, kept.len() as f64, ms)
}

fn logit(p: f64) -> f64 {
    (p / (1.0 - p)).ln()
}

fn quantile(sorted: &[f64], q: f64) -> f64 {
    let h = (sorted.len() - 1) as f64 * q;
    let (lo, hi) = (h.floor() as usize, h.ceil() as usize);
    sorted[lo] + (h - lo as f64) * (sorted[hi] - sorted[lo])
}

fn median(v: &mut [f64]) -> f64 {
    v.sort_by(f64::total_cmp);
    let m = v.len() / 2;
    if v.len() % 2 == 0 { 0.5 * (v[m - 1] + v[m]) } else { v[m] }
}

/// Logit shrinkage toward the median-logit-ρ trend over 20 quantile bins of log1p(mean N), weight n/(n+10)
/// (h14_jcal.shrink_rho). Input per junction: (raw ρ or NaN, mean N, kept cells, _).
pub fn shrink_to_trend(per: &[(f64, f64, f64, [u32; 3])]) -> Vec<f64> {
    let info: Vec<(f64, f64)> =
        per.iter().filter(|x| x.0.is_finite()).map(|x| (x.1.ln_1p(), logit(x.0))).collect();
    let mut xs: Vec<f64> = info.iter().map(|x| x.0).collect();
    xs.sort_by(f64::total_cmp);
    let mut edges: Vec<f64> = if xs.is_empty() {
        vec![0.0, 1.0]
    } else {
        (0..=20).map(|i| quantile(&xs, f64::from(i) / 20.0)).collect()
    };
    edges.dedup();
    if edges.len() < 2 {
        edges.push(edges[0] + 1.0);
    }
    let inner = &edges[1..edges.len() - 1];
    let nb = edges.len() - 1;
    let bin = |x: f64| inner.iter().filter(|&&e| e <= x).count().min(nb - 1);
    let mut ys: Vec<f64> = info.iter().map(|x| x.1).collect();
    let glob = if ys.is_empty() { logit(0.01) } else { median(&mut ys) };
    let mut by: Vec<Vec<f64>> = vec![Vec::new(); nb];
    for &(x, y) in &info {
        by[bin(x)].push(y);
    }
    let trend: Vec<f64> = by.iter_mut().map(|v| if v.is_empty() { glob } else { median(v) }).collect();
    per.iter()
        .map(|&(r, mn, n, _)| {
            let t = trend[bin(mn.ln_1p())];
            let w = if r.is_finite() { n / (n + 10.0) } else { 0.0 };
            let l = if r.is_finite() { logit(r) } else { 0.0 };
            1.0 / (1.0 + (-(w * l + (1.0 - w) * t)).exp())
        })
        .collect()
}

//! OUTRIDER-style expression outliers and FRASER 2.0 / Intron-Jaccard splicing outliers, both realised
//! in the per-sample expression plan (and therefore in the reads) before any molecule is drawn.
//!
//! Expression (Brechtmann et al. 2018 *AJHG* `10.1016/j.ajhg.2018.10.025`): a hit `(i, g)` scales
//! `lambda_gi` by a fold change, log-uniform in `|log2 FC|` in `[0.5, 1)` (modest) or
//! `[1, log2 max_fc]` (strong), either sign. Its `z` is defined on the noise left after confounders:
//! `z = (log2(FC mu_gi + 1) - log2(mu_gi + 1)) / sd_gi`, `sd_gi` = SD of `log2(K + 1)` for
//! `K ~ NB(mu_gi, alpha_g)` (delta method), `mu_gi` the confounder-adjusted mean.
//! Splicing (Scheller et al. 2023 *AJHG* `10.1016/j.ajhg.2023.10.014`): the target junction's isoform
//! share moves by `|Delta Psi| ~ U(min, max)`; competing isoforms absorb the change (gene total fixed).

use std::collections::{BTreeMap, BTreeSet, HashMap};

use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

use crate::cohort_model::{CohortDesign, CohortGene, CohortSample, mean};
use crate::config::{SimConfig, derive_rng_seed};
use crate::genome::{ReferenceData, Strand};

/// Genes whose cohort mean expected molecules fall below this are never outlier targets.
const MIN_OUTLIER_MEAN: f64 = 1.0;

/// One injected expression outlier.
#[derive(Debug, Clone, PartialEq)]
pub struct ExpressionOutlier {
    /// Sample index.
    pub sample_idx: usize,
    /// Gene index into `CohortPlan::genes`.
    pub gene_idx: usize,
    /// Injected `log2` fold change on `lambda`.
    pub log2_fc: f64,
    /// Residual `z` (see module docs).
    pub z_resid: f64,
    /// NB residual SD of `log2(K + 1)` at `mu_gi`.
    pub sd_resid_log2: f64,
    /// Confounder-adjusted mean `mu_gi` (before the biological residual).
    pub mu: f64,
    /// Expected molecules before injection.
    pub lambda_before: f64,
    /// Expected molecules after injection.
    pub lambda_after: f64,
    /// Tracer at a fixed residual `|z|` (not from the fold-change mixture).
    pub tracer: bool,
}

/// One injected splicing outlier.
#[derive(Debug, Clone, PartialEq)]
pub struct SplicingOutlier {
    /// Sample index.
    pub sample_idx: usize,
    /// Gene identifier.
    pub gene_id: String,
    /// Chromosome.
    pub chrom: String,
    /// 0-based intron start (donor side in genomic orientation).
    pub intron_start_0b: usize,
    /// 0-based exclusive intron end.
    pub intron_end_0b: usize,
    /// Gene strand.
    pub strand: Strand,
    /// Baseline isoform-share `Psi` of the junction.
    pub baseline_psi: f64,
    /// Target `Psi` in this sample.
    pub target_psi: f64,
    /// Transcript share multipliers realising the shift.
    pub tx_multipliers: Vec<(String, f64)>,
}

/// SD of `log2(K + 1)` for `K ~ NB(mu, alpha)` (delta method: `sqrt(mu + alpha mu^2) / ((mu + 1) ln 2)`).
#[must_use]
pub fn residual_sd_log2(mu: f64, alpha: f64) -> f64 {
    (mu + alpha * mu * mu).max(0.0).sqrt() / ((mu + 1.0) * std::f64::consts::LN_2)
}

/// Draw a signed outlier `log2 FC` (see module docs).
fn draw_log2_fc<R: Rng + ?Sized>(rng: &mut R, design: &CohortDesign) -> f64 {
    let (lo, hi) = if rng.gen_bool(design.expression_outlier_modest_frac) {
        (0.5, 1.0)
    } else {
        (1.0, design.expression_outlier_max_fc.log2().max(1.0 + 1e-9))
    };
    let l = rng.gen_range(lo..hi);
    if rng.gen_bool(0.5) { l } else { -l }
}

/// Inject expression outliers into `lambda` in place.
pub(crate) fn inject_expression_outliers(
    cfg: &SimConfig,
    design: &CohortDesign,
    samples: &[CohortSample],
    genes: &[CohortGene],
    lambda: &mut [Vec<f64>],
) -> Vec<ExpressionOutlier> {
    let cohort_mean: Vec<f64> = (0..genes.len())
        .map(|g| mean(&lambda.iter().map(|r| r[g]).collect::<Vec<_>>()))
        .collect();
    let mut rng = ChaCha8Rng::from_seed(derive_rng_seed(cfg.seed, "cohort_expr_outliers", "", 0));
    let mut out = Vec::new();
    for (sample_idx, (row, sample)) in lambda.iter_mut().zip(samples).enumerate() {
        for (gene_idx, (l, gene)) in row.iter_mut().zip(genes).enumerate() {
            let hit = rng.gen_range(0.0..1.0) < design.expression_outlier_freq;
            let log2_fc = draw_log2_fc(&mut rng, design);
            if !hit || cohort_mean[gene_idx] < MIN_OUTLIER_MEAN {
                continue;
            }
            let mu = gene.mean_for(sample);
            let sd = residual_sd_log2(mu, gene.dispersion);
            let shift = (mu * log2_fc.exp2() + 1.0).log2() - (mu + 1.0).log2();
            let before = *l;
            *l = before * log2_fc.exp2();
            out.push(ExpressionOutlier {
                sample_idx,
                gene_idx,
                log2_fc,
                z_resid: shift / sd.max(1e-12),
                sd_resid_log2: sd,
                mu,
                lambda_before: before,
                lambda_after: *l,
                tracer: false,
            });
        }
    }
    out
}

/// Minimum cohort mean (molecules) of a tracer gene, so the target `|z|` is reachable both ways.
const MIN_TRACER_MEAN: f64 = 50.0;

/// Inject `design.expression_tracers_per_z` tracers per `|z|` in `design.expression_tracer_z`: the
/// fold change is solved so that `z_resid` equals the target exactly (random sign; a down-tracer that
/// would need `FC < 0.01` is redrawn as up).
pub(crate) fn inject_tracers(
    cfg: &SimConfig,
    design: &CohortDesign,
    samples: &[CohortSample],
    genes: &[CohortGene],
    lambda: &mut [Vec<f64>],
) -> Vec<ExpressionOutlier> {
    let eligible: Vec<usize> = (0..genes.len())
        .filter(|&g| mean(&lambda.iter().map(|r| r[g]).collect::<Vec<_>>()) >= MIN_TRACER_MEAN)
        .collect();
    let mut rng = ChaCha8Rng::from_seed(derive_rng_seed(cfg.seed, "cohort_expr_tracers", "", 0));
    let mut out = Vec::new();
    if eligible.is_empty() || samples.is_empty() {
        return out;
    }
    for &z in &design.expression_tracer_z {
        for _ in 0..design.expression_tracers_per_z {
            let (s, g) = (
                rng.gen_range(0..samples.len()),
                eligible[rng.gen_range(0..eligible.len())],
            );
            let mu = genes[g].mean_for(&samples[s]);
            let sd = residual_sd_log2(mu, genes[g].dispersion);
            let fc_for = |shift: f64| ((mu + 1.0) * shift.exp2() - 1.0) / mu;
            let mut shift = if rng.gen_bool(0.5) { z * sd } else { -z * sd };
            if fc_for(shift) < 0.01 {
                shift = shift.abs();
            }
            let fc = fc_for(shift);
            let before = lambda[s][g];
            lambda[s][g] = before * fc;
            out.push(ExpressionOutlier {
                sample_idx: s,
                gene_idx: g,
                log2_fc: fc.log2(),
                z_resid: shift / sd.max(1e-12),
                sd_resid_log2: sd,
                mu,
                lambda_before: before,
                lambda_after: lambda[s][g],
                tracer: true,
            });
        }
    }
    out
}

/// Junction whose isoform share is strictly between 2 % and 98 % (so it can move either way).
#[derive(Debug)]
struct Candidate {
    chrom: String,
    start: usize,
    end: usize,
    strand: Strand,
    psi: f64,
    /// `(tx_id, contains_junction)` over expressed isoforms.
    txs: Vec<(String, bool)>,
}

fn junction_candidates(
    reference: &ReferenceData,
    base_scale: &HashMap<String, f64>,
) -> BTreeMap<String, Vec<Candidate>> {
    let mut by_gene: BTreeMap<&str, Vec<(f64, &crate::genome::Transcript)>> = BTreeMap::new();
    for tx in &reference.transcripts {
        let w = tx.baseline_psi.max(0.0) * base_scale.get(&tx.tx_id).copied().unwrap_or(1.0);
        if w > 0.0 {
            by_gene
                .entry(tx.gene_id.as_str())
                .or_default()
                .push((w, tx));
        }
    }
    let mut out = BTreeMap::new();
    for (gene, txs) in by_gene {
        let total: f64 = txs.iter().map(|(w, _)| w).sum();
        let introns: BTreeSet<(usize, usize)> = txs.iter().flat_map(|(_, t)| t.introns()).collect();
        let cands: Vec<Candidate> = introns
            .into_iter()
            .filter_map(|j| {
                let has = |t: &crate::genome::Transcript| t.introns().contains(&j);
                let psi = txs
                    .iter()
                    .filter(|(_, t)| has(t))
                    .map(|(w, _)| w)
                    .sum::<f64>()
                    / total;
                (0.02 < psi && psi < 0.98).then(|| Candidate {
                    chrom: txs[0].1.chrom.clone(),
                    start: j.0,
                    end: j.1,
                    strand: txs[0].1.strand,
                    psi,
                    txs: txs.iter().map(|(_, t)| (t.tx_id.clone(), has(t))).collect(),
                })
            })
            .collect();
        if !cands.is_empty() {
            out.insert(String::from(gene), cands);
        }
    }
    out
}

/// Plan splicing outliers (realised later through `CohortPlan::sample_expression`).
pub(crate) fn plan_splicing_outliers(
    cfg: &SimConfig,
    design: &CohortDesign,
    reference: &ReferenceData,
    gene_info: (&[CohortGene], &HashMap<String, f64>),
    lambda: &[Vec<f64>],
) -> Vec<SplicingOutlier> {
    let (genes, base_scale) = gene_info;
    if design.splicing_outlier_freq <= 0.0 {
        return Vec::new();
    }
    let cands = junction_candidates(reference, base_scale);
    let mut rng = ChaCha8Rng::from_seed(derive_rng_seed(cfg.seed, "cohort_splice_outliers", "", 0));
    let mut out = Vec::new();
    for sample_idx in 0..lambda.len() {
        for (g_idx, gene) in genes.iter().enumerate() {
            let hit = rng.gen_range(0.0..1.0) < design.splicing_outlier_freq;
            let Some(list) = cands.get(&gene.gene_id).filter(|_| hit) else {
                continue;
            };
            let m = mean(&lambda.iter().map(|r| r[g_idx]).collect::<Vec<_>>());
            if m < MIN_OUTLIER_MEAN {
                continue;
            }
            let c = &list[rng.gen_range(0..list.len())];
            let delta = rng.gen_range(design.splicing_delta_min..=design.splicing_delta_max);
            let target = shifted_psi(c.psi, delta, rng.gen_bool(0.5));
            out.push(realise(sample_idx, &gene.gene_id, c, target));
        }
    }
    out
}

/// Move `psi` by `delta` in the preferred direction, flipping or truncating when it would leave `[0, 1]`.
fn shifted_psi(psi: f64, delta: f64, up: bool) -> f64 {
    let (up_room, down_room) = (1.0 - psi, psi);
    let up = if (up && up_room < delta) || (!up && down_room < delta) {
        up_room >= down_room
    } else {
        up
    };
    if up {
        psi + delta.min(up_room)
    } else {
        psi - delta.min(down_room)
    }
}

fn realise(sample_idx: usize, gene_id: &str, c: &Candidate, target: f64) -> SplicingOutlier {
    let inc = target / c.psi;
    let exc = (1.0 - target) / (1.0 - c.psi);
    SplicingOutlier {
        sample_idx,
        gene_id: String::from(gene_id),
        chrom: c.chrom.clone(),
        intron_start_0b: c.start,
        intron_end_0b: c.end,
        strand: c.strand,
        baseline_psi: c.psi,
        target_psi: target,
        tx_multipliers: c
            .txs
            .iter()
            .map(|(id, has)| (id.clone(), if *has { inc } else { exc }))
            .collect(),
    }
}

#[cfg(test)]
mod tests {
    use super::shifted_psi;

    #[test]
    fn psi_shift_stays_in_unit_interval_with_min_effect() {
        for &(psi, d, up) in &[
            (0.9, 0.5, true),
            (0.1, 0.5, false),
            (0.5, 0.8, true),
            (0.3, 0.2, true),
        ] {
            let t = shifted_psi(psi, d, up);
            assert!((0.0..=1.0).contains(&t));
            assert!((t - psi).abs() >= 0.2 - 1e-12, "psi {psi} -> {t}");
        }
    }
}

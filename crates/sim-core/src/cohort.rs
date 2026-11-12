//! Allelic regulation priors, differential expression (`DE`), NMD weights, and Case-Control cohort simulation.

use rand::Rng;
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;
use serde::{Deserialize, Serialize};

use std::collections::{HashMap, HashSet};

use crate::config::{ScenarioPreset, SimConfig, SimError, derive_rng_seed};
use crate::engine::simulate_run_with_de;
use crate::genome::{
    ReferenceData, SpliceEventKind, Strand, Transcript, build_synthetic_reference,
};
use crate::haplotype::{
    AllelicRegime, AsjTruth, DifferentialGeneTruth, GeneAseTruth, JunctionTruth, PhasedVariant,
    SpliceOutlierTruth, synthesize_phased_variants,
};
use crate::math::{sample_beta, sample_gamma, usize_to_f64};
use crate::molecules::gc_survival_multiplier;
use crate::read_gen::{PreparedTx, SimRunOutput};

/// Single simulated sample inside a Case-vs-Control cohort run.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CohortSampleRun {
    /// Sample identifier (`CTRL_01`..`CTRL_N` or `CASE_01`..`CASE_M`).
    pub sample_id: String,
    /// True if this sample belongs to the disease/perturbation case group.
    pub is_case: bool,
    /// Sequencing center / latent batch identifier (`0` when unbatched, `1..=q` when batched).
    pub batch_id: usize,
    /// Sample-specific configuration.
    pub sample_cfg: SimConfig,
    /// Complete simulated output bundle for this sample.
    pub output: SimRunOutput,
    /// Per-gene total simulated molecule counts `(gene_id, read_count)`.
    pub gene_read_counts: Vec<(String, usize)>,
}

/// Complete output of a multi-sample Case-vs-Control cohort simulation.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CohortRunOutput {
    /// Shared reference genome and isoform annotation.
    pub reference: ReferenceData,
    /// Ground-truth per-gene differential expression and NMD table.
    pub de_truth: Vec<DifferentialGeneTruth>,
    /// Control group sample simulation outputs (`CTRL_01..CTRL_N`).
    pub controls: Vec<CohortSampleRun>,
    /// Case group sample simulation outputs (`CASE_01..CASE_M`).
    pub cases: Vec<CohortSampleRun>,
}

/// Draw per-gene ASE truth (`pi_g` and `AllelicRegime`) across all genes in `reference`.
#[must_use]
pub fn build_gene_ase_priors(cfg: &SimConfig, reference: &ReferenceData) -> Vec<GeneAseTruth> {
    let mut rng = ChaCha8Rng::from_seed(derive_rng_seed(cfg.seed, "ase", &cfg.sample_id, 0));
    let mut genes: Vec<(String, String)> = reference
        .transcripts
        .iter()
        .map(|t| (t.gene_id.clone(), t.chrom.clone()))
        .collect();
    genes.sort();
    genes.dedup();

    let force_null = cfg.scenario == Some(ScenarioPreset::AseFdrNull);
    let mut mono_left = if force_null {
        0
    } else {
        cfg.monoallelic_gene_count
    };

    genes
        .into_iter()
        .enumerate()
        .map(|(idx, (gene_id, chrom))| {
            let cryptic_tx = reference.transcripts.iter().find(|t| {
                t.gene_id == gene_id && t.event_kind == SpliceEventKind::CrypticPseudoexon
            });
            let (regime, pi_truth, is_skewed) = if force_null {
                (
                    AllelicRegime::Balanced,
                    sample_beta(&mut rng, 50.0, 50.0).clamp(0.05, 0.95),
                    false,
                )
            } else if let Some(c_tx) = cryptic_tx {
                let pi_pre = sample_beta(&mut rng, 50.0, 50.0).clamp(0.46, 0.54);
                let surv_h1 = (1.0 - c_tx.psi_h1) + c_tx.psi_h1 * c_tx.nmd_survival;
                let surv_h2 = (1.0 - c_tx.psi_h2) + c_tx.psi_h2 * c_tx.nmd_survival;
                let denom = (pi_pre * surv_h1 + (1.0 - pi_pre) * surv_h2).max(1e-9);
                let pi_post = (pi_pre * surv_h1 / denom).clamp(0.02, 0.98);
                (
                    AllelicRegime::NmdDepleted,
                    pi_post,
                    (pi_post - 0.5).abs() > 0.08,
                )
            } else if mono_left > 0 {
                mono_left -= 1;
                let pi = if idx.is_multiple_of(2) {
                    rng.gen_range(0.96..=0.99)
                } else {
                    rng.gen_range(0.01..=0.04)
                };
                (AllelicRegime::Monoallelic, pi, true)
            } else {
                sample_cis_or_balanced(&mut rng, cfg, idx)
            };
            GeneAseTruth {
                gene_id,
                chrom,
                regime,
                pi_truth,
                h1_reads: 0,
                h2_reads: 0,
                is_skewed,
            }
        })
        .collect()
}

fn sample_cis_or_balanced<R: Rng + ?Sized>(
    rng: &mut R,
    cfg: &SimConfig,
    idx: usize,
) -> (AllelicRegime, f64, bool) {
    let skew_prob = cfg.ase_skew_fraction.clamp(0.0, 1.0);
    let is_cis = skew_prob > 0.0 && (idx == 3 || rng.gen_range(0.0..1.0) < skew_prob);
    if is_cis {
        let pi = if idx.is_multiple_of(2) {
            sample_beta(rng, 8.0, 3.0)
        } else {
            sample_beta(rng, 3.0, 8.0)
        };
        (AllelicRegime::CisEqtl, pi.clamp(0.05, 0.95), true)
    } else {
        (
            AllelicRegime::Balanced,
            sample_beta(rng, 50.0, 50.0).clamp(0.05, 0.95),
            false,
        )
    }
}

/// Build per-gene differential expression (`DE`) and toxic-exon NMD truth rows.
#[must_use]
pub fn build_de_truth(
    cfg: &SimConfig,
    reference: &ReferenceData,
    variants: &[PhasedVariant],
    ase_truth: &[GeneAseTruth],
) -> Vec<DifferentialGeneTruth> {
    if ase_truth.is_empty() {
        return Vec::new();
    }
    let raw_ctrl: Vec<f64> = (0..ase_truth.len())
        .map(|i| 150.0 + 15.0 * usize_to_f64(i % 3))
        .collect();
    let ctrl_sum: f64 = raw_ctrl.iter().sum::<f64>().max(1e-9);
    let mut de_left = cfg.de_gene_count;

    ase_truth
        .iter()
        .enumerate()
        .map(|(idx, ase)| {
            let control_tpm = raw_ctrl[idx] / ctrl_sum * 1_000_000.0;
            let cryptic_tx = reference.transcripts.iter().find(|t| {
                t.gene_id == ase.gene_id && t.event_kind == SpliceEventKind::CrypticPseudoexon
            });
            if let Some(c_tx) = cryptic_tx {
                build_toxic_de_row(ase, control_tpm, c_tx, variants)
            } else {
                build_nontoxic_de_row(ase, control_tpm, &mut de_left)
            }
        })
        .collect()
}

fn build_toxic_de_row(
    ase: &GeneAseTruth,
    control_tpm: f64,
    c_tx: &Transcript,
    variants: &[PhasedVariant],
) -> DifferentialGeneTruth {
    let surv_h1 = (1.0 - c_tx.psi_h1) + c_tx.psi_h1 * c_tx.nmd_survival;
    let surv_h2 = (1.0 - c_tx.psi_h2) + c_tx.psi_h2 * c_tx.nmd_survival;
    let fc = f64::midpoint(surv_h1, surv_h2).max(0.05);
    let log2_fc = fc.log2();
    let case_tpm = control_tpm * fc;
    let span =
        c_tx.exons.first().map_or(0, |e| e.start_0b)..c_tx.exons.last().map_or(0, |e| e.end_0b);
    let event_var = variants
        .iter()
        .find(|v| v.event_id.is_some() && v.chrom == ase.chrom && span.contains(&v.pos_0b));
    let expected_pos = c_tx.exons.get(2).map(|e| e.start_0b.saturating_sub(2));
    let causal_variant_pos_0b = event_var.map(|v| v.pos_0b).or(expected_pos);

    DifferentialGeneTruth {
        gene_id: ase.gene_id.clone(),
        chrom: ase.chrom.clone(),
        regime: ase.regime,
        control_tpm,
        case_tpm,
        log2_fc,
        nmd_survival_h1: c_tx.nmd_survival,
        has_toxic_exon: true,
        causal_variant_pos_0b,
        is_de: log2_fc.abs() > 0.05,
    }
}

fn build_nontoxic_de_row(
    ase: &GeneAseTruth,
    control_tpm: f64,
    de_left: &mut usize,
) -> DifferentialGeneTruth {
    let (log2_fc, is_de) = if *de_left > 0 {
        let sign = if (*de_left).is_multiple_of(2) {
            1.15
        } else {
            -1.10
        };
        *de_left -= 1;
        (sign, true)
    } else {
        (0.0, false)
    };
    let case_tpm = control_tpm * 2.0_f64.powf(log2_fc);
    DifferentialGeneTruth {
        gene_id: ase.gene_id.clone(),
        chrom: ase.chrom.clone(),
        regime: ase.regime,
        control_tpm,
        case_tpm,
        log2_fc,
        nmd_survival_h1: 1.0,
        has_toxic_exon: false,
        causal_variant_pos_0b: None,
        is_de,
    }
}

/// Per-gene context shared by all isoforms (cryptic isoform, non-cryptic `Psi` mass, priors).
struct GeneCtx<'a> {
    cryptic: Option<&'a Transcript>,
    psi_sum: (f64, f64),
    expr: f64,
    pi: f64,
}

fn gene_contexts<'a>(
    txs: &[&'a Transcript],
    ase_truth: &[GeneAseTruth],
    de_truth: &[DifferentialGeneTruth],
) -> HashMap<&'a str, GeneCtx<'a>> {
    let de: HashMap<&str, f64> = de_truth
        .iter()
        .map(|d| (d.gene_id.as_str(), d.case_tpm.max(1.0)))
        .collect();
    let ase: HashMap<&str, f64> = ase_truth
        .iter()
        .map(|a| (a.gene_id.as_str(), a.pi_truth))
        .collect();
    let mut ctx: HashMap<&str, GeneCtx<'_>> = HashMap::new();
    for &tx in txs {
        let g = ctx.entry(tx.gene_id.as_str()).or_insert_with(|| GeneCtx {
            cryptic: None,
            psi_sum: (0.0, 0.0),
            expr: de.get(tx.gene_id.as_str()).copied().unwrap_or(150_000.0),
            pi: ase.get(tx.gene_id.as_str()).copied().unwrap_or(0.5),
        });
        if tx.event_kind == SpliceEventKind::CrypticPseudoexon {
            g.cryptic.get_or_insert(tx);
        } else if tx.baseline_psi > 0.0 {
            g.psi_sum.0 += tx.psi_h1;
            g.psi_sum.1 += tx.psi_h2;
        }
    }
    ctx
}

/// Haplotype-resolved molecule weights `(weight_h1, weight_h2)` for one isoform.
fn tx_haplotype_weights(tx: &Transcript, g: &GeneCtx<'_>) -> (f64, f64) {
    if tx.baseline_psi <= 0.0 || (tx.psi_h1 <= 0.0 && tx.psi_h2 <= 0.0) {
        return (0.0, 0.0);
    }
    let share1 = tx.psi_h1 / g.psi_sum.0.max(1e-9);
    let share2 = tx.psi_h2 / g.psi_sum.1.max(1e-9);
    if let Some(c_tx) = g.cryptic {
        let surv_h1 = (1.0 - c_tx.psi_h1) + c_tx.psi_h1 * c_tx.nmd_survival;
        let surv_h2 = (1.0 - c_tx.psi_h2) + c_tx.psi_h2 * c_tx.nmd_survival;
        let norm = f64::midpoint(surv_h1, surv_h2).max(1e-9);
        if tx.event_kind == SpliceEventKind::CrypticPseudoexon {
            let w1 = g.expr * (0.5 * c_tx.psi_h1 * c_tx.nmd_survival) / norm;
            let w2 = g.expr * (0.5 * c_tx.psi_h2 * c_tx.nmd_survival) / norm;
            return (w1, w2);
        }
        let w1 = g.expr * (0.5 * (1.0 - c_tx.psi_h1) * share1 * tx.nmd_survival) / norm;
        let w2 = g.expr * (0.5 * (1.0 - c_tx.psi_h2) * share2 * tx.nmd_survival) / norm;
        return (w1, w2);
    }
    let w = g.expr * tx.nmd_survival;
    (w * g.pi * share1, w * (1.0 - g.pi) * share2)
}

/// Build `(cdf, hap_prob_h1)` over prepared transcripts in `O(T)` (GC survival folded in).
#[must_use]
pub fn build_tx_sampling_cdf(
    prepared: &[PreparedTx],
    ase_truth: &[GeneAseTruth],
    de_truth: &[DifferentialGeneTruth],
    gc_bias_strength: f64,
) -> (Vec<f64>, Vec<f64>) {
    let txs: Vec<&Transcript> = prepared.iter().map(|p| &p.tx).collect();
    let ctx = gene_contexts(&txs, ase_truth, de_truth);
    let raw: Vec<(f64, f64)> = prepared
        .iter()
        .map(|p| {
            let (w1, w2) = ctx
                .get(p.tx.gene_id.as_str())
                .map_or((0.0, 0.0), |g| tx_haplotype_weights(&p.tx, g));
            let m = gc_survival_multiplier(p.gc_frac, gc_bias_strength);
            let (s1, s2) = p.tx.hap_survival;
            (w1 * m * s1, w2 * m * s2)
        })
        .collect();
    let total: f64 = raw.iter().map(|(w1, w2)| w1 + w2).sum();
    let denom = if total > 0.0 { total } else { 1.0 };
    let mut cdf = Vec::with_capacity(raw.len());
    let mut hap_probs = Vec::with_capacity(raw.len());
    let mut acc = 0.0_f64;
    let last_pos = raw.iter().rposition(|(w1, w2)| w1 + w2 > 0.0);
    for (idx, &(w1, w2)) in raw.iter().enumerate() {
        let w = w1 + w2;
        acc += w / denom;
        if Some(idx) == last_pos {
            acc = 1.0;
        }
        cdf.push(acc.min(1.0));
        hap_probs.push(if w > 0.0 {
            (w1 / w).clamp(0.0, 1.0)
        } else {
            0.5
        });
    }
    (cdf, hap_probs)
}

/// Build `FRASER 2.0`-style zero-sum splicing outlier cohort records.
#[must_use]
pub fn build_cohort_outliers(
    cfg: &SimConfig,
    junctions: &[JunctionTruth],
) -> Vec<SpliceOutlierTruth> {
    let mut rng = ChaCha8Rng::from_seed(derive_rng_seed(cfg.seed, "outliers", &cfg.sample_id, 0));
    let mut rows = Vec::new();
    let n_samples = cfg.cohort_samples.max(1);
    let mut outlier_budget = cfg.cohort_outlier_count;

    for s_idx in 0..n_samples {
        let sample_id = if s_idx == 0 {
            cfg.sample_id.clone()
        } else {
            format!("{}_COHORT_{:02}", cfg.sample_id, s_idx + 1)
        };
        for (j_idx, j) in junctions.iter().take(6).enumerate() {
            let is_outlier = outlier_budget > 0 && s_idx == 0 && j_idx < cfg.cohort_outlier_count;
            if is_outlier {
                outlier_budget = outlier_budget.saturating_sub(1);
            }
            let delta = if is_outlier {
                let mag = 0.35 + 0.10 * usize_to_f64(j_idx % 3);
                if j.psi_truth > 0.5 { -mag } else { mag }
            } else {
                (sample_beta(&mut rng, 30.0, 30.0) - 0.5) * 0.06
            };
            let sample_psi = (j.psi_truth + delta).clamp(0.01, 0.99);
            let nmd = if is_outlier {
                sample_beta(&mut rng, 3.0, 7.0).clamp(0.15, 0.75)
            } else {
                1.0
            };
            rows.push(SpliceOutlierTruth {
                sample_id: sample_id.clone(),
                gene_id: j.gene_id.clone(),
                junction_id: j.junction_id.clone(),
                chrom: j.chrom.clone(),
                intron_start_0b: j.intron_start_0b,
                intron_end_0b: j.intron_end_0b,
                baseline_psi: j.psi_truth,
                sample_psi,
                delta_psi: sample_psi - j.psi_truth,
                nmd_attenuation: nmd,
                is_outlier,
            });
        }
    }
    rows
}

/// Simulate a multi-sample Case-vs-Control cohort (`CTRL_01..CTRL_N` and `CASE_01..CASE_M`).
pub fn simulate_case_control_cohort(
    cfg: &SimConfig,
    n_controls: usize,
    n_cases: usize,
) -> Result<CohortRunOutput, SimError> {
    cfg.validate()?;
    if n_controls == 0 || n_cases == 0 {
        return Err(SimError::InvalidInput(String::from(
            "n_controls and n_cases must both be >= 1",
        )));
    }
    let reference = build_synthetic_reference(cfg);
    let variants = synthesize_phased_variants(cfg, &reference);
    let ase_truth = build_gene_ase_priors(cfg, &reference);
    let de_truth = build_de_truth(cfg, &reference, &variants, &ase_truth);

    let mut controls = Vec::with_capacity(n_controls);
    for idx in 0..n_controls {
        let sample_id = format!("CTRL_{:02}", idx + 1);
        controls.push(simulate_cohort_sample(
            cfg,
            &reference,
            &variants,
            &de_truth,
            (&sample_id, idx, false),
        )?);
    }
    let mut cases = Vec::with_capacity(n_cases);
    for idx in 0..n_cases {
        let sample_id = format!("CASE_{:02}", idx + 1);
        cases.push(simulate_cohort_sample(
            cfg,
            &reference,
            &variants,
            &de_truth,
            (&sample_id, idx, true),
        )?);
    }
    Ok(CohortRunOutput {
        reference,
        de_truth,
        controls,
        cases,
    })
}

fn simulate_cohort_sample(
    base_cfg: &SimConfig,
    reference: &ReferenceData,
    variants: &[PhasedVariant],
    de_truth: &[DifferentialGeneTruth],
    sample_spec: (&str, usize, bool),
) -> Result<CohortSampleRun, SimError> {
    let (sample_id, rep_idx, is_case) = sample_spec;
    let mut sample_cfg = base_cfg.clone();
    sample_cfg.sample_id = String::from(sample_id);
    sample_cfg.seed = base_cfg
        .seed
        .wrapping_add(if is_case { 500 } else { 100 })
        .wrapping_add(rep_idx as u64);
    let batch_id = if base_cfg.cohort_batch_factors > 0 {
        (rep_idx % base_cfg.cohort_batch_factors) + 1
    } else {
        0
    };

    let mut rng = ChaCha8Rng::from_seed(derive_rng_seed(
        sample_cfg.seed,
        "cohort_nb",
        sample_id,
        rep_idx as u64,
    ));
    let mut sample_ref = reference.clone();
    if !is_case {
        for tx in &mut sample_ref.transcripts {
            if tx.event_kind == SpliceEventKind::CrypticPseudoexon {
                tx.psi_h1 = 0.02;
                tx.psi_h2 = 0.02;
                tx.nmd_survival = 1.0;
            }
        }
    }
    let sample_de = build_sample_de(
        &mut rng,
        de_truth,
        is_case,
        (base_cfg.seed, batch_id, base_cfg.cohort_batch_factors),
    );

    let output = simulate_run_with_de(
        &sample_cfg,
        Some(sample_ref),
        Some(variants.to_vec()),
        Some(sample_de),
    )?;
    let gene_read_counts = output
        .ase_truth
        .iter()
        .map(|g| (g.gene_id.clone(), g.h1_reads + g.h2_reads))
        .collect();

    Ok(CohortSampleRun {
        sample_id: String::from(sample_id),
        is_case,
        batch_id,
        sample_cfg,
        output,
        gene_read_counts,
    })
}

fn build_sample_de<R: Rng + ?Sized>(
    rng: &mut R,
    de_truth: &[DifferentialGeneTruth],
    is_case: bool,
    batch_spec: (u64, usize, usize),
) -> Vec<DifferentialGeneTruth> {
    let (seed, batch_id, q_factors) = batch_spec;
    de_truth
        .iter()
        .enumerate()
        .map(|(g_idx, d)| {
            let base_tpm = if is_case { d.case_tpm } else { d.control_tpm };
            let gamma_mult = sample_gamma(rng, 25.0, 1.0 / 25.0).clamp(0.4, 2.5);
            let batch_mult = latent_batch_multiplier(seed, batch_id, g_idx, q_factors);
            let mut row = d.clone();
            row.case_tpm = base_tpm * gamma_mult * batch_mult;
            if !is_case && row.has_toxic_exon {
                row.regime = AllelicRegime::Balanced;
                row.nmd_survival_h1 = 1.0;
            }
            row
        })
        .collect()
}

fn latent_batch_multiplier(seed: u64, batch_id: usize, gene_idx: usize, q_factors: usize) -> f64 {
    if batch_id == 0 || q_factors == 0 {
        return 1.0;
    }
    let mut dot = 0.0_f64;
    for k in 0..q_factors {
        let mut h_rng = ChaCha8Rng::from_seed(derive_rng_seed(
            seed,
            "batch_h",
            "LATENT",
            (batch_id * 31 + k) as u64,
        ));
        let mut w_rng = ChaCha8Rng::from_seed(derive_rng_seed(
            seed,
            "batch_w",
            "LATENT",
            (gene_idx * 31 + k) as u64,
        ));
        let h_sk = (sample_beta(&mut h_rng, 4.0, 4.0) - 0.5) * 0.45;
        let w_gk = (sample_beta(&mut w_rng, 4.0, 4.0) - 0.5) * 0.45;
        dot += h_sk * w_gk;
    }
    2.0_f64.powf(dot).clamp(0.5, 2.0)
}

/// Build `JunctionTruth` and `AsjTruth` tables from streamed per-haplotype junction counts.
#[must_use]
pub(crate) fn build_junction_and_asj_tables(
    reference: &ReferenceData,
    junction_hap: &HashMap<(String, usize, usize), (usize, usize)>,
) -> (Vec<JunctionTruth>, Vec<AsjTruth>) {
    let mut j_rows = Vec::new();
    let mut asj_rows = Vec::new();
    let mut seen = HashSet::new();
    for tx in &reference.transcripts {
        let Some(seq) = reference.chrom_seq(&tx.chrom) else {
            continue;
        };
        for (intron_start, intron_end) in tx.introns() {
            let j_id = format!(
                "{}:{}-{}:{}",
                tx.chrom,
                intron_start,
                intron_end,
                tx.strand.as_char()
            );
            if !seen.insert(j_id.clone()) {
                continue;
            }
            let (h1_cnt, h2_cnt) = junction_hap
                .get(&(tx.chrom.clone(), intron_start, intron_end))
                .copied()
                .unwrap_or((0, 0));
            let motif = extract_intron_motif(seq, intron_start, intron_end, tx.strand);
            j_rows.push(JunctionTruth {
                junction_id: j_id.clone(),
                gene_id: tx.gene_id.clone(),
                tx_id: tx.tx_id.clone(),
                chrom: tx.chrom.clone(),
                intron_start_0b: intron_start,
                intron_end_0b: intron_end,
                strand: tx.strand,
                motif,
                event_kind: tx.event_kind,
                is_annotated: tx.is_annotated,
                psi_truth: tx.baseline_psi,
                read_count: h1_cnt + h2_cnt,
            });
            let (psi_h1, psi_h2) = if h1_cnt + h2_cnt > 0 {
                let total = usize_to_f64(h1_cnt + h2_cnt);
                (usize_to_f64(h1_cnt) / total, usize_to_f64(h2_cnt) / total)
            } else {
                (tx.psi_h1, tx.psi_h2)
            };
            asj_rows.push(AsjTruth {
                junction_id: j_id,
                gene_id: tx.gene_id.clone(),
                chrom: tx.chrom.clone(),
                intron_start_0b: intron_start,
                intron_end_0b: intron_end,
                strand: tx.strand,
                psi_h1,
                psi_h2,
                delta_psi: psi_h1 - psi_h2,
                h1_reads: h1_cnt,
                h2_reads: h2_cnt,
            });
        }
    }
    (j_rows, asj_rows)
}

fn extract_intron_motif(seq: &[u8], start_0b: usize, end_0b: usize, strand: Strand) -> String {
    if end_0b <= start_0b + 4 || end_0b > seq.len() {
        return String::from("NN-NN");
    }
    match strand {
        Strand::Plus => format!(
            "{}{}-{}{}",
            char::from(seq[start_0b]),
            char::from(seq[start_0b + 1]),
            char::from(seq[end_0b - 2]),
            char::from(seq[end_0b - 1])
        ),
        Strand::Minus => {
            let rc = |b: u8| match b {
                b'A' => 'T',
                b'T' => 'A',
                b'C' => 'G',
                b'G' => 'C',
                _ => 'N',
            };
            format!(
                "{}{}-{}{}",
                rc(seq[end_0b - 1]),
                rc(seq[end_0b - 2]),
                rc(seq[start_0b + 1]),
                rc(seq[start_0b])
            )
        }
    }
}

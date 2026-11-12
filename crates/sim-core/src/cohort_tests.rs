//! Cohort model tests on realised molecule draws (the reads' gene of origin), not on the plan.

use std::collections::HashMap;

use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

use crate::cohort_model::{CohortDesign, CohortPlan, plan_cohort};
use crate::config::SimConfig;
use crate::engine::{RunPlan, plan_run};
use crate::genome::{Chrom, Exon, ReferenceData, SpliceEventKind, Strand, Transcript};
use crate::math::usize_to_f64;
use crate::molecules::sample_molecule;

/// `n` two-exon single-isoform genes on one random chromosome.
fn many_gene_reference(n: usize) -> ReferenceData {
    let mut rng = ChaCha8Rng::seed_from_u64(7);
    let seq: Vec<u8> = (0..n * 1500 + 500)
        .map(|_| b"ACGT"[rng.gen_range(0..4)])
        .collect();
    let transcripts = (0..n)
        .map(|g| {
            let s = 200 + g * 1500;
            Transcript {
                tx_id: format!("T{g:04}"),
                gene_id: format!("G{g:04}"),
                chrom: String::from("c1"),
                strand: Strand::Plus,
                exons: vec![
                    Exon {
                        start_0b: s,
                        end_0b: s + 400,
                    },
                    Exon {
                        start_0b: s + 700,
                        end_0b: s + 1100,
                    },
                ],
                event_kind: SpliceEventKind::Annotated,
                baseline_psi: 1.0,
                psi_h1: 1.0,
                psi_h2: 1.0,
                nmd_survival: 1.0,
                hap_survival: (1.0, 1.0),
                is_annotated: true,
            }
        })
        .collect();
    ReferenceData {
        chroms: vec![Chrom {
            name: String::from("c1"),
            seq,
        }],
        transcripts,
    }
}

fn quiet_design(samples: usize, depth: f64) -> CohortDesign {
    CohortDesign {
        samples,
        depth,
        latent_factors: 0,
        dispersion_scatter_sd: 0.0,
        de_fraction: 0.0,
        expression_outlier_freq: 0.0,
        splicing_outlier_freq: 0.0,
        ..CohortDesign::default()
    }
}

/// Realised molecules per `(sample, gene)` via the engine's own molecule sampler.
fn realised_counts(cfg: &SimConfig, plan: &mut RunPlan, cohort: &CohortPlan) -> Vec<Vec<f64>> {
    let gene_idx: HashMap<&str, usize> = cohort
        .genes
        .iter()
        .enumerate()
        .map(|(i, g)| (g.gene_id.as_str(), i))
        .collect();
    (0..cohort.samples.len())
        .map(|i| {
            let s_cfg = cohort.sample_config(cfg, i);
            plan.set_expression(&s_cfg, &cohort.sample_expression(i));
            let mut row = vec![0.0; cohort.genes.len()];
            for m in 0..s_cfg.read_count {
                let mol = sample_molecule(&s_cfg, &plan.cdf, &plan.prepared, m);
                row[gene_idx[plan.prepared[mol.tx_idx].tx.gene_id.as_str()]] += 1.0;
            }
            row
        })
        .collect()
}

fn setup(design: &CohortDesign) -> (SimConfig, RunPlan, CohortPlan) {
    let cfg = SimConfig::default();
    let reference = many_gene_reference(150);
    let plan = plan_run(&cfg, Some(reference), Some(Vec::new()), None).expect("plan");
    let cohort = plan_cohort(&cfg, design, &plan.reference, None).expect("cohort");
    (cfg, plan, cohort)
}

fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(f64::total_cmp);
    v[v.len().div_euclid(2)]
}

#[test]
fn realised_counts_follow_dispersion_trend() {
    let design = quiet_design(30, 100_000.0);
    let (cfg, mut plan, cohort) = setup(&design);
    let counts = realised_counts(&cfg, &mut plan, &cohort);
    // Unbiased moment estimate per gene: mean_i[((K - mu)^2 - mu) / mu^2] vs alpha(mu) = a0 + a1/mu.
    let mut ratios: Vec<(f64, f64)> = Vec::new();
    for (g, gene) in cohort.genes.iter().enumerate() {
        let base = design.depth * gene.q;
        if base < 20.0 {
            continue;
        }
        let est: f64 = cohort
            .samples
            .iter()
            .zip(&counts)
            .map(|(s, row)| {
                let mu = gene.mean_for(s);
                ((row[g] - mu).powi(2) - mu) / (mu * mu)
            })
            .sum::<f64>()
            / usize_to_f64(cohort.samples.len());
        ratios.push((base, est / gene.dispersion));
    }
    assert!(
        ratios.len() > 60,
        "need enough expressed genes, got {}",
        ratios.len()
    );
    ratios.sort_by(|a, b| a.0.total_cmp(&b.0));
    let half = ratios.len().div_euclid(2);
    let low = median(ratios[..half].iter().map(|r| r.1).collect());
    let high = median(ratios[half..].iter().map(|r| r.1).collect());
    assert!((0.7..1.4).contains(&low), "low-mean alpha ratio {low}");
    assert!((0.7..1.4).contains(&high), "high-mean alpha ratio {high}");
}

#[test]
fn expression_outliers_are_extreme_in_realised_counts() {
    let design = CohortDesign {
        expression_outlier_freq: 0.01,
        expression_outlier_z: 4.0,
        ..quiet_design(16, 50_000.0)
    };
    let (cfg, mut plan, cohort) = setup(&design);
    assert!(cohort.expression_outliers.len() >= 5);
    let counts = realised_counts(&cfg, &mut plan, &cohort);
    let lib_mean = cohort.samples.iter().map(|s| s.library_size).sum::<f64>()
        / usize_to_f64(cohort.samples.len());
    let norm = |i: usize, g: usize| {
        (counts[i][g] / (cohort.samples[i].library_size / lib_mean) + 1.0).log2()
    };
    let mut extreme = 0usize;
    for o in &cohort.expression_outliers {
        let others: Vec<f64> = (0..cohort.samples.len())
            .filter(|&i| i != o.sample_idx)
            .map(|i| norm(i, o.gene_idx))
            .collect();
        let m = others.iter().sum::<f64>() / usize_to_f64(others.len());
        let sd = (others.iter().map(|x| (x - m).powi(2)).sum::<f64>()
            / usize_to_f64(others.len() - 1))
        .sqrt()
        .max(1e-6);
        let z = (norm(o.sample_idx, o.gene_idx) - m) / sd;
        extreme += usize::from(z * o.z.signum() > 2.0);
    }
    let frac = usize_to_f64(extreme) / usize_to_f64(cohort.expression_outliers.len());
    assert!(
        frac >= 0.8,
        "only {frac} of outliers extreme in realised counts"
    );
}

#[test]
fn outlier_truth_only_references_simulated_samples_and_genes() {
    let design = CohortDesign {
        samples: 4,
        depth: 1_000.0,
        expression_outlier_freq: 0.2,
        splicing_outlier_freq: 0.5,
        ..CohortDesign::default()
    };
    let cfg = SimConfig::default();
    let plan = plan_run(&cfg, None, None, None).expect("plan");
    let cohort = plan_cohort(&cfg, &design, &plan.reference, None).expect("cohort");
    assert!(cohort.splicing_outliers.len() > 1);
    for o in &cohort.expression_outliers {
        assert!(o.sample_idx < 4 && o.gene_idx < cohort.genes.len());
    }
    for o in &cohort.splicing_outliers {
        assert!(o.sample_idx < 4);
        let gene_txs: Vec<&str> = plan
            .reference
            .transcripts
            .iter()
            .filter(|t| t.gene_id == o.gene_id)
            .map(|t| t.tx_id.as_str())
            .collect();
        assert!(
            o.tx_multipliers
                .iter()
                .all(|(t, _)| gene_txs.contains(&t.as_str()))
        );
        assert!((o.target_psi - o.baseline_psi).abs() >= 0.2 - 1e-9);
    }
    let again = plan_cohort(&cfg, &design, &plan.reference, None).expect("cohort");
    assert_eq!(cohort, again, "cohort plan must be deterministic");
}

#[test]
fn sample_event_validation_rejects_unknown_samples_ids_and_fields() {
    let ev = |sample: &str, id: &str, extra: &str| {
        format!(
            "samples = 3\ncases = 1\n[[sample_event]]\nsample = \"{sample}\"\nid = \"{id}\"\n\
             kind = \"ptc_nmd\"\ngene = \"GENE3\"\n{extra}"
        )
    };
    let ok = CohortDesign::from_toml_str(&ev("CASE_01", "P", "")).expect("valid");
    assert_eq!(ok.private_events("CASE_01").len(), 1);
    assert_eq!(ok.private_events("CTRL_01").len(), 0);
    let err = CohortDesign::from_toml_str(&ev("CASE_02", "P", "")).expect_err("unknown sample");
    assert!(
        err.to_string().contains("unknown sample 'CASE_02'"),
        "{err}"
    );
    assert!(CohortDesign::from_toml_str(&ev("CASE_01", "P", "nmd_escap = 0.2\n")).is_err());
    let dup = format!(
        "{}[[sample_event]]\nsample = \"CTRL_01\"\nid = \"P\"\nkind = \"monoallelic\"\ngene = \"GENE2\"\n",
        ev("CASE_01", "P", "")
    );
    assert!(
        CohortDesign::from_toml_str(&dup).is_err(),
        "duplicate private id"
    );
    // Private ids must not collide with shared `[[event]]` ids either.
    let cfg = SimConfig {
        event: crate::events::parse_events_toml(
            "[[event]]\nid = \"P\"\nkind = \"monoallelic\"\ngene = \"GENE2\"\n",
        )
        .expect("events"),
        ..SimConfig::default()
    };
    let plan = plan_run(&cfg, None, None, None).expect("plan");
    assert!(plan_cohort(&cfg, &ok, &plan.reference, None).is_err());
    assert!(
        ok.to_toml_string()
            .expect("toml")
            .contains("[[sample_event]]")
    );
}

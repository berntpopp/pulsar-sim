//! `H3` alignment and variant perturbations for evaluator sensitivity verification.

use sim_core::{CigarOp, PhasedVariant, RnaEditingSite, TruthAlignment};

/// Perturbation 1: shift the first spliced junction (`N`) by `+4 bp` (`H3`).
#[must_use]
pub fn perturb_shift_junction(alns: &[TruthAlignment]) -> Vec<TruthAlignment> {
    let mut out = alns.to_vec();
    for a in &mut out {
        if let Some(pos) = a.cigar.iter().position(|op| matches!(op, CigarOp::N(_)))
            && let CigarOp::N(n) = a.cigar[pos]
        {
            a.cigar[pos] = CigarOp::N(n + 4);
            break;
        }
    }
    out
}

/// Perturbation 2: drop the indels (`I`/`D`) of the first read that has any (`H3`).
#[must_use]
pub fn perturb_drop_indel(alns: &[TruthAlignment]) -> Vec<TruthAlignment> {
    let mut out = alns.to_vec();
    // Every indel of that read: a surviving same-length indel on the read could still match the
    // dropped one along a shifted diagonal (`same_indel_event`).
    if let Some(a) = out.iter_mut().find(|a| {
        a.cigar
            .iter()
            .any(|op| matches!(op, CigarOp::I(_) | CigarOp::D(_)))
    }) {
        for op in &mut a.cigar {
            if matches!(op, CigarOp::I(_) | CigarOp::D(_)) {
                *op = CigarOp::M(op.len());
                a.nm = a.nm.saturating_add(1);
            }
        }
    }
    out
}

/// Perturbation 3: mark the first mate alignment as unmapped (`FLAG |= 0x4`) (`H3`).
#[must_use]
pub fn perturb_unmap_mate(alns: &[TruthAlignment]) -> Vec<TruthAlignment> {
    let mut out = alns.to_vec();
    if let Some(first) = out.first_mut() {
        first.flag |= 0x4;
    }
    out
}

/// Perturbation 4: flip the haplotype `HP:i` tag on one read (`H3`).
#[must_use]
pub fn perturb_swap_hp(alns: &[TruthAlignment]) -> Vec<TruthAlignment> {
    let mut out = alns.to_vec();
    if let Some(first) = out.first_mut() {
        first.hp = if first.hp == 1 { 2 } else { 1 };
    }
    out
}

/// Perturbation 5: inject a false germline SNP call at the first RNA editing site (`H3`).
#[must_use]
pub fn perturb_editing_false_snp(
    vars: &[PhasedVariant],
    editing_sites: &[RnaEditingSite],
) -> Vec<PhasedVariant> {
    let mut out = vars.to_vec();
    if let Some(ed) = editing_sites.first() {
        out.push(PhasedVariant {
            chrom: ed.chrom.clone(),
            pos_0b: ed.pos_0b,
            ref_bases: vec![ed.ref_base],
            alt_bases: vec![ed.edited_base],
            h1_alt: true,
            h2_alt: false,
            phase_set: 1,
            event_id: None,
        });
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::score_bundle;
    use sim_core::{ScenarioPreset, SimConfig, simulate_run};
    use sim_io::LoadedTruthBundle;

    fn make_test_bundle() -> LoadedTruthBundle {
        let mut cfg = SimConfig::for_scenario(ScenarioPreset::ShortIndelGrid);
        cfg.read_count = 40;
        let run = simulate_run(&cfg, None, None).expect("sim run");
        LoadedTruthBundle {
            alignments: run.alignments,
            variants: run.variants,
            editing_sites: run.editing_sites,
            ase_truth: run.ase_truth,
            asj_truth: run.asj_truth,
            junction_truth: run.junction_truth,
            outlier_truth: run.outlier_truth,
            de_truth: run.de_truth,
        }
    }

    #[test]
    fn self_score_is_exact_h3() {
        let b = make_test_bundle();
        let r = score_bundle(&b, &b.alignments, Some(&b.variants));
        assert!((r.mapping_f1 - 1.0).abs() < 1e-9 && (r.base_cigar_accuracy - 1.0).abs() < 1e-9);
        assert!(r.edit_diff.abs() < 1e-9 && (r.junction_f1_0bp - 1.0).abs() < 1e-9);
        assert_eq!((r.snp_f1, r.indel_f1), (Some(1.0), Some(1.0)));
        assert!((r.cigar_indel_recall - 1.0).abs() < 1e-9);
        assert!(r.editing_fpr == Some(0.0) && r.mec_switch_error.abs() < 1e-9);
        assert!((r.ase_spearman_r - 1.0).abs() < 1e-9 && (r.asj_f1 - 1.0).abs() < 1e-9);

        let mut untagged = b.alignments.clone();
        for a in &mut untagged {
            a.gene_id.clear();
            a.hp = 0;
            a.ps = 0;
        }
        let u = score_bundle(&b, &untagged, Some(&b.variants));
        assert!(u.mec_switch_error < 0.05);
        // Zero-variant bundle must not leak ground-truth `t_aln.hp` into untagged alignments.
        let mut no_vars = b.clone();
        no_vars.variants.clear();
        let leaked = score_bundle(&no_vars, &untagged, Some(&[]));
        assert!(
            leaked.asj_f1.abs() < 1e-9,
            "untagged 0-variant alignments must not leak truth HP: {}",
            leaked.asj_f1
        );
    }

    #[test]
    fn duplicate_snps_cannot_exceed_f1_one_and_phasing_sorts_by_position() {
        let mut b = make_test_bundle();
        let snp = b.variants.iter().find(|v| v.is_snv()).expect("snp").clone();
        let mut lower_dup = snp.clone();
        lower_dup.ref_bases.make_ascii_lowercase();
        lower_dup.alt_bases.make_ascii_lowercase();
        b.variants = vec![snp.clone()];
        let r = score_bundle(&b, &b.alignments, Some(&[snp, lower_dup]));
        assert!(
            (r.snp_f1.expect("snp") - (2.0 / 3.0)).abs() < 1e-9,
            "duplicate SNP must score F1 = 2/3, got {:?}",
            r.snp_f1
        );
        // Flip HP on the second genomic half of one phase block; interleaved reads must still show
        // exactly one genomic switch rather than zero or random transitions.
        let ps = b.alignments[0].ps;
        let mut positions: Vec<usize> = b
            .alignments
            .iter()
            .filter(|a| a.ps == ps)
            .map(|a| a.pos_0b)
            .collect();
        positions.sort_unstable();
        let mid = positions[positions.len().div_euclid(2)];
        let mut switched = b.alignments.clone();
        for a in &mut switched {
            if a.ps == ps && a.pos_0b >= mid {
                a.hp = if a.hp == 1 { 2 } else { 1 };
            }
        }
        let s = score_bundle(&b, &switched, None);
        assert!(s.mec_switch_error > 0.0, "must detect genomic phase switch");
        // Distant unphased reads (hp=0, ps=0) must not create a fake chromosome-wide phase block.
        let base_n50 = score_bundle(&b, &b.alignments, None).phase_block_n50;
        let mut with_unphased = b.alignments.clone();
        if let Some(a) = with_unphased.last_mut() {
            (a.hp, a.ps, a.pos_0b) = (0, 0, a.pos_0b + 500_000);
        }
        let n50 = score_bundle(&b, &with_unphased, None).phase_block_n50;
        assert!(
            n50 <= base_n50 + 500,
            "unphased ps=0 read inflated phase_block_n50: {base_n50} -> {n50}"
        );
    }

    #[test]
    fn all_five_perturbations_degrade_target_metrics_h3() {
        let b = make_test_bundle();
        let p_junc = score_bundle(
            &b,
            &perturb_shift_junction(&b.alignments),
            Some(&b.variants),
        );
        // One read's +4 bp shift is a single-read junction: filtered from the set F1 (min support 2),
        // penalised by the per-read junction metrics.
        assert!(p_junc.read_junction_recall_0bp < 1.0 && p_junc.read_junction_precision_0bp < 1.0);
        assert!((p_junc.junction_f1_10bp - 1.0).abs() < 1e-9);

        let p_indel = score_bundle(&b, &perturb_drop_indel(&b.alignments), Some(&b.variants));
        assert!(
            p_indel.base_cigar_accuracy < 1.0
                && p_indel.cigar_indel_recall < 1.0
                && p_indel.edit_diff > 0.0
        );

        let p_mate = score_bundle(&b, &perturb_unmap_mate(&b.alignments), Some(&b.variants));
        assert!(p_mate.mapping_f1 < 1.0);

        let p_hp = score_bundle(&b, &perturb_swap_hp(&b.alignments), Some(&b.variants));
        assert!(p_hp.mec_switch_error > 0.0);

        let p_ed = score_bundle(
            &b,
            &b.alignments,
            Some(&perturb_editing_false_snp(&b.variants, &b.editing_sites)),
        );
        assert!(p_ed.editing_fpr > Some(0.0) && p_ed.snp_f1 < Some(1.0));
    }
}

use super::*;
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;

fn trace_of(seq: &[u8]) -> Vec<TxBase> {
    seq.iter()
        .enumerate()
        .map(|(i, &base)| TxBase {
            ref_pos_0b: Some(i),
            base,
            editing_site_idx: None,
        })
        .collect()
}

#[test]
fn sr_substitutions_are_calibrated_to_emitted_quality() {
    let mut cfg = SimConfig::for_mode(ReadMode::Sr);
    cfg.quality_binning = true;
    cfg.ins_rate = 0.0;
    cfg.del_rate = 0.0;
    let trace = trace_of(&b"ACGTTGCAAGCT".repeat(20));
    let mut rng = ChaCha8Rng::seed_from_u64(11);
    let (mut observed, mut expected) = (0.0, 0.0);
    for i in 0..600 {
        let steps = mutate_slice_to_steps(
            &mut rng,
            &cfg,
            (&trace, i % 2 == 0, i % 3 == 0),
            &[],
            &mut Vec::new(),
        );
        for (s, t) in steps.iter().zip(&trace) {
            observed += f64::from(u8::from(s.base != t.base));
            expected += sr_sub_prob(s.qual);
        }
    }
    let rel = (observed - expected).abs() / expected;
    assert!(rel < 0.08, "observed {observed} vs expected {expected}");
    assert!((sr_sub_prob(b'#') - SR_LOW_Q_ERR[0]).abs() < 1e-12);
    assert!((sr_sub_prob(b'5') - phred_error_prob(b'5')).abs() < 1e-12);
}

#[test]
fn sr_sub_rate_override_scales_substitutions() {
    let trace = trace_of(&b"ACGTTGCAAGCT".repeat(20));
    let count_subs = |sub_rate: f64| {
        let mut cfg = SimConfig::for_mode(ReadMode::Sr);
        (cfg.sub_rate, cfg.ins_rate, cfg.del_rate) = (sub_rate, 0.0, 0.0);
        let mut rng = ChaCha8Rng::seed_from_u64(19);
        (0..400)
            .map(|_| {
                mutate_slice_to_steps(&mut rng, &cfg, (&trace, false, false), &[], &mut Vec::new())
                    .iter()
                    .zip(&trace)
                    .filter(|(s, t)| s.base != t.base)
                    .count()
            })
            .sum::<usize>()
    };
    assert_eq!(count_subs(0.0), 0);
    let base = count_subs(DEFAULT_SR_SUB_RATE);
    let high = count_subs(0.02);
    assert!(
        high > base * 4,
        "expected scaled subs: base={base}, high={high}"
    );
}

#[test]
fn measured_hp_curves_apply_to_rna004_and_hifi_deletions_only() {
    let hifi = SimConfig::for_mode(ReadMode::Hifi);
    assert_eq!(homopolymer_mults(&hifi, 9), (51.58, 1.0));
    assert_eq!(homopolymer_mults(&hifi, 1), (1.0, 1.0));
    let sr = SimConfig::for_mode(ReadMode::Sr);
    let (d, i) = homopolymer_mults(&sr, 5);
    assert!((d - 2.6).abs() < 1e-12 && (d - i).abs() < 1e-12);
}

#[test]
fn sr_slippage_matches_the_fitted_per_run_probability() {
    let sr = SimConfig::for_mode(ReadMode::Sr);
    for (len, want) in [(6, 0.0036), (11, 0.19)] {
        let (d, i) = homopolymer_mults(&sr, len);
        let per_run = usize_to_f64(len) * (d * sr.del_rate + i * sr.ins_rate);
        assert!((per_run - want).abs() < 0.1 * want, "L={len}: {per_run}");
        assert!(i * sr.ins_rate > 3.0 * d * sr.del_rate);
    }
}

#[test]
fn rna004_indel_scale_is_narrower_than_substitution_scale() {
    let cfg = SimConfig::for_mode(ReadMode::OntDrna);
    let mut rng = ChaCha8Rng::seed_from_u64(2);
    let draws: Vec<(f64, f64)> = (0..4000)
        .map(|_| per_read_error_scales(&mut rng, &cfg))
        .collect();
    let log_sd = |f: fn(&(f64, f64)) -> f64| {
        let v: Vec<f64> = draws.iter().map(|d| f(d).ln()).collect();
        let m = v.iter().sum::<f64>() / 4000.0;
        (v.iter().map(|x| (x - m).powi(2)).sum::<f64>() / 4000.0).sqrt()
    };
    assert!((log_sd(|d| d.0) - RNA004_ERR_SIGMA.0).abs() < 0.03);
    assert!((log_sd(|d| d.1) - RNA004_ERR_SIGMA.1).abs() < 0.03);
}

#[test]
fn deletions_grow_with_homopolymer_length() {
    let m: Vec<f64> = (1..=8).map(|h| homopolymer_multiplier(2.75, h)).collect();
    assert!(m.windows(2).all(|w| w[1] >= w[0]));
    assert!((m[0] - 1.0).abs() < 1e-12 && (m[5] - 2.75).abs() < 1e-12);
    let trace = trace_of(b"ACGAAAAAAAACGTTTTTTTTTTTTTTA");
    assert_eq!(homopolymer_run_at(&trace, 5).1, 8);
    assert_eq!(homopolymer_run_at(&trace, 20).1, 12);
    assert_eq!(homopolymer_run_at(&trace, 1).1, 1);
}

#[test]
fn indel_lengths_follow_platform_cdf() {
    let mut rng = ChaCha8Rng::seed_from_u64(7);
    let hifi = SimConfig::for_mode(ReadMode::Hifi);
    let draws: Vec<usize> = (0..20_000)
        .map(|_| sample_indel_len(&mut rng, indel_len_cdf(&hifi)))
        .collect();
    let one_bp = draws.iter().filter(|&&l| l == 1).count();
    assert!((17_900..18_900).contains(&one_bp), "{one_bp}");
    assert!(draws.iter().all(|l| (1..=4).contains(l)));
}

#[test]
fn zero_alloc_haplotype_len_gc_matches_full_trace() {
    let cfg = SimConfig::for_scenario(crate::config::ScenarioPreset::ShortIndelGrid);
    let reference = crate::genome::build_synthetic_reference(&cfg);
    let vars = crate::haplotype::synthesize_phased_variants(&cfg, &reference);
    let site_idx = SiteIndex::new(&vars, &[]);
    let sites = (&*vars, &[][..], &site_idx);
    for tx in &reference.transcripts {
        let seq = reference.chrom_seq(&tx.chrom).expect("chrom");
        for hap in [Haplotype::H1, Haplotype::H2] {
            let full = crate::haplotype::build_haplotype_transcript(tx, seq, hap, sites);
            let (len, gc) = haplotype_len_gc(tx, seq, hap, sites, true);
            assert_eq!(len, full.len(), "len mismatch on {}", tx.tx_id);
            let want_gc = full
                .iter()
                .filter(|t| matches!(t.base, b'G' | b'C' | b'g' | b'c'))
                .count();
            assert_eq!(gc, want_gc, "gc mismatch on {}", tx.tx_id);
        }
    }
}

#[test]
fn qual_coupled_rna004_error_rates_are_strictly_monotone_across_q_bins() {
    let mut cfg = SimConfig::for_mode(ReadMode::OntDrna);
    cfg.qual_coupled_errors = true;
    cfg.ins_rate = 0.0;
    cfg.del_rate = 0.0;
    let trace = trace_of(&b"ACGTTGCAAGCT".repeat(25));
    let mut rng = ChaCha8Rng::seed_from_u64(42);
    let mut errs = [0usize; 4];
    let mut totals = [0usize; 4];
    let bin = |q: u8| match q {
        0..=9 => 0,
        10..=14 => 1,
        15..=19 => 2,
        _ => 3,
    };
    for _ in 0..2000 {
        let steps =
            mutate_slice_to_steps(&mut rng, &cfg, (&trace, false, false), &[], &mut Vec::new());
        for (s, t) in steps.iter().zip(&trace) {
            let b = bin(s.qual.saturating_sub(33));
            totals[b] += 1;
            errs[b] += usize::from(s.base != t.base);
        }
    }
    let rates: Vec<f64> = errs
        .iter()
        .zip(&totals)
        .map(|(&e, &n)| usize_to_f64(e) / usize_to_f64(n.max(1)))
        .collect();
    assert!(totals.iter().all(|&n| n >= 500), "totals {totals:?}");
    assert!(
        rates.windows(2).all(|w| w[0] > w[1]),
        "expected strictly monotone Q<10 > Q10-14 > Q15-19 > Q>=20, got {rates:?}"
    );
}

#[test]
fn hp_indels_depress_emitted_flanking_qualities() {
    let mut cfg = SimConfig::for_mode(ReadMode::OntDrna);
    cfg.qual_coupled_errors = true;
    cfg.sub_rate = 0.0;
    let trace = trace_of(&b"ACGTAAAAAACGT".repeat(20));
    let mut rng = ChaCha8Rng::seed_from_u64(7);
    let (mut flank_sum, mut flank_n, mut other_sum, mut other_n) = (0usize, 0usize, 0usize, 0usize);
    for _ in 0..500 {
        let steps =
            mutate_slice_to_steps(&mut rng, &cfg, (&trace, false, false), &[], &mut Vec::new());
        let mut is_flank = vec![false; steps.len()];
        for i in 0..steps.len() {
            let is_ins = steps[i].ref_pos_0b.is_none();
            let is_del = i + 1 < steps.len()
                && matches!(
                    (steps[i].ref_pos_0b, steps[i + 1].ref_pos_0b),
                    (Some(a), Some(b)) if b > a + 1
                );
            if is_ins || is_del {
                for slot in &mut is_flank[i.saturating_sub(1)..=(i + 1).min(steps.len() - 1)] {
                    *slot = true;
                }
            }
        }
        for (i, s) in steps.iter().enumerate() {
            let q = usize::from(s.qual.saturating_sub(33));
            if is_flank[i] {
                flank_sum += q;
                flank_n += 1;
            } else {
                other_sum += q;
                other_n += 1;
            }
        }
    }
    assert!(flank_n >= 100 && other_n >= 1000);
    let mean_flank = usize_to_f64(flank_sum) / usize_to_f64(flank_n);
    let mean_other = usize_to_f64(other_sum) / usize_to_f64(other_n);
    assert!(
        mean_flank + 5.0 < mean_other,
        "expected depressed flank Q: flank={mean_flank:.2}, other={mean_other:.2}"
    );
}

#[test]
fn sr_mode_is_unaffected_by_qual_coupled_errors() {
    let mut cfg_off = SimConfig::for_mode(ReadMode::Sr);
    cfg_off.ins_rate = 0.02;
    cfg_off.del_rate = 0.02;
    let mut cfg_on = cfg_off.clone();
    cfg_on.qual_coupled_errors = true;
    let trace = trace_of(&b"ACGTAAAAAACGT".repeat(12));
    let mut rng_off = ChaCha8Rng::seed_from_u64(99);
    let mut rng_on = ChaCha8Rng::seed_from_u64(99);
    for i in 0..200 {
        let a = mutate_slice_to_steps(
            &mut rng_off,
            &cfg_off,
            (&trace, i % 2 == 0, i % 3 == 0),
            &[],
            &mut Vec::new(),
        );
        let b = mutate_slice_to_steps(
            &mut rng_on,
            &cfg_on,
            (&trace, i % 2 == 0, i % 3 == 0),
            &[],
            &mut Vec::new(),
        );
        assert_eq!(a.len(), b.len());
        for (sa, sb) in a.iter().zip(&b) {
            assert_eq!(
                (sa.ref_pos_0b, sa.base, sa.qual, sa.is_soft_clip),
                (sb.ref_pos_0b, sb.base, sb.qual, sb.is_soft_clip)
            );
        }
    }
}

use std::collections::HashMap;

use super::{LibPrep, PcrFamilies, UmiLocation};
use crate::config::{ReadMode, SimConfig};
use crate::engine::simulate_run;
use crate::read_gen::SimRunOutput;

fn sr(reads: usize) -> SimConfig {
    let mut cfg = SimConfig::for_mode(ReadMode::Sr);
    cfg.read_count = reads;
    (cfg.ins_rate, cfg.del_rate, cfg.homopolymer_indel_multiplier) = (0.0, 0.0, 0.0);
    cfg.synthetic_indel_count = 0;
    cfg
}

fn branching(cfg: &mut SimConfig, molecules_per_read: f64) {
    cfg.libprep.pcr_cycles = 12;
    cfg.libprep.pcr_efficiency = 0.9;
    cfg.libprep.pcr_library_size = molecules_per_read * crate::math::usize_to_f64(cfg.read_count);
}

fn dup_flags(out: &SimRunOutput) -> HashMap<&str, bool> {
    out.alignments
        .iter()
        .map(|a| (a.qname.as_str(), a.flag & 0x400 != 0))
        .collect()
}

#[test]
fn pcr_duplicate_copies_its_originals_fragment() {
    let mut cfg = sr(600);
    cfg.pcr_dup_rate = 0.3;
    let out = simulate_run(&cfg, None, None).expect("sim");
    let dup = dup_flags(&out);
    let (mut last, mut n_dup) = (None, 0);
    for row in &out.truth_reads {
        if dup[row.qname.as_str()] {
            let orig: &crate::read_gen::TruthReadRow =
                last.expect("a duplicate follows an original");
            assert_eq!(
                (&row.tx_id, row.r1_pos_0b, row.r2_pos_0b),
                (&orig.tx_id, orig.r1_pos_0b, orig.r2_pos_0b),
                "{} vs {}",
                row.qname,
                orig.qname
            );
            n_dup += 1;
        } else {
            last = Some(row);
        }
    }
    assert!(n_dup > 100, "{n_dup} duplicates");
}

#[test]
fn legacy_pcr_dup_rate_does_not_starve_low_cdf_transcripts() {
    let mut cfg = sr(1200);
    cfg.pcr_dup_rate = 0.4;
    let plan = crate::engine::plan_run(&cfg, None, None, None).expect("plan");
    let low_tx: std::collections::HashSet<&str> = plan
        .prepared
        .iter()
        .zip(&plan.cdf)
        .filter(|(_, c)| **c < 0.4)
        .map(|(p, _)| p.tx.tx_id.as_str())
        .collect();
    assert!(!low_tx.is_empty(), "expected transcripts in bottom 40% CDF");
    let out = simulate_run(&cfg, None, None).expect("sim");
    let low_hits = out
        .truth_reads
        .iter()
        .filter(|r| low_tx.contains(r.tx_id.as_str()))
        .count();
    assert!(
        low_hits > 100,
        "bottom-CDF transcripts starved under pcr_dup_rate: {low_hits}"
    );
}

#[test]
fn branching_families_are_chunk_independent_and_scale_with_complexity() {
    let mut cfg = sr(5000);
    branching(&mut cfg, 0.5);
    let fam = PcrFamilies::new(&cfg);
    let all = fam.origins(&cfg, 0..5000);
    let mut parts = fam.origins(&cfg, 0..1777);
    parts.extend(fam.origins(&cfg, 1777..5000));
    assert_eq!(all, parts);
    assert!(all.iter().enumerate().all(|(i, &o)| o <= i && all[o] == o));
    let dup_frac = |o: &[usize]| {
        let d = o.iter().enumerate().filter(|&(i, &x)| i != x).count();
        crate::math::usize_to_f64(d) / crate::math::usize_to_f64(o.len())
    };
    // ~2 reads per molecule: a zero-truncated Poisson(2) family has mean 2.31 => 57% duplicates.
    let low = dup_frac(&all);
    assert!((0.45..0.7).contains(&low), "dup fraction {low}");
    branching(&mut cfg, 1e6);
    let high = dup_frac(&PcrFamilies::new(&cfg).origins(&cfg, 0..5000));
    assert!(high < 0.01, "dup fraction {high}");
}

#[test]
fn umis_are_shared_within_a_family_and_go_where_configured() {
    let mut cfg = sr(800);
    branching(&mut cfg, 0.5);
    cfg.libprep.umi_len = 8;
    let out = simulate_run(&cfg, None, None).expect("sim");
    let dup = dup_flags(&out);
    let mut last_umi = String::new();
    for fq in &out.r1_fastq {
        let umi = fq.name.rsplit('_').next().expect("umi").to_string();
        assert_eq!(umi.len(), 8);
        if dup[fq.name.as_str()] {
            assert_eq!(umi, last_umi, "error-free UMIs are shared by a family");
        }
        last_umi = umi;
    }
    cfg.libprep.umi_location = UmiLocation::Comment;
    cfg.libprep.umi_error_rate = 0.1;
    let out = simulate_run(&cfg, None, None).expect("sim");
    assert!(out.r1_fastq.iter().all(|f| f.name.contains(" RX:Z:")));
    assert!(out.alignments.iter().all(|a| !a.qname.contains('_')));
}

fn first_base_and_gc(cfg: &SimConfig) -> (f64, f64) {
    let out = simulate_run(cfg, None, None).expect("sim");
    let n = crate::math::usize_to_f64(out.r1_fastq.len());
    let a = out.r1_fastq.iter().filter(|f| f.seq[0] == b'A').count();
    let gc: f64 = out
        .r1_fastq
        .iter()
        .chain(&out.r2_fastq)
        .map(|f| {
            let g = f.seq.iter().filter(|b| matches!(b, b'G' | b'C')).count();
            crate::math::usize_to_f64(g) / crate::math::usize_to_f64(f.seq.len())
        })
        .sum();
    (crate::math::usize_to_f64(a) / n, gc / (2.0 * n))
}

#[test]
fn start_bias_and_gc_curve_reweight_fragments() {
    let mut cfg = sr(1500);
    cfg.antisense_rate = 0.0;
    let (a0, gc0) = first_base_and_gc(&cfg);
    cfg.libprep.start_bias_r1 = vec![[8.0, 1.0, 1.0, 1.0]];
    let (a1, _) = first_base_and_gc(&cfg);
    assert!(a1 > a0 + 0.2, "R1 first-base A {a0} -> {a1}");
    cfg.libprep = LibPrep {
        frag_gc_curve: vec![0.0, 0.0, 1.0],
        ..LibPrep::default()
    };
    let (_, gc1) = first_base_and_gc(&cfg);
    assert!(gc1 > gc0 + 0.01, "read GC {gc0} -> {gc1}");
}

#[test]
fn unset_libprep_is_absent_from_the_config_and_validated_when_set() {
    let mut cfg = sr(10);
    assert!(!cfg.to_toml_string().expect("toml").contains("libprep"));
    let lp =
        LibPrep::from_toml_str("pcr_cycles = 10\npcr_efficiency = 0.8\npcr_library_size = 1e6\n")
            .expect("parse");
    cfg.libprep = lp;
    assert!(cfg.validate().is_ok());
    assert!(cfg.to_toml_string().expect("toml").contains("[libprep]"));
    cfg.pcr_dup_rate = 0.1;
    assert!(cfg.validate().is_err());
    let mut hifi = SimConfig::for_mode(ReadMode::Hifi);
    hifi.libprep.umi_len = 6;
    assert!(hifi.validate().is_err());
    assert!(LibPrep::from_toml_str("bogus = 1").is_err());
}

/// Share of reads in families of >= 5 reads, and the duplicate fraction.
fn tail_share(cfg: &SimConfig) -> (f64, f64) {
    let o = PcrFamilies::new(cfg).origins(cfg, 0..cfg.read_count);
    let mut size: HashMap<usize, usize> = HashMap::new();
    for &x in &o {
        *size.entry(x).or_default() += 1;
    }
    let n = crate::math::usize_to_f64(o.len());
    let big: usize = size.values().filter(|&&k| k >= 5).sum();
    let dup = 1.0 - crate::math::usize_to_f64(size.len()) / n;
    (crate::math::usize_to_f64(big) / n, dup)
}

#[test]
fn heterogeneous_pcr_efficiency_fattens_the_family_tail() {
    let mut cfg = sr(20_000);
    branching(&mut cfg, 2.0);
    // Upward copy-number spread is bounded by ((1 + 1) / (1 + mu))^cycles: needs a mean efficiency < 1.
    cfg.libprep.pcr_efficiency = 0.6;
    let (tail0, dup0) = tail_share(&cfg);
    cfg.libprep.pcr_efficiency_concentration = 2.0;
    let (tail1, dup1) = tail_share(&cfg);
    // Same library size: reads concentrate on high-copy molecules (more duplicates, larger families).
    assert!(tail1 > 5.0 * tail0.max(0.002), "tail {tail0} -> {tail1}");
    assert!(dup1 > dup0, "dup {dup0} -> {dup1}");
    cfg.libprep.pcr_efficiency_concentration = -1.0;
    assert!(cfg.validate().is_err());
}

#[test]
fn start_bias_strength_varies_by_sample() {
    let mut cfg = sr(1500);
    cfg.antisense_rate = 0.0;
    cfg.libprep.start_bias_r1 = vec![[4.0, 1.0, 1.0, 1.0]];
    cfg.libprep.start_bias_sample_sd = 1.0;
    let a: Vec<f64> = ["S1", "S2", "S3", "S4"]
        .iter()
        .map(|id| {
            cfg.sample_id = (*id).to_string();
            first_base_and_gc(&cfg).0
        })
        .collect();
    let spread =
        a.iter().copied().fold(f64::MIN, f64::max) - a.iter().copied().fold(f64::MAX, f64::min);
    assert!(spread > 0.05, "first-base A per sample {a:?}");
}

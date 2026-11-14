use std::collections::HashSet;

use super::Locus;
use crate::config::{ReadMode, SimConfig};
use crate::engine::simulate_run;
use crate::genome::SpliceEventKind;
use crate::math::usize_to_f64;
use crate::read_gen::TruthReadRow;

fn sr(reads: usize) -> SimConfig {
    let mut cfg = SimConfig::for_mode(ReadMode::Sr);
    cfg.read_count = reads;
    // No indels: a hot spot then has one genomic position on both haplotypes and in every read.
    (cfg.ins_rate, cfg.del_rate, cfg.homopolymer_indel_multiplier) = (0.0, 0.0, 0.0);
    cfg.synthetic_indel_count = 0;
    cfg
}

fn locus(chrom: &str, (start, end): (usize, usize), share: f64, theta: f64) -> Locus {
    Locus {
        chrom: String::from(chrom),
        start,
        end,
        share,
        theta,
    }
}

/// `(reads, distinct fragments)` among the rows that `keep` selects (a fragment = its mate positions).
fn fragments(cfg: &SimConfig, keep: impl Fn(&TruthReadRow) -> bool) -> (usize, usize) {
    let out = simulate_run(cfg, None, None).expect("sim");
    let rows: Vec<_> = out.truth_reads.iter().filter(|r| keep(r)).collect();
    let distinct: HashSet<_> = rows
        .iter()
        .map(|r| {
            let r2 = r.r2_pos_0b.unwrap_or(r.r1_pos_0b);
            (r.chrom.as_str(), r.r1_pos_0b.min(r2), r.r1_pos_0b.max(r2))
        })
        .collect();
    (rows.len(), distinct.len())
}

#[test]
fn locus_share_is_realised_inside_the_locus() {
    let mut cfg = sr(4000);
    cfg.libprep.loci = vec![locus("chr2", (1000, 3000), 0.3, 0.0)];
    let out = simulate_run(&cfg, None, None).expect("sim");
    let rows: Vec<_> = out
        .truth_reads
        .iter()
        .filter(|r| r.event_kind == SpliceEventKind::Contamination)
        .collect();
    let share = usize_to_f64(rows.len()) / usize_to_f64(out.truth_reads.len());
    assert!((share - 0.3).abs() < 0.03, "{share}");
    let inside = |p: usize| (1000..3000).contains(&p);
    assert!(rows.iter().all(|r| r.chrom == "chr2"
        && inside(r.r1_pos_0b)
        && r.r2_pos_0b.is_some_and(inside)
        && r.gene_id == "locus_chr2_1000_3000"));
}

#[test]
fn hot_spots_follow_the_dirichlet_process_fragment_count() {
    let run = |theta: f64| {
        let mut cfg = sr(4000);
        cfg.libprep.loci = vec![locus("chr2", (1000, 3000), 0.5, theta)];
        fragments(&cfg, |r| r.event_kind == SpliceEventKind::Contamination)
    };
    let (n, uniform) = run(0.0);
    assert!(
        usize_to_f64(uniform) > 0.9 * usize_to_f64(n),
        "{uniform} of {n}"
    );
    let (n, hot) = run(40.0);
    let expected = 40.0 * (1.0 + usize_to_f64(n) / 40.0).ln();
    let ratio = usize_to_f64(hot) / expected;
    assert!(
        (0.7..1.3).contains(&ratio),
        "{hot} distinct vs E[K] {expected:.0}"
    );
}

#[test]
fn theta_alone_concentrates_transcript_fragments() {
    let run = |theta: f64| {
        let mut cfg = sr(3000);
        cfg.libprep.loci = vec![locus("chr1", (0, 18_000), 0.0, theta)];
        fragments(&cfg, |r| {
            r.chrom == "chr1" && r.event_kind != SpliceEventKind::PreMrna
        })
    };
    let (n0, k0) = run(0.0);
    let (n1, k1) = run(30.0);
    assert_eq!(n0, n1, "theta must not change the molecule draw");
    assert!(k1 * 4 < k0, "{k1} vs {k0} distinct of {n1}");
}

#[test]
fn loci_are_thread_invariant_with_pcr() {
    let run = |threads: usize| {
        let mut cfg = sr(2000);
        cfg.threads = threads;
        cfg.libprep.loci = vec![
            locus("chr2", (1000, 3000), 0.2, 10.0),
            locus("chr1", (0, 9000), 0.0, 50.0),
        ];
        cfg.libprep.loci_share_sdlog = 0.5;
        cfg.libprep.pcr_cycles = 10;
        cfg.libprep.pcr_efficiency = 0.8;
        cfg.libprep.pcr_library_size = 1500.0;
        simulate_run(&cfg, None, None).expect("sim").truth_reads
    };
    assert_eq!(run(1), run(8));
}

#[test]
fn bad_loci_are_rejected() {
    for loci in [
        vec![locus("chr1", (10, 10), 0.1, 0.0)],
        vec![
            locus("chr1", (0, 10), 0.6, 0.0),
            locus("chr2", (0, 10), 0.4, 0.0),
        ],
        vec![locus("chr1", (0, 10), 0.1, -1.0)],
    ] {
        let mut cfg = sr(10);
        cfg.libprep.loci = loci;
        assert!(cfg.validate().is_err());
    }
    let mut cfg = sr(10);
    cfg.libprep.loci = vec![locus("chr21", (0, 10), 0.1, 0.0)];
    assert!(
        simulate_run(&cfg, None, None).is_err(),
        "locus off the reference"
    );
    let mut cfg = SimConfig::for_mode(ReadMode::Hifi);
    cfg.libprep.loci = vec![locus("chr1", (0, 10), 0.1, 0.0)];
    assert!(cfg.validate().is_err());
}

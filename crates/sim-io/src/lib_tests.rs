//! Unit tests for `lib`.

use super::*;
use sim_core::simulate_run;

#[test]
fn roundtrip_simulation_io_and_bam() {
    let cfg = SimConfig {
        read_count: 16,
        out_dir: std::env::temp_dir().join("pulsar_sim_io_test"),
        ..SimConfig::default()
    };
    let run = simulate_run(&cfg, None, None).expect("sim");
    let prov = write_simulation_outputs(&cfg, &run).expect("write io");
    assert_eq!(prov.read_count, 16);

    let bundle = load_truth_bundle(&cfg.out_dir).expect("load truth");
    assert_eq!(bundle.alignments.len(), run.alignments.len());

    let bam_alns = read_sam_or_bam(cfg.out_dir.join("truth.bam")).expect("read bam");
    assert_eq!(bam_alns.len(), run.alignments.len());

    let _ = fs::remove_dir_all(&cfg.out_dir);
}

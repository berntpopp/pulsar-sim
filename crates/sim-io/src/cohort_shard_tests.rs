//! `--shard K/N` + `--merge` cohort runs equal the unsharded run byte for byte.

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use sim_core::{CohortDesign, SimConfig, plan_cohort, plan_run};

use crate::cohort_io::{CohortPart, simulate_cohort_part};

const DESIGN: &str = "samples = 5\ncases = 2\ndepth = 4000.0\nlatent_factors = 1\n\
    expression_outlier_freq = 0.05\nsplicing_outlier_freq = 0.4\n\n\
    [[sample_event]]\nsample = \"CASE_02\"\nid = \"PTC2\"\nkind = \"ptc_nmd\"\ngene = \"GENE3\"\n\
    haplotype = 1\nnmd_escape = 0.25\n";

fn run(out: &Path, parts: &[CohortPart]) {
    let cfg = SimConfig {
        out_dir: out.to_path_buf(),
        write_sam: false,
        ..SimConfig::default()
    };
    let design = CohortDesign::parse_toml_str(DESIGN).expect("design");
    let cohort_plan = |p: &sim_core::RunPlan| plan_cohort(&cfg, &design, &p.reference, None);
    for &part in parts {
        // Each part is its own process in practice: fresh plan + cohort per call.
        let mut plan = plan_run(&cfg, None, None, None).expect("plan");
        let cohort = cohort_plan(&plan).expect("cohort");
        simulate_cohort_part(&cfg, &mut plan, &cohort, part).expect("cohort part");
    }
}

fn files(root: &Path) -> BTreeMap<PathBuf, Vec<u8>> {
    let mut out = BTreeMap::new();
    let mut stack = vec![root.to_path_buf()];
    while let Some(dir) = stack.pop() {
        for e in fs::read_dir(&dir).expect("read_dir") {
            let p = e.expect("entry").path();
            if p.is_dir() {
                stack.push(p);
            } else {
                let rel = p.strip_prefix(root).expect("rel").to_path_buf();
                out.insert(rel, fs::read(&p).expect("read"));
            }
        }
    }
    out
}

#[test]
fn sharded_cohort_plus_merge_equals_unsharded_run() {
    let out = std::env::temp_dir().join("pulsar_sim_cohort_shard");
    let whole = std::env::temp_dir().join("pulsar_sim_cohort_shard_whole");
    let _ = (fs::remove_dir_all(&out), fs::remove_dir_all(&whole));
    // Same out_dir for both runs: provenance records the path.
    run(&out, &[CohortPart::All]);
    fs::rename(&out, &whole).expect("rename");
    let shard = |k| CohortPart::Shard { k, n: 2 };
    run(&out, &[shard(1), shard(0)]);
    assert!(
        !out.join("cohort/truth_counts.tsv").exists(),
        "shards write no cohort tables"
    );
    run(&out, &[CohortPart::Merge]);
    let (a, b) = (files(&whole), files(&out));
    assert!(a.contains_key(Path::new("cohort/truth_sample_events.tsv")));
    assert!(a.contains_key(Path::new("CASE_02/truth_events.tsv")));
    assert_eq!(a.keys().collect::<Vec<_>>(), b.keys().collect::<Vec<_>>());
    for (k, v) in &a {
        assert!(b[k] == *v, "{} differs", k.display());
    }
    // A missing sidecar, or one from another sample / seed, is an error naming the file.
    let merge_err = |seed| {
        let cfg = SimConfig {
            out_dir: out.clone(),
            seed,
            ..SimConfig::default()
        };
        let design = CohortDesign::parse_toml_str(DESIGN).expect("design");
        let mut plan = plan_run(&cfg, None, None, None).expect("plan");
        let cohort = plan_cohort(&cfg, &design, &plan.reference, None).expect("cohort");
        let part = CohortPart::Merge;
        simulate_cohort_part(&cfg, &mut plan, &cohort, part)
            .unwrap_err()
            .to_string()
    };
    let seed = SimConfig::default().seed;
    let tally = |s: &str| out.join(s).join("cohort_tally.json");
    assert!(merge_err(seed.wrapping_add(1)).contains("does not match"));
    // Changing simulation parameters with the same seed/read_count must also fail merge.
    let changed_cfg = SimConfig {
        out_dir: out.clone(),
        sub_rate: 0.05,
        ..SimConfig::default()
    };
    let design = CohortDesign::parse_toml_str(DESIGN).expect("design");
    let mut plan = plan_run(&changed_cfg, None, None, None).expect("plan");
    let cohort = plan_cohort(&changed_cfg, &design, &plan.reference, None).expect("cohort");
    assert!(
        simulate_cohort_part(&changed_cfg, &mut plan, &cohort, CohortPart::Merge)
            .unwrap_err()
            .to_string()
            .contains("does not match")
    );
    fs::copy(tally("CTRL_02"), tally("CTRL_01")).expect("cp");
    assert!(merge_err(seed).contains("does not match"));
    fs::remove_file(tally("CTRL_01")).expect("rm");
    let err = merge_err(seed);
    assert!(err.contains("CTRL_01/cohort_tally.json"), "{err}");
    let _ = (fs::remove_dir_all(&out), fs::remove_dir_all(&whole));
}

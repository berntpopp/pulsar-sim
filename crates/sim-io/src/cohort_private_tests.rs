//! Proband-private `[[sample_event]]` cohort tests (synthetic genome, 4 samples, ~16k molecules).

use std::fs;
use std::path::{Path, PathBuf};

use sim_core::{CohortDesign, SimConfig, extract_cigar_introns, plan_cohort, plan_run};

use crate::{read_sam_or_bam, simulate_cohort_to_dir};

const DESIGN: &str = "samples = 4\ncases = 2\ndepth = 4000.0\nlatent_factors = 1\n\
    expression_outlier_freq = 0.0\nsplicing_outlier_freq = 0.0\n\
    dispersion_hv_frac = 0.0\ndispersion_scatter_sd = 0.5\n\n\
    [[sample_event]]\nsample = \"CASE_01\"\nid = \"PE1\"\nkind = \"pseudoexon\"\ngene = \"GENE5\"\n\
    haplotype = 1\npsi = 0.8\nnmd_escape = 0.3\n\n\
    [[sample_event]]\nsample = \"CASE_02\"\nid = \"PTC2\"\nkind = \"ptc_nmd\"\ngene = \"GENE3\"\n\
    haplotype = 1\nnmd_escape = 0.25\n";
const SHARED: &str =
    "[[event]]\nid = \"SK\"\nkind = \"exon_skip\"\ngene = \"GENE4\"\nexon = 2\npsi = 0.5\n";
const SAMPLES: [&str; 4] = ["CTRL_01", "CTRL_02", "CASE_01", "CASE_02"];

fn run(threads: usize, tag: &str) -> PathBuf {
    let out = std::env::temp_dir().join(format!("pulsar_sim_cohort_private_{tag}"));
    let _ = fs::remove_dir_all(&out);
    let cfg = SimConfig {
        threads,
        out_dir: out.clone(),
        write_sam: false,
        event: sim_core::parse_events_toml(SHARED).expect("events"),
        ..SimConfig::default()
    };
    let design = CohortDesign::from_toml_str(DESIGN).expect("design");
    let mut plan = plan_run(&cfg, None, None, None).expect("plan");
    let cohort = plan_cohort(&cfg, &design, &plan.reference, None).expect("cohort");
    simulate_cohort_to_dir(&cfg, &mut plan, &cohort).expect("cohort run");
    out
}

fn rows(path: &Path) -> Vec<Vec<String>> {
    fs::read_to_string(path)
        .expect("read")
        .lines()
        .filter(|l| !l.starts_with('#'))
        .skip(1)
        .map(|l| l.split('\t').map(String::from).collect())
        .collect()
}

/// Reads with an intron ending at the pseudoexon start or starting at its end.
fn pe_junction_reads(dir: &Path, pe: (usize, usize)) -> usize {
    read_sam_or_bam(dir.join("truth.bam"))
        .expect("bam")
        .iter()
        .filter(|a| {
            extract_cigar_introns(a.pos_0b, &a.cigar)
                .iter()
                .any(|&(s, e)| e == pe.0 || s == pe.1)
        })
        .count()
}

fn h1_share(dir: &Path, gene: &str) -> f64 {
    let ase = rows(&dir.join("truth_ase.tsv"));
    let r = ase.iter().find(|r| r[0] == gene).expect("ase row");
    let (h1, h2): (f64, f64) = (r[4].parse().expect("h1"), r[5].parse().expect("h2"));
    h1 / (h1 + h2)
}

fn event_ids(dir: &Path) -> Vec<String> {
    rows(&dir.join("truth_events.tsv"))
        .into_iter()
        .map(|r| r[0].clone())
        .collect()
}

/// Shared event in every sample; private events, their causal variants and their pseudoexon
/// junction reads only in their own sample.
fn assert_sample_scoped(dir: &Path, s: &str, pe_span: (usize, usize)) {
    let ids = event_ids(dir);
    let vcf = fs::read_to_string(dir.join("truth_variants.vcf")).expect("vcf");
    assert!(ids.iter().any(|i| i == "SK"), "shared event missing in {s}");
    for (id, owner) in [("PE1", "CASE_01"), ("PTC2", "CASE_02")] {
        assert_eq!(ids.iter().any(|i| i == id), s == owner, "{s} {id}");
        assert_eq!(vcf.contains(&format!("EVENT={id}")), s == owner, "{s} {id}");
    }
    let pe = pe_junction_reads(dir, pe_span);
    let ok = if s == "CASE_01" { pe > 20 } else { pe == 0 };
    assert!(ok, "{s}: {pe} pseudoexon junction reads");
}

/// The PTC's carrier fraction matches its expectation, and only `CASE_02`'s `GENE3` H1 share drops.
fn assert_ptc_shift(out: &Path, ptc: &[String]) {
    let num = |v: &str| v.parse::<f64>().expect("num");
    let (o1, o2, expected) = (num(&ptc[10]), num(&ptc[11]), num(&ptc[8]));
    let n = o1 + o2;
    let sd = (expected * (1.0 - expected) / n).sqrt();
    assert!(
        n > 50.0 && (o1 / n - expected).abs() < 4.0 * sd,
        "PTC2 {o1}/{n} vs {expected}"
    );
    let case = h1_share(&out.join("CASE_02"), "GENE3");
    for s in ["CTRL_01", "CTRL_02", "CASE_01"] {
        let other = h1_share(&out.join(s), "GENE3");
        assert!(
            other - case > 0.15,
            "{s} H1 share {other} vs CASE_02 {case}"
        );
    }
}

#[test]
fn private_events_apply_only_to_their_sample_and_are_deterministic() {
    let a = run(1, "t1");
    let b = run(4, "t4");
    let p = Path::new("cohort/truth_sample_events.tsv");
    for s in SAMPLES {
        for f in ["truth.bam", "truth_events.tsv", "truth_variants.vcf"] {
            let f = Path::new(s).join(f);
            assert_eq!(
                fs::read(a.join(&f)).ok(),
                fs::read(b.join(&f)).ok(),
                "{f:?}"
            );
        }
    }
    assert_eq!(fs::read(a.join(p)).ok(), fs::read(b.join(p)).ok());
    let truth = rows(&a.join(p));
    let ids: Vec<(&str, &str)> = truth
        .iter()
        .map(|r| (r[0].as_str(), r[1].as_str()))
        .collect();
    assert_eq!(ids, [("CASE_01", "PE1"), ("CASE_02", "PTC2")]);
    let pe_span = (
        truth[0][5].parse().expect("start"),
        truth[0][6].parse().expect("end"),
    );
    for s in SAMPLES {
        assert_sample_scoped(&a.join(s), s, pe_span);
    }
    assert_ptc_shift(&a, &truth[1]);
    let _ = (fs::remove_dir_all(&a), fs::remove_dir_all(&b));
}

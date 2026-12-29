//! `cohort_io` unit tests (synthetic genome cohorts, TPM table parsing).

use super::*;
use sim_core::{plan_cohort, plan_run};

fn run_cohort(threads: usize, tag: &str) -> std::path::PathBuf {
    let out = std::env::temp_dir().join(format!("pulsar_sim_cohort_{tag}"));
    let _ = fs::remove_dir_all(&out);
    let cfg = SimConfig {
        threads,
        out_dir: out.clone(),
        write_sam: false,
        ..SimConfig::default()
    };
    let design = CohortDesign {
        samples: 6,
        cases: 2,
        depth: 4_000.0,
        latent_factors: 1,
        expression_outlier_freq: 0.05,
        splicing_outlier_freq: 0.4,
        ..CohortDesign::default()
    };
    let mut plan = plan_run(&cfg, None, None, None).expect("plan");
    let cohort = plan_cohort(&cfg, &design, &plan.reference, None).expect("cohort");
    simulate_cohort_to_dir(&cfg, &mut plan, &cohort).expect("cohort run");
    out
}

fn rows(path: &Path) -> Vec<Vec<String>> {
    fs::read_to_string(path)
        .expect("read")
        .lines()
        .skip(1)
        .map(|l| l.split('\t').map(String::from).collect())
        .collect()
}

#[test]
fn cohort_is_thread_deterministic_and_truth_matches_reads() {
    let a = run_cohort(1, "t1");
    let b = run_cohort(4, "t4");
    for f in [
        "cohort/samples.tsv",
        "cohort/truth_counts.tsv",
        "cohort/truth_splicing_outliers.tsv",
        "cohort/truth_expression_outliers.tsv",
        "CASE_02/truth.bam",
    ] {
        assert_eq!(
            fs::read(a.join(f)).ok(),
            fs::read(b.join(f)).ok(),
            "{f} differs"
        );
    }
    let samples = rows(&a.join("cohort/samples.tsv"));
    assert_eq!(samples.len(), 6);
    let sample_ids: Vec<&str> = samples.iter().map(|r| r[0].as_str()).collect();
    // Truth counts equal the per-sample streamed molecule totals.
    let counts = rows(&a.join("cohort/truth_counts.tsv"));
    for (i, s) in samples.iter().enumerate() {
        let total: usize = counts
            .iter()
            .map(|r| r[i + 1].parse::<usize>().expect("n"))
            .sum();
        assert_eq!(total.to_string(), s[5], "sample {}", s[0]);
    }
    let splice = rows(&a.join("cohort/truth_splicing_outliers.tsv"));
    assert!(splice.len() > 1);
    let mut moved = 0usize;
    for r in &splice {
        assert!(
            sample_ids.contains(&r[0].as_str()),
            "truth row for unsimulated sample"
        );
        let frac = r[11].parse::<f64>().expect("j") / r[12].parse::<f64>().expect("g").max(1.0);
        let base: f64 = r[13].parse().expect("median");
        let up = r[10] == "up";
        moved += usize::from(if up { frac > base } else { frac < base });
    }
    assert!(
        moved * 10 >= splice.len() * 7,
        "{moved}/{} outliers visible in junction reads",
        splice.len()
    );
    for r in rows(&a.join("cohort/truth_expression_outliers.tsv")) {
        assert!(sample_ids.contains(&r[0].as_str()));
    }
    let _ = (fs::remove_dir_all(&a), fs::remove_dir_all(&b));
}

#[test]
fn cohort_samples_write_event_truth_consistent_with_reads() {
    let out = std::env::temp_dir().join("pulsar_sim_cohort_events");
    let _ = fs::remove_dir_all(&out);
    let ev = "[[event]]\nid = \"PTC\"\nkind = \"ptc_nmd\"\ngene = \"GENE3\"\nhaplotype = 1\nnmd_escape = 0.25\n";
    let cfg = SimConfig {
        out_dir: out.clone(),
        write_sam: false,
        event: sim_core::parse_events_toml(ev).expect("events"),
        ..SimConfig::default()
    };
    let design = CohortDesign {
        samples: 3,
        cases: 1,
        depth: 20_000.0,
        latent_factors: 1,
        dispersion_hv_frac: 0.0, // event plumbing test: keep the event gene expressed
        dispersion_scatter_sd: 0.5,
        ..CohortDesign::default()
    };
    let mut plan = plan_run(&cfg, None, None, None).expect("plan");
    let cohort = plan_cohort(&cfg, &design, &plan.reference, None).expect("cohort");
    simulate_cohort_to_dir(&cfg, &mut plan, &cohort).expect("cohort run");
    let samples = rows(&out.join("cohort/samples.tsv"));
    let counts = rows(&out.join("cohort/truth_counts.tsv"));
    let gene3 = counts
        .iter()
        .find(|r| r[0] == "GENE3")
        .expect("GENE3 counts");
    let num = |v: &str| v.parse::<f64>().expect("num");
    for (i, s) in samples.iter().enumerate() {
        let ev_rows = rows(&out.join(&s[0]).join("truth_events.tsv"));
        let r = ev_rows.iter().find(|r| r[0] == "PTC").expect("PTC row");
        assert!(out.join(&s[0]).join("truth_dog.tsv").exists());
        // Event gene molecules are the same streamed reads the cohort count matrix reports.
        assert_eq!(num(&r[19]) + num(&r[20]), num(&gene3[i + 1]), "{}", s[0]);
        let (o1, o2) = (num(&r[15]), num(&r[16]));
        let expected = num(&r[13]);
        assert!((expected - 0.2).abs() < 1e-3, "expected_aaf {expected}");
        let n = o1 + o2;
        let sd = (expected * (1.0 - expected) / n).sqrt();
        assert!(
            n > 100.0 && (o1 / n - expected).abs() < 4.0 * sd,
            "{} {o1}/{n}",
            s[0]
        );
    }
    let _ = fs::remove_dir_all(&out);
}

#[test]
fn tpm_table_parses_salmon_and_headerless() {
    let dir = std::env::temp_dir().join("pulsar_sim_tpm_parse");
    fs::create_dir_all(&dir).expect("dir");
    let salmon = dir.join("quant.sf");
    fs::write(
        &salmon,
        "Name\tLength\tEffectiveLength\tTPM\tNumReads\nT1\t900\t700\t12.5\t40\n",
    )
    .expect("w");
    assert!((parse_tpm_table(&salmon).expect("salmon")["T1"] - 12.5).abs() < 1e-12);
    let plain = dir.join("plain.tsv");
    fs::write(&plain, "G1\t3\nG2\t0\n").expect("w");
    assert_eq!(parse_tpm_table(&plain).expect("plain").len(), 2);
    fs::write(&plain, "G1\t-3\n").expect("w");
    assert!(parse_tpm_table(&plain).is_err());
    let _ = fs::remove_dir_all(&dir);
}

fn vcf_body(s: &str) -> &str {
    s.split_once("CTRL_01\n")
        .or_else(|| s.split_once("CTRL_02\n"))
        .or_else(|| s.split_once("CASE_02\n"))
        .expect("hdr")
        .1
}

#[test]
fn shared_site_cohort_vcf_matches_direct_write_byte_for_byte() {
    let out = run_cohort(2, "shared_vcf_parity");
    let first = fs::read_to_string(out.join("CTRL_01/truth_variants.vcf")).expect("first");
    let second = fs::read_to_string(out.join("CTRL_02/truth_variants.vcf")).expect("second");
    let last = fs::read_to_string(out.join("CASE_02/truth_variants.vcf")).expect("last");
    assert!(first.contains("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCTRL_01\n"));
    assert!(second.contains("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCTRL_02\n"));
    assert!(last.contains("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCASE_02\n"));
    assert_eq!(vcf_body(&first), vcf_body(&second));
    assert_eq!(vcf_body(&first), vcf_body(&last));
    let _ = fs::remove_dir_all(&out);
}

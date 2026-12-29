use super::*;

#[test]
fn bare_simulate_uses_the_fitted_sr_defaults() {
    let bare = parse_simulate_config(&[]).expect("bare");
    let sr = parse_simulate_config(&["--mode".into(), "sr".into()]).expect("sr");
    assert_eq!(bare.to_toml_string().ok(), sr.to_toml_string().ok());
    assert!(bare.splice_noise > 0.0 && bare.pre_mrna_fraction > 0.0);
}

#[test]
fn cli_dispatch_simulate_and_score_roundtrip() {
    let out_dir = std::env::temp_dir().join("pulsar_sim_cli_test");
    let sim_args = vec![
        String::from("simulate"),
        String::from("--reads"),
        String::from("12"),
        String::from("--out-dir"),
        out_dir.display().to_string(),
    ];
    let sim_out = dispatch(&sim_args).expect("cli simulate");
    assert!(sim_out.contains("pulsar-sim"));

    let score_args = vec![
        String::from("score"),
        String::from("--truth-dir"),
        out_dir.display().to_string(),
    ];
    let score_out = dispatch(&score_args).expect("cli score");
    assert!(score_out.contains("mapping_f1"));
    assert!(score_out.contains("homopolymer_flank"));

    let prof_path = out_dir.join("learned.profile.toml");
    let learn_args = vec![
        String::from("learn-profile"),
        String::from("--sam"),
        out_dir.join("truth.sam").display().to_string(),
        String::from("--out"),
        prof_path.display().to_string(),
    ];
    let learn_out = dispatch(&learn_args).expect("cli learn-profile");
    assert!(learn_out.contains("profile_name"));

    let cohort_dir = out_dir.join("cohort_out");
    let design_path = out_dir.join("cohort.toml");
    fs::write(&design_path, "depth = 300.0\nlatent_factors = 1\n").expect("design");
    let cohort_args = vec![
        String::from("cohort"),
        String::from("--design"),
        design_path.display().to_string(),
        String::from("--out-dir"),
        cohort_dir.display().to_string(),
        String::from("--samples"),
        String::from("2"),
        String::from("--cases"),
        String::from("1"),
        String::from("--profile"),
        prof_path.display().to_string(),
    ];
    let cohort_out = dispatch(&cohort_args).expect("cli cohort");
    assert!(cohort_out.contains("2 samples (1 cases)"));
    assert!(cohort_dir.join("cohort/truth_counts.tsv").exists());
    assert!(
        dispatch(&[
            "cohort".into(),
            "--shard".into(),
            "0/2".into(),
            "--merge".into()
        ])
        .is_err()
    );
    assert!(dispatch(&["score-fusions".into(), "--bogus".into(), "1".into()]).is_err());
    let _ = fs::remove_dir_all(&out_dir);
}

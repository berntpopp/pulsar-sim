//! `pulsar-sim` command-line interface (`simulate`, `score`, `realism`, `export-fixtures`).

use std::fmt::Write as _;
use std::fs;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use sim_core::{
    CohortDesign, ReadMode, RunPlan, ScenarioPreset, SimConfig, SimError, Strandedness, TpmTable,
    evaluate_realism, format_cigar, learn_profile_from_alignments, plan_cohort, plan_run,
    simulate_matched_platforms, simulate_run,
};
use sim_io::{
    io_err, load_cohort_design, load_config_file, load_external_reference, load_profile_file,
    parse_tpm_table, parse_vcf_file, read_sam_or_bam, simulate_cohort_to_dir, simulate_to_dir,
    write_profile_file, write_realism_outputs, write_simulation_outputs,
};
use sim_score::{
    CallFormat, score_counts, score_from_paths, score_junction_counts, score_outliers,
    write_score_report,
};

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    match dispatch(&args) {
        Ok(msg) => {
            let _ = writeln!(std::io::stdout(), "{msg}");
            ExitCode::SUCCESS
        }
        Err(err) => {
            let _ = writeln!(std::io::stderr(), "error: {err}");
            ExitCode::FAILURE
        }
    }
}

fn dispatch(args: &[String]) -> Result<String, SimError> {
    let Some(cmd) = args.first().map(String::as_str) else {
        return Ok(usage_text());
    };
    match cmd {
        "simulate" => run_simulate(&args[1..]),
        "matched" => run_matched(&args[1..]),
        "cohort" => run_cohort(&args[1..]),
        "learn-profile" => run_learn_profile(&args[1..]),
        "score" => run_score(&args[1..]),
        "score-outliers" | "score-counts" | "score-junction-counts" => run_cohort_score(args),
        "realism" => run_realism(&args[1..]),
        "export-fixtures" => run_export_fixtures(&args[1..]),
        "-h" | "--help" | "help" => Ok(usage_text()),
        "-V" | "--version" | "version" => Ok(String::from(concat!(
            "pulsar-sim ",
            env!("CARGO_PKG_VERSION")
        ))),
        other => Err(SimError::InvalidInput(format!(
            "unknown subcommand '{other}'\n{}",
            usage_text()
        ))),
    }
}

fn usage_text() -> String {
    String::from(
        "pulsar-sim\n\
         Usage:\n  \
           pulsar-sim simulate [--config <sim.toml>] [--profile <prof.toml>] [--scenario <preset>] [--mode sr|ont-cdna|ont-drna|hifi] [--out-dir <dir>] [--threads <n>] [--seed <u64>] [--reads <n>] [--pre-mrna <f64>] [--chimera-rate <f64>] [--pcr-dup-rate <f64>] [--gc-bias <f64>] [--nmd-inhibition] [--single] [--strandedness reverse|forward|unstranded] [--read-len <n>] [--frag-mean <f64>] [--frag-sd <f64>] [--sample-id <id>] [--fasta <ref.fa> --gtf <genes.gtf>] [--vcf <phased.vcf>] [--expression-tsv <quant.sf|tpm.tsv>] [--gzip] [--no-sam]\n  \
           pulsar-sim matched --out-dir <dir> [--reads <n>] [--seed <u64>] [--threads <n>]\n  \
           pulsar-sim cohort --out-dir <dir> [--samples <n>] [--cases <m>] [--design <cohort.toml>] [simulate flags: --config/--mode/--fasta/--gtf/--vcf/--expression-tsv/--threads/--seed ...]\n  \
           pulsar-sim learn-profile --sam <in.sam|bam> --out <profile.toml> [--name <str>]\n  \
           pulsar-sim score --truth-dir <dir> [--sam <truth.sam>] [--vcf <cand.vcf>] [--out <score.json>]\n  \
           pulsar-sim score-outliers --truth <truth_*_outliers.tsv> --calls <tsv> [--format pulsar-fraser|outrider|generic] [--alpha <p>] [--out <json>]\n  \
           pulsar-sim score-counts --truth <cohort/truth_counts.tsv> --counts <pulsar --out-counts tsv> [--sample <id>] [--out <json>]\n  \
           pulsar-sim score-junction-counts --truth-dir <sample dir> --calls <pulsar --out-fraser tsv> [--outliers <cohort/truth_splicing_outliers.tsv>] [--out <json>]\n  \
           pulsar-sim realism [--seed <u64>] [--out-json <path>] [--out-md <path>] [--git-sha <sha>]\n  \
           pulsar-sim export-fixtures --out-dir <dir>",
    )
}

fn run_simulate(args: &[String]) -> Result<String, SimError> {
    let cfg = parse_simulate_config(args)?;
    let plan = load_plan(&cfg)?;
    let prov = simulate_to_dir(&cfg, &plan)?;
    serde_json::to_string_pretty(&prov).map_err(|e| SimError::Serialization(e.to_string()))
}

/// Optional user TPM table from `cfg.expression_tsv`.
fn load_tpm(cfg: &SimConfig) -> Result<Option<TpmTable>, SimError> {
    cfg.expression_tsv.as_ref().map(parse_tpm_table).transpose()
}

/// Validate `cfg`, load external FASTA/GTF/VCF/TPM inputs, and build the run plan.
fn load_plan(cfg: &SimConfig) -> Result<RunPlan, SimError> {
    cfg.validate()?;
    let ext_ref = match (&cfg.fasta_path, &cfg.gtf_path) {
        (Some(fa), Some(gtf)) => Some(load_external_reference(fa, gtf)?),
        _ => None,
    };
    let ext_vars = cfg.vcf_path.as_ref().map(parse_vcf_file).transpose()?;
    plan_run(cfg, ext_ref, ext_vars, load_tpm(cfg)?.as_ref())
}

/// Value-less boolean switches accepted by `simulate`.
fn apply_switch(cfg: &mut SimConfig, flag: &str) -> bool {
    match flag {
        "--nmd-inhibition" => cfg.nmd_inhibition = true,
        "--single" => cfg.paired = false,
        "--gzip" => cfg.fastq_gz = true,
        "--no-sam" => cfg.write_sam = false,
        _ => return false,
    }
    true
}

fn parse_simulate_config(args: &[String]) -> Result<SimConfig, SimError> {
    let mut cfg = SimConfig::default();
    let mut idx = 0usize;
    while idx < args.len() {
        let flag = args[idx].as_str();
        if apply_switch(&mut cfg, flag) {
            idx += 1;
            continue;
        }
        let val = args
            .get(idx + 1)
            .ok_or_else(|| SimError::InvalidInput(format!("missing value for {flag}")))?;
        match flag {
            "--config" => cfg = load_config_file(val)?,
            "--scenario" => cfg = SimConfig::for_scenario(ScenarioPreset::parse_str(val)?),
            "--mode" => cfg = SimConfig::for_mode(ReadMode::parse_str(val)?),
            _ => {}
        }
        idx += 2;
    }
    apply_simulate_overrides(&mut cfg, args)?;
    Ok(cfg)
}

fn apply_simulate_overrides(cfg: &mut SimConfig, args: &[String]) -> Result<(), SimError> {
    let mut idx = 0usize;
    while idx < args.len() {
        let flag = args[idx].as_str();
        if apply_switch(cfg, flag) {
            idx += 1;
            continue;
        }
        let val = args
            .get(idx + 1)
            .ok_or_else(|| SimError::InvalidInput(format!("missing value for {flag}")))?;
        match flag {
            "--config" | "--scenario" | "--mode" => {}
            "--profile" => {
                let prof = load_profile_file(val)?;
                cfg.apply_profile(&prof);
            }
            "--out-dir" => cfg.out_dir = PathBuf::from(val),
            "--threads" => cfg.threads = parse_num(val, "--threads")?,
            "--seed" => cfg.seed = parse_num(val, "--seed")?,
            "--reads" => cfg.read_count = parse_num(val, "--reads")?,
            "--fasta" => cfg.fasta_path = Some(PathBuf::from(val)),
            "--gtf" => cfg.gtf_path = Some(PathBuf::from(val)),
            "--vcf" => cfg.vcf_path = Some(PathBuf::from(val)),
            "--expression-tsv" => cfg.expression_tsv = Some(PathBuf::from(val)),
            "--pre-mrna" => cfg.pre_mrna_fraction = parse_num(val, "--pre-mrna")?,
            "--chimera-rate" => cfg.chimera_rate = parse_num(val, "--chimera-rate")?,
            "--pcr-dup-rate" => cfg.pcr_dup_rate = parse_num(val, "--pcr-dup-rate")?,
            "--gc-bias" => cfg.gc_bias_strength = parse_num(val, "--gc-bias")?,
            "--read-len" => cfg.read_len = parse_num(val, "--read-len")?,
            "--frag-mean" => cfg.frag_len_mean = parse_num(val, "--frag-mean")?,
            "--frag-sd" => cfg.frag_len_sd = parse_num(val, "--frag-sd")?,
            "--strandedness" => cfg.strandedness = Strandedness::parse_str(val)?,
            "--sample-id" => cfg.sample_id.clone_from(val),
            other => {
                return Err(SimError::InvalidInput(format!(
                    "unknown simulate flag '{other}'"
                )));
            }
        }
        idx += 2;
    }
    Ok(())
}

fn run_matched(args: &[String]) -> Result<String, SimError> {
    let cfg = parse_simulate_config(args)?;
    let modes = [
        ReadMode::Sr,
        ReadMode::OntDrna,
        ReadMode::OntCdna,
        ReadMode::Hifi,
    ];
    let runs = simulate_matched_platforms(&cfg, &modes)?;
    for (mode, run) in &runs {
        let mut m_cfg = cfg.clone();
        m_cfg.read_mode = *mode;
        m_cfg.out_dir = cfg.out_dir.join(mode.as_str());
        write_simulation_outputs(&m_cfg, run)?;
    }
    Ok(format!(
        "simulated matched platforms (sr, ont-drna, ont-cdna, hifi) in {}",
        cfg.out_dir.display()
    ))
}

fn parse_num<T: std::str::FromStr>(val: &str, flag: &str) -> Result<T, SimError> {
    val.parse()
        .map_err(|_| SimError::InvalidInput(format!("invalid {flag} '{val}'")))
}

fn run_cohort(args: &[String]) -> Result<String, SimError> {
    let mut design = CohortDesign::default();
    let (mut samples, mut cases) = (None, None);
    let mut rest = Vec::new();
    let mut idx = 0usize;
    while idx < args.len() {
        let flag = args[idx].as_str();
        let val = args.get(idx + 1);
        match (flag, val) {
            ("--design", Some(v)) => design = load_cohort_design(v)?,
            ("--samples", Some(v)) => samples = Some(parse_num(v, "--samples")?),
            ("--cases", Some(v)) => cases = Some(parse_num(v, "--cases")?),
            _ => {
                rest.push(args[idx].clone());
                idx += 1;
                continue;
            }
        }
        idx += 2;
    }
    design.samples = samples.unwrap_or(design.samples);
    design.cases = cases.unwrap_or(design.cases);
    design.validate()?;
    let cfg = parse_simulate_config(&rest)?;
    let mut plan = load_plan(&cfg)?;
    let cohort = plan_cohort(&cfg, &design, &plan.reference, load_tpm(&cfg)?.as_ref())?;
    simulate_cohort_to_dir(&cfg, &mut plan, &cohort)?;
    Ok(format!(
        "simulated cohort: {} samples ({} cases), {} expression + {} splicing outliers in {}",
        cohort.samples.len(),
        design.cases,
        cohort.expression_outliers.len(),
        cohort.splicing_outliers.len(),
        cfg.out_dir.display()
    ))
}

fn run_learn_profile(args: &[String]) -> Result<String, SimError> {
    let mut sam_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;
    let mut name = String::from("learned-empirical-profile");
    let mut idx = 0usize;
    while idx < args.len() {
        let flag = args[idx].as_str();
        let val = args
            .get(idx + 1)
            .ok_or_else(|| SimError::InvalidInput(format!("missing value for {flag}")))?;
        match flag {
            "--sam" => sam_path = Some(PathBuf::from(val)),
            "--out" => out_path = Some(PathBuf::from(val)),
            "--name" => name.clone_from(val),
            other => {
                return Err(SimError::InvalidInput(format!(
                    "unknown learn-profile flag '{other}'"
                )));
            }
        }
        idx += 2;
    }
    let sam = sam_path.ok_or_else(|| SimError::InvalidInput(String::from("--sam is required")))?;
    let out = out_path.ok_or_else(|| SimError::InvalidInput(String::from("--out is required")))?;
    let alns = read_sam_or_bam(&sam)?;
    let prof = learn_profile_from_alignments(&name, &alns);
    write_profile_file(&out, &prof)?;
    prof.to_toml_string()
}

fn run_score(args: &[String]) -> Result<String, SimError> {
    let mut truth_dir: Option<PathBuf> = None;
    let mut sam_path: Option<PathBuf> = None;
    let mut vcf_path: Option<PathBuf> = None;
    let mut out_path: Option<PathBuf> = None;

    let mut idx = 0usize;
    while idx < args.len() {
        let flag = args[idx].as_str();
        let val = args
            .get(idx + 1)
            .ok_or_else(|| SimError::InvalidInput(format!("missing value for {flag}")))?;
        match flag {
            "--truth-dir" => truth_dir = Some(PathBuf::from(val)),
            "--sam" => sam_path = Some(PathBuf::from(val)),
            "--vcf" => vcf_path = Some(PathBuf::from(val)),
            "--out" => out_path = Some(PathBuf::from(val)),
            other => {
                return Err(SimError::InvalidInput(format!(
                    "unknown score flag '{other}'"
                )));
            }
        }
        idx += 2;
    }
    let t_dir =
        truth_dir.ok_or_else(|| SimError::InvalidInput(String::from("--truth-dir is required")))?;
    let cand_sam = sam_path.unwrap_or_else(|| t_dir.join("truth.sam"));
    let report = score_from_paths(&t_dir, &cand_sam, vcf_path.as_deref())?;
    if let Some(op) = out_path {
        write_score_report(&report, op)?;
    }
    serde_json::to_string_pretty(&report).map_err(|e| SimError::Serialization(e.to_string()))
}

/// `score-outliers`, `score-counts`, `score-junction-counts`: `--flag value` pairs, JSON to stdout (+ `--out`).
fn run_cohort_score(args: &[String]) -> Result<String, SimError> {
    let mut opts: std::collections::BTreeMap<&str, &str> = std::collections::BTreeMap::new();
    for pair in args[1..].chunks(2) {
        match pair {
            [f, v] if f.starts_with("--") => {
                opts.insert(f.as_str(), v.as_str());
            }
            _ => return Err(SimError::InvalidInput(format!("bad arguments {pair:?}"))),
        }
    }
    let req = |k: &str| {
        opts.get(k)
            .map(PathBuf::from)
            .ok_or_else(|| SimError::InvalidInput(format!("{k} is required")))
    };
    let json = match args[0].as_str() {
        "score-outliers" => {
            let fmt = CallFormat::parse_str(opts.get("--format").copied().unwrap_or("generic"))?;
            let alpha = opts
                .get("--alpha")
                .map_or(Ok(0.05), |v| parse_num(v, "--alpha"))?;
            serde_json::to_string_pretty(&score_outliers(
                &req("--truth")?,
                &req("--calls")?,
                fmt,
                alpha,
            )?)
        }
        "score-counts" => serde_json::to_string_pretty(&score_counts(
            &req("--truth")?,
            &req("--counts")?,
            opts.get("--sample").copied(),
        )?),
        _ => serde_json::to_string_pretty(&score_junction_counts(
            &req("--truth-dir")?,
            &req("--calls")?,
            opts.get("--outliers").map(Path::new),
        )?),
    }
    .map_err(|e| SimError::Serialization(e.to_string()))?;
    if let Some(out) = opts.get("--out") {
        fs::write(out, &json).map_err(|e| io_err(out, e))?;
    }
    Ok(json)
}

fn run_realism(args: &[String]) -> Result<String, SimError> {
    let mut seed = 42u64;
    let mut out_json = PathBuf::from("results/raw/SIM_realism.json");
    let mut out_md = PathBuf::from("results/realism.md");
    let mut git_sha = String::from("HEAD");

    let mut idx = 0usize;
    while idx < args.len() {
        let flag = args[idx].as_str();
        let val = args
            .get(idx + 1)
            .ok_or_else(|| SimError::InvalidInput(format!("missing value for {flag}")))?;
        match flag {
            "--seed" => {
                seed = val
                    .parse()
                    .map_err(|_| SimError::InvalidInput(format!("invalid --seed '{val}'")))?;
            }
            "--out-json" => out_json = PathBuf::from(val),
            "--out-md" => out_md = PathBuf::from(val),
            "--git-sha" => git_sha.clone_from(val),
            other => {
                return Err(SimError::InvalidInput(format!(
                    "unknown realism flag '{other}'"
                )));
            }
        }
        idx += 2;
    }
    let report = evaluate_realism(seed)?;
    write_realism_outputs(&report, &out_json, &out_md, &git_sha)?;
    serde_json::to_string_pretty(&report).map_err(|e| SimError::Serialization(e.to_string()))
}

fn run_export_fixtures(args: &[String]) -> Result<String, SimError> {
    let mut out_dir = PathBuf::from("fixtures");
    let mut idx = 0usize;
    while idx < args.len() {
        if args[idx] == "--out-dir" {
            let val = args
                .get(idx + 1)
                .ok_or_else(|| SimError::InvalidInput(String::from("missing --out-dir value")))?;
            out_dir = PathBuf::from(val);
            idx += 2;
        } else {
            return Err(SimError::InvalidInput(format!(
                "unknown export-fixtures flag '{}'",
                args[idx]
            )));
        }
    }
    export_compact_fixtures(&out_dir)?;
    Ok(format!(
        "exported 10 scenario fixtures to {}",
        out_dir.display()
    ))
}

fn export_compact_fixtures(out_dir: &Path) -> Result<(), SimError> {
    fs::create_dir_all(out_dir).map_err(|e| io_err(out_dir, e))?;
    let mut manifest = String::from(
        "# Deterministic `pulsar-sim` v0.1.0 scenario fixtures (< 200 KB total)\n\
         # Provenance: generated by `pulsar-sim export-fixtures --out-dir <dir>` with seed = 42\n\
         scenario\tmode\tseed\treads\talignments\tvariants\tediting_sites\n",
    );
    for preset in ScenarioPreset::ALL {
        let mut cfg = SimConfig::for_scenario(preset);
        cfg.read_count = 6;
        let run = simulate_run(&cfg, None, None)?;
        let path = out_dir.join(format!("{}.tsv", preset.as_str()));
        let mut body = format!(
            "# provenance: pulsar-sim v0.1.0 scenario={} mode={} seed={} config_sha256={}\n\
             qname\tflag\tchrom\tpos_1b\tcigar\tnm\thp\tps\tstrand\ttx_id\tseq\n",
            preset.as_str(),
            cfg.read_mode.as_str(),
            cfg.seed,
            cfg.config_sha256()?
        );
        for aln in &run.alignments {
            let _ = writeln!(
                body,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                aln.qname,
                aln.flag,
                aln.chrom,
                aln.pos_0b + 1,
                format_cigar(&aln.cigar),
                aln.nm,
                aln.hp,
                aln.ps,
                aln.xs_strand.as_char(),
                aln.tx_id,
                String::from_utf8_lossy(&aln.seq)
            );
        }
        fs::write(&path, body).map_err(|e| io_err(&path, e))?;
        let _ = writeln!(
            manifest,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}",
            preset.as_str(),
            cfg.read_mode.as_str(),
            cfg.seed,
            cfg.read_count,
            run.alignments.len(),
            run.variants.len(),
            run.editing_sites.len()
        );
    }
    let m_path = out_dir.join("MANIFEST.tsv");
    fs::write(&m_path, manifest).map_err(|e| io_err(&m_path, e))
}

#[cfg(test)]
mod tests {
    use super::*;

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
        let _ = fs::remove_dir_all(&out_dir);
    }
}

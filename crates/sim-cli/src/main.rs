//! `pulsar-sim` command-line interface (`simulate`, `matched`, `cohort`, `score`, `score-*`, `realism`, `export-fixtures`).

use std::fmt::Write as _;
use std::fs;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use sim_core::{
    CohortDesign, DrnaChemistry, HifiQualityBins, LibPrep, ObservedDistributions, ReadMode,
    RunPlan, ScenarioPreset, SimConfig, SimError, Strandedness, TpmTable, compare_distributions,
    format_cigar, learn_profile_from_alignments, plan_cohort_with_qtl, plan_run, simulate_run,
};
use sim_io::{
    CohortPart, io_err, load_cohort_design, load_cohort_genotypes, load_cohort_technical,
    load_config_file, load_events_file, load_external_reference, load_profile_file,
    parse_fasta_file, parse_tpm_table, parse_vcf_file, prehash_inputs, read_fastq_file_limited,
    read_primary_alignments, read_sam_or_bam, simulate_cohort_counts_only, simulate_cohort_part,
    simulate_matched_to_dir, simulate_to_dir, write_profile_file, write_realism_outputs,
};
use sim_score::{
    CallFormat, score_counts, score_from_paths, score_fusions, score_junction_counts,
    score_outliers, write_score_report,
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
        "score-outliers" | "score-counts" | "score-junction-counts" | "score-fusions" => {
            run_cohort_score(args)
        }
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
           pulsar-sim simulate [--config <sim.toml>] [--profile <prof.toml>] [--scenario <preset>] [--mode sr|ont-cdna|ont-drna|hifi] [--out-dir <dir>] [--threads <n>] [--seed <u64>] [--reads <n>] [--pre-mrna <f64>] [--chimera-rate <f64>] [--pcr-dup-rate <f64>] [--gc-bias <f64>] [--nmd-inhibition] [--single] [--strandedness reverse|forward|unstranded] [--read-len <n>] [--frag-mean <f64>] [--frag-sd <f64>] [--sample-id <id>] [--fasta <ref.fa[.gz]> --gtf <ann.gtf[.gz]>] [--vcf <phased.vcf[.gz]>] [--expression-tsv <quant.sf|tpm.tsv>] [--events <events.toml>] [--gzip] [--no-sam] [--quality-binning] [--two-colour] [--antisense-rate <f64>] [--internal-priming-rate <f64>] [--kinnex-truncation-rate <f64>] [--splice-noise <scale>] [--drna-chemistry rna004|rna002] [--hifi-quality-bins revio-q40|revio-q50] [--aligner-gtf-hide-fraction <f64>] [--libprep <libprep.toml>] [--degradation <per_kb>]\n  \
           pulsar-sim matched --out-dir <dir> [--reads <n>] [--seed <u64>] [--threads <n>]\n  \
           pulsar-sim cohort --out-dir <dir> [--samples <n>] [--cases <m>] [--design <cohort.toml>] [--counts-only] [--shard <K/N> | --merge] [simulate flags: --config/--mode/--fasta/--gtf/--vcf/--expression-tsv/--threads/--seed ...]\n  \
           pulsar-sim learn-profile --sam <in.sam|bam> --out <profile.toml> [--name <str>]\n  \
           pulsar-sim score --truth-dir <dir> [--sam <truth.sam>] [--vcf <cand.vcf>] [--out <score.json>]\n  \
           pulsar-sim score-outliers --truth <truth_*_outliers.tsv> --calls <tsv> [--format pulsar-fraser|outrider|generic] [--alpha <p>] [--out <json>]\n  \
           pulsar-sim score-counts --truth <cohort/truth_counts.tsv> --counts <pulsar --out-counts tsv> [--sample <id>] [--out <json>]\n  \
           pulsar-sim score-junction-counts --truth-dir <sample dir> --calls <pulsar --out-fraser tsv> [--outliers <cohort/truth_splicing_outliers.tsv>] [--out <json>]\n  \
           pulsar-sim score-fusions --truth <truth_fusions.tsv> --calls <arriba | star-fusion | bedpe tsv> [--tolerance <bp, default 10>] [--out <json>]\n  \
           pulsar-sim realism (--real-bam <real.bam> | --real-fastq <real.fq.gz>) --mode sr|ont-cdna|ont-drna|hifi [--fasta <real_ref.fa[.gz]>] [--sim-dir <dir>] [--reads <n>] [--seed <u64>] [--max-reads <n>] [--out-json <path>] [--out-md <path>] [--git-sha <sha>]\n  \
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
    prehash_inputs(cfg);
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
        "--quality-binning" => cfg.quality_binning = true,
        "--two-colour" => cfg.two_colour_chemistry = true,
        _ => return false,
    }
    true
}

fn parse_simulate_config(args: &[String]) -> Result<SimConfig, SimError> {
    let mut cfg = SimConfig::for_mode(ReadMode::Sr); // bare `simulate` == `--mode sr` (fitted noise + pre-mRNA)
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
            "--events" => cfg.event.extend(load_events_file(val)?),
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
            "--antisense-rate" => cfg.antisense_rate = parse_num(val, "--antisense-rate")?,
            "--internal-priming-rate" => {
                cfg.internal_priming_rate = parse_num(val, "--internal-priming-rate")?;
            }
            "--drna-chemistry" => cfg.set_drna_chemistry(DrnaChemistry::parse_str(val)?),
            "--hifi-quality-bins" => cfg.hifi_quality_bins = HifiQualityBins::parse_str(val)?,
            "--kinnex-truncation-rate" => {
                cfg.kinnex_truncation_rate = parse_num(val, "--kinnex-truncation-rate")?;
            }
            "--splice-noise" => cfg.splice_noise = parse_num(val, "--splice-noise")?,
            "--libprep" => cfg.libprep = load_libprep_file(val)?,
            "--degradation" => cfg.degradation_per_kb = Some(parse_num(val, "--degradation")?),
            "--aligner-gtf-hide-fraction" => {
                cfg.aligner_gtf_hide_fraction =
                    Some(parse_num(val, "--aligner-gtf-hide-fraction")?);
            }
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

fn load_libprep_file(path: &str) -> Result<LibPrep, SimError> {
    let raw = fs::read_to_string(path)
        .map_err(|e| SimError::InvalidInput(format!("--libprep {path}: {e}")))?;
    LibPrep::from_toml_str(&raw)
}

fn run_matched(args: &[String]) -> Result<String, SimError> {
    let cfg = parse_simulate_config(args)?;
    simulate_matched_to_dir(&cfg)?;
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
    let (mut samples, mut cases, mut part) = (None, None, None);
    let counts_only = args.iter().any(|a| a == "--counts-only");
    let (mut rest, mut idx) = (Vec::new(), 0usize);
    while idx < args.len() {
        let (flag, val) = (args[idx].as_str(), args.get(idx + 1));
        match (flag, val) {
            ("--design", Some(v)) => design = load_cohort_design(v)?,
            ("--samples", Some(v)) => samples = Some(parse_num(v, "--samples")?),
            ("--cases", Some(v)) => cases = Some(parse_num(v, "--cases")?),
            ("--shard", Some(v)) => {
                if part.replace(parse_shard(v)?).is_some() {
                    return Err(SimError::InvalidInput(
                        "--shard and --merge are mutually exclusive".into(),
                    ));
                }
            }
            ("--counts-only" | "--merge", _) => {
                if flag == "--merge" && part.replace(CohortPart::Merge).is_some() {
                    return Err(SimError::InvalidInput(
                        "--shard and --merge are mutually exclusive".into(),
                    ));
                }
                idx += 1;
                continue;
            }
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
    let cfg = parse_simulate_config(&rest)?;
    load_cohort_technical(&mut design, cfg.gtf_path.as_deref())?;
    design.validate()?;
    let mut plan = load_plan(&cfg)?;
    let genotypes = load_cohort_genotypes(&design)?;
    let tpm = load_tpm(&cfg)?;
    let cohort = plan_cohort_with_qtl(&cfg, &design, &plan.reference, tpm.as_ref(), genotypes)?;
    match (counts_only, part.unwrap_or(CohortPart::All)) {
        (true, CohortPart::All) => simulate_cohort_counts_only(&cfg, &cohort)?,
        (true, _) => {
            return Err(SimError::InvalidInput(
                "--counts-only cannot be sharded".into(),
            ));
        }
        (false, p) => simulate_cohort_part(&cfg, &mut plan, &cohort, p)?,
    }
    Ok(format!(
        "simulated cohort: {} samples ({} cases), {} expression + {} splicing outliers in {}",
        cohort.samples.len(),
        design.cases,
        cohort.expression_outliers.len(),
        cohort.splicing_outliers.len(),
        cfg.out_dir.display()
    ))
}

/// `--shard K/N` (0-based `K < N`).
fn parse_shard(v: &str) -> Result<CohortPart, SimError> {
    let (k, n) = v.split_once('/').unwrap_or((v, ""));
    let (k, n) = (parse_num(k, "--shard K")?, parse_num(n, "--shard N")?);
    if k >= n {
        return Err(SimError::InvalidInput(format!(
            "--shard {v}: need 0 <= K < N"
        )));
    }
    Ok(CohortPart::Shard { k, n })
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
    let cand_sam = sam_path.unwrap_or_else(|| sim_io::truth_alignment_path(&t_dir));
    let report = score_from_paths(&t_dir, &cand_sam, vcf_path.as_deref())?;
    if let Some(op) = out_path {
        write_score_report(&report, op)?;
    }
    serde_json::to_string_pretty(&report).map_err(|e| SimError::Serialization(e.to_string()))
}

/// Allowed flags for one `score-*` subcommand.
fn score_flags(cmd: &str) -> &'static [&'static str] {
    match cmd {
        "score-outliers" => &["--truth", "--calls", "--format", "--alpha", "--out"],
        "score-fusions" => &["--truth", "--calls", "--tolerance", "--out"],
        "score-counts" => &["--truth", "--counts", "--sample", "--out"],
        _ => &["--truth-dir", "--calls", "--outliers", "--out"],
    }
}

/// `score-outliers`, `score-counts`, `score-junction-counts`, `score-fusions`: `--flag value` pairs, JSON to stdout (+ `--out`).
fn run_cohort_score(args: &[String]) -> Result<String, SimError> {
    let allowed = score_flags(&args[0]);
    let mut opts: std::collections::BTreeMap<&str, &str> = std::collections::BTreeMap::new();
    for pair in args[1..].chunks(2) {
        match pair {
            [f, v] if allowed.contains(&f.as_str()) => {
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
        "score-fusions" => serde_json::to_string_pretty(&score_fusions(
            &req("--truth")?,
            &req("--calls")?,
            opts.get("--tolerance")
                .map_or(Ok(10), |v| parse_num(v, "--tolerance"))?,
        )?),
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

/// Parsed `realism` arguments.
#[derive(Debug, Default)]
struct RealismArgs {
    real_bam: Option<PathBuf>,
    real_fastq: Option<PathBuf>,
    real_fasta: Option<PathBuf>,
    sim_dir: Option<PathBuf>,
    mode: ReadMode,
    seed: u64,
    reads: usize,
    max_reads: usize,
    out_json: PathBuf,
    out_md: PathBuf,
    git_sha: String,
}

fn parse_realism_args(args: &[String]) -> Result<RealismArgs, SimError> {
    let mut ra = RealismArgs {
        seed: 42,
        reads: 4000,
        max_reads: 200_000,
        out_json: PathBuf::from("results/raw/H4_realism.json"),
        out_md: PathBuf::from("results/raw/H4_realism.md"),
        git_sha: String::from("HEAD"),
        ..RealismArgs::default()
    };
    for pair in args.chunks(2) {
        let flag = pair[0].as_str();
        let val = pair
            .get(1)
            .ok_or_else(|| SimError::InvalidInput(format!("missing value for {flag}")))?;
        match flag {
            "--real-bam" => ra.real_bam = Some(PathBuf::from(val)),
            "--real-fastq" => ra.real_fastq = Some(PathBuf::from(val)),
            "--fasta" => ra.real_fasta = Some(PathBuf::from(val)),
            "--sim-dir" => ra.sim_dir = Some(PathBuf::from(val)),
            "--mode" => ra.mode = ReadMode::parse_str(val)?,
            "--seed" => ra.seed = parse_num(val, "--seed")?,
            "--reads" => ra.reads = parse_num(val, "--reads")?,
            "--max-reads" => ra.max_reads = parse_num(val, "--max-reads")?,
            "--out-json" => ra.out_json = PathBuf::from(val),
            "--out-md" => ra.out_md = PathBuf::from(val),
            "--git-sha" => ra.git_sha.clone_from(val),
            other => {
                return Err(SimError::InvalidInput(format!(
                    "unknown realism flag '{other}'"
                )));
            }
        }
    }
    Ok(ra)
}

/// Learn distributions from a REAL BAM/FASTQ and from simulated truth, then gate them (`H4`).
fn run_realism(args: &[String]) -> Result<String, SimError> {
    let ra = parse_realism_args(args)?;
    let real_ref = ra.real_fasta.as_ref().map(parse_fasta_file).transpose()?;
    let (real, real_src) = match (&ra.real_bam, &ra.real_fastq) {
        (Some(bam), _) => {
            let alns = read_primary_alignments(bam, ra.max_reads)?;
            let d =
                ObservedDistributions::from_alignments(&alns, real_ref.as_deref(), ra.max_reads);
            (d, bam.display().to_string())
        }
        (None, Some(fq)) => {
            let recs = read_fastq_file_limited(fq, ra.max_reads)?;
            (
                ObservedDistributions::from_fastq(&recs, ra.max_reads),
                fq.display().to_string(),
            )
        }
        (None, None) => {
            return Err(SimError::InvalidInput(String::from(
                "realism requires --real-bam <bam> or --real-fastq <fq.gz>",
            )));
        }
    };
    let (sim, sim_src) = if let Some(dir) = &ra.sim_dir {
        let alns = read_primary_alignments(dir.join("truth.bam"), ra.max_reads)?;
        let sim_ref = parse_fasta_file(dir.join("reference.fa"))?;
        let d = ObservedDistributions::from_alignments(&alns, Some(&sim_ref), ra.max_reads);
        (d, dir.display().to_string())
    } else {
        let cfg = SimConfig {
            seed: ra.seed,
            read_count: ra.reads,
            ..SimConfig::for_mode(ra.mode)
        };
        let run = simulate_run(&cfg, None, None)?;
        let d = ObservedDistributions::from_alignments(
            &run.alignments,
            Some(&run.reference.chroms),
            ra.max_reads,
        );
        (
            d,
            format!(
                "in-memory synthetic genome, mode={}, seed={}, reads={}",
                ra.mode.as_str(),
                ra.seed,
                ra.reads
            ),
        )
    };
    let report = compare_distributions(ra.mode, (&real_src, &sim_src), &sim, &real);
    write_realism_outputs(&report, &ra.out_json, &ra.out_md, &ra.git_sha)?;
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
    let mut manifest = String::from(concat!(
        "# Deterministic `pulsar-sim` v",
        env!("CARGO_PKG_VERSION"),
        " scenario fixtures (< 200 KB total)\n\
         # Provenance: generated by `pulsar-sim export-fixtures --out-dir <dir>` with seed = 42\n\
         scenario\tmode\tseed\treads\talignments\tvariants\tediting_sites\n"
    ));
    for preset in ScenarioPreset::ALL {
        let mut cfg = SimConfig::for_scenario(preset);
        cfg.read_count = 6;
        let run = simulate_run(&cfg, None, None)?;
        let path = out_dir.join(format!("{}.tsv", preset.as_str()));
        let mut body = format!(
            "# provenance: pulsar-sim v{} scenario={} mode={} seed={} config_sha256={}\n\
             qname\tflag\tchrom\tpos_1b\tcigar\tnm\thp\tps\tstrand\ttx_id\tseq\n",
            env!("CARGO_PKG_VERSION"),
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
}

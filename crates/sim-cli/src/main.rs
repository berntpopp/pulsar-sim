//! `pulsar-sim` command-line interface (`simulate`, `score`, `realism`, `export-fixtures`).

use std::fmt::Write as _;
use std::fs;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use sim_core::{
    ReadMode, ScenarioPreset, SimConfig, SimError, evaluate_realism, format_cigar, simulate_run,
};
use sim_io::{
    io_err, load_config_file, load_external_reference, parse_vcf_file, write_realism_outputs,
    write_simulation_outputs,
};
use sim_score::{score_from_paths, write_score_report};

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
        "score" => run_score(&args[1..]),
        "realism" => run_realism(&args[1..]),
        "export-fixtures" => run_export_fixtures(&args[1..]),
        "-h" | "--help" | "help" => Ok(usage_text()),
        "-V" | "--version" | "version" => Ok(String::from("pulsar-sim 0.1.0")),
        other => Err(SimError::InvalidInput(format!(
            "unknown subcommand '{other}'\n{}",
            usage_text()
        ))),
    }
}

fn usage_text() -> String {
    String::from(
        "pulsar-sim 0.1.0\n\
         Usage:\n  \
           pulsar-sim simulate [--config <sim.toml>] [--scenario <preset>] [--mode sr|ont-cdna|ont-drna|hifi] [--out-dir <dir>] [--threads <n>] [--seed <u64>] [--reads <n>]\n  \
           pulsar-sim score --truth-dir <dir> [--sam <truth.sam>] [--vcf <cand.vcf>] [--out <score.json>]\n  \
           pulsar-sim realism [--seed <u64>] [--out-json <path>] [--out-md <path>] [--git-sha <sha>]\n  \
           pulsar-sim export-fixtures --out-dir <dir>",
    )
}

fn run_simulate(args: &[String]) -> Result<String, SimError> {
    let cfg = parse_simulate_config(args)?;
    cfg.validate()?;
    let ext_ref = match (&cfg.fasta_path, &cfg.gtf_path) {
        (Some(fa), Some(gtf)) => Some(load_external_reference(fa, gtf)?),
        _ => None,
    };
    let ext_vars = match &cfg.vcf_path {
        Some(vp) => Some(parse_vcf_file(vp)?),
        None => None,
    };
    let run = simulate_run(&cfg, ext_ref, ext_vars)?;
    let prov = write_simulation_outputs(&cfg, &run)?;
    serde_json::to_string_pretty(&prov).map_err(|e| SimError::Serialization(e.to_string()))
}

fn parse_simulate_config(args: &[String]) -> Result<SimConfig, SimError> {
    let mut cfg = SimConfig::default();
    let mut idx = 0usize;
    while idx < args.len() {
        let flag = args[idx].as_str();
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
        let val = args
            .get(idx + 1)
            .ok_or_else(|| SimError::InvalidInput(format!("missing value for {flag}")))?;
        match flag {
            "--config" | "--scenario" | "--mode" => {}
            "--out-dir" => cfg.out_dir = PathBuf::from(val),
            "--threads" => {
                cfg.threads = val
                    .parse()
                    .map_err(|_| SimError::InvalidInput(format!("invalid --threads '{val}'")))?;
            }
            "--seed" => {
                cfg.seed = val
                    .parse()
                    .map_err(|_| SimError::InvalidInput(format!("invalid --seed '{val}'")))?;
            }
            "--reads" => {
                cfg.read_count = val
                    .parse()
                    .map_err(|_| SimError::InvalidInput(format!("invalid --reads '{val}'")))?;
            }
            "--fasta" => cfg.fasta_path = Some(PathBuf::from(val)),
            "--gtf" => cfg.gtf_path = Some(PathBuf::from(val)),
            "--vcf" => cfg.vcf_path = Some(PathBuf::from(val)),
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
        let _ = fs::remove_dir_all(&out_dir);
    }
}

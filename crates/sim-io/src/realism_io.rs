//! Writers for `H4` realism JSON and Markdown reports.

use std::fmt::Write as _;
use std::fs;
use std::path::Path;

use sim_core::{RealismReport, SimError};

use crate::io_err;

/// Write the `H4` realism JSON and Markdown report files.
pub fn write_realism_outputs(
    report: &RealismReport,
    json_path: impl AsRef<Path>,
    md_path: impl AsRef<Path>,
    git_sha: &str,
) -> Result<(), SimError> {
    if let Some(parent) = json_path.as_ref().parent() {
        fs::create_dir_all(parent).map_err(|e| io_err(parent, e))?;
    }
    if let Some(parent) = md_path.as_ref().parent() {
        fs::create_dir_all(parent).map_err(|e| io_err(parent, e))?;
    }
    let json_str =
        serde_json::to_string_pretty(report).map_err(|e| SimError::Serialization(e.to_string()))?;
    fs::write(json_path.as_ref(), json_str).map_err(|e| io_err(json_path, e))?;
    let md_str = render_realism_markdown(report, git_sha);
    fs::write(md_path.as_ref(), md_str).map_err(|e| io_err(md_path, e))
}

fn render_realism_markdown(report: &RealismReport, git_sha: &str) -> String {
    let mut out = String::new();
    let verdict = if report.all_passed { "PASS" } else { "FAIL" };
    let _ = writeln!(
        out,
        "# `pulsar-sim` Realism Report (`H4`, mode `{}`)\n\n- **Gate Verdict:** `{verdict}`\n- **Real:** `{}`\n- **Simulated:** `{}`\n- **Git SHA:** `{git_sha}`\n",
        report.mode.as_str(),
        report.real_source,
        report.sim_source
    );
    out.push_str("| Metric | N real | N sim | Real median | Sim median | `D_KS` | `W_1 / IQR` | Gate |\n|---|---:|---:|---:|---:|---:|---:|---|\n");
    for r in &report.continuous {
        let g = if r.passed { "PASS" } else { "FAIL" };
        let _ = writeln!(
            out,
            "| `{}` | {} | {} | {:.4} | {:.4} | {:.4} | {:.4} | `{g}` |",
            r.id, r.n_real, r.n_sim, r.ref_median, r.sim_median, r.d_ks, r.w1_iqr
        );
    }
    out.push_str("\n| Metric | Categories | Real probs | Sim probs | `JSD (bits)` | Gate |\n|---|---|---|---|---:|---|\n");
    let fmt = |v: &[f64]| {
        v.iter()
            .map(|x| format!("{x:.4}"))
            .collect::<Vec<_>>()
            .join(", ")
    };
    for d in &report.discrete {
        let g = if d.passed { "PASS" } else { "FAIL" };
        let _ = writeln!(
            out,
            "| `{}` | `{}` | {} | {} | {:.5} | `{g}` |",
            d.id,
            d.categories.join(", "),
            fmt(&d.ref_probs),
            fmt(&d.sim_probs),
            d.jsd_bits
        );
    }
    out
}

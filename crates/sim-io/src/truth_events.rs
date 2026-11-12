//! Writers for `truth_events.tsv` and `truth_dog.tsv`.

use std::fmt::Write as _;
use std::fs;
use std::path::Path;

use sim_core::{DogTruth, EventSpec, EventTruth, SimError, parse_events_toml};

use crate::io_err;
use crate::parsers::read_text_file;

/// Load an events TOML file (`[[event]]` array).
pub fn load_events_file(path: impl AsRef<Path>) -> Result<Vec<EventSpec>, SimError> {
    parse_events_toml(&read_text_file(path)?)
}

fn opt(v: Option<f64>) -> String {
    v.map_or_else(|| String::from("*"), |x| format!("{x:.4}"))
}

/// Write `truth_events.tsv` (one row per applied event, observed counts after simulation).
pub fn write_events_tsv(path: &Path, rows: &[EventTruth]) -> Result<(), SimError> {
    let mut out = String::from(
        "event_id\tkind\tgene_id\ttx_id\tevent_tx_ids\tchrom\tstart_0b\tend_0b\tstrand\thaplotype\tparams\texpected_psi_h1\texpected_psi_h2\texpected_aaf\texpected_obs_share\tobs_mols_h1\tobs_mols_h2\tobserved_aaf\tobserved_obs_share\tgene_mols_h1\tgene_mols_h2\n",
    );
    for r in rows {
        let (o1, o2) = r.obs_mols;
        let total = o1 + o2;
        let carrier = if r.haplotype == 2 { o2 } else { o1 };
        #[expect(clippy::cast_precision_loss, reason = "molecule counts << 2^52")]
        let observed = (total > 0).then(|| carrier as f64 / total as f64);
        let gene_total = r.gene_mols.0 + r.gene_mols.1;
        #[expect(clippy::cast_precision_loss, reason = "molecule counts << 2^52")]
        let obs_share = (gene_total > 0).then(|| total as f64 / gene_total as f64);
        let scope = if r.event_tx_ids.is_empty() {
            String::from("*")
        } else {
            r.event_tx_ids.join(",")
        };
        let _ = writeln!(
            out,
            "{}\t{}\t{}\t{}\t{scope}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{o1}\t{o2}\t{}\t{}\t{}\t{}",
            r.event_id,
            r.kind.as_str(),
            r.gene_id,
            r.tx_id,
            r.chrom,
            r.start_0b,
            r.end_0b,
            r.strand.as_char(),
            r.haplotype,
            r.params,
            opt(r.expected_psi.map(|p| p.0)),
            opt(r.expected_psi.map(|p| p.1)),
            opt(r.expected_aaf),
            opt(r.expected_obs_share),
            opt(observed),
            opt(obs_share),
            r.gene_mols.0,
            r.gene_mols.1
        );
    }
    fs::write(path, out).map_err(|e| io_err(path, e))
}

/// Write `truth_dog.tsv` (downstream-of-gene readthrough regions and molecule counts).
pub fn write_dog_tsv(path: &Path, rows: &[DogTruth]) -> Result<(), SimError> {
    let mut out = String::from(
        "event_id\tgene_id\ttx_id\tchrom\tstrand\ttes_0b\tdecay_len\textension_len\tfraction\tmolecules_h1\tmolecules_h2\n",
    );
    for r in rows {
        let _ = writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}\t{}\t{:.1}\t{}\t{:.4}\t{}\t{}",
            r.event_id,
            r.gene_id,
            r.tx_id,
            r.chrom,
            r.strand.as_char(),
            r.tes_0b,
            r.decay_len,
            r.extension_len,
            r.fraction,
            r.molecules.0,
            r.molecules.1
        );
    }
    fs::write(path, out).map_err(|e| io_err(path, e))
}

/// `cohort/truth_sample_events.tsv` body: `(sample_id, row)` pairs of proband-private events as
/// simulated in that sample (`observed_aaf` = carrier-haplotype share of in-scope molecules).
pub(crate) fn sample_events_tsv(rows: &[(String, EventTruth)]) -> String {
    let mut out = String::from(
        "sample_id\tevent_id\tkind\tgene_id\tchrom\tstart_0b\tend_0b\thaplotype\texpected_aaf\texpected_obs_share\tobs_mols_h1\tobs_mols_h2\tobserved_aaf\tgene_mols_h1\tgene_mols_h2\n",
    );
    for (sample, r) in rows {
        let (o1, o2) = r.obs_mols;
        let carrier = if r.haplotype == 2 { o2 } else { o1 };
        let observed = (o1 + o2 > 0)
            .then(|| sim_core::math::usize_to_f64(carrier) / sim_core::math::usize_to_f64(o1 + o2));
        let _ = writeln!(
            out,
            "{sample}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{o1}\t{o2}\t{}\t{}\t{}",
            r.event_id,
            r.kind.as_str(),
            r.gene_id,
            r.chrom,
            r.start_0b,
            r.end_0b,
            r.haplotype,
            opt(r.expected_aaf),
            opt(r.expected_obs_share),
            opt(observed),
            r.gene_mols.0,
            r.gene_mols.1
        );
    }
    out
}

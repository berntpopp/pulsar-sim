//! Writers for `truth_events.tsv`, `truth_dog.tsv`, and `truth_fusions.{tsv,fa}`.

use std::fmt::Write as _;
use std::fs;
use std::path::Path;

use sim_core::libprep::{read_umi, sr_qname};
use sim_core::{
    DogTruth, EventSpec, EventTruth, FusionTruth, PcrFamilies, SimConfig, SimError,
    parse_events_toml,
};

use crate::io_err;
use crate::parsers::read_text_file;

/// Load an events TOML file (`[[event]]` array).
pub fn load_events_file(path: impl AsRef<Path>) -> Result<Vec<EventSpec>, SimError> {
    parse_events_toml(&read_text_file(path)?)
}

/// Write `truth_umi.tsv` (`sr` with `umi_len > 0`): per read its name, its family (the original
/// read it was amplified from), the family's true UMI and the UMI as read.
pub fn write_umi_tsv(path: &Path, cfg: &SimConfig) -> Result<(), SimError> {
    use std::io::Write as _;
    let file = fs::File::create(path).map_err(|e| io_err(path, e))?;
    let mut out = std::io::BufWriter::new(file);
    let fam = PcrFamilies::new(cfg);
    let mut text = String::from("qname\tfamily\tumi_true\tumi_read\n");
    for start in (0..cfg.read_count).step_by(1 << 16) {
        let end = (start + (1 << 16)).min(cfg.read_count);
        for (idx, origin) in (start..end).zip(fam.origins(cfg, start..end)) {
            if let Some((truth, read)) = read_umi(cfg, origin, idx) {
                let q = sr_qname(cfg, idx, Some(&read));
                let _ = writeln!(
                    text,
                    "{q}\t{}\t{truth}\t{read}",
                    sr_qname(cfg, origin, None)
                );
            }
        }
        out.write_all(text.as_bytes())
            .map_err(|e| io_err(path, e))?;
        text.clear();
    }
    out.flush().map_err(|e| io_err(path, e))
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

/// `truth_fusions.tsv` header: BEDPE (RNA junction bases, 0-based half-open) then fusion columns.
pub const FUSIONS_HEADER: &str = "chrom1\tstart1\tend1\tchrom2\tstart2\tend2\tname\tscore\tstrand1\tstrand2\tclass\tframe\tgene1\ttx1\tgene2\ttx2\tdna_pos1\tdna_pos2\thaplotype\tfraction\tfusion_tx_id\texpected_molecules\tmolecules\tsplit_reads\tspanning_pairs\n";

/// Write `truth_fusions.tsv` (one row per fused transcript) and `truth_fusions.fa` (its sequence).
pub fn write_fusions(dir: &Path, rows: &[FusionTruth]) -> Result<(), SimError> {
    let (mut tsv, mut fa) = (String::from(FUSIONS_HEADER), String::new());
    for f in rows {
        let (a, b) = (&f.five, &f.three);
        let _ = writeln!(
            tsv,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t.\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{}\t{:.2}\t{}\t{}\t{}",
            a.chrom,
            a.junction_0b,
            a.junction_0b + 1,
            b.chrom,
            b.junction_0b,
            b.junction_0b + 1,
            f.event_id,
            a.strand.as_char(),
            b.strand.as_char(),
            f.class.as_str(),
            f.frame.as_str(),
            a.gene_id,
            a.tx_id,
            b.gene_id,
            b.tx_id,
            a.dna_0b + 1,
            b.dna_0b + 1,
            f.haplotype,
            f.fraction,
            f.tx_id,
            f.expected_molecules,
            f.molecules.0 + f.molecules.1,
            f.split_reads,
            f.spanning_pairs
        );
        let _ = writeln!(
            fa,
            ">{} {}--{} {}",
            f.tx_id,
            a.gene_id,
            b.gene_id,
            f.class.as_str()
        );
        for line in f.sequence.chunks(80) {
            fa.push_str(&String::from_utf8_lossy(line));
            fa.push('\n');
        }
    }
    let (tp, fp) = (dir.join("truth_fusions.tsv"), dir.join("truth_fusions.fa"));
    fs::write(&tp, tsv).map_err(|e| io_err(&tp, e))?;
    fs::write(&fp, fa).map_err(|e| io_err(&fp, e))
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

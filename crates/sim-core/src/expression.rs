//! Baseline gene/transcript abundance and the per-sample expression plan that drives molecule sampling.
//!
//! Default baseline: per-gene TPM ~ `LogNormal(ln 10, 1.5)` renormalised to `1e6`. Expressed-gene
//! abundance in bulk RNA-seq is approximately log-normal with a long right tail (Hebenstreit et al.
//! 2011 *Mol Syst Biol* `10.1038/msb.2011.28`, "high" expression class; `GTEx` median TPMs of expressed
//! genes span ~4 decades). A user table (`gene_id`/`tx_id` + `TPM`, e.g. salmon `quant.sf`, RSEM
//! `*.results`) replaces the draw.

use std::collections::{BTreeMap, HashMap};

use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

use crate::config::{ReadMode, SimConfig, derive_rng_seed};
use crate::genome::{ReferenceData, Transcript};
use crate::math::{sample_lognormal, usize_to_f64};

/// Log-space mean of the default baseline TPM distribution (`ln 10`).
pub const BASELINE_MEANLOG: f64 = std::f64::consts::LN_10;
/// Log-space SD of the default baseline TPM distribution.
pub const BASELINE_SDLOG: f64 = 1.5;

/// User abundance table: `gene_id` or `tx_id` -> TPM.
pub type TpmTable = HashMap<String, f64>;

/// Unit of [`ExpressionPlan::gene_weight`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ExprUnits {
    /// Relative abundance (TPM): short-read fragments become `TPM x effective length`.
    Tpm,
    /// Expected molecules (fragments) per gene: length only redistributes within a gene.
    Molecules,
}

/// Per-sample expression plan consumed by the transcript sampling table.
#[derive(Debug, Clone, PartialEq)]
pub struct ExpressionPlan {
    /// Unit of `gene_weight`.
    pub units: ExprUnits,
    /// Per-gene abundance (missing genes are not expressed).
    pub gene_weight: HashMap<String, f64>,
    /// Per-transcript multiplier on its within-gene share (gene totals are preserved).
    pub tx_scale: HashMap<String, f64>,
}

/// Kinnex FLNC size-selection window: log2-normal in transcript length, fitted on the fit half of
/// the Revio HG002 Kinnex reads (`fit_platforms`; real lengths span ~1-4 kb, median 1.86 kb).
const KINNEX_SIZE_MU_BP: f64 = 1850.0;
const KINNEX_SIZE_SD_LOG2: f64 = 0.45;

/// Effective length used for fragment allocation: `max(len - frag_mean + 1, 1)` for short reads,
/// the Kinnex size-selection weight for `hifi`, and `1` for ONT.
#[must_use]
pub fn effective_length(tx: &Transcript, cfg: &SimConfig) -> f64 {
    let len = usize_to_f64(tx.spliced_len());
    match cfg.read_mode {
        ReadMode::Sr => (len - cfg.frag_len_mean + 1.0).max(1.0),
        ReadMode::Hifi => {
            let z = (len.max(1.0) / KINNEX_SIZE_MU_BP).log2() / KINNEX_SIZE_SD_LOG2;
            (-0.5 * z * z).exp().max(1e-6)
        }
        ReadMode::OntDrna | ReadMode::OntCdna => 1.0,
    }
}

/// Baseline per-gene TPM (sums to `1e6`) and per-transcript share scales.
///
/// Without a table: deterministic log-normal draw over sorted gene ids (independent of `sample_id`,
/// so every cohort sample shares the same baseline). With a table: transcript-level rows set both the
/// gene TPM (sum) and isoform shares; gene-level rows set the gene TPM; absent genes get TPM 0.
#[must_use]
pub fn baseline_expression(
    cfg: &SimConfig,
    reference: &ReferenceData,
    table: Option<&TpmTable>,
) -> (BTreeMap<String, f64>, HashMap<String, f64>) {
    let mut genes: BTreeMap<String, f64> = BTreeMap::new();
    let mut tx_scale = HashMap::new();
    match table {
        None => {
            let mut rng = ChaCha8Rng::from_seed(derive_rng_seed(cfg.seed, "expression", "", 0));
            for tx in &reference.transcripts {
                genes.entry(tx.gene_id.clone()).or_insert(0.0);
            }
            for v in genes.values_mut() {
                *v = sample_lognormal(&mut rng, BASELINE_MEANLOG, BASELINE_SDLOG);
            }
            // Non-poly(A) small-RNA genes (every isoform at the GTF parser's 0.01 weight) are
            // depleted by that weight; all other genes keep their draw.
            let mut depletion: HashMap<&str, f64> = HashMap::new();
            for tx in &reference.transcripts {
                let d = depletion.entry(tx.gene_id.as_str()).or_insert(0.0);
                *d = d.max(tx.baseline_psi.min(1.0));
            }
            for (gene, v) in &mut genes {
                let d = depletion.get(gene.as_str()).copied().unwrap_or(1.0);
                if d <= 0.01 {
                    *v *= d;
                }
            }
        }
        Some(t) => {
            genes = table_gene_tpm(reference, t);
            tx_scale = table_tx_scale(reference, t, &genes);
        }
    }
    let total: f64 = genes.values().sum();
    if total > 0.0 {
        for v in genes.values_mut() {
            *v *= 1e6 / total;
        }
    }
    (genes, tx_scale)
}

fn table_gene_tpm(reference: &ReferenceData, table: &TpmTable) -> BTreeMap<String, f64> {
    let mut genes: BTreeMap<String, f64> = BTreeMap::new();
    let mut from_tx: BTreeMap<String, f64> = BTreeMap::new();
    for tx in &reference.transcripts {
        genes.entry(tx.gene_id.clone()).or_insert(0.0);
        if let Some(&tpm) = table.get(&tx.tx_id) {
            *from_tx.entry(tx.gene_id.clone()).or_insert(0.0) += tpm.max(0.0);
        }
    }
    for (gene, v) in &mut genes {
        *v = from_tx
            .get(gene)
            .copied()
            .or_else(|| table.get(gene).copied())
            .unwrap_or(0.0)
            .max(0.0);
    }
    genes
}

/// Transcript-level TPM rows -> share multipliers relative to the annotation's baseline `Psi` shares.
fn table_tx_scale(
    reference: &ReferenceData,
    table: &TpmTable,
    genes: &BTreeMap<String, f64>,
) -> HashMap<String, f64> {
    let mut psi_sum: HashMap<&str, f64> = HashMap::new();
    for tx in &reference.transcripts {
        *psi_sum.entry(tx.gene_id.as_str()).or_insert(0.0) += tx.baseline_psi.max(0.0);
    }
    let mut scale = HashMap::new();
    for tx in &reference.transcripts {
        let (Some(&tpm), Some(&g_tpm)) = (table.get(&tx.tx_id), genes.get(&tx.gene_id)) else {
            continue;
        };
        let base_share = tx.baseline_psi / psi_sum.get(tx.gene_id.as_str()).copied().unwrap_or(1.0);
        if g_tpm > 0.0 && base_share > 0.0 {
            scale.insert(tx.tx_id.clone(), (tpm.max(0.0) / g_tpm) / base_share);
        }
    }
    scale
}

/// Per-gene mean effective length weighted by baseline isoform shares (`x tx_scale`).
#[must_use]
pub(crate) fn gene_mean_effective_length(
    cfg: &SimConfig,
    reference: &ReferenceData,
    tx_scale: &HashMap<String, f64>,
) -> HashMap<String, f64> {
    let mut acc: HashMap<String, (f64, f64)> = HashMap::new();
    for tx in &reference.transcripts {
        let w = tx.baseline_psi.max(0.0) * tx_scale.get(&tx.tx_id).copied().unwrap_or(1.0);
        let slot = acc.entry(tx.gene_id.clone()).or_insert((0.0, 0.0));
        slot.0 += w;
        slot.1 += w * effective_length(tx, cfg);
    }
    acc.into_iter()
        .map(|(g, (w, wl))| (g, if w > 0.0 { wl / w } else { 1.0 }))
        .collect()
}

/// DE effect `log2 FC` with `FC = 1.5 + Exp(1)` and random sign (compcodeR / Soneson 2014 convention).
pub fn sample_de_log2_fc<R: Rng + ?Sized>(rng: &mut R) -> f64 {
    let u: f64 = rng.gen_range(1e-12..1.0);
    let fc = 1.5 - u.ln();
    if rng.gen_bool(0.5) {
        fc.log2()
    } else {
        -fc.log2()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::genome::build_synthetic_reference;

    #[test]
    fn lognormal_baseline_is_deterministic_and_heavy_tailed() {
        let cfg = SimConfig::default();
        let reference = build_synthetic_reference(&cfg);
        let (a, _) = baseline_expression(&cfg, &reference, None);
        let (b, _) = baseline_expression(&cfg, &reference, None);
        assert_eq!(a, b);
        assert!((a.values().sum::<f64>() - 1e6).abs() < 1e-3);
        let max = a.values().copied().fold(0.0, f64::max);
        let min = a.values().copied().fold(f64::INFINITY, f64::min);
        assert!(max / min > 2.0, "log-normal baseline must not be flat");
    }

    #[test]
    fn tx_level_table_sets_gene_sum_and_isoform_scale() {
        let cfg = SimConfig::default();
        let reference = build_synthetic_reference(&cfg);
        let tx = &reference.transcripts[0];
        let table: TpmTable = [(tx.tx_id.clone(), 30.0)].into_iter().collect();
        let (genes, scale) = baseline_expression(&cfg, &reference, Some(&table));
        assert!(
            (genes[&tx.gene_id] - 1e6).abs() < 1e-3,
            "only gene in table"
        );
        assert!(scale.contains_key(&tx.tx_id));
        assert!(
            genes
                .iter()
                .filter(|(g, _)| **g != tx.gene_id)
                .all(|(_, v)| *v <= 0.0)
        );
    }
}

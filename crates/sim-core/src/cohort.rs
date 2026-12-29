//! Allelic regulation priors, per-gene expression / DE truth, NMD weights, and the transcript sampling table.

use rand::Rng;
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;

use std::collections::{BTreeMap, HashMap, HashSet};

use crate::config::{ScenarioPreset, SimConfig, derive_rng_seed};
use crate::expression::{ExprUnits, ExpressionPlan, effective_length, sample_de_log2_fc};
use crate::genome::{ReferenceData, SpliceEventKind, Strand, Transcript};
use crate::haplotype::{
    AllelicRegime, AsjTruth, DifferentialGeneTruth, GeneAseTruth, JunctionTruth, PhasedVariant,
};
use crate::math::{sample_beta, usize_to_f64};
use crate::molecules::gc_survival_multiplier;
use crate::read_gen::PreparedTx;

/// First cryptic-pseudoexon isoform per gene (one pass; per-gene scans were `O(genes x tx)`).
fn cryptic_by_gene(reference: &ReferenceData) -> HashMap<&str, &Transcript> {
    let mut map = HashMap::new();
    for t in &reference.transcripts {
        if t.event_kind == SpliceEventKind::CrypticPseudoexon {
            map.entry(t.gene_id.as_str()).or_insert(t);
        }
    }
    map
}

/// Draw per-gene ASE truth (`pi_g` and `AllelicRegime`) across all genes in `reference`.
#[must_use]
pub fn build_gene_ase_priors(cfg: &SimConfig, reference: &ReferenceData) -> Vec<GeneAseTruth> {
    let mut rng = ChaCha8Rng::from_seed(derive_rng_seed(cfg.seed, "ase", &cfg.sample_id, 0));
    let mut genes: Vec<(String, String)> = reference
        .transcripts
        .iter()
        .map(|t| (t.gene_id.clone(), t.chrom.clone()))
        .collect();
    genes.sort();
    genes.dedup();

    let force_null = cfg.scenario == Some(ScenarioPreset::AseFdrNull);
    let mut mono_left = if force_null {
        0
    } else {
        cfg.monoallelic_gene_count
    };

    let cryptic = cryptic_by_gene(reference);
    genes
        .into_iter()
        .enumerate()
        .map(|(idx, (gene_id, chrom))| {
            let cryptic_tx = cryptic.get(gene_id.as_str()).copied();
            let (regime, pi_truth, is_skewed) = if force_null {
                (
                    AllelicRegime::Balanced,
                    sample_beta(&mut rng, 50.0, 50.0).clamp(0.05, 0.95),
                    false,
                )
            } else if let Some(c_tx) = cryptic_tx {
                let pi_pre = sample_beta(&mut rng, 50.0, 50.0).clamp(0.46, 0.54);
                let surv_h1 = (1.0 - c_tx.psi_h1) + c_tx.psi_h1 * c_tx.nmd_survival;
                let surv_h2 = (1.0 - c_tx.psi_h2) + c_tx.psi_h2 * c_tx.nmd_survival;
                let denom = (pi_pre * surv_h1 + (1.0 - pi_pre) * surv_h2).max(1e-9);
                let pi_post = (pi_pre * surv_h1 / denom).clamp(0.02, 0.98);
                (
                    AllelicRegime::NmdDepleted,
                    pi_post,
                    (pi_post - 0.5).abs() > 0.08,
                )
            } else if mono_left > 0 {
                mono_left -= 1;
                let pi = if idx.is_multiple_of(2) {
                    rng.gen_range(0.96..=0.99)
                } else {
                    rng.gen_range(0.01..=0.04)
                };
                (AllelicRegime::Monoallelic, pi, true)
            } else {
                sample_cis_or_balanced(&mut rng, cfg, idx)
            };
            GeneAseTruth {
                gene_id,
                chrom,
                regime,
                pi_truth,
                h1_reads: 0,
                h2_reads: 0,
                is_skewed,
            }
        })
        .collect()
}

fn sample_cis_or_balanced<R: Rng + ?Sized>(
    rng: &mut R,
    cfg: &SimConfig,
    idx: usize,
) -> (AllelicRegime, f64, bool) {
    let skew_prob = cfg.ase_skew_fraction.clamp(0.0, 1.0);
    let is_cis = skew_prob > 0.0 && (idx == 3 || rng.gen_range(0.0..1.0) < skew_prob);
    if is_cis {
        let pi = if idx.is_multiple_of(2) {
            sample_beta(rng, 8.0, 3.0)
        } else {
            sample_beta(rng, 3.0, 8.0)
        };
        (AllelicRegime::CisEqtl, pi.clamp(0.05, 0.95), true)
    } else {
        (
            AllelicRegime::Balanced,
            sample_beta(rng, 50.0, 50.0).clamp(0.05, 0.95),
            false,
        )
    }
}

/// Build per-gene differential expression (`DE`) and toxic-exon NMD truth rows.
#[must_use]
pub fn build_de_truth(
    cfg: &SimConfig,
    reference: &ReferenceData,
    variants: &[PhasedVariant],
    ase_truth: &[GeneAseTruth],
    baseline_tpm: &BTreeMap<String, f64>,
) -> Vec<DifferentialGeneTruth> {
    let mut rng = ChaCha8Rng::from_seed(derive_rng_seed(cfg.seed, "de", &cfg.sample_id, 0));
    let mut de_left = cfg.de_gene_count;
    let cryptic = cryptic_by_gene(reference);
    ase_truth
        .iter()
        .map(|ase| {
            let control_tpm = baseline_tpm.get(&ase.gene_id).copied().unwrap_or(0.0);
            let cryptic_tx = cryptic.get(ase.gene_id.as_str()).copied();
            if let Some(c_tx) = cryptic_tx {
                build_toxic_de_row(ase, control_tpm, c_tx, variants)
            } else {
                let log2_fc = if de_left > 0 {
                    de_left -= 1;
                    sample_de_log2_fc(&mut rng)
                } else {
                    0.0
                };
                build_nontoxic_de_row(ase, control_tpm, log2_fc)
            }
        })
        .collect()
}

fn build_toxic_de_row(
    ase: &GeneAseTruth,
    control_tpm: f64,
    c_tx: &Transcript,
    variants: &[PhasedVariant],
) -> DifferentialGeneTruth {
    let surv_h1 = (1.0 - c_tx.psi_h1) + c_tx.psi_h1 * c_tx.nmd_survival;
    let surv_h2 = (1.0 - c_tx.psi_h2) + c_tx.psi_h2 * c_tx.nmd_survival;
    let fc = f64::midpoint(surv_h1, surv_h2).max(0.05);
    let log2_fc = fc.log2();
    let case_tpm = control_tpm * fc;
    let span =
        c_tx.exons.first().map_or(0, |e| e.start_0b)..c_tx.exons.last().map_or(0, |e| e.end_0b);
    let event_var = variants
        .iter()
        .find(|v| v.event_id.is_some() && v.chrom == ase.chrom && span.contains(&v.pos_0b));
    let expected_pos = c_tx.exons.get(2).map(|e| e.start_0b.saturating_sub(2));
    let causal_variant_pos_0b = event_var.map(|v| v.pos_0b).or(expected_pos);

    DifferentialGeneTruth {
        gene_id: ase.gene_id.clone(),
        chrom: ase.chrom.clone(),
        regime: ase.regime,
        control_tpm,
        case_tpm,
        log2_fc,
        nmd_survival_h1: c_tx.nmd_survival,
        has_toxic_exon: true,
        causal_variant_pos_0b,
        is_de: log2_fc.abs() > 0.05,
    }
}

fn build_nontoxic_de_row(
    ase: &GeneAseTruth,
    control_tpm: f64,
    log2_fc: f64,
) -> DifferentialGeneTruth {
    let is_de = log2_fc.abs() > 0.0;
    let case_tpm = control_tpm * 2.0_f64.powf(log2_fc);
    DifferentialGeneTruth {
        gene_id: ase.gene_id.clone(),
        chrom: ase.chrom.clone(),
        regime: ase.regime,
        control_tpm,
        case_tpm,
        log2_fc,
        nmd_survival_h1: 1.0,
        has_toxic_exon: false,
        causal_variant_pos_0b: None,
        is_de,
    }
}

/// Per-gene context shared by all isoforms (cryptic isoform, non-cryptic `Psi` mass, priors).
struct GeneCtx<'a> {
    cryptic: Option<&'a Transcript>,
    psi_sum: (f64, f64),
    expr: f64,
    pi: f64,
}

fn gene_contexts<'a>(
    txs: &[&'a Transcript],
    ase_truth: &[GeneAseTruth],
    gene_weight: &HashMap<String, f64>,
) -> HashMap<&'a str, GeneCtx<'a>> {
    let ase: HashMap<&str, f64> = ase_truth
        .iter()
        .map(|a| (a.gene_id.as_str(), a.pi_truth))
        .collect();
    let mut ctx: HashMap<&str, GeneCtx<'_>> = HashMap::new();
    for &tx in txs {
        let g = ctx.entry(tx.gene_id.as_str()).or_insert_with(|| GeneCtx {
            cryptic: None,
            psi_sum: (0.0, 0.0),
            expr: gene_weight
                .get(&tx.gene_id)
                .copied()
                .unwrap_or(0.0)
                .max(0.0),
            pi: ase.get(tx.gene_id.as_str()).copied().unwrap_or(0.5),
        });
        if tx.event_kind == SpliceEventKind::CrypticPseudoexon {
            g.cryptic.get_or_insert(tx);
        } else if tx.baseline_psi > 0.0 {
            g.psi_sum.0 += tx.psi_h1;
            g.psi_sum.1 += tx.psi_h2;
        }
    }
    ctx
}

/// Haplotype-resolved molecule weights `(weight_h1, weight_h2)` for one isoform.
fn tx_haplotype_weights(tx: &Transcript, g: &GeneCtx<'_>) -> (f64, f64) {
    if tx.baseline_psi <= 0.0 || (tx.psi_h1 <= 0.0 && tx.psi_h2 <= 0.0) {
        return (0.0, 0.0);
    }
    let share1 = tx.psi_h1 / g.psi_sum.0.max(1e-9);
    let share2 = tx.psi_h2 / g.psi_sum.1.max(1e-9);
    if let Some(c_tx) = g.cryptic {
        let surv_h1 = (1.0 - c_tx.psi_h1) + c_tx.psi_h1 * c_tx.nmd_survival;
        let surv_h2 = (1.0 - c_tx.psi_h2) + c_tx.psi_h2 * c_tx.nmd_survival;
        let norm = f64::midpoint(surv_h1, surv_h2).max(1e-9);
        if tx.event_kind == SpliceEventKind::CrypticPseudoexon {
            let w1 = g.expr * (0.5 * c_tx.psi_h1 * c_tx.nmd_survival) / norm;
            let w2 = g.expr * (0.5 * c_tx.psi_h2 * c_tx.nmd_survival) / norm;
            return (w1, w2);
        }
        let w1 = g.expr * (0.5 * (1.0 - c_tx.psi_h1) * share1 * tx.nmd_survival) / norm;
        let w2 = g.expr * (0.5 * (1.0 - c_tx.psi_h2) * share2 * tx.nmd_survival) / norm;
        return (w1, w2);
    }
    let w = g.expr * tx.nmd_survival;
    (w * g.pi * share1, w * (1.0 - g.pi) * share2)
}

/// Build `(cdf, hap_prob_h1)` over prepared transcripts in `O(T)`.
///
/// Per-isoform haplotype weights are scaled by `expr.tx_scale` and the effective length, then
/// renormalised per gene so the gene total is `expr x mean effective length` (`Tpm` units) or exactly
/// the planned expected molecules (`Molecules` units). GC survival is applied last as a technical bias.
#[must_use]
pub fn build_tx_sampling_cdf(
    cfg: &SimConfig,
    prepared: &[PreparedTx],
    ase_truth: &[GeneAseTruth],
    expr: &ExpressionPlan,
) -> (Vec<f64>, Vec<f64>) {
    let txs: Vec<&Transcript> = prepared.iter().map(|p| &p.tx).collect();
    let ctx = gene_contexts(&txs, ase_truth, &expr.gene_weight);
    let base: Vec<(f64, f64)> = prepared
        .iter()
        .map(|p| {
            let (w1, w2) = ctx
                .get(p.tx.gene_id.as_str())
                .map_or((0.0, 0.0), |g| tx_haplotype_weights(&p.tx, g));
            // Event-driven per-haplotype NMD survival enters before per-gene normalisation so it
            // lowers the gene total instead of being renormalised away.
            let (s1, s2) = p.tx.hap_survival;
            (w1 * s1, w2 * s2)
        })
        .collect();
    // Per gene: (sum of base weights, sum after share scale, sum after share scale x length).
    let mut sums: HashMap<&str, (f64, f64, f64)> = HashMap::new();
    for (p, &(w1, w2)) in prepared.iter().zip(&base) {
        let scaled = (w1 + w2) * expr.tx_scale.get(&p.tx.tx_id).copied().unwrap_or(1.0);
        let s = sums.entry(p.tx.gene_id.as_str()).or_default();
        s.0 += w1 + w2;
        s.1 += scaled;
        s.2 += scaled * effective_length(&p.tx, cfg);
    }
    let raw: Vec<(f64, f64)> = prepared
        .iter()
        .zip(&base)
        .map(|(p, &(w1, w2))| {
            let (s0, s1, s2) = sums.get(p.tx.gene_id.as_str()).copied().unwrap_or_default();
            let len = effective_length(&p.tx, cfg);
            let norm = match expr.units {
                ExprUnits::Tpm if s1 > 0.0 => s0 / s1 * len,
                ExprUnits::Molecules if s2 > 0.0 => s0 / s2 * len,
                _ => 0.0,
            };
            let m = expr.tx_scale.get(&p.tx.tx_id).copied().unwrap_or(1.0)
                * norm
                * gc_survival_multiplier(p.gc_frac, cfg.gc_bias_strength);
            (w1 * m, w2 * m)
        })
        .collect();
    weights_to_cdf(&raw)
}

fn weights_to_cdf(raw: &[(f64, f64)]) -> (Vec<f64>, Vec<f64>) {
    let total: f64 = raw.iter().map(|(w1, w2)| w1 + w2).sum();
    let denom = if total > 0.0 { total } else { 1.0 };
    let mut cdf = Vec::with_capacity(raw.len());
    let mut hap_probs = Vec::with_capacity(raw.len());
    let mut acc = 0.0_f64;
    let last_pos = raw.iter().rposition(|(w1, w2)| w1 + w2 > 0.0);
    for (idx, &(w1, w2)) in raw.iter().enumerate() {
        let w = w1 + w2;
        acc += w / denom;
        if Some(idx) == last_pos {
            acc = 1.0;
        }
        cdf.push(acc.min(1.0));
        hap_probs.push(if w > 0.0 {
            (w1 / w).clamp(0.0, 1.0)
        } else {
            0.5
        });
    }
    (cdf, hap_probs)
}

/// `(chrom_ids, junction_hap)` indexed by numeric chromosome id.
pub(crate) type JunctionHapMap<'a> = (
    &'a HashMap<String, usize>,
    &'a HashMap<(usize, usize, usize), (usize, usize)>,
);

/// Build `JunctionTruth` and `AsjTruth` tables from streamed per-haplotype junction counts.
#[must_use]
pub(crate) fn build_junction_and_asj_tables(
    reference: &ReferenceData,
    (chrom_ids, junction_hap): JunctionHapMap<'_>,
) -> (Vec<JunctionTruth>, Vec<AsjTruth>) {
    let mut j_rows = Vec::new();
    let mut asj_rows = Vec::new();
    let mut seen = HashSet::new();
    for tx in &reference.transcripts {
        let Some(seq) = reference.chrom_seq(&tx.chrom) else {
            continue;
        };
        let cid = chrom_ids.get(&tx.chrom).copied();
        for (intron_start, intron_end) in tx.introns() {
            let j_id = format!(
                "{}:{}-{}:{}",
                tx.chrom,
                intron_start,
                intron_end,
                tx.strand.as_char()
            );
            if !seen.insert(j_id.clone()) {
                continue;
            }
            let (h1_cnt, h2_cnt) = cid
                .and_then(|id| junction_hap.get(&(id, intron_start, intron_end)))
                .copied()
                .unwrap_or((0, 0));
            let motif = extract_intron_motif(seq, intron_start, intron_end, tx.strand);
            j_rows.push(JunctionTruth {
                junction_id: j_id.clone(),
                gene_id: tx.gene_id.clone(),
                tx_id: tx.tx_id.clone(),
                chrom: tx.chrom.clone(),
                intron_start_0b: intron_start,
                intron_end_0b: intron_end,
                strand: tx.strand,
                motif,
                event_kind: tx.event_kind,
                is_annotated: tx.is_annotated,
                psi_truth: tx.baseline_psi,
                read_count: h1_cnt + h2_cnt,
            });
            let (psi_h1, psi_h2) = if h1_cnt + h2_cnt > 0 {
                let total = usize_to_f64(h1_cnt + h2_cnt);
                (usize_to_f64(h1_cnt) / total, usize_to_f64(h2_cnt) / total)
            } else {
                (tx.psi_h1, tx.psi_h2)
            };
            asj_rows.push(AsjTruth {
                junction_id: j_id,
                gene_id: tx.gene_id.clone(),
                chrom: tx.chrom.clone(),
                intron_start_0b: intron_start,
                intron_end_0b: intron_end,
                strand: tx.strand,
                psi_h1,
                psi_h2,
                delta_psi: psi_h1 - psi_h2,
                h1_reads: h1_cnt,
                h2_reads: h2_cnt,
            });
        }
    }
    (j_rows, asj_rows)
}

/// Append `splicing_noise` rows for noise-molecule junctions that no transcript of `reference` has.
pub(crate) fn append_noise_junctions(
    reference: &ReferenceData,
    rows: &mut Vec<JunctionTruth>,
    noise: &HashMap<(String, usize, usize), (String, String, Strand)>,
    (chrom_ids, junction_hap): JunctionHapMap<'_>,
) {
    let known: HashSet<(&str, usize, usize)> = rows
        .iter()
        .map(|r| (r.chrom.as_str(), r.intron_start_0b, r.intron_end_0b))
        .collect();
    let mut extra: Vec<JunctionTruth> = noise
        .iter()
        .filter(|((c, s, e), _)| !known.contains(&(c.as_str(), *s, *e)))
        .map(|((c, s, e), (gene, tx, strand))| {
            let (h1, h2) = chrom_ids
                .get(c)
                .and_then(|&cid| junction_hap.get(&(cid, *s, *e)))
                .copied()
                .unwrap_or((0, 0));
            let motif = reference.chrom_seq(c).map_or_else(
                || String::from("NN-NN"),
                |seq| extract_intron_motif(seq, *s, *e, *strand),
            );
            JunctionTruth {
                junction_id: format!("{c}:{s}-{e}:{}", strand.as_char()),
                gene_id: gene.clone(),
                tx_id: tx.clone(),
                chrom: c.clone(),
                intron_start_0b: *s,
                intron_end_0b: *e,
                strand: *strand,
                motif,
                event_kind: SpliceEventKind::SplicingNoise,
                is_annotated: false,
                psi_truth: 0.0,
                read_count: h1 + h2,
            }
        })
        .collect();
    extra.sort_by(|a, b| {
        (&a.chrom, a.intron_start_0b, a.intron_end_0b).cmp(&(
            &b.chrom,
            b.intron_start_0b,
            b.intron_end_0b,
        ))
    });
    rows.extend(extra);
}

fn extract_intron_motif(seq: &[u8], start_0b: usize, end_0b: usize, strand: Strand) -> String {
    if end_0b <= start_0b + 4 || end_0b > seq.len() {
        return String::from("NN-NN");
    }
    match strand {
        Strand::Plus => format!(
            "{}{}-{}{}",
            char::from(seq[start_0b]),
            char::from(seq[start_0b + 1]),
            char::from(seq[end_0b - 2]),
            char::from(seq[end_0b - 1])
        ),
        Strand::Minus => {
            let rc = |b: u8| match b {
                b'A' => 'T',
                b'T' => 'A',
                b'C' => 'G',
                b'G' => 'C',
                _ => 'N',
            };
            format!(
                "{}{}-{}{}",
                rc(seq[end_0b - 1]),
                rc(seq[end_0b - 2]),
                rc(seq[start_0b + 1]),
                rc(seq[start_0b])
            )
        }
    }
}

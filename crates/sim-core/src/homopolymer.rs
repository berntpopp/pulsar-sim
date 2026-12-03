//! Homopolymer run-length measurement and platform-specific indel rate multipliers.

use crate::config::{DrnaChemistry, ReadMode, SimConfig};
use crate::haplotype::TxBase;
use crate::math::usize_to_f64;

/// Measured deletion probability at homopolymer length 1..=6+ relative to length 1
/// (`fit_platform.py` `p_del_by_hp_1_to_6plus`). RNA004: HG002 (a pooled same-lab fit lost in
/// H4b leave-one-out); `HiFi`: mean of the HG002, SCRI heart and UHRR Kinnex Revio runs.
const RNA004_HP_DEL: [f64; 6] = [1.0, 1.13, 1.6, 2.6, 4.05, 7.75];
const HIFI_HP_DEL: [f64; 6] = [1.0, 5.11, 10.57, 18.0, 26.69, 51.58];

/// Illumina homopolymer slippage `[a, b, insertion share]`: a read crossing a run of length `L`
/// carries an indel there with probability `logistic(a + b * L)` (~0.4% at `L = 6`, ~20% at
/// `L = 11`). Fitted on the STAR alignments of four Geuvadis `HiSeq` 2000 runs (`ERR188383`,
/// `ERR188428`, `ERR188454`, `ERR204916`; `scripts/cluster/h4d_sr.py slip`), which agree to
/// `a` -10.2..-11.2, `b` 0.82..0.90; the same rate in four individuals rules out germline variants.
const SR_SLIP: [f64; 3] = [-10.692, 0.843, 0.8];

/// Return `(run_end, (del_mult, ins_mult))` for the homopolymer run containing `slice[idx]`.
pub(crate) fn homopolymer_run_mults(
    cfg: &SimConfig,
    slice: &[TxBase],
    idx: usize,
) -> (usize, (f64, f64)) {
    let (end, len) = homopolymer_run_at(slice, idx);
    (end, homopolymer_mults(cfg, len))
}

/// Return `(run_end, run_len.min(12))` for the homopolymer run containing `slice[idx]`.
pub(crate) fn homopolymer_run_at(slice: &[TxBase], idx: usize) -> (usize, usize) {
    let b = slice[idx].base;
    let mut end = idx + 1;
    while end < slice.len() && slice[end].base == b {
        end += 1;
    }
    let mut start = idx;
    while start > 0 && slice[start - 1].base == b {
        start -= 1;
    }
    (end, (end - start).min(12))
}

/// Per-base `(deletion, insertion)` multipliers that spread the slippage probability of a run of
/// `run_len >= 6` over its bases; shorter runs keep the linear ramp (the fit is dominated there by
/// the all-base error rate).
fn sr_slip_mults(cfg: &SimConfig, run_len: usize) -> (f64, f64) {
    let [a, b, ins_share] = SR_SLIP;
    let len = usize_to_f64(run_len);
    let p_run = 1.0 / (1.0 + (-(a + b * len)).exp());
    let per_base = |share: f64, rate: f64| (p_run * share / (len * rate.max(1e-12))).max(1.0);
    (
        per_base(1.0 - ins_share, cfg.del_rate),
        per_base(ins_share, cfg.ins_rate),
    )
}

/// `(deletion, insertion)` rate multipliers for a base in a homopolymer run of `run_len`.
///
/// RNA004 and `HiFi` use their measured deletion curve, and their insertion rate is already the
/// measured all-base average (no boost). `sr` runs of 6+ use the slippage model. Other cases keep
/// the linear `homopolymer_indel_multiplier` ramp on both. `ponytail:` the measured curves ignore a user `homopolymer_indel_multiplier`.
pub(crate) fn homopolymer_mults(cfg: &SimConfig, run_len: usize) -> (f64, f64) {
    if cfg.read_mode == ReadMode::Sr && run_len >= 6 {
        return sr_slip_mults(cfg, run_len);
    }
    let curve = match (cfg.read_mode, cfg.drna_chemistry) {
        (ReadMode::OntDrna, DrnaChemistry::Rna004) => Some(&RNA004_HP_DEL),
        (ReadMode::Hifi, _) => Some(&HIFI_HP_DEL),
        _ => None,
    };
    curve.map_or_else(
        || {
            let m = homopolymer_multiplier(cfg.homopolymer_indel_multiplier, run_len);
            (m, m)
        },
        |c| (c[run_len.clamp(1, 6) - 1], 1.0),
    )
}

/// Indel multiplier growing linearly from `1` at run length 1 to `max_mult` at run length >= 6.
pub(crate) fn homopolymer_multiplier(max_mult: f64, run_len: usize) -> f64 {
    let steps = usize_to_f64(run_len.saturating_sub(1).min(5));
    1.0 + (max_mult - 1.0) * steps / 5.0
}

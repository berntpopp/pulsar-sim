//! Splicing noise (Varabyou et al. 2020, *Genome Res*, PMID 33361112): low-rate per-molecule splicing
//! errors, recorded in truth as `splicing_noise` (never as `[[event]]`s), H13 gap 2.
//!
//! Two kinds, both fitted on the H13 TRAINING runs (`scripts/cluster/simbench_fit_noise.py`):
//! - **shift**: one end of an annotated intron moves to a nearby site (donor or acceptor, into the intron
//!   or the exon, by an empirical distance, onto a canonical GT/AG dinucleotide with the fitted share);
//! - **skip**: an internal exon is skipped (a junction joining two annotated ends that no annotated
//!   transcript joins).
//!
//! The per-intron rate depends on expression, as in the training runs: low-coverage junctions carry
//! relatively more noise. Expression is the transcript's expected molecule count in this run. The rates
//! below are the per-bin training rates times one calibration factor per platform (sr 13.6, cDNA 2.33,
//! RNA004 3.6, `HiFi` 5.0) that makes a simulation with the TRAINING-run abundance reproduce the training
//! run's unannotated-junction share (truth BAM; `scripts/cluster/simbench_premrna_fit.sh`), because the
//! per-bin training rates undercount noise whose parent junction is itself unannotated.

use rand::Rng;

use crate::config::{ReadMode, SimConfig};
use crate::genome::{Exon, SpliceEventKind, Strand};
use crate::read_gen::PreparedTx;

/// Fitted noise shape for one platform.
#[derive(Debug, Clone, Copy)]
pub(crate) struct NoiseShape {
    /// Shift rate per intron by expected transcript molecules (`< 10`, `< 100`, `< 1000`, `>= 1000`).
    rate_by_expr: [f64; 4],
    /// Skip rate per internal exon / shift rate per intron (the "other" unannotated class).
    skip_ratio: f64,
    /// Share of shifts that move the donor (transcript sense).
    p_donor: f64,
    /// Share of shifts that move the site into the intron (intron gets shorter).
    p_shorter: f64,
    /// Share of shifted sites keeping the canonical GT donor / AG acceptor.
    p_canonical: f64,
    /// 40 quantiles of the shift distance (bp).
    shifts: [u16; 40],
}

/// Geuvadis ERR188383 (STAR 2-pass, 1M spliced reads).
const SR: NoiseShape = NoiseShape {
    rate_by_expr: [0.18210, 0.01863, 0.01292, 0.01782],
    skip_ratio: 3.23,
    p_donor: 0.395,
    p_shorter: 0.374,
    p_canonical: 0.936,
    shifts: [
        1, 3, 3, 3, 4, 5, 7, 11, 13, 18, 25, 27, 36, 47, 65, 83, 112, 158, 212, 228, 240, 299, 421,
        521, 665, 826, 1031, 1218, 1484, 1970, 2785, 3435, 4848, 6372, 7418, 7418, 7418, 7418,
        7682, 13070,
    ],
};
/// SG-NEx Hct116 cDNA rep1 run6 (minimap2 `-ax splice`).
const ONT_CDNA: NoiseShape = NoiseShape {
    rate_by_expr: [0.06540, 0.01934, 0.00860, 0.00650],
    skip_ratio: 1.277,
    p_donor: 0.436,
    p_shorter: 0.274,
    p_canonical: 0.796,
    shifts: [
        1, 9, 12, 14, 15, 17, 18, 20, 21, 23, 24, 27, 29, 31, 33, 35, 38, 41, 45, 48, 53, 58, 64,
        71, 83, 97, 116, 153, 202, 295, 459, 755, 1044, 1433, 1455, 1914, 2100, 3132, 5636, 10859,
    ],
};
/// ONT HG002 RNA004 rep1 (minimap2 `-ax splice -k14 -uf`).
const RNA004: NoiseShape = NoiseShape {
    rate_by_expr: [0.04777, 0.00659, 0.00457, 0.00443],
    skip_ratio: 1.552,
    p_donor: 0.501,
    p_shorter: 0.467,
    p_canonical: 0.867,
    shifts: [
        1, 8, 11, 15, 18, 21, 24, 28, 34, 40, 47, 57, 68, 84, 100, 131, 135, 161, 193, 223, 259,
        304, 361, 430, 472, 545, 649, 750, 867, 1005, 1243, 1544, 1892, 2280, 2804, 3678, 4831,
        6313, 9013, 14295,
    ],
};
/// `PacBio` Revio `HG002` Kinnex FLNC (minimap2 `-ax splice:hq -uf`); the `>= 1000` bin had no noise
/// observation, so it takes the `< 1000` rate.
const HIFI: NoiseShape = NoiseShape {
    rate_by_expr: [0.07090, 0.00905, 0.00300, 0.00300],
    skip_ratio: 2.492,
    p_donor: 0.489,
    p_shorter: 0.463,
    p_canonical: 0.925,
    shifts: [
        1, 4, 5, 8, 12, 15, 18, 23, 28, 33, 40, 50, 63, 78, 92, 114, 143, 172, 210, 250, 305, 370,
        445, 531, 644, 773, 887, 1013, 1202, 1396, 1607, 1909, 2312, 2859, 3748, 4789, 5911, 8116,
        10709, 17670,
    ],
};

/// Minimum intron and exon length a noise junction may leave behind.
const MIN_INTRON: usize = 30;

const fn shape_for(mode: ReadMode) -> &'static NoiseShape {
    match mode {
        ReadMode::Sr => &SR,
        ReadMode::OntCdna => &ONT_CDNA,
        ReadMode::OntDrna => &RNA004,
        ReadMode::Hifi => &HIFI,
    }
}

/// Default per-platform noise scale (`1.0` = the fitted training-run rate).
pub(crate) const DEFAULT_SPLICE_NOISE: f64 = 1.0;

/// A noisy copy of `base` (one or more shifted / skipped junctions) or `None` (no noise drawn).
///
/// `cfg.splice_noise` scales the fitted rates (`0` disables); `expected_mols` is the transcript's expected
/// molecule count in this run.
pub(crate) fn noisy_tx<R: Rng + ?Sized>(
    rng: &mut R,
    cfg: &SimConfig,
    expected_mols: f64,
    base: &PreparedTx,
    seq: &[u8],
) -> Option<PreparedTx> {
    let n = base.tx.exons.len();
    let scale = cfg.splice_noise;
    if scale <= 0.0 || n < 2 {
        return None;
    }
    let shape = shape_for(cfg.read_mode);
    let bin = [10.0, 100.0, 1000.0]
        .iter()
        .filter(|&&e| expected_mols >= e)
        .count();
    let p_shift = (shape.rate_by_expr[bin] * scale).min(0.5);
    let p_skip = (p_shift * shape.skip_ratio).min(0.5);
    // Copy the exon chain only once a noise junction is drawn (most molecules carry none).
    let mut exons: Option<Vec<Exon>> = None;
    for k in 0..n - 1 {
        if !rng.gen_bool(p_shift) {
            continue;
        }
        let chain = exons.as_deref().unwrap_or(&base.tx.exons);
        if let Some((s, e)) = shift_intron(rng, shape, chain, k, (seq, base.tx.strand)) {
            let ex = exons.get_or_insert_with(|| base.tx.exons.clone());
            ex[k].end_0b = s;
            ex[k + 1].start_0b = e;
        }
    }
    if n >= 3 && rng.gen_bool(p_skip) {
        let idx = rng.gen_range(1..n - 1);
        exons
            .get_or_insert_with(|| base.tx.exons.clone())
            .remove(idx);
    }
    exons.map(|exons| {
        let mut t = base.clone();
        t.tx.tx_id = format!("{}_NOISE", base.tx.tx_id);
        t.tx.exons = exons;
        t.tx.event_kind = SpliceEventKind::SplicingNoise;
        t.tx.is_annotated = false;
        t
    })
}

/// New `(intron_start, intron_end)` for intron `k` with one end moved, or `None` if it would not fit.
fn shift_intron<R: Rng + ?Sized>(
    rng: &mut R,
    shape: &NoiseShape,
    exons: &[Exon],
    k: usize,
    (seq, strand): (&[u8], Strand),
) -> Option<(usize, usize)> {
    let (s, e) = (exons[k].end_0b, exons[k + 1].start_0b);
    let donor = rng.gen_bool(shape.p_donor);
    let move_left = donor == (strand == Strand::Plus);
    let d = usize::from(shape.shifts[rng.gen_range(0..shape.shifts.len())]).max(1);
    let shorter = rng.gen_bool(shape.p_shorter);
    let target = match (move_left, shorter) {
        (true, true) => s + d,
        (true, false) => s.checked_sub(d)?,
        (false, true) => e.checked_sub(d)?,
        (false, false) => e + d,
    };
    let pos = if rng.gen_bool(shape.p_canonical) {
        nearest_motif(seq, target, move_left, strand)?
    } else {
        target
    };
    let (ns, ne) = if move_left { (pos, e) } else { (s, pos) };
    let fits = ne >= ns + MIN_INTRON
        && ns > exons[k].start_0b
        && ne < exons[k + 1].end_0b
        && ne <= seq.len()
        && (ns, ne) != (s, e);
    fits.then_some((ns, ne))
}

/// Nearest intron end within 10 bp of `target` with the canonical dinucleotide for that end.
fn nearest_motif(seq: &[u8], target: usize, left_end: bool, strand: Strand) -> Option<usize> {
    let want: &[u8; 2] = match (left_end, strand) {
        (true, Strand::Plus) => b"GT",
        (true, Strand::Minus) => b"CT",
        (false, Strand::Plus) => b"AG",
        (false, Strand::Minus) => b"AC",
    };
    let hit = |p: usize| {
        let w = if left_end {
            p..p + 2
        } else {
            p.saturating_sub(2)..p
        };
        p >= 2 && p + 2 <= seq.len() && seq[w].eq_ignore_ascii_case(want)
    };
    (0..=10usize)
        .flat_map(|o| [target.checked_add(o), target.checked_sub(o)])
        .flatten()
        .find(|&p| hit(p))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::genome::Transcript;
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;

    fn ptx(exons: Vec<Exon>) -> PreparedTx {
        PreparedTx {
            tx: Transcript {
                tx_id: String::from("t"),
                gene_id: String::from("g"),
                chrom: String::from("c"),
                strand: Strand::Plus,
                exons,
                event_kind: SpliceEventKind::Annotated,
                baseline_psi: 1.0,
                psi_h1: 1.0,
                psi_h2: 1.0,
                nmd_survival: 1.0,
                hap_survival: (1.0, 1.0),
                is_annotated: true,
            },
            hap_prob_h1: 0.5,
            phase_set: 0,
            gc_frac: 0.5,
            dog_decay_len: None,
        }
    }

    #[test]
    fn noise_moves_one_end_onto_a_motif_or_skips_an_exon() {
        let mut seq = b"ACGATCGATTCA".repeat(500);
        for p in (100..seq.len() - 2).step_by(37) {
            seq[p..p + 2].copy_from_slice(b"GT");
        }
        let ex = |a, b| Exon {
            start_0b: a,
            end_0b: b,
        };
        let base = ptx(vec![ex(100, 400), ex(2000, 2300), ex(4000, 4300)]);
        let mut rng = ChaCha8Rng::seed_from_u64(7);
        assert!(noisy_tx(&mut rng, &SimConfig::default(), 1.0, &base, &seq).is_none());
        let mut cdna = SimConfig::for_mode(ReadMode::OntCdna);
        cdna.splice_noise = 20.0;
        let (mut shifted, mut skipped) = (0, 0);
        for _ in 0..2000 {
            let Some(n) = noisy_tx(&mut rng, &cdna, 1.0, &base, &seq) else {
                continue;
            };
            assert_eq!(n.tx.event_kind, SpliceEventKind::SplicingNoise);
            assert!(n.tx.tx_id.ends_with("_NOISE") && !n.tx.is_annotated);
            assert_eq!(n.tx.exons[0].start_0b, 100);
            if n.tx.exons.len() == 2 {
                skipped += 1;
            }
            for w in n.tx.exons.windows(2) {
                assert!(w[1].start_0b >= w[0].end_0b + MIN_INTRON);
            }
            shifted += usize::from(n.tx.exons.len() == 3 && n.tx.exons != base.tx.exons);
        }
        assert!(shifted > 0 && skipped > 0, "{shifted} {skipped}");
        assert_eq!(nearest_motif(&seq, 101, true, Strand::Plus), Some(100));
    }
}

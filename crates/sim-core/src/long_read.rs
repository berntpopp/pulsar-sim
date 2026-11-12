//! Long-read span selection: 3'-anchored reads with platform-specific 5' truncation, ONT cDNA
//! oligo-dT internal priming at A-rich stretches, and Kinnex/MAS-seq truncated arrays.

use rand::Rng;

use crate::config::{ReadMode, SimConfig};
use crate::genome::Strand;
use crate::haplotype::TxBase;
use crate::math::{
    f64_to_usize, sample_beta, sample_drna_truncation_fraction, sample_lognormal, usize_to_f64,
};
use crate::read_gen::{ReadArtifact, is_rna004};

/// Internal-priming window (`>= 6` consecutive A or `> 60%` A in 20 nt, transcript sense).
const PRIME_WINDOW: usize = 20;
/// Minimum emitted long-read length in bases.
const MIN_LONG_READ: usize = 60;

/// RNA004 3'-anchored survival length `X ~ LogNormal(mu, sigma)` in nt (read span =
/// `min(available, X)`), matched to the Kaplan-Meier estimate on transcript-assigned reads of the
/// pooled same-lab HAC runs (`h4c_cov.py --km`, H4c `C1`): long transcripts are truncated more.
const RNA004_SURVIVAL_LN: (f64, f64) = (7.475, 1.114);

/// Selected genome-ordered trace slice `[start, end)` for one long read.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct LongSpan {
    pub start: usize,
    pub end: usize,
    /// Fraction of the full transcript not covered, in permille.
    pub trunc_permille: u16,
    pub artifact: ReadArtifact,
}

/// 5' truncation fraction removed from the 3'-anchored molecule.
///
/// `ont-drna` (RNA002; RNA004 uses `RNA004_SURVIVAL_LN`): 3'->5' pore/degradation mixture. `ont-cdna`: RT drop-off mixture (75% near
/// full-length). `hifi`: FLNC reads are ~92% full-length. `ponytail:` cDNA/HiFi mixtures are
/// hand-set (no transcript-assigned local data); fit against `realism` read-length rows.
fn sample_truncation<R: Rng + ?Sized>(rng: &mut R, mode: ReadMode) -> f64 {
    let frac = match mode {
        ReadMode::OntDrna => sample_drna_truncation_fraction(rng),
        ReadMode::OntCdna if rng.gen_bool(0.75) => sample_beta(rng, 1.2, 8.5),
        ReadMode::OntCdna => sample_beta(rng, 2.0, 2.8),
        ReadMode::Hifi if rng.gen_bool(0.92) => sample_beta(rng, 1.0, 60.0),
        ReadMode::Hifi => sample_beta(rng, 1.5, 3.0),
        ReadMode::Sr => 0.0,
    };
    frac.clamp(0.0, 0.85)
}

/// Transcript-sense base `i` (0 = transcript 5' end) of a genome-ordered trace.
fn sense_base(trace: &[TxBase], strand: Strand, i: usize) -> u8 {
    match strand {
        Strand::Plus => trace[i].base,
        Strand::Minus => match trace[trace.len() - 1 - i].base {
            b'A' => b'T',
            b'T' => b'A',
            b'C' => b'G',
            b'G' => b'C',
            other => other,
        },
    }
}

/// All transcript-sense end positions `e` whose preceding 20 nt are A-rich, excluding the true
/// 3' end (`e <= len - 40`) and requiring at least `MIN_LONG_READ` bases upstream.
pub(crate) fn internal_priming_sites(trace: &[TxBase], strand: Strand) -> Vec<usize> {
    let len = trace.len();
    let mut sites = Vec::new();
    let (mut a_in_win, mut run, mut last_run6) = (0usize, 0usize, None::<usize>);
    for i in 0..len {
        let is_a = sense_base(trace, strand, i) == b'A';
        a_in_win += usize::from(is_a);
        if i >= PRIME_WINDOW {
            a_in_win -= usize::from(sense_base(trace, strand, i - PRIME_WINDOW) == b'A');
        }
        run = if is_a { run + 1 } else { 0 };
        if run >= 6 {
            last_run6 = Some(i);
        }
        let end = i + 1;
        let has_run = last_run6.is_some_and(|j| j + PRIME_WINDOW >= end + 5);
        let rich = a_in_win * 10 > PRIME_WINDOW * 6 || has_run;
        if end >= MIN_LONG_READ.max(PRIME_WINDOW) && end + 40 <= len && rich {
            sites.push(end);
        }
    }
    sites
}

/// Pick the read span (and any injected artifact) for one long-read molecule.
pub(crate) fn select_long_read_span<R: Rng + ?Sized>(
    rng: &mut R,
    cfg: &SimConfig,
    trace: &[TxBase],
    strand: Strand,
) -> LongSpan {
    let len = trace.len();
    let mut avail = len;
    let mut artifact = ReadArtifact::None;
    if cfg.read_mode == ReadMode::OntCdna
        && cfg.internal_priming_rate > 0.0
        && rng.gen_bool(cfg.internal_priming_rate)
    {
        let sites = internal_priming_sites(trace, strand);
        if !sites.is_empty() {
            avail = sites[rng.gen_range(0..sites.len())];
            artifact = ReadArtifact::InternalPriming;
        }
    }
    if cfg.read_mode == ReadMode::Hifi
        && cfg.kinnex_truncation_rate > 0.0
        && rng.gen_bool(cfg.kinnex_truncation_rate)
    {
        avail =
            f64_to_usize(usize_to_f64(len) * rng.gen_range(0.2..0.8)).max(MIN_LONG_READ.min(len));
        artifact = ReadArtifact::KinnexTruncated;
    }
    let keep = if is_rna004(cfg) {
        f64_to_usize(sample_lognormal(
            rng,
            RNA004_SURVIVAL_LN.0,
            RNA004_SURVIVAL_LN.1,
        ))
    } else {
        f64_to_usize((1.0 - sample_truncation(rng, cfg.read_mode)) * usize_to_f64(avail))
    }
    .clamp(MIN_LONG_READ.min(avail), avail);
    let uncovered = 1.0 - usize_to_f64(keep) / usize_to_f64(len.max(1));
    let trunc_permille = u16::try_from(f64_to_usize((uncovered * 1000.0).round())).unwrap_or(0);
    let (start, end) = match strand {
        Strand::Plus => (avail - keep, avail),
        Strand::Minus => (len - avail, len - avail + keep),
    };
    LongSpan {
        start,
        end,
        trunc_permille,
        artifact,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::SeedableRng;
    use rand_chacha::ChaCha8Rng;

    fn trace_of(seq: &[u8]) -> Vec<TxBase> {
        seq.iter()
            .enumerate()
            .map(|(i, &base)| TxBase {
                ref_pos_0b: Some(i),
                base,
                editing_site_idx: None,
            })
            .collect()
    }

    fn is_a_rich(w: &[u8]) -> bool {
        w.iter().map(|&b| usize::from(b == b'A')).sum::<usize>() * 10 > w.len() * 6
            || w.windows(6).any(|x| x == b"AAAAAA")
    }

    #[test]
    fn internal_priming_only_at_a_rich_sites() {
        let mut seq = b"CGT".repeat(100);
        seq[150..158].copy_from_slice(b"AAAAAAAA");
        let plus = trace_of(&seq);
        let sites = internal_priming_sites(&plus, Strand::Plus);
        assert_ne!(sites.len(), 0);
        for &e in &sites {
            assert!(is_a_rich(&seq[e - PRIME_WINDOW..e]), "site {e} not A-rich");
        }
        assert_eq!(
            internal_priming_sites(&trace_of(&b"CGT".repeat(100)), Strand::Plus).len(),
            0
        );
        // Minus strand: genomic T-run is a transcript-sense A-run.
        let mut minus_seq = b"CGA".repeat(100);
        minus_seq[140..148].copy_from_slice(b"TTTTTTTT");
        assert_ne!(
            internal_priming_sites(&trace_of(&minus_seq), Strand::Minus).len(),
            0
        );
        let mut cfg = SimConfig::for_mode(ReadMode::OntCdna);
        cfg.internal_priming_rate = 1.0;
        let mut rng = ChaCha8Rng::seed_from_u64(3);
        for _ in 0..50 {
            let span = select_long_read_span(&mut rng, &cfg, &plus, Strand::Plus);
            assert_eq!(span.artifact, ReadArtifact::InternalPriming);
            assert!(is_a_rich(&seq[span.end - PRIME_WINDOW..span.end]));
        }
    }

    #[test]
    fn rna004_truncates_long_transcripts_more() {
        let cfg = SimConfig::for_mode(ReadMode::OntDrna);
        let mut rng = ChaCha8Rng::seed_from_u64(1);
        let mut full_fraction = |repeats: usize| {
            let tr = trace_of(&b"ACGT".repeat(repeats));
            (0..400)
                .filter(|_| select_long_read_span(&mut rng, &cfg, &tr, Strand::Plus).start == 0)
                .count()
        };
        assert!(full_fraction(100) > 2 * full_fraction(2000)); // 400 nt vs 8 kb
    }

    #[test]
    fn long_reads_are_three_prime_anchored() {
        let tr = trace_of(&b"ACGT".repeat(500));
        let mut rng = ChaCha8Rng::seed_from_u64(9);
        for mode in [ReadMode::OntDrna, ReadMode::OntCdna, ReadMode::Hifi] {
            let cfg = SimConfig::for_mode(mode);
            let p = select_long_read_span(&mut rng, &cfg, &tr, Strand::Plus);
            assert_eq!(p.end, tr.len());
            let m = select_long_read_span(&mut rng, &cfg, &tr, Strand::Minus);
            assert_eq!(m.start, 0);
        }
    }
}

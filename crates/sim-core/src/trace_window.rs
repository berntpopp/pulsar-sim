//! Windows of a haplotype transcript trace, built without materialising the whole trace.
//!
//! A short-read fragment reads a few hundred bases of a transcript that can be 100 kb long;
//! [`LazyTrace`] gives the trace length and any sub-range, equal to slicing
//! [`build_haplotype_transcript`](crate::haplotype::build_haplotype_transcript).

use std::borrow::Cow;
use std::ops::Range;

use crate::genome::Transcript;
use crate::haplotype::{Haplotype, PhasedVariant, TraceSites, TxBase, exon_variants};

/// A stretch of a haplotype trace: reference bases `[start, end)` or one carried variant's ALT.
#[derive(Clone, Copy)]
enum Seg<'a> {
    Ref(usize, usize),
    Alt(&'a PhasedVariant),
}

impl Seg<'_> {
    fn len(self) -> usize {
        match self {
            Seg::Ref(a, b) => b - a,
            Seg::Alt(v) => v.alt_bases.len(),
        }
    }
}

/// A haplotype trace a short read windows into: a full trace slice, or a [`LazyTrace`].
pub(crate) trait TraceView {
    /// Total trace length.
    fn trace_len(&self) -> usize;
    /// Bases `[range]` of the trace.
    fn bases(&self, range: Range<usize>) -> Cow<'_, [TxBase]>;
}

impl TraceView for [TxBase] {
    fn trace_len(&self) -> usize {
        self.len()
    }
    fn bases(&self, range: Range<usize>) -> Cow<'_, [TxBase]> {
        Cow::Borrowed(&self[range])
    }
}

impl TraceView for LazyTrace<'_> {
    fn trace_len(&self) -> usize {
        self.len
    }
    fn bases(&self, range: Range<usize>) -> Cow<'_, [TxBase]> {
        Cow::Owned(self.window(range))
    }
}

/// Haplotype trace of one transcript as segments; bases are built only for requested windows.
pub(crate) struct LazyTrace<'a> {
    tx: &'a Transcript,
    chrom_seq: &'a [u8],
    sites: TraceSites<'a>,
    segs: Vec<Seg<'a>>,
    /// Total trace length (`build_haplotype_transcript(..).len()`).
    pub(crate) len: usize,
}

impl<'a> LazyTrace<'a> {
    /// Segments follow the walk of `push_exon_trace`: variants that start inside an
    /// already-consumed REF span are skipped, and an exon ends at the chromosome end.
    pub(crate) fn new(
        tx: &'a Transcript,
        chrom_seq: &'a [u8],
        hap: Haplotype,
        sites: TraceSites<'a>,
    ) -> Self {
        let mut segs = Vec::new();
        for exon in &tx.exons {
            let end = exon.end_0b.min(chrom_seq.len());
            let mut pos = exon.start_0b;
            for v in exon_variants((tx, exon), end, hap, sites) {
                if v.pos_0b >= pos && pos < end {
                    if v.pos_0b > pos {
                        segs.push(Seg::Ref(pos, v.pos_0b));
                    }
                    segs.push(Seg::Alt(v));
                    pos = v.pos_0b + v.ref_len();
                }
            }
            if pos < end {
                segs.push(Seg::Ref(pos, end));
            }
        }
        let len = segs.iter().map(|s| s.len()).sum();
        Self {
            tx,
            chrom_seq,
            sites,
            segs,
            len,
        }
    }

    /// `build_haplotype_transcript(..)[range]`.
    pub(crate) fn window(&self, range: Range<usize>) -> Vec<TxBase> {
        let mut out = Vec::with_capacity(range.len());
        let mut offset = 0usize;
        for &seg in &self.segs {
            let len = seg.len();
            let (lo, hi) = (
                range.start.max(offset) - offset,
                range.end.min(offset + len),
            );
            if lo + offset < hi {
                self.push_seg(&mut out, seg, lo..hi - offset);
            }
            offset += len;
            if offset >= range.end {
                break;
            }
        }
        out
    }

    fn push_seg(&self, out: &mut Vec<TxBase>, seg: Seg<'_>, part: Range<usize>) {
        match seg {
            Seg::Alt(v) => out.extend(part.map(|i| TxBase {
                ref_pos_0b: (i == 0).then_some(v.pos_0b),
                base: v.alt_bases[i],
                editing_site_idx: None,
            })),
            Seg::Ref(a, _) => {
                let (from, to) = (a + part.start, a + part.end);
                let (_, editing_sites, index) = self.sites;
                let mut edits = index
                    .editing_in(&self.tx.chrom, from, to)
                    .filter(|&(_, i)| editing_sites[i].strand == self.tx.strand)
                    .peekable();
                out.extend((from..to).map(|pos| {
                    while edits.next_if(|&(p, _)| p < pos).is_some() {}
                    TxBase {
                        ref_pos_0b: Some(pos),
                        base: self.chrom_seq[pos],
                        editing_site_idx: edits.next_if(|&(p, _)| p == pos).map(|(_, i)| i),
                    }
                }));
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::SimConfig;
    use crate::genome::build_synthetic_reference;
    use crate::genome::{Exon, SpliceEventKind, Strand};
    use crate::haplotype::{EditingEnzyme, RnaEditingSite};
    use crate::haplotype::{
        build_haplotype_transcript, synthesize_editing_sites, synthesize_phased_variants,
    };
    use crate::sites::SiteIndex;

    #[test]
    fn windows_equal_slices_of_the_full_trace() {
        let cfg = SimConfig::default();
        let reference = build_synthetic_reference(&cfg);
        let variants = synthesize_phased_variants(&cfg, &reference);
        let editing = synthesize_editing_sites(&cfg, &reference, &variants);
        let index = SiteIndex::new(&variants, &editing);
        let sites = (variants.as_slice(), editing.as_slice(), &index);
        let mut checked = 0;
        for tx in &reference.transcripts {
            let seq = reference.chrom_seq(&tx.chrom).unwrap_or(&[]);
            for hap in [Haplotype::H1, Haplotype::H2] {
                let full = build_haplotype_transcript(tx, seq, hap, sites);
                let lazy = LazyTrace::new(tx, seq, hap, sites);
                assert_eq!(lazy.len, full.len(), "{}", tx.tx_id);
                for (a, b) in [
                    (0, full.len()),
                    (0, 1),
                    (7, 300),
                    (full.len().div_euclid(3), full.len()),
                ] {
                    let (a, b) = (a.min(full.len()), b.min(full.len()));
                    assert_eq!(lazy.window(a..b), full[a..b], "{} {a}..{b}", tx.tx_id);
                    checked += 1;
                }
            }
        }
        assert!(checked > 100);
    }

    type Fixture = (Vec<PhasedVariant>, Vec<RnaEditingSite>, Vec<u8>, Transcript);

    /// Deletion 12..15 overlapping a SNV at 13, insertion at 20, MNP at 31, SNV at an exon edge,
    /// edits under the deletion and on the other strand, and an exon past the chromosome end.
    fn edge_case_fixture() -> Fixture {
        let var = |pos, r: &str, a: &str| PhasedVariant {
            chrom: String::from("c"),
            pos_0b: pos,
            ref_bases: r.as_bytes().to_vec(),
            alt_bases: a.as_bytes().to_vec(),
            h1_alt: true,
            h2_alt: pos % 2 == 0,
            phase_set: 1,
            event_id: None,
        };
        let variants = vec![
            var(12, "AAA", "A"),
            var(13, "A", "G"),
            var(20, "C", "CTTT"),
            var(31, "GG", "TT"),
            var(39, "A", "C"),
        ];
        let edit = |pos, strand| RnaEditingSite {
            chrom: String::from("c"),
            pos_0b: pos,
            strand,
            enzyme: EditingEnzyme::Adar,
            motif: String::from("UAG"),
            ref_base: b'A',
            edited_base: b'G',
            phi_truth: 0.5,
            edited_reads: 0,
            total_reads: 0,
        };
        let editing = [
            (11, Strand::Plus),
            (14, Strand::Plus),
            (25, Strand::Minus),
            (26, Strand::Plus),
        ]
        .map(|(p, s)| edit(p, s))
        .to_vec();
        let seq: Vec<u8> = (0..45u8).map(|i| b"ACGT"[usize::from(i % 4)]).collect();
        let tx = Transcript {
            tx_id: String::from("T"),
            gene_id: String::from("G"),
            chrom: String::from("c"),
            strand: Strand::Plus,
            exons: [(5, 22), (24, 40), (42, 60)]
                .map(|(start_0b, end_0b)| Exon { start_0b, end_0b })
                .to_vec(),
            event_kind: SpliceEventKind::Annotated,
            baseline_psi: 1.0,
            psi_h1: 1.0,
            psi_h2: 1.0,
            nmd_survival: 1.0,
            hap_survival: (1.0, 1.0),
            is_annotated: true,
        };
        (variants, editing, seq, tx)
    }

    #[test]
    fn windows_handle_overlapping_indels_and_edits_under_deletions() {
        let (variants, editing, seq, tx) = edge_case_fixture();
        let index = SiteIndex::new(&variants, &editing);
        let sites = (variants.as_slice(), editing.as_slice(), &index);
        for hap in [Haplotype::H1, Haplotype::H2] {
            let full = build_haplotype_transcript(&tx, &seq, hap, sites);
            let lazy = LazyTrace::new(&tx, &seq, hap, sites);
            assert_eq!(lazy.len, full.len());
            for a in 0..=full.len() {
                for b in a..=full.len() {
                    assert_eq!(lazy.window(a..b), full[a..b], "{hap:?} {a}..{b}");
                }
            }
        }
    }
}

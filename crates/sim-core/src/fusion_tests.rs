//! Gene fusion events: every class and platform, chimeric truth records, support counts, frame.

use std::collections::BTreeMap;

use crate::cigar::{TruthAlignment, cigar_ref_span, verify_read_invariant};
use crate::config::{ReadMode, SimConfig};
use crate::engine::simulate_run;
use crate::events::parse_events_toml;
use crate::fusion::{FusionClass, FusionFrame, FusionTruth, cut, fused_frame};
use crate::genome::{Exon, Strand, build_synthetic_reference};
use crate::library::complement;
use crate::read_gen::SimRunOutput;

fn fusion_toml(five: &str, three: &str, extra: &str) -> String {
    format!(
        "[[event]]\nid = \"F\"\nkind = \"fusion\"\ntx = \"{five}.1\"\npartner_tx = \"{three}.1\"\n{extra}\n"
    )
}

fn run(mode: ReadMode, events: &str, reads: usize) -> SimRunOutput {
    let mut cfg = SimConfig::for_mode(mode);
    cfg.read_count = reads;
    cfg.uracil_alphabet = mode == ReadMode::OntDrna;
    cfg.read_len = 100; // 2x100 on 320 bp inserts: spanning pairs as well as split reads
    cfg.event = parse_events_toml(events).expect("events");
    simulate_run(&cfg, None, None).expect("sim")
}

fn truth<'a>(out: &'a SimRunOutput, id: &str) -> &'a FusionTruth {
    out.fusion_truth
        .iter()
        .find(|f| f.event_id == id)
        .expect("fusion row")
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter().rev().map(|&b| complement(b)).collect()
}

/// Every record verifies on its own chromosome; a read's records share one SEQ (up to reverse
/// complement), primary first, `SA:Z` on every record of a split read. Returns `(split, spanning)`.
fn check_records(out: &SimRunOutput, f: &FusionTruth) -> (usize, usize) {
    let mut reads: BTreeMap<(&str, u16), Vec<&TruthAlignment>> = BTreeMap::new();
    for a in &out.alignments {
        let seq = out.reference.chrom_seq(&a.chrom).expect("chrom");
        verify_read_invariant(a, seq).expect("segment invariant");
        if a.tx_id == f.tx_id {
            reads
                .entry((a.qname.as_str(), a.flag & 0xC0))
                .or_default()
                .push(a);
        } else if out.fusion_truth.iter().all(|g| g.tx_id != a.tx_id) {
            assert!(
                a.flag & 0x800 == 0 && a.sa.is_empty(),
                "non-fusion read split"
            );
        }
    }
    let mut split = 0;
    for recs in reads.values() {
        assert_eq!(recs[0].flag & 0x800, 0, "primary first");
        if recs.len() == 2 {
            split += 1;
            let (p, s) = (recs[0], recs[1]);
            assert!(s.flag & 0x800 != 0 && !p.sa.is_empty() && !s.sa.is_empty());
            assert_ne!(p.gene_id, s.gene_id);
            let same_orient = (p.flag ^ s.flag) & 0x10 == 0;
            let want = if same_orient {
                p.seq.clone()
            } else {
                revcomp(&p.seq)
            };
            assert_eq!(s.seq, want, "segments carry the same read");
            assert!(p.sa.starts_with(&format!("{},{},", s.chrom, s.pos_0b + 1)));
        }
    }
    let spanning = out
        .truth_reads
        .iter()
        .filter(|r| r.tx_id == f.tx_id)
        .filter(|r| {
            let mates = [reads.get(&(r.qname.as_str(), 0x40)), reads.get(&(r.qname.as_str(), 0x80))];
            matches!(mates, [Some(a), Some(b)] if a.len() == 1 && b.len() == 1 && a[0].gene_id != b[0].gene_id)
        })
        .count();
    (split, spanning)
}

/// 5' segments end at (3' segments start at) the RNA junction in transcript direction.
fn junction_hits(out: &SimRunOutput, f: &FusionTruth) -> (usize, usize) {
    let (mut hit, mut total) = (0, 0);
    for a in out
        .alignments
        .iter()
        .filter(|a| a.tx_id == f.tx_id && !a.sa.is_empty())
    {
        let (lo, hi) = (a.pos_0b, a.pos_0b + cigar_ref_span(&a.cigar) - 1);
        let (end, five) = if a.gene_id == f.five.gene_id {
            (&f.five, true)
        } else {
            (&f.three, false)
        };
        let at = if (end.strand == Strand::Plus) == five {
            hi
        } else {
            lo
        };
        total += 1;
        hit += usize::from(at == end.junction_0b);
    }
    (hit, total)
}

#[test]
fn every_class_yields_verified_split_reads_and_spanning_pairs() {
    let cases = [
        ("GENE1", "GENE5", FusionClass::Translocation),
        ("GENE2", "GENE6", FusionClass::Translocation),
        ("GENE1", "GENE2", FusionClass::Inversion),
        ("GENE5", "GENE4", FusionClass::Inversion),
        ("GENE1", "GENE3", FusionClass::Deletion),
        ("GENE6", "GENE4", FusionClass::Duplication),
    ];
    for (five, three, class) in cases {
        let out = run(
            ReadMode::Sr,
            &fusion_toml(five, three, "exon = 2\npartner_exon = 3\nfraction = 0.9"),
            20_000,
        );
        let f = truth(&out, "F");
        assert_eq!(f.class, class, "{five}->{three}");
        let (split, spanning) = check_records(&out, f);
        assert!(
            split > 5 && spanning > 5,
            "{five}->{three}: {split} split, {spanning} spanning"
        );
        assert_eq!((f.split_reads, f.spanning_pairs), (split, spanning));
        let (hit, total) = junction_hits(&out, f);
        assert!(
            hit * 10 >= total * 9,
            "{five}->{three}: {hit}/{total} at the junction"
        );
        assert!(f.molecules.1 == 0 && f.molecules.0 > 20 && f.expected_molecules > 20.0);
        // Canonical genes: genomic exons 260, 240, 260, 360 bp; head = exons 1-2, tail = 3-4.
        let len =
            |s: Strand, plus: usize, minus: usize| if s == Strand::Plus { plus } else { minus };
        let want = len(f.five.strand, 500, 620) + len(f.three.strand, 620, 500);
        assert_eq!(f.sequence.len(), want, "{five}->{three}");
    }
}

#[test]
fn bnd_alts_follow_vcf_breakend_notation() {
    let out = run(
        ReadMode::Sr,
        &fusion_toml("GENE1", "GENE5", "exon = 2\npartner_exon = 3"),
        200,
    );
    let f = truth(&out, "F");
    // GENE1 (+) head ends in intron 2 (1240..1650): DNA break mid-intron; GENE5 (-) tail keeps
    // exons 3-4, its DNA break is mid-intron between exons 2 and 3 (5840..6250).
    assert_eq!((f.five.junction_0b, f.five.dna_0b), (1239, 1445));
    assert_eq!((f.three.junction_0b, f.three.dna_0b), (5839, 6045));
    let [five, three] = f.bnd_records();
    let (ref5, ref3) = (char::from(f.five.dna_ref), char::from(f.three.dna_ref));
    assert_eq!(five.3, format!("{ref5}]chr2:6046]"));
    assert_eq!(three.3, format!("{ref3}]chr1:1446]"));
    let mut flipped = f.clone();
    (flipped.five.strand, flipped.three.strand) = (Strand::Minus, Strand::Plus);
    let [five, three] = flipped.bnd_records();
    assert_eq!(five.3, format!("[chr2:6046[{ref5}"));
    assert_eq!(three.3, format!("[chr1:1446[{ref3}"));
}

#[test]
fn all_platforms_split_long_and_single_end_reads() {
    let ev = fusion_toml(
        "GENE1",
        "GENE5",
        "exon = 2\npartner_exon = 3\nhaplotype = 2",
    );
    for mode in [ReadMode::OntCdna, ReadMode::OntDrna, ReadMode::Hifi] {
        let out = run(mode, &ev, 1500);
        let f = truth(&out, "F");
        let (split, spanning) = check_records(&out, f);
        assert!(split > 20 && spanning == 0, "{mode:?}: {split}");
        assert_eq!(f.split_reads, split);
        assert!(f.molecules.0 == 0 && f.molecules.1 > 20);
    }
    let mut cfg = SimConfig::for_mode(ReadMode::Sr);
    (cfg.read_count, cfg.paired) = (4000, false);
    cfg.event = parse_events_toml(&ev).expect("events");
    let out = simulate_run(&cfg, None, None).expect("se");
    let f = truth(&out, "F");
    assert!(check_records(&out, f).0 > 5 && f.spanning_pairs == 0);
}

#[test]
fn intronic_and_intra_exonic_breakpoints_keep_the_given_bases() {
    // GENE1 intron 2 is 1240..1650: head keeps 1240..=1299 of intron; GENE4 exon 3 is 1750..2010.
    let ev = fusion_toml(
        "GENE1",
        "GENE4",
        "pos = 1300\npartner_pos = 1801\nreciprocal = true",
    );
    let out = run(ReadMode::Sr, &ev, 8000);
    let f = truth(&out, "F");
    assert_eq!((f.five.junction_0b, f.three.junction_0b), (1299, 1800));
    assert_eq!((f.five.dna_0b, f.three.dna_0b), (1299, 1800));
    assert_eq!(f.sequence.len(), 260 + 240 + 60 + (2010 - 1800) + 360);
    assert!(junction_hits(&out, f).0 > 5);
    check_records(&out, f);
    let r = truth(&out, "F_reciprocal");
    assert_eq!(
        (r.five.gene_id.as_str(), r.three.gene_id.as_str()),
        ("GENE4", "GENE1")
    );
    assert_eq!((r.five.junction_0b, r.three.junction_0b), (1799, 1300));
    assert_eq!(r.class, FusionClass::Translocation);
    assert!(check_records(&out, r).0 > 0);
}

#[test]
fn reciprocal_of_exon_boundaries_uses_the_complementary_exons() {
    let ev = fusion_toml(
        "GENE1",
        "GENE5",
        "exon = 2\npartner_exon = 3\nreciprocal = true",
    );
    let out = run(ReadMode::Sr, &ev, 300);
    let r = truth(&out, "F_reciprocal");
    // GENE5 (-) exons 1-2 head ends at exon 2's 5' (genomic start 6250); GENE1 tail starts exon 3.
    assert_eq!((r.five.junction_0b, r.three.junction_0b), (6250, 1650));
    // Balanced: the reciprocal breakends sit one base beside the primary ones (1445|1446, 6045|6046).
    assert_eq!((r.five.dna_0b, r.three.dna_0b), (6046, 1446));
}

#[test]
fn fusion_runs_are_thread_count_invariant() {
    let mut cfg = SimConfig::for_mode(ReadMode::Sr);
    cfg.read_count = 3000;
    cfg.event = parse_events_toml(&fusion_toml("GENE2", "GENE5", "exon = 1\npartner_exon = 2"))
        .expect("events");
    cfg.threads = 1;
    let one = simulate_run(&cfg, None, None).expect("t1");
    cfg.threads = 4;
    let four = simulate_run(&cfg, None, None).expect("t4");
    assert_eq!(one.alignments, four.alignments);
    assert_eq!(one.fusion_truth, four.fusion_truth);
}

#[test]
fn invalid_fusions_are_rejected() {
    let cfg = |ev: &str| SimConfig {
        read_count: 10,
        event: parse_events_toml(ev).expect("toml"),
        ..SimConfig::default()
    };
    for (ev, msg) in [
        (
            fusion_toml("GENE1", "GENE1", "exon = 2\npartner_exon = 3"),
            "different genes",
        ),
        (
            fusion_toml("GENE1", "GENE5", "partner_exon = 3"),
            "exactly one",
        ),
        (
            fusion_toml("GENE1", "GENE5", "exon = 2\npos = 5\npartner_exon = 3"),
            "exactly one",
        ),
        (
            fusion_toml("GENE1", "GENE5", "exon = 4\npartner_exon = 3"),
            "out of range",
        ),
        (
            fusion_toml("GENE1", "GENE5", "exon = 2\npartner_exon = 1"),
            "out of range",
        ),
        (
            fusion_toml("GENE1", "GENE5", "pos = 10\npartner_exon = 2"),
            "outside",
        ),
    ] {
        let err = simulate_run(&cfg(&ev), None, None)
            .expect_err("must fail")
            .to_string();
        assert!(err.contains(msg), "{err}");
    }
}

#[test]
fn cut_truncates_or_extends_in_transcript_direction() {
    let reference = build_synthetic_reference(&SimConfig::default());
    let tx = |id: &str| {
        reference
            .transcripts
            .iter()
            .find(|t| t.tx_id == id)
            .expect("tx")
    };
    let e = |s, t| Exon {
        start_0b: s,
        end_0b: t,
    };
    // GENE5 (-): exons 5000..5260, 5600..5840, 6250..6510, 6900..7260.
    let g5 = tx("GENE5.1");
    assert_eq!(
        cut(g5, 6300, true),
        Some(vec![e(6300, 6510), e(6900, 7260)])
    );
    assert_eq!(
        cut(g5, 6000, true),
        Some(vec![e(6000, 6510), e(6900, 7260)])
    );
    assert_eq!(
        cut(g5, 6000, false),
        Some(vec![e(5000, 5260), e(5600, 6001)])
    );
    assert_eq!(cut(g5, 4000, false), None);
    assert_eq!(cut(g5, 8000, true), None);
}

#[test]
fn frame_follows_the_cds_phase_at_both_breakpoints() {
    let mut reference = build_synthetic_reference(&SimConfig::default());
    let tx = |id: &str| {
        reference
            .transcripts
            .iter()
            .find(|t| t.tx_id == id)
            .cloned()
            .expect("tx")
    };
    let (g1, g4) = (tx("GENE1.1"), tx("GENE4.1"));
    assert_eq!(
        fused_frame(&reference, (&g1, 500), (&g4, 500)),
        FusionFrame::Unknown
    );
    // GENE1 CDS from 410 (spliced 10), GENE4 CDS from 520 (spliced 20); GENE4 is 1120 bp spliced.
    reference.cds.insert(String::from("GENE1.1"), (410, 2600));
    reference.cds.insert(String::from("GENE4.1"), (520, 2700));
    // Head 500 -> phase (500 - 10) % 3 = 1; tail 1120 - o3: o3 = 21 -> (21 - 20) % 3 = 1.
    assert_eq!(
        fused_frame(&reference, (&g1, 500), (&g4, 1099)),
        FusionFrame::InFrame
    );
    assert_eq!(
        fused_frame(&reference, (&g1, 500), (&g4, 1100)),
        FusionFrame::OutOfFrame
    );
    assert_eq!(
        fused_frame(&reference, (&g1, 5), (&g4, 1099)),
        FusionFrame::Unknown
    );
}

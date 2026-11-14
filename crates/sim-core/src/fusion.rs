//! Gene fusions (`[[event]] kind = "fusion"`; SV classes as in Arriba, Uhrig 2021 *Genome Res*
//! 31:448, PMID 33441414). The 5' partner head (`exon` | `pos`) is joined to the 3' partner tail
//! (`partner_exon` | `partner_pos`) on one haplotype, under the 5' partner promoter. Molecules are
//! sequenced on a virtual sense-strand contig (head then tail, each in transcript orientation);
//! [`crate::fusion_lift`] lifts every read back to verified per-locus truth records.

use std::collections::HashMap;

use serde::{Deserialize, Serialize};

use crate::config::{SimConfig, SimError};
use crate::engine::{RunPlan, RunTally};
use crate::event_apply::{base_row, derived_tx};
use crate::event_ops::{bad, genomic_to_spliced, psi_mass, resolve_tx, tx_order};
use crate::events::{EventOutcome, EventSpec};
use crate::genome::{Exon, ReferenceData, SpliceEventKind, Strand, Transcript};
use crate::haplotype::{
    Haplotype, PhasedVariant, RnaEditingSite, TxBase, build_haplotype_transcript,
};
use crate::library::complement;
use crate::sites::SiteIndex;

/// Structural class of the causal SV (Arriba `type` labels).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum FusionClass {
    /// Partners on different chromosomes.
    Translocation,
    /// Same chromosome, opposite strands.
    Inversion,
    /// Same chromosome and strand, 3' partner downstream of the 5' partner.
    Deletion,
    /// Same chromosome and strand, 3' partner upstream of the 5' partner.
    Duplication,
}

impl FusionClass {
    /// Arriba label (`translocation`, `inversion`, `deletion/read-through`, `duplication`).
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Translocation => "translocation",
            Self::Inversion => "inversion",
            Self::Deletion => "deletion/read-through",
            Self::Duplication => "duplication",
        }
    }
}

/// Reading frame of the fused CDS.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum FusionFrame {
    /// Both breakpoints inside the CDS, 3' frame preserved.
    InFrame,
    /// Both breakpoints inside the CDS, 3' frame shifted.
    OutOfFrame,
    /// No CDS on a partner, or a breakpoint outside its CDS.
    Unknown,
}

impl FusionFrame {
    /// `in-frame`, `out-of-frame`, or `.`.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::InFrame => "in-frame",
            Self::OutOfFrame => "out-of-frame",
            Self::Unknown => ".",
        }
    }
}

/// One fusion partner breakend.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Breakend {
    /// Partner gene.
    pub gene_id: String,
    /// Partner source transcript.
    pub tx_id: String,
    /// Chromosome.
    pub chrom: String,
    /// Partner gene strand.
    pub strand: Strand,
    /// RNA junction base (0-based): last retained 5' base / first retained 3' base.
    pub junction_0b: usize,
    /// DNA breakpoint of the causal SV (0-based; mid-intron for exon-boundary breakpoints).
    pub dna_0b: usize,
    /// Reference base at `dna_0b`.
    pub dna_ref: u8,
}

/// Ground-truth row of `truth_fusions.tsv` (+ the `truth_fusions.fa` record).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FusionTruth {
    /// Event identifier (`<id>_reciprocal` for the reciprocal product).
    pub event_id: String,
    /// Fused transcript id.
    pub tx_id: String,
    /// SV class.
    pub class: FusionClass,
    /// CDS frame across the junction.
    pub frame: FusionFrame,
    /// Carrier haplotype.
    pub haplotype: u8,
    /// Share of the carrier haplotype's 5' partner molecules.
    pub fraction: f64,
    /// 5' partner breakend.
    pub five: Breakend,
    /// 3' partner breakend.
    pub three: Breakend,
    /// Fused transcript sequence (reference alleles, 5' -> 3').
    pub sequence: Vec<u8>,
    /// Expected sampled molecules (fragments / long reads).
    pub expected_molecules: f64,
    /// Observed molecules `(H1, H2)`.
    pub molecules: (usize, usize),
    /// Reads (mates) crossing the junction (primary + supplementary records).
    pub split_reads: usize,
    /// Pairs with one mate per partner and no split mate.
    pub spanning_pairs: usize,
}

impl FusionTruth {
    /// VCF 4.3 breakend pair `[(chrom, pos_0b, ref, alt); 2]` for the 5' and 3' DNA breakpoints.
    #[must_use]
    pub fn bnd_records(&self) -> [(String, usize, u8, String); 2] {
        // A 5' head on `+` (or 3' tail on `-`) lies left of its breakpoint: the join follows it.
        let after = [
            self.five.strand == Strand::Plus,
            self.three.strand == Strand::Minus,
        ];
        let ends = [&self.five, &self.three];
        std::array::from_fn(|i| {
            let (me, mate) = (ends[i], ends[1 - i]);
            let t = char::from(me.dna_ref);
            let b = if after[1 - i] { ']' } else { '[' };
            let p = format!("{b}{}:{}{b}", mate.chrom, mate.dna_0b + 1);
            let alt = if after[i] {
                format!("{t}{p}")
            } else {
                format!("{p}{t}")
            };
            (me.chrom.clone(), me.dna_0b, me.dna_ref, alt)
        })
    }
}

/// One partner's retained exons and its slice of the virtual contig.
#[derive(Debug, Clone)]
pub(crate) struct Part {
    /// Partner transcript restricted to the retained exons (real chromosome coordinates).
    pub(crate) tx: Transcript,
    off: usize,
    lo: usize,
    hi: usize,
}

impl Part {
    fn new(tx: Transcript, off: usize) -> Self {
        let lo = tx.exons.first().map_or(0, |e| e.start_0b);
        let hi = tx.exons.last().map_or(0, |e| e.end_0b);
        Self { tx, off, lo, hi }
    }

    /// Genomic position of virtual position `v` (inside this part).
    pub(crate) const fn to_genomic(&self, v: usize) -> usize {
        match self.tx.strand {
            Strand::Plus => self.lo + (v - self.off),
            Strand::Minus => self.hi - 1 - (v - self.off),
        }
    }

    const fn to_virtual(&self, g: usize) -> usize {
        match self.tx.strand {
            Strand::Plus => self.off + g - self.lo,
            Strand::Minus => self.off + self.hi - 1 - g,
        }
    }

    const fn virtual_exon(&self, e: Exon) -> Exon {
        match self.tx.strand {
            Strand::Plus => Exon {
                start_0b: self.to_virtual(e.start_0b),
                end_0b: self.to_virtual(e.end_0b - 1) + 1,
            },
            Strand::Minus => Exon {
                start_0b: self.to_virtual(e.end_0b - 1),
                end_0b: self.to_virtual(e.start_0b) + 1,
            },
        }
    }
}

/// A simulated fusion: truth row, partner parts, and the virtual contig it is sequenced on.
#[derive(Debug, Clone)]
pub struct FusionModel {
    /// Truth row (observed counts filled at finalisation).
    pub truth: FusionTruth,
    pub(crate) parts: [Part; 2],
    /// Fused transcript on the virtual contig (`+` strand).
    pub(crate) vtx: Transcript,
    /// Virtual contig: 5' head region then 3' tail region, both in transcript orientation.
    pub(crate) vseq: Vec<u8>,
}

impl FusionModel {
    /// Part index (`0` = 5', `1` = 3') of virtual position `v`.
    pub(crate) fn part_of(&self, v: usize) -> usize {
        usize::from(v >= self.parts[1].off)
    }

    /// Haplotype trace of the fused molecule on the virtual contig (no RNA editing).
    pub(crate) fn trace<'a>(
        &self,
        seq_of: &dyn Fn(&str) -> Option<&'a [u8]>,
        hap: Haplotype,
        sites: (&[PhasedVariant], &[RnaEditingSite], &SiteIndex),
    ) -> Vec<TxBase> {
        let mut out = Vec::with_capacity(self.vseq.len());
        for p in &self.parts {
            let mut t =
                build_haplotype_transcript(&p.tx, seq_of(&p.tx.chrom).unwrap_or(&[]), hap, sites);
            let minus = p.tx.strand == Strand::Minus;
            if minus {
                t.reverse();
            }
            for b in &mut t {
                if minus {
                    b.base = complement(b.base);
                }
                b.ref_pos_0b = b.ref_pos_0b.map(|g| p.to_virtual(g));
                // `ponytail:` RNA editing is not simulated on fusion molecules.
                b.editing_site_idx = None;
            }
            out.extend(t);
        }
        out
    }
}

/// Breakpoint as given: exon boundary (1-based transcript-order exon) or 0-based genomic base.
#[derive(Debug, Clone, Copy)]
enum Bp {
    Exon(usize),
    Pos(usize),
}

fn parse_bp(spec: &EventSpec, exon: Option<usize>, pos: Option<usize>) -> Result<Bp, SimError> {
    match (exon, pos) {
        (Some(k), None) => Ok(Bp::Exon(k)),
        (None, Some(p)) if p > 0 => Ok(Bp::Pos(p - 1)),
        _ => Err(bad(
            spec,
            "give exactly one of exon / pos (and of partner_exon / partner_pos), pos 1-based",
        )),
    }
}

/// The complementary breakpoint of the reciprocal product (one base / one exon further on).
const fn reciprocal_bp(bp: Bp, strand: Strand, downstream: bool) -> Bp {
    match bp {
        Bp::Exon(k) if downstream => Bp::Exon(k + 1),
        Bp::Exon(k) => Bp::Exon(k.saturating_sub(1)),
        Bp::Pos(p) => {
            if downstream == matches!(strand, Strand::Plus) {
                Bp::Pos(p + 1)
            } else {
                Bp::Pos(p.saturating_sub(1))
            }
        }
    }
}

const fn tx_start(e: Exon, s: Strand) -> usize {
    match s {
        Strand::Plus => e.start_0b,
        Strand::Minus => e.end_0b - 1,
    }
}

const fn tx_end(e: Exon, s: Strand) -> usize {
    match s {
        Strand::Plus => e.end_0b - 1,
        Strand::Minus => e.start_0b,
    }
}

/// Junction base and, for exon boundaries, the adjacent intron `(lo, hi)`.
fn resolve_bp(
    spec: &EventSpec,
    tx: &Transcript,
    bp: Bp,
    head: bool,
) -> Result<(usize, Option<(usize, usize)>), SimError> {
    let k = match bp {
        Bp::Pos(p) => return Ok((p, None)),
        Bp::Exon(k) => k,
    };
    let to = tx_order(tx);
    let n = to.len();
    let ok = if head {
        (1..n).contains(&k)
    } else {
        (2..=n).contains(&k)
    };
    if !ok {
        let want = if head { "1..n-1" } else { "2..n" };
        return Err(bad(
            spec,
            format!("fusion exon {k} out of range {want} (n = {n})"),
        ));
    }
    let (left, right) = if head {
        (to[k - 1], to[k])
    } else {
        (to[k - 2], to[k - 1])
    };
    let intron = (
        left.end_0b.min(right.end_0b),
        left.start_0b.max(right.start_0b),
    );
    let pos = if head {
        tx_end(left, tx.strand)
    } else {
        tx_start(right, tx.strand)
    };
    Ok((pos, Some(intron)))
}

/// Exons of `tx` up to (`head`) or from (`!head`) base `pos` in transcript order, ascending.
/// An intronic `pos` retains the intronic sequence between `pos` and the nearest kept exon.
pub(crate) fn cut(tx: &Transcript, pos: usize, head: bool) -> Option<Vec<Exon>> {
    let plus = tx.strand == Strand::Plus;
    let to = tx_order(tx);
    let i = to.iter().rposition(|e| {
        if plus {
            e.start_0b <= pos
        } else {
            e.end_0b > pos
        }
    })?;
    let inside = (to[i].start_0b..to[i].end_0b).contains(&pos);
    if !inside && i + 1 == to.len() {
        return None;
    }
    let mut kept = if head {
        let mut h = to[..=i].to_vec();
        let last = &mut h[i];
        if plus {
            last.end_0b = pos + 1;
        } else {
            last.start_0b = pos;
        }
        h
    } else {
        let mut t = to[if inside { i } else { i + 1 }..].to_vec();
        if plus {
            t[0].start_0b = pos;
        } else {
            t[0].end_0b = pos + 1;
        }
        t
    };
    kept.sort_by_key(|e| e.start_0b);
    Some(kept)
}

/// Retained partner part and its breakend.
fn partner_end(
    spec: &EventSpec,
    reference: &ReferenceData,
    end: (&Transcript, Bp),
    head: bool,
) -> Result<(Transcript, Breakend), SimError> {
    let (tx, bp) = end;
    let (pos, intron) = resolve_bp(spec, tx, bp, head)?;
    let exons = cut(tx, pos, head).ok_or_else(|| {
        bad(
            spec,
            format!("breakpoint {} outside '{}'", pos + 1, tx.tx_id),
        )
    })?;
    // Exon boundary: DNA break between mid-intron bases `m | m + 1`; a piece left of it ends at `m`.
    let right_piece = usize::from(head != (tx.strand == Strand::Plus));
    let dna_0b = intron.map_or(pos, |(lo, hi)| lo + (hi - lo).div_euclid(2) + right_piece);
    let dna_ref = reference
        .chrom_seq(&tx.chrom)
        .and_then(|s| s.get(dna_0b).copied())
        .ok_or_else(|| bad(spec, "breakpoint off chromosome"))?;
    let end = Breakend {
        gene_id: tx.gene_id.clone(),
        tx_id: tx.tx_id.clone(),
        chrom: tx.chrom.clone(),
        strand: tx.strand,
        junction_0b: pos,
        dna_0b,
        dna_ref,
    };
    Ok((
        Transcript {
            exons,
            ..tx.clone()
        },
        end,
    ))
}

fn classify(five: &Breakend, three: &Breakend) -> FusionClass {
    if five.chrom != three.chrom {
        FusionClass::Translocation
    } else if five.strand != three.strand {
        FusionClass::Inversion
    } else if (three.junction_0b > five.junction_0b) == (five.strand == Strand::Plus) {
        FusionClass::Deletion
    } else {
        FusionClass::Duplication
    }
}

/// Spliced CDS `[start, end)` offsets of `tx` (GTF `CDS` span; stop codon excluded in GENCODE).
fn cds_offsets(reference: &ReferenceData, tx: &Transcript) -> Option<(usize, usize)> {
    let &(lo, hi) = reference.cds.get(&tx.tx_id)?;
    let (first, last) = match tx.strand {
        Strand::Plus => (lo, hi.checked_sub(1)?),
        Strand::Minus => (hi.checked_sub(1)?, lo),
    };
    Some((
        genomic_to_spliced(tx, first)?,
        genomic_to_spliced(tx, last)? + 1,
    ))
}

/// Frame of a head of `head_len` spliced bases of `t5` joined to a tail of `tail_len` of `t3`.
pub(crate) fn fused_frame(
    reference: &ReferenceData,
    five: (&Transcript, usize),
    three: (&Transcript, usize),
) -> FusionFrame {
    let ((t5, head_len), (t3, tail_len)) = (five, three);
    let (Some((s5, e5)), Some((s3, e3))) = (cds_offsets(reference, t5), cds_offsets(reference, t3))
    else {
        return FusionFrame::Unknown;
    };
    let Some(o3) = t3.spliced_len().checked_sub(tail_len) else {
        return FusionFrame::Unknown;
    };
    if !(s5 < head_len && head_len <= e5 && (s3..e3).contains(&o3)) {
        FusionFrame::Unknown
    } else if (head_len - s5) % 3 == (o3 - s3) % 3 {
        FusionFrame::InFrame
    } else {
        FusionFrame::OutOfFrame
    }
}

/// Give `tx` (fused, gene = 5' partner) `fraction` of the carrier haplotype's gene isoform mass.
fn set_carrier_share(
    reference: &ReferenceData,
    spec: &EventSpec,
    tx: &mut Transcript,
    hap: u8,
    fraction: f64,
) -> Result<(), SimError> {
    let (s1, s2) = psi_mass(reference, &tx.gene_id, None);
    let mass = if hap == 2 { s2 } else { s1 };
    if mass <= 0.0 {
        return Err(bad(spec, "5' partner has no expressed isoform"));
    }
    let k = fraction / (1.0 - fraction) * mass;
    (tx.psi_h1, tx.psi_h2) = if hap == 2 { (0.0, k) } else { (k, 0.0) };
    (tx.baseline_psi, tx.nmd_survival, tx.hap_survival) = (fraction, 1.0, (1.0, 1.0));
    Ok(())
}

/// Virtual contig, virtual exons, partner parts, and the fused (spliced) sequence.
type Assembled = (Vec<u8>, Vec<Exon>, [Part; 2], Vec<u8>);

/// Virtual contig, virtual-coordinate exons, and parts for `[head, tail]`.
fn assemble(
    spec: &EventSpec,
    reference: &ReferenceData,
    parts: [Transcript; 2],
) -> Result<Assembled, SimError> {
    let mut vseq = Vec::new();
    let mut vexons = Vec::new();
    let mut out = Vec::with_capacity(2);
    for t in parts {
        let p = Part::new(t, vseq.len());
        let region = reference
            .chrom_seq(&p.tx.chrom)
            .and_then(|s| s.get(p.lo..p.hi))
            .ok_or_else(|| bad(spec, "fusion part off chromosome"))?;
        match p.tx.strand {
            Strand::Plus => vseq.extend_from_slice(region),
            Strand::Minus => vseq.extend(region.iter().rev().map(|&b| complement(b))),
        }
        vexons.extend(p.tx.exons.iter().map(|&e| p.virtual_exon(e)));
        out.push(p);
    }
    vexons.sort_by_key(|e| e.start_0b);
    let parts: [Part; 2] = out
        .try_into()
        .map_err(|_| bad(spec, "fusion needs two parts"))?;
    let fused = vexons
        .iter()
        .flat_map(|e| vseq[e.start_0b..e.end_0b].iter().copied())
        .collect();
    Ok((vseq, vexons, parts, fused))
}

/// Apply a `fusion` event (and its reciprocal product when `reciprocal = true`).
pub(crate) fn fusion_event(
    spec: &EventSpec,
    reference: &mut ReferenceData,
    out: &mut EventOutcome,
) -> Result<(), SimError> {
    let t5 = reference.transcripts[resolve_tx(reference, spec)?].clone();
    let partner = EventSpec {
        gene: spec.partner_gene.clone(),
        tx: spec.partner_tx.clone(),
        ..spec.clone()
    };
    let t3 = reference.transcripts[resolve_tx(reference, &partner)?].clone();
    if t5.gene_id == t3.gene_id {
        return Err(bad(spec, "fusion partners must be different genes"));
    }
    let b5 = parse_bp(spec, spec.exon, spec.pos)?;
    let b3 = parse_bp(spec, spec.partner_exon, spec.partner_pos)?;
    add_fusion(spec, reference, out, (&t5, b5), (&t3, b3))?;
    if spec.reciprocal == Some(true) {
        let rec = EventSpec {
            id: format!("{}_reciprocal", spec.id),
            ..spec.clone()
        };
        let r5 = reciprocal_bp(b3, t3.strand, false);
        let r3 = reciprocal_bp(b5, t5.strand, true);
        add_fusion(&rec, reference, out, (&t3, r5), (&t5, r3))?;
    }
    Ok(())
}

fn add_fusion(
    spec: &EventSpec,
    reference: &mut ReferenceData,
    out: &mut EventOutcome,
    five: (&Transcript, Bp),
    three: (&Transcript, Bp),
) -> Result<(), SimError> {
    let hap = spec.haplotype.unwrap_or(1);
    let fraction = spec.fraction.unwrap_or(0.5);
    let (head, e5) = partner_end(spec, reference, five, true)?;
    let (tail, e3) = partner_end(spec, reference, three, false)?;
    if head.spliced_len() < 40 {
        return Err(bad(spec, "5' head shorter than 40 bp"));
    }
    let frame = fused_frame(
        reference,
        (five.0, head.spliced_len()),
        (three.0, tail.spliced_len()),
    );
    let mut tx = derived_tx(reference, five.0, spec, SpliceEventKind::Fusion)?;
    tx.exons.clone_from(&head.exons);
    set_carrier_share(reference, spec, &mut tx, hap, fraction)?;
    let (vseq, vexons, parts, sequence) = assemble(spec, reference, [head, tail])?;
    let class = classify(&e5, &e3);
    let params = format!(
        "partner_gene={};partner_tx={};class={};frame={};fraction={fraction:.4}",
        e3.gene_id,
        e3.tx_id,
        class.as_str(),
        frame.as_str()
    );
    let mut row = base_row(spec, five.0, (e5.junction_0b, e5.junction_0b + 1), params);
    row.haplotype = hap;
    row.event_tx_ids = vec![tx.tx_id.clone()];
    let vtx = Transcript {
        chrom: format!("fusion:{}", spec.id),
        strand: Strand::Plus,
        exons: vexons,
        ..tx.clone()
    };
    out.fusions.push(FusionModel {
        truth: FusionTruth {
            event_id: spec.id.clone(),
            tx_id: tx.tx_id.clone(),
            class,
            frame,
            haplotype: hap,
            fraction,
            five: e5,
            three: e3,
            sequence,
            expected_molecules: 0.0,
            molecules: (0, 0),
            split_reads: 0,
            spanning_pairs: 0,
        },
        parts,
        vtx,
        vseq,
    });
    reference.transcripts.push(tx);
    out.truth.push(row);
    Ok(())
}
/// Fusion truth rows with observed molecules, junction support and expected molecules.
pub(crate) fn finalize_fusions(
    cfg: &SimConfig,
    plan: &RunPlan,
    tally: &RunTally,
) -> Vec<FusionTruth> {
    let get = |m: &HashMap<String, (usize, usize)>, k: &str| m.get(k).copied().unwrap_or_default();
    plan.events
        .fusions
        .iter()
        .map(|m| {
            let tx = m.truth.tx_id.as_str();
            let (split_reads, spanning_pairs) = get(&tally.fusion_support, tx);
            let expected_molecules = plan
                .prepared
                .iter()
                .position(|p| p.tx.tx_id == tx)
                .map_or(0.0, |i| plan.expected_molecules(cfg, i));
            FusionTruth {
                molecules: get(&tally.tx_hap, tx),
                split_reads,
                spanning_pairs,
                expected_molecules,
                ..m.truth.clone()
            }
        })
        .collect()
}

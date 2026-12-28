//! Application of `[[event]]` specs to the transcript model (one handler per event family).

use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;

use crate::config::{SimConfig, SimError, derive_rng_seed};
use crate::event_ops::{
    bad, default_ptc_pos, downstream_gene, exon_genomic_idx, exons_valid, gene_span,
    genomic_to_spliced, intron_left_idx, is_nmd_target, longest_tx, psi_mass, resolve_tx,
    transition, tx_span,
};
use crate::event_siblings::{derive_edited, intron_edit, sibling_edits};
use crate::events::{AltSite, DogTruth, EventKind, EventOutcome, EventSpec, EventTruth};
use crate::fusion::fusion_event;
use crate::genome::{Exon, ReferenceData, SpliceEventKind, Strand, Transcript};
use crate::haplotype::{AllelicRegime, PhasedVariant};
use crate::math::{f64_to_usize, sample_beta, sample_lognormal};
use crate::poison_exon::poison_exon_event;
use crate::pseudoexon_sites::{place_pseudoexon, pseudoexon_interval, snap_note};

/// Map version-less gene ids (`ENSG00000075624`) to the annotation's versioned ids
/// (`ENSG00000075624.18`, GENCODE) so event files work across annotation releases.
fn canonical_gene_ids(reference: &ReferenceData, spec: &EventSpec) -> EventSpec {
    let canon = |g: &Option<String>| {
        g.as_ref().map(|g| {
            let exact = reference.transcripts.iter().any(|t| &t.gene_id == g);
            let versioned = reference
                .transcripts
                .iter()
                .find(|t| t.gene_id.split_once('.').is_some_and(|(base, _)| base == g));
            match (exact, versioned) {
                (false, Some(t)) => t.gene_id.clone(),
                _ => g.clone(),
            }
        })
    };
    EventSpec {
        gene: canon(&spec.gene),
        downstream_gene: canon(&spec.downstream_gene),
        partner_gene: canon(&spec.partner_gene),
        ..spec.clone()
    }
}

/// Apply `cfg.event` in order to `reference`, returning truth rows, causal variants, and
/// allelic-expression overrides. The reference sequence itself is never modified.
pub fn apply_events(
    cfg: &SimConfig,
    reference: &mut ReferenceData,
) -> Result<EventOutcome, SimError> {
    let mut out = EventOutcome::default();
    let specs: Vec<EventSpec> = cfg
        .event
        .iter()
        .map(|s| canonical_gene_ids(reference, s))
        .collect();
    for spec in &specs {
        match spec.kind {
            EventKind::ExonSkip | EventKind::IntronRetention | EventKind::AltSs => {
                structural_event(spec, reference, &mut out)?;
            }
            EventKind::Pseudoexon => pseudoexon_event(cfg, spec, reference, &mut out)?,
            EventKind::Sqtl => sqtl_event(spec, reference, &mut out)?,
            EventKind::PtcNmd => ptc_event(cfg, spec, reference, &mut out)?,
            EventKind::AllelicImbalance | EventKind::Monoallelic => {
                allelic_event(cfg, spec, reference, &mut out)?;
            }
            EventKind::ReadthroughDog => dog_event(cfg, spec, reference, &mut out)?,
            EventKind::ReadthroughChimera => chimera_event(spec, reference, &mut out)?,
            EventKind::PoisonExon => poison_exon_event(cfg, spec, reference, &mut out)?,
            EventKind::Fusion => fusion_event(spec, reference, &mut out)?,
        }
    }
    Ok(out)
}

pub(crate) fn base_row(
    spec: &EventSpec,
    tx: &Transcript,
    feature: (usize, usize),
    params: String,
) -> EventTruth {
    EventTruth {
        event_id: spec.id.clone(),
        kind: spec.kind,
        gene_id: tx.gene_id.clone(),
        tx_id: tx.tx_id.clone(),
        event_tx_ids: Vec::new(),
        chrom: tx.chrom.clone(),
        start_0b: feature.0,
        end_0b: feature.1,
        strand: tx.strand,
        haplotype: 0,
        params,
        expected_psi: None,
        expected_aaf: None,
        expected_obs_share: None,
        obs_mols: (0, 0),
        gene_mols: (0, 0),
    }
}

pub(crate) fn derived_tx(
    reference: &ReferenceData,
    parent: &Transcript,
    spec: &EventSpec,
    kind: SpliceEventKind,
) -> Result<Transcript, SimError> {
    let tx_id = format!("{}.{}", parent.tx_id, spec.id);
    if reference.transcripts.iter().any(|t| t.tx_id == tx_id) {
        return Err(bad(
            spec,
            format!("transcript '{tx_id}' already exists (events applied twice?)"),
        ));
    }
    Ok(Transcript {
        tx_id,
        event_kind: kind,
        is_annotated: false,
        ..parent.clone()
    })
}

fn rng_for(cfg: &SimConfig, spec: &EventSpec) -> ChaCha8Rng {
    ChaCha8Rng::from_seed(derive_rng_seed(cfg.seed, "event", &spec.id, 0))
}

pub(crate) fn alt_base(spec: &EventSpec, ref_b: u8) -> Result<Option<u8>, SimError> {
    match spec.alt.as_deref().map(str::as_bytes) {
        None => Ok(None),
        Some([b @ (b'A' | b'C' | b'G' | b'T')]) if *b != ref_b.to_ascii_uppercase() => Ok(Some(*b)),
        Some([b'A' | b'C' | b'G' | b'T']) => Err(bad(spec, "alt base equals reference base")),
        Some(_) => Err(bad(spec, "alt must be a single base A/C/G/T")),
    }
}

pub(crate) fn chrom_seq<'a>(
    reference: &'a ReferenceData,
    spec: &EventSpec,
    chrom: &str,
) -> Result<&'a [u8], SimError> {
    reference
        .chrom_seq(chrom)
        .ok_or_else(|| bad(spec, format!("chromosome '{chrom}' missing from reference")))
}

pub(crate) fn causal_snv(
    spec: &EventSpec,
    chrom: &str,
    pos_0b: usize,
    bases: (u8, u8),
    hap: u8,
) -> PhasedVariant {
    PhasedVariant {
        chrom: String::from(chrom),
        pos_0b,
        ref_bases: vec![bases.0],
        alt_bases: vec![bases.1],
        h1_alt: hap == 1,
        h2_alt: hap == 2,
        phase_set: u32::try_from(pos_0b + 1).unwrap_or(u32::MAX),
        event_id: Some(spec.id.clone()),
    }
}

/// Give `tx` a fixed share `f` of `gene`'s isoform weight on both haplotypes.
fn set_share(
    reference: &ReferenceData,
    spec: &EventSpec,
    tx: &mut Transcript,
    f: f64,
) -> Result<(), SimError> {
    let (s1, s2) = psi_mass(reference, &tx.gene_id, None);
    if s1 + s2 <= 0.0 {
        return Err(bad(spec, "gene has no expressed isoform"));
    }
    let k = f / (1.0 - f);
    tx.psi_h1 = k * s1;
    tx.psi_h2 = k * s2;
    tx.baseline_psi = f;
    tx.nmd_survival = 1.0;
    tx.hap_survival = (1.0, 1.0);
    Ok(())
}

/// Edited exon chain, event feature interval, isoform kind, and parameter string.
type ExonEdit = (Vec<Exon>, (usize, usize), SpliceEventKind, String);

/// Exon chain edit for `exon_skip`, `intron_retention`, and `alt_ss`.
fn edit_exons(spec: &EventSpec, parent: &Transcript) -> Result<ExonEdit, SimError> {
    let mut exons = parent.exons.clone();
    let n = exons.len();
    match spec.kind {
        EventKind::ExonSkip => {
            let k = spec.exon.ok_or_else(|| bad(spec, "needs `exon`"))?;
            let g = exon_genomic_idx(parent, k)
                .filter(|_| k >= 2 && k < n)
                .ok_or_else(|| {
                    bad(
                        spec,
                        format!("exon must be internal (2..={})", n.saturating_sub(1)),
                    )
                })?;
            let e = exons.remove(g);
            Ok((
                exons,
                (e.start_0b, e.end_0b),
                SpliceEventKind::ExonSkip,
                format!("exon={k}"),
            ))
        }
        EventKind::IntronRetention => {
            let i = spec.intron.ok_or_else(|| bad(spec, "needs `intron`"))?;
            let g = intron_left_idx(parent, i).ok_or_else(|| bad(spec, "intron out of range"))?;
            let feature = (exons[g].end_0b, exons[g + 1].start_0b);
            exons[g].end_0b = exons[g + 1].end_0b;
            exons.remove(g + 1);
            Ok((
                exons,
                feature,
                SpliceEventKind::IntronRetention,
                format!("intron={i}"),
            ))
        }
        _ => alt_ss_exons(spec, parent),
    }
}

fn alt_ss_exons(spec: &EventSpec, parent: &Transcript) -> Result<ExonEdit, SimError> {
    let i = spec.intron.ok_or_else(|| bad(spec, "needs `intron`"))?;
    let site = spec
        .site
        .ok_or_else(|| bad(spec, "needs `site` (a5ss|a3ss)"))?;
    let shift = spec
        .shift
        .filter(|&s| s != 0)
        .ok_or_else(|| bad(spec, "needs non-zero `shift`"))?;
    let g = intron_left_idx(parent, i).ok_or_else(|| bad(spec, "intron out of range"))?;
    let mut exons = parent.exons.clone();
    // Donor = upstream exon end in transcript orientation (left exon on `+`, right exon on `-`).
    let move_left_end = (site == AltSite::A5ss) == (parent.strand == Strand::Plus);
    let moved = |coord: usize, delta: i64| {
        i64::try_from(coord)
            .ok()
            .and_then(|c| usize::try_from(c + delta).ok())
            .ok_or_else(|| bad(spec, "shift moves the site off the chromosome"))
    };
    if move_left_end {
        exons[g].end_0b = moved(exons[g].end_0b, shift)?;
    } else {
        exons[g + 1].start_0b = moved(exons[g + 1].start_0b, -shift)?;
    }
    let kind = match site {
        AltSite::A5ss => SpliceEventKind::Alt5SS,
        AltSite::A3ss => SpliceEventKind::Alt3SS,
    };
    let label = if site == AltSite::A5ss {
        "a5ss"
    } else {
        "a3ss"
    };
    let feature = (exons[g].end_0b, exons[g + 1].start_0b);
    Ok((
        exons,
        feature,
        kind,
        format!("intron={i};site={label};shift={shift}"),
    ))
}

fn structural_event(
    spec: &EventSpec,
    reference: &mut ReferenceData,
    out: &mut EventOutcome,
) -> Result<(), SimError> {
    let ti = resolve_tx(reference, spec)?;
    let parent = reference.transcripts[ti].clone();
    let (exons, feature, kind, detail) = edit_exons(spec, &parent)?;
    if !exons_valid(&exons) {
        return Err(bad(
            spec,
            "edited exon chain overlaps or leaves an intron < 20 bp",
        ));
    }
    let psi = (
        spec.psi_h1.or(spec.psi).unwrap_or(0.5),
        spec.psi_h2.or(spec.psi).unwrap_or(0.5),
    );
    let edit = intron_edit(&parent.exons, &exons);
    let mut targets = vec![(ti, exons)];
    targets.extend(sibling_edits(reference, &parent, (&edit.0, &edit.1)));
    let mut ids = Vec::with_capacity(targets.len());
    for (i, ex) in targets {
        ids.push(derive_edited(reference, (i, ex), spec, kind, psi)?);
    }
    let params = format!("{detail};psi_h1={:.4};psi_h2={:.4}", psi.0, psi.1);
    let mut row = base_row(spec, &parent, feature, params);
    row.event_tx_ids = ids;
    row.expected_psi = Some(psi);
    out.truth.push(row);
    Ok(())
}

/// SNV that creates (or, if already canonical, marks) the pseudoexon acceptor `AG` on `hap`.
fn pseudoexon_causal_variant(
    spec: &EventSpec,
    tx: &Transcript,
    pe: Exon,
    seq: &[u8],
    hap: u8,
) -> Result<PhasedVariant, SimError> {
    let (p0, c0, p1, c1) = match tx.strand {
        Strand::Plus => (
            pe.start_0b.saturating_sub(2),
            b'A',
            pe.start_0b.saturating_sub(1),
            b'G',
        ),
        Strand::Minus => (pe.end_0b, b'C', pe.end_0b + 1, b'T'),
    };
    let base_at = |p: usize| {
        seq.get(p)
            .copied()
            .ok_or_else(|| bad(spec, "variant off chromosome"))
    };
    let pos = match spec.pos {
        Some(p) => p
            .checked_sub(1)
            .ok_or_else(|| bad(spec, "pos is 1-based"))?,
        None if base_at(p1)? != c1 => p1,
        None => p0,
    };
    let ref_b = base_at(pos)?;
    let canon = [(p0, c0), (p1, c1)]
        .into_iter()
        .find(|&(p, c)| p == pos && c != ref_b)
        .map(|(_, c)| c);
    let alt = alt_base(spec, ref_b)?
        .or(canon)
        .unwrap_or_else(|| transition(ref_b));
    Ok(causal_snv(spec, &tx.chrom, pos, (ref_b, alt), hap))
}

/// Explicit `pos` keeps the requested interval; otherwise snap to canonical AG/GT motifs.
fn place_with_variant(
    spec: &EventSpec,
    parent: &Transcript,
    requested: Exon,
    seq: &[u8],
    hap: u8,
) -> Result<(Exon, PhasedVariant), SimError> {
    if spec.pos.is_some() {
        let var = pseudoexon_causal_variant(spec, parent, requested, seq, hap)?;
        return Ok((requested, var));
    }
    let (pe, (pos, alt)) = place_pseudoexon(parent, requested, seq).ok_or_else(|| {
        bad(
            spec,
            "no canonical AG/GT pseudoexon placement within 60 bp; give pos/alt",
        )
    })?;
    Ok((
        pe,
        causal_snv(spec, &parent.chrom, pos, (seq[pos], alt), hap),
    ))
}

fn pseudoexon_event(
    cfg: &SimConfig,
    spec: &EventSpec,
    reference: &mut ReferenceData,
    out: &mut EventOutcome,
) -> Result<(), SimError> {
    let ti = resolve_tx(reference, spec)?;
    let parent = reference.transcripts[ti].clone();
    if reference
        .transcripts
        .iter()
        .any(|t| t.gene_id == parent.gene_id && t.event_kind == SpliceEventKind::CrypticPseudoexon)
    {
        return Err(bad(spec, "gene already has a pseudoexon (one per gene)"));
    }
    let hap = spec.haplotype.unwrap_or(1);
    let requested = pseudoexon_interval(spec, &parent)?;
    let seq = chrom_seq(reference, spec, &parent.chrom)?;
    let (pe, mut var) = place_with_variant(spec, &parent, requested, seq, hap)?;
    let mut exons = parent.exons.clone();
    let at = exons.partition_point(|e| e.start_0b < pe.start_0b);
    exons.insert(at, pe);
    if at == 0 || at + 1 == exons.len() || !exons_valid(&exons) {
        return Err(bad(
            spec,
            "pseudoexon must lie inside an intron, >= 20 bp from both exons",
        ));
    }
    let carrier = spec.psi.unwrap_or(0.8);
    let psi = (
        spec.psi_h1.unwrap_or(if hap == 1 { carrier } else { 0.0 }),
        spec.psi_h2.unwrap_or(if hap == 2 { carrier } else { 0.0 }),
    );
    // The pseudoexon is variant-activated: every haplotype that includes it carries the variant.
    var.h1_alt |= psi.0 > 0.0;
    var.h2_alt |= psi.1 > 0.0;
    let r = if cfg.nmd_inhibition {
        1.0
    } else {
        spec.nmd_escape.unwrap_or(0.25)
    };
    let mut tx = derived_tx(reference, &parent, spec, SpliceEventKind::CrypticPseudoexon)?;
    tx.exons = exons;
    tx.psi_h1 = psi.0;
    tx.psi_h2 = psi.1;
    tx.baseline_psi = f64::midpoint(psi.0, psi.1);
    tx.nmd_survival = r;
    let params = format!(
        "psi_h1={:.4};psi_h2={:.4};nmd_escape={r:.4};causal_pos_1b={}{}",
        psi.0,
        psi.1,
        var.pos_0b + 1,
        snap_note(requested, pe)
    );
    let mut row = base_row(spec, &parent, (pe.start_0b, pe.end_0b), params);
    row.haplotype = hap;
    row.event_tx_ids = vec![tx.tx_id.clone()];
    row.expected_psi = Some(psi);
    reference.transcripts.push(tx);
    out.causal.push(var);
    out.truth.push(row);
    Ok(())
}

fn sqtl_event(
    spec: &EventSpec,
    reference: &mut ReferenceData,
    out: &mut EventOutcome,
) -> Result<(), SimError> {
    let ti = resolve_tx(reference, spec)?;
    let (Some(p1), Some(p2)) = (spec.psi_h1.or(spec.psi), spec.psi_h2.or(spec.psi)) else {
        return Err(bad(spec, "needs psi_h1 and psi_h2"));
    };
    let tx = reference.transcripts[ti].clone();
    if p1 >= 1.0 || p2 >= 1.0 || tx.event_kind == SpliceEventKind::CrypticPseudoexon {
        return Err(bad(
            spec,
            "psi must be < 1 and the target must not be a pseudoexon",
        ));
    }
    let other = psi_mass(reference, &tx.gene_id, Some(&tx.tx_id));
    if other.0 <= 0.0 || other.1 <= 0.0 {
        return Err(bad(spec, "gene needs another expressed isoform"));
    }
    let t = &mut reference.transcripts[ti];
    t.psi_h1 = p1 * other.0 / (1.0 - p1);
    t.psi_h2 = p2 * other.1 / (1.0 - p2);
    t.baseline_psi = f64::midpoint(p1, p2);
    let mut row = base_row(
        spec,
        &tx,
        tx_span(&tx),
        format!("psi_h1={p1:.4};psi_h2={p2:.4}"),
    );
    row.event_tx_ids = vec![tx.tx_id.clone()];
    row.expected_psi = Some((p1, p2));
    out.truth.push(row);
    Ok(())
}

/// 0-based PTC position: `pos` as given, else [`default_ptc_pos`]; it must be exonic in `target`.
fn ptc_pos(spec: &EventSpec, target: &Transcript) -> Result<usize, SimError> {
    let pos = match spec.pos {
        Some(p) => p
            .checked_sub(1)
            .ok_or_else(|| bad(spec, "pos is 1-based"))?,
        None => default_ptc_pos(target)
            .ok_or_else(|| bad(spec, "no exonic position can trigger NMD; set `pos`"))?,
    };
    if genomic_to_spliced(target, pos).is_none() {
        return Err(bad(
            spec,
            "PTC position must be exonic in the target transcript",
        ));
    }
    Ok(pos)
}

fn ptc_event(
    cfg: &SimConfig,
    spec: &EventSpec,
    reference: &mut ReferenceData,
    out: &mut EventOutcome,
) -> Result<(), SimError> {
    let target = reference.transcripts[resolve_tx(reference, spec)?].clone();
    let pos = ptc_pos(spec, &target)?;
    let ref_b = chrom_seq(reference, spec, &target.chrom)?
        .get(pos)
        .copied()
        .ok_or_else(|| bad(spec, "PTC off chromosome"))?;
    let alt = alt_base(spec, ref_b)?.unwrap_or_else(|| transition(ref_b));
    let hap = spec.haplotype.unwrap_or(1);
    let r = if cfg.nmd_inhibition {
        1.0
    } else {
        spec.nmd_escape.unwrap_or(0.25)
    };
    let (mut scope, mut targets) = (Vec::new(), 0usize);
    for t in reference
        .transcripts
        .iter_mut()
        .filter(|t| t.gene_id == target.gene_id && genomic_to_spliced(t, pos).is_some())
    {
        let s = if is_nmd_target(t, pos) {
            targets += 1;
            r
        } else {
            1.0
        };
        if hap == 1 {
            t.hap_survival.0 *= s;
        } else {
            t.hap_survival.1 *= s;
        }
        scope.push(t.tx_id.clone());
    }
    let params = format!(
        "pos_1b={};ref={};alt={};nmd_escape={r:.4};nmd_targets={targets}/{}",
        pos + 1,
        char::from(ref_b),
        char::from(alt),
        scope.len()
    );
    let mut row = base_row(spec, &target, (pos, pos + 1), params);
    row.haplotype = hap;
    row.event_tx_ids = scope;
    out.causal
        .push(causal_snv(spec, &target.chrom, pos, (ref_b, alt), hap));
    out.ase
        .push((target.gene_id.clone(), 0.5, AllelicRegime::NmdDepleted));
    out.truth.push(row);
    Ok(())
}

fn allelic_event(
    cfg: &SimConfig,
    spec: &EventSpec,
    reference: &ReferenceData,
    out: &mut EventOutcome,
) -> Result<(), SimError> {
    let tx = &reference.transcripts[resolve_tx(reference, spec)?];
    let (hap, pi, regime, params) = if spec.kind == EventKind::AllelicImbalance {
        let aaf = spec.aaf.ok_or_else(|| bad(spec, "needs `aaf`"))?;
        let hap = spec.haplotype.unwrap_or(1);
        let pi = if hap == 1 { aaf } else { 1.0 - aaf };
        (hap, pi, AllelicRegime::CisEqtl, format!("aaf={aaf:.4}"))
    } else {
        let hap = spec.haplotype.unwrap_or(2);
        let leak = spec
            .leak
            .unwrap_or_else(|| sample_beta(&mut rng_for(cfg, spec), 0.5, 25.0));
        let pi = if hap == 2 { 1.0 - leak } else { leak };
        (
            hap,
            pi,
            AllelicRegime::Monoallelic,
            format!("silenced=H{hap};leak={leak:.5}"),
        )
    };
    let span = gene_span(reference, &tx.gene_id).unwrap_or_else(|| tx_span(tx));
    let mut row = base_row(spec, tx, span, params);
    row.haplotype = hap;
    out.ase.push((tx.gene_id.clone(), pi, regime));
    out.truth.push(row);
    Ok(())
}

fn dog_event(
    cfg: &SimConfig,
    spec: &EventSpec,
    reference: &mut ReferenceData,
    out: &mut EventOutcome,
) -> Result<(), SimError> {
    let tx = reference.transcripts[resolve_tx(reference, spec)?].clone();
    let (gs, ge) = gene_span(reference, &tx.gene_id).unwrap_or_else(|| tx_span(&tx));
    let chrom_len = chrom_seq(reference, spec, &tx.chrom)?.len();
    let fraction = spec.fraction.unwrap_or(0.05);
    let decay_len = spec.decay_len.filter(|&l| l > 0.0).unwrap_or_else(|| {
        sample_lognormal(&mut rng_for(cfg, spec), 10_000_f64.ln(), 0.8).max(4_000.0)
    });
    let room = match tx.strand {
        Strand::Plus => chrom_len.saturating_sub(ge),
        Strand::Minus => gs,
    };
    let ext = f64_to_usize(5.0 * decay_len).min(room).min(500_000);
    if ext < 1_000 {
        return Err(bad(
            spec,
            "less than 1 kb of chromosome downstream of the TES",
        ));
    }
    let (tes, exon) = match tx.strand {
        Strand::Plus => (
            ge,
            Exon {
                start_0b: ge,
                end_0b: ge + ext,
            },
        ),
        Strand::Minus => (
            gs,
            Exon {
                start_0b: gs - ext,
                end_0b: gs,
            },
        ),
    };
    let mut dog = derived_tx(reference, &tx, spec, SpliceEventKind::DownstreamOfGene)?;
    dog.exons = vec![exon];
    set_share(reference, spec, &mut dog, fraction)?;
    let params = format!("fraction={fraction:.4};decay_len={decay_len:.1};extension_len={ext}");
    let mut row = base_row(spec, &tx, (exon.start_0b, exon.end_0b), params);
    row.event_tx_ids = vec![dog.tx_id.clone()];
    out.dog.push(DogTruth {
        event_id: spec.id.clone(),
        gene_id: tx.gene_id.clone(),
        tx_id: dog.tx_id.clone(),
        chrom: tx.chrom.clone(),
        strand: tx.strand,
        tes_0b: tes,
        decay_len,
        extension_len: ext,
        fraction,
        molecules: (0, 0),
    });
    reference.transcripts.push(dog);
    out.truth.push(row);
    Ok(())
}

fn chimera_event(
    spec: &EventSpec,
    reference: &mut ReferenceData,
    out: &mut EventOutcome,
) -> Result<(), SimError> {
    let up = reference.transcripts[resolve_tx(reference, spec)?].clone();
    let dgene = spec
        .downstream_gene
        .clone()
        .or_else(|| downstream_gene(reference, &up.gene_id))
        .ok_or_else(|| bad(spec, "no downstream same-strand gene"))?;
    let down = longest_tx(reference, &dgene)
        .map(|i| reference.transcripts[i].clone())
        .ok_or_else(|| bad(spec, format!("downstream gene '{dgene}' not found")))?;
    let (n, m) = (up.exons.len(), down.exons.len());
    if up.chrom != down.chrom || up.strand != down.strand || n < 2 || m < 2 {
        return Err(bad(
            spec,
            "genes must share chrom and strand and have >= 2 exons each",
        ));
    }
    // Upstream exons 1..n-1 joined to downstream exons 2..m (transcript order).
    let (exons, junction) = match up.strand {
        Strand::Plus => {
            let mut ex = up.exons[..n - 1].to_vec();
            ex.extend_from_slice(&down.exons[1..]);
            (ex, (up.exons[n - 2].end_0b, down.exons[1].start_0b))
        }
        Strand::Minus => {
            let mut ex = down.exons[..m - 1].to_vec();
            ex.extend_from_slice(&up.exons[1..]);
            (ex, (down.exons[m - 2].end_0b, up.exons[1].start_0b))
        }
    };
    if !exons_valid(&exons) {
        return Err(bad(spec, "downstream gene overlaps the upstream gene"));
    }
    let fraction = spec.fraction.unwrap_or(0.02);
    let mut ch = derived_tx(reference, &up, spec, SpliceEventKind::ReadthroughChimera)?;
    ch.exons = exons;
    set_share(reference, spec, &mut ch, fraction)?;
    let params = format!(
        "downstream_gene={dgene};downstream_tx={};fraction={fraction:.4}",
        down.tx_id
    );
    let mut row = base_row(spec, &up, junction, params);
    row.event_tx_ids = vec![ch.tx_id.clone()];
    reference.transcripts.push(ch);
    out.truth.push(row);
    Ok(())
}

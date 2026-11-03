//! Shared biological molecule pool (`MDF` concept from `TKSM`/`SQANTI-SIM`), unspliced pre-mRNA
//! background (`CAMPAREE`/`BEERS2`), GC bias, PCR duplicates, and cDNA ligation chimeras (`Badread`).

use rand::Rng;
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::cigar::{ReadBaseStep, compose_and_verify_alignment};
use crate::cohort::{build_de_truth, compute_tx_haplotype_weights};
use crate::config::{ReadMode, ScenarioPreset, SimConfig, SimError, derive_rng_seed};
use crate::genome::{
    Exon, ReferenceData, SpliceEventKind, Strand, Transcript, build_synthetic_reference,
};
use crate::haplotype::{
    DifferentialGeneTruth, GeneAseTruth, Haplotype, PhasedVariant, RnaEditingSite, TxBase,
    build_gene_ase_priors, build_haplotype_transcript, synthesize_editing_sites,
    synthesize_phased_variants,
};
use crate::math::{f64_to_usize, sample_normal, usize_to_f64};
use crate::read_gen::{
    FastqRecord, MoleculeResult, PreparedTx, SimRunOutput, append_polya_soft_clip,
    assemble_run_output, build_pair_truth_row, compose_mate_alignments, make_aln_meta,
    mutate_slice_to_steps, prepare_transcripts, select_long_read_span,
};

/// A single biological RNA molecule sampled prior to platform-specific library prep and sequencing.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct SampledMolecule {
    /// Zero-based molecule index (`0..read_count`).
    pub mol_idx: usize,
    /// Index into the prepared transcript table.
    pub tx_idx: usize,
    /// Parental haplotype of origin (`H1` or `H2`).
    pub haplotype: Haplotype,
    /// True if this molecule is unspliced nascent pre-mRNA spanning introns (`CAMPAREE`).
    pub is_pre_mrna: bool,
    /// True if this fragment is a PCR duplicate of the preceding molecule (`BEERS2`/`TKSM`).
    pub is_pcr_duplicate: bool,
    /// True if this molecule underwent in-vitro cDNA ligation chimerism (`Badread`/`TKSM`).
    pub is_chimera: bool,
    /// Optional partner transcript index for chimeric molecules.
    pub chimera_partner_tx_idx: Option<usize>,
    /// Shared 5' start position quantile in permille (`0..=1000`) for PCR duplicate & multi-platform reuse.
    pub rel_start_permille: u16,
}

/// Shared pool of biological RNA molecules that can be sequenced across one or multiple platforms.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct MoleculePool {
    /// Biological sample identifier.
    pub sample_id: String,
    /// Master deterministic seed used to draw the molecule pool.
    pub seed: u64,
    /// Sampled biological molecules (`len == read_count`).
    pub molecules: Vec<SampledMolecule>,
}

/// Compute GC fraction in `[0.0, 1.0]` for a transcript trace.
#[must_use]
pub fn trace_gc_fraction(trace: &[TxBase]) -> f64 {
    if trace.is_empty() {
        return 0.50;
    }
    let gc = trace
        .iter()
        .filter(|t| matches!(t.base, b'G' | b'C' | b'g' | b'c'))
        .count();
    usize_to_f64(gc) / usize_to_f64(trace.len())
}

/// Compute the quadratic GC survival multiplier `exp(-strength * (gc - 0.50)^2)`.
#[must_use]
pub fn gc_survival_multiplier(trace: &[TxBase], gc_bias_strength: f64) -> f64 {
    if gc_bias_strength <= 0.0 {
        return 1.0;
    }
    let dev = trace_gc_fraction(trace) - 0.50;
    (-gc_bias_strength * dev * dev).exp().clamp(0.05, 1.0)
}

fn build_gc_adjusted_cdf(
    prepared: &[PreparedTx],
    ase_truth: &[GeneAseTruth],
    de_truth: &[DifferentialGeneTruth],
    gc_bias_strength: f64,
) -> (Vec<f64>, Vec<f64>) {
    let all_txs: Vec<Transcript> = prepared.iter().map(|p| p.tx.clone()).collect();
    let raw: Vec<(f64, f64)> = prepared
        .iter()
        .map(|p| {
            let (w1, w2) = compute_tx_haplotype_weights(&p.tx, &all_txs, ase_truth, de_truth);
            let m = gc_survival_multiplier(&p.h1_trace, gc_bias_strength);
            (w1 * m, w2 * m)
        })
        .collect();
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

/// Deterministically sample a `MoleculePool` of `cfg.read_count` biological RNA molecules.
#[must_use]
pub fn sample_molecule_pool(cfg: &SimConfig, cdf: &[f64], hap_probs: &[f64]) -> MoleculePool {
    let n_tx = cdf.len().max(1);
    let mut molecules: Vec<SampledMolecule> = Vec::with_capacity(cfg.read_count);

    for read_idx in 0..cfg.read_count {
        let mut rng = ChaCha8Rng::from_seed(derive_rng_seed(
            cfg.seed,
            "molecule",
            &cfg.sample_id,
            read_idx as u64,
        ));
        let u = ((usize_to_f64(read_idx) + rng.gen_range(0.08..0.92))
            / usize_to_f64(cfg.read_count.max(1)))
        .clamp(0.0, 1.0 - 1e-12);
        let mut tx_idx = cdf.partition_point(|&cum| cum <= u).min(n_tx - 1);
        let mut haplotype = if rng.gen_bool(hap_probs[tx_idx].clamp(0.0, 1.0)) {
            Haplotype::H1
        } else {
            Haplotype::H2
        };
        let mut rel_start_permille = rng.gen_range(0..=1000u16);
        let mut is_pre_mrna =
            cfg.pre_mrna_fraction > 0.0 && rng.gen_bool(cfg.pre_mrna_fraction.clamp(0.0, 1.0));
        let is_pcr_duplicate = cfg.pcr_dup_rate > 0.0
            && read_idx > 0
            && rng.gen_bool(cfg.pcr_dup_rate.clamp(0.0, 1.0));

        if is_pcr_duplicate && let Some(prev) = molecules.last().cloned() {
            tx_idx = prev.tx_idx;
            haplotype = prev.haplotype;
            is_pre_mrna = prev.is_pre_mrna;
            rel_start_permille = prev.rel_start_permille;
        }
        let is_chimera = cfg.chimera_rate > 0.0 && rng.gen_bool(cfg.chimera_rate.clamp(0.0, 1.0));
        let chimera_partner_tx_idx = if is_chimera {
            Some((tx_idx + 1) % n_tx)
        } else {
            None
        };
        molecules.push(SampledMolecule {
            mol_idx: read_idx,
            tx_idx,
            haplotype,
            is_pre_mrna,
            is_pcr_duplicate,
            is_chimera,
            chimera_partner_tx_idx,
            rel_start_permille,
        });
    }
    MoleculePool {
        sample_id: cfg.sample_id.clone(),
        seed: cfg.seed,
        molecules,
    }
}

/// Construct an unspliced nascent pre-mRNA transcript and its haplotype trace (`CAMPAREE` model).
#[must_use]
pub fn build_pre_mrna_tx_and_trace(
    tx: &Transcript,
    chrom_seq: &[u8],
    hap: Haplotype,
    variants: &[PhasedVariant],
    editing_sites: &[RnaEditingSite],
) -> (Transcript, Vec<TxBase>) {
    let start_0b = tx.exons.first().map_or(0, |e| e.start_0b);
    let end_0b = tx.exons.last().map_or(chrom_seq.len(), |e| e.end_0b);
    let mut pre_tx = tx.clone();
    pre_tx.tx_id = format!("{}_PRE", tx.tx_id);
    pre_tx.exons = vec![Exon { start_0b, end_0b }];
    pre_tx.event_kind = SpliceEventKind::IntronRetention;
    pre_tx.is_annotated = false;
    let trace = build_haplotype_transcript(&pre_tx, chrom_seq, hap, variants, editing_sites);
    (pre_tx, trace)
}

/// Append a cDNA adapter + chimeric partner tail as soft-clipped bases (`Badread`/`TKSM` model).
pub fn append_chimera_soft_clip<R: Rng + ?Sized>(
    rng: &mut R,
    steps: &mut Vec<ReadBaseStep>,
    partner_trace: &[TxBase],
    strand: Strand,
) {
    const ADAPTER: &[u8] = b"AAGCAGTGGTATCAACGCAGAGTAC";
    let partner_take = partner_trace.len().min(20);
    let mut clip = Vec::with_capacity(12 + partner_take);
    for &b in &ADAPTER[..12] {
        clip.push(ReadBaseStep {
            ref_pos_0b: None,
            base: b,
            qual: b'5',
            is_soft_clip: true,
        });
    }
    for item in partner_trace.iter().take(partner_take) {
        let base = if rng.gen_bool(0.02) { b'A' } else { item.base };
        clip.push(ReadBaseStep {
            ref_pos_0b: None,
            base,
            qual: b'5',
            is_soft_clip: true,
        });
    }
    match strand {
        Strand::Plus => steps.extend(clip),
        Strand::Minus => {
            clip.append(steps);
            *steps = clip;
        }
    }
}

/// Execute a simulation run using a shared or newly drawn `MoleculePool`.
pub fn simulate_run_with_pool(
    cfg: &SimConfig,
    external_ref: Option<ReferenceData>,
    external_vars: Option<Vec<PhasedVariant>>,
    external_de: Option<Vec<DifferentialGeneTruth>>,
    external_pool: Option<MoleculePool>,
) -> Result<(SimRunOutput, MoleculePool), SimError> {
    cfg.validate()?;
    let reference = external_ref.unwrap_or_else(|| build_synthetic_reference(cfg));
    let variants = external_vars.unwrap_or_else(|| synthesize_phased_variants(cfg, &reference));
    let mut editing_sites = synthesize_editing_sites(cfg, &reference, &variants);
    let mut ase_truth = build_gene_ase_priors(cfg, &reference);
    let de_truth =
        external_de.unwrap_or_else(|| build_de_truth(cfg, &reference, &variants, &ase_truth));

    let (mut prepared, _) = prepare_transcripts(
        &reference,
        &variants,
        &editing_sites,
        (&ase_truth, &de_truth),
    )?;
    let (cdf, hap_probs) =
        build_gc_adjusted_cdf(&prepared, &ase_truth, &de_truth, cfg.gc_bias_strength);
    for (p, hp) in prepared.iter_mut().zip(&hap_probs) {
        p.hap_prob_h1 = *hp;
    }
    let mol_pool = external_pool.unwrap_or_else(|| sample_molecule_pool(cfg, &cdf, &hap_probs));

    let thread_pool = rayon::ThreadPoolBuilder::new()
        .num_threads(cfg.threads.max(1))
        .build()
        .map_err(|e| SimError::InvalidInput(format!("rayon pool init failed: {e}")))?;
    let molecules: Result<Vec<MoleculeResult>, SimError> = thread_pool.install(|| {
        mol_pool
            .molecules
            .par_iter()
            .map(|mol| {
                simulate_pooled_molecule(
                    cfg,
                    &reference,
                    &prepared,
                    (&variants, &editing_sites),
                    mol,
                )
            })
            .collect()
    });
    let out = assemble_run_output(
        cfg,
        reference,
        variants,
        (&mut editing_sites, &mut ase_truth, de_truth),
        molecules?,
    );
    Ok((out, mol_pool))
}

fn simulate_pooled_molecule(
    cfg: &SimConfig,
    reference: &ReferenceData,
    prepared: &[PreparedTx],
    sites: (&[PhasedVariant], &[RnaEditingSite]),
    mol: &SampledMolecule,
) -> Result<MoleculeResult, SimError> {
    let (variants, editing_sites) = sites;
    let base_ptx = &prepared[mol.tx_idx.min(prepared.len() - 1)];
    let chrom_seq = reference
        .chrom_seq(&base_ptx.tx.chrom)
        .ok_or_else(|| SimError::InvalidInput(format!("missing chrom {}", base_ptx.tx.chrom)))?;
    let mut rng = ChaCha8Rng::from_seed(derive_rng_seed(
        cfg.seed,
        "seq_mol",
        &cfg.sample_id,
        mol.mol_idx as u64,
    ));

    let (active_ptx, owned_ptx);
    let trace: &[TxBase] = if mol.is_pre_mrna {
        let (pre_tx, pre_trace) = build_pre_mrna_tx_and_trace(
            &base_ptx.tx,
            chrom_seq,
            mol.haplotype,
            variants,
            editing_sites,
        );
        owned_ptx = PreparedTx {
            tx: pre_tx,
            h1_trace: pre_trace.clone(),
            h2_trace: pre_trace,
            hap_prob_h1: base_ptx.hap_prob_h1,
            phase_set: base_ptx.phase_set,
        };
        active_ptx = &owned_ptx;
        &active_ptx.h1_trace
    } else {
        active_ptx = base_ptx;
        match mol.haplotype {
            Haplotype::H1 => &active_ptx.h1_trace,
            Haplotype::H2 => &active_ptx.h2_trace,
        }
    };
    let partner_trace = mol
        .chimera_partner_tx_idx
        .and_then(|idx| prepared.get(idx))
        .map(|p| p.h1_trace.as_slice());

    sequence_pooled_trace(
        &mut rng,
        cfg,
        active_ptx,
        chrom_seq,
        (mol, trace, partner_trace, editing_sites),
    )
}

fn sequence_pooled_trace<R: Rng + ?Sized>(
    rng: &mut R,
    cfg: &SimConfig,
    p_tx: &PreparedTx,
    chrom_seq: &[u8],
    ctx: (
        &SampledMolecule,
        &[TxBase],
        Option<&[TxBase]>,
        &[RnaEditingSite],
    ),
) -> Result<MoleculeResult, SimError> {
    let (mol, trace, partner_trace, editing_sites) = ctx;
    if cfg.read_mode == ReadMode::Sr {
        return sequence_pooled_short(rng, cfg, p_tx, chrom_seq, (mol, trace, editing_sites));
    }
    let qname = format!("{}:L{:06}", cfg.sample_id, mol.mol_idx + 1);
    let (slice_start, slice_end, trunc_permille) =
        select_long_read_span(rng, cfg.read_mode, trace.len(), p_tx.tx.strand);
    let mut ed_hits = Vec::new();
    let mut steps = mutate_slice_to_steps(
        rng,
        cfg,
        &trace[slice_start..slice_end],
        editing_sites,
        &mut ed_hits,
    );
    if let Some(p_tr) = partner_trace {
        append_chimera_soft_clip(rng, &mut steps, p_tr, p_tx.tx.strand);
    } else {
        append_polya_soft_clip(rng, &mut steps, p_tx.tx.strand, cfg.read_mode);
    }
    let mut flag = if p_tx.tx.strand == Strand::Minus {
        0x10
    } else {
        0
    };
    if mol.is_pcr_duplicate {
        flag |= 0x400;
    }
    let meta = make_aln_meta(&qname, p_tx, mol.haplotype, (flag, "*", None, 0));
    let aln = compose_and_verify_alignment(&steps, chrom_seq, &p_tx.tx.exons, meta)?;
    let edited_cnt = ed_hits.iter().filter(|(_, e)| *e).count();
    let row = build_pair_truth_row(
        &qname,
        cfg,
        p_tx,
        (&aln, None),
        (mol.haplotype, edited_cnt, trunc_permille),
    );
    let use_uracil = cfg.uracil_alphabet && cfg.read_mode == ReadMode::OntDrna;
    let fq = to_fastq_record(
        &qname,
        &aln.seq,
        &aln.qual,
        p_tx.tx.strand == Strand::Minus,
        use_uracil,
    );
    Ok(MoleculeResult {
        r1_fq: fq,
        r2_fq: None,
        alns: vec![aln],
        row,
        edited_site_hits: ed_hits,
    })
}

fn sequence_pooled_short<R: Rng + ?Sized>(
    rng: &mut R,
    cfg: &SimConfig,
    p_tx: &PreparedTx,
    chrom_seq: &[u8],
    ctx: (&SampledMolecule, &[TxBase], &[RnaEditingSite]),
) -> Result<MoleculeResult, SimError> {
    let (mol, trace, editing_sites) = ctx;
    let qname = format!("{}:R{:06}", cfg.sample_id, mol.mol_idx + 1);
    let rlen = cfg.read_len.min(trace.len().div_euclid(2).max(30));
    let frag_len = if mol.is_pcr_duplicate {
        f64_to_usize(cfg.frag_len_mean).clamp(rlen + 10, trace.len())
    } else {
        f64_to_usize(sample_normal(rng, cfg.frag_len_mean, cfg.frag_len_sd))
            .clamp(rlen + 10, trace.len())
    };
    let start_max = trace.len().saturating_sub(frag_len);
    let frag_start = (start_max * usize::from(mol.rel_start_permille)).div_euclid(1000);
    let frag_end = (frag_start + frag_len).min(trace.len());
    let mut ed_hits = Vec::new();
    let r1_steps = mutate_slice_to_steps(
        rng,
        cfg,
        &trace[frag_start..frag_start + rlen],
        editing_sites,
        &mut ed_hits,
    );
    let r2_steps = mutate_slice_to_steps(
        rng,
        cfg,
        &trace[frag_end - rlen..frag_end],
        editing_sites,
        &mut ed_hits,
    );
    let discordant =
        cfg.scenario == Some(ScenarioPreset::ShortDiscordantMates) && mol.mol_idx % 5 == 0;
    let (mut aln1, mut aln2) = compose_mate_alignments(
        &qname,
        (&r1_steps, &r2_steps),
        chrom_seq,
        p_tx,
        (mol.haplotype, discordant),
    )?;
    if mol.is_pcr_duplicate {
        aln1.flag |= 0x400;
        aln2.flag |= 0x400;
    }
    let edited_cnt = ed_hits.iter().filter(|(_, e)| *e).count();
    let row = build_pair_truth_row(
        &qname,
        cfg,
        p_tx,
        (&aln1, Some(&aln2)),
        (mol.haplotype, edited_cnt, 0),
    );
    let r1_fq = to_fastq_record(&qname, &aln1.seq, &aln1.qual, false, cfg.uracil_alphabet);
    let r2_fq = to_fastq_record(&qname, &aln2.seq, &aln2.qual, true, cfg.uracil_alphabet);
    Ok(MoleculeResult {
        r1_fq,
        r2_fq: Some(r2_fq),
        alns: vec![aln1, aln2],
        row,
        edited_site_hits: ed_hits,
    })
}

/// Simulate matched sequencing runs across multiple `ReadMode` platforms from the **exact same**
/// biological RNA molecule pool (`SQANTI-SIM` / `TKSM` multi-platform benchmark design).
pub fn simulate_matched_platforms(
    base_cfg: &SimConfig,
    modes: &[ReadMode],
) -> Result<Vec<(ReadMode, SimRunOutput)>, SimError> {
    base_cfg.validate()?;
    if modes.is_empty() {
        return Err(SimError::InvalidInput(String::from(
            "modes slice for simulate_matched_platforms must not be empty",
        )));
    }
    let reference = build_synthetic_reference(base_cfg);
    let variants = synthesize_phased_variants(base_cfg, &reference);
    let mut results = Vec::with_capacity(modes.len());
    let mut shared_pool: Option<MoleculePool> = None;

    for &mode in modes {
        let mut mode_cfg = SimConfig::for_mode(mode);
        mode_cfg.seed = base_cfg.seed;
        mode_cfg.threads = base_cfg.threads;
        mode_cfg.sample_id.clone_from(&base_cfg.sample_id);
        mode_cfg.read_count = base_cfg.read_count;
        mode_cfg.pre_mrna_fraction = base_cfg.pre_mrna_fraction;
        mode_cfg.chimera_rate = base_cfg.chimera_rate;
        mode_cfg.pcr_dup_rate = base_cfg.pcr_dup_rate;
        mode_cfg.gc_bias_strength = base_cfg.gc_bias_strength;
        mode_cfg.nmd_inhibition = base_cfg.nmd_inhibition;
        mode_cfg.monoallelic_gene_count = base_cfg.monoallelic_gene_count;
        mode_cfg.de_gene_count = base_cfg.de_gene_count;

        let (out, pool) = simulate_run_with_pool(
            &mode_cfg,
            Some(reference.clone()),
            Some(variants.clone()),
            None,
            shared_pool.clone(),
        )?;
        if shared_pool.is_none() {
            shared_pool = Some(pool);
        }
        results.push((mode, out));
    }
    Ok(results)
}

pub(crate) fn to_fastq_record(
    qname: &str,
    sam_seq: &[u8],
    sam_qual: &[u8],
    rev_comp: bool,
    uracil_alphabet: bool,
) -> FastqRecord {
    let mut seq = if rev_comp {
        sam_seq
            .iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'T' => b'A',
                b'C' => b'G',
                b'G' => b'C',
                other => other,
            })
            .collect()
    } else {
        sam_seq.to_vec()
    };
    if uracil_alphabet {
        for b in &mut seq {
            if *b == b'T' {
                *b = b'U';
            }
        }
    }
    let qual = if rev_comp {
        sam_qual.iter().copied().rev().collect()
    } else {
        sam_qual.to_vec()
    };
    FastqRecord {
        name: String::from(qname),
        seq,
        qual,
    }
}

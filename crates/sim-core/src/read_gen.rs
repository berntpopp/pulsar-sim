//! Parallel deterministic molecule simulation for short-read (`sr`) and long-read (`ont-drna`, `ont-cdna`, `hifi`) modes.

use rand::Rng;
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::cigar::{
    AlignmentMeta, ReadBaseStep, TruthAlignment, compose_and_verify_alignment, format_cigar,
};
use crate::cohort::{build_de_truth, build_tx_sampling_cdf};
use crate::config::{ReadMode, ScenarioPreset, SimConfig, SimError, derive_rng_seed};
use crate::genome::{
    ReferenceData, SpliceEventKind, Strand, Transcript, build_synthetic_reference,
};
use crate::haplotype::{
    AsjTruth, DifferentialGeneTruth, GeneAseTruth, Haplotype, JunctionTruth, PhasedVariant,
    RnaEditingSite, SpliceOutlierTruth, TxBase, build_cohort_outliers, build_gene_ase_priors,
    build_haplotype_transcript, build_junction_and_asj_tables, synthesize_editing_sites,
    synthesize_phased_variants,
};
use crate::math::{
    f64_to_usize, sample_drna_truncation_fraction, sample_empirical_indel_len, sample_lognormal,
    sample_normal, sample_phred_ascii, sample_polya_len, usize_to_f64,
};

/// Single FASTQ read record.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct FastqRecord {
    /// Read identifier (without leading `@`).
    pub name: String,
    /// Nucleotide sequence (`A/C/G/T` or `A/C/G/U` when `uracil_alphabet` is active).
    pub seq: Vec<u8>,
    /// Phred+33 ASCII quality string.
    pub qual: Vec<u8>,
}

/// Per-molecule ground-truth summary row written to `truth_reads.tsv`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct TruthReadRow {
    pub qname: String,
    pub sample_id: String,
    pub gene_id: String,
    pub tx_id: String,
    pub chrom: String,
    pub strand: Strand,
    pub haplotype: u8,
    pub phase_set: u32,
    pub r1_pos_0b: usize,
    pub r1_cigar: String,
    pub r1_nm: u32,
    pub r2_pos_0b: Option<usize>,
    pub r2_cigar: String,
    pub r2_nm: u32,
    pub event_kind: SpliceEventKind,
    pub edited_loci_count: usize,
    pub trunc_permille: u16,
}

/// Complete output bundle produced by a `pulsar-sim` simulation run.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SimRunOutput {
    pub reference: ReferenceData,
    pub r1_fastq: Vec<FastqRecord>,
    pub r2_fastq: Vec<FastqRecord>,
    pub alignments: Vec<TruthAlignment>,
    pub truth_reads: Vec<TruthReadRow>,
    pub variants: Vec<PhasedVariant>,
    pub editing_sites: Vec<RnaEditingSite>,
    pub ase_truth: Vec<GeneAseTruth>,
    pub asj_truth: Vec<AsjTruth>,
    pub junction_truth: Vec<JunctionTruth>,
    pub outlier_truth: Vec<SpliceOutlierTruth>,
    pub de_truth: Vec<DifferentialGeneTruth>,
}

struct PreparedTx {
    tx: Transcript,
    h1_trace: Vec<TxBase>,
    h2_trace: Vec<TxBase>,
    hap_prob_h1: f64,
    phase_set: u32,
}

struct MoleculeResult {
    r1_fq: FastqRecord,
    r2_fq: Option<FastqRecord>,
    alns: Vec<TruthAlignment>,
    row: TruthReadRow,
    edited_site_hits: Vec<(usize, bool)>,
}

/// Execute a complete deterministic simulation run in memory (`sim-core` has zero filesystem I/O).
pub fn simulate_run(
    cfg: &SimConfig,
    external_ref: Option<ReferenceData>,
    external_vars: Option<Vec<PhasedVariant>>,
) -> Result<SimRunOutput, SimError> {
    simulate_run_with_de(cfg, external_ref, external_vars, None)
}

/// Execute a deterministic simulation run with optional precomputed differential expression weights.
pub fn simulate_run_with_de(
    cfg: &SimConfig,
    external_ref: Option<ReferenceData>,
    external_vars: Option<Vec<PhasedVariant>>,
    external_de: Option<Vec<DifferentialGeneTruth>>,
) -> Result<SimRunOutput, SimError> {
    cfg.validate()?;
    let reference = external_ref.unwrap_or_else(|| build_synthetic_reference(cfg));
    let variants = external_vars.unwrap_or_else(|| synthesize_phased_variants(cfg, &reference));
    let mut editing_sites = synthesize_editing_sites(cfg, &reference, &variants);
    let mut ase_truth = build_gene_ase_priors(cfg, &reference);
    let de_truth =
        external_de.unwrap_or_else(|| build_de_truth(cfg, &reference, &variants, &ase_truth));

    let (prepared, cdf) = prepare_transcripts(
        &reference,
        &variants,
        &editing_sites,
        (&ase_truth, &de_truth),
    )?;
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(cfg.threads.max(1))
        .build()
        .map_err(|e| SimError::InvalidInput(format!("rayon pool init failed: {e}")))?;

    let molecules: Result<Vec<MoleculeResult>, SimError> = pool.install(|| {
        (0..cfg.read_count)
            .into_par_iter()
            .map(|read_idx| {
                simulate_one_molecule(cfg, &reference, (&prepared, &cdf), &editing_sites, read_idx)
            })
            .collect()
    });

    Ok(assemble_run_output(
        cfg,
        reference,
        variants,
        (&mut editing_sites, &mut ase_truth, de_truth),
        molecules?,
    ))
}

fn prepare_transcripts(
    reference: &ReferenceData,
    variants: &[PhasedVariant],
    editing_sites: &[RnaEditingSite],
    priors: (&[GeneAseTruth], &[DifferentialGeneTruth]),
) -> Result<(Vec<PreparedTx>, Vec<f64>), SimError> {
    let (ase_truth, de_truth) = priors;
    let mut valid_txs = Vec::with_capacity(reference.transcripts.len());
    let mut traces = Vec::with_capacity(reference.transcripts.len());
    for (idx, tx) in reference.transcripts.iter().enumerate() {
        let chrom_seq = reference.chrom_seq(&tx.chrom).ok_or_else(|| {
            SimError::InvalidInput(format!(
                "missing chromosome {} for tx {}",
                tx.chrom, tx.tx_id
            ))
        })?;
        let h1_trace =
            build_haplotype_transcript(tx, chrom_seq, Haplotype::H1, variants, editing_sites);
        let h2_trace =
            build_haplotype_transcript(tx, chrom_seq, Haplotype::H2, variants, editing_sites);
        if h1_trace.len() < 40 || h2_trace.len() < 40 {
            continue;
        }
        let phase_set = u32::try_from(idx.div_euclid(2) + 1).unwrap_or(1);
        valid_txs.push(tx.clone());
        traces.push((h1_trace, h2_trace, phase_set));
    }
    if valid_txs.is_empty() {
        return Err(SimError::InvalidInput(String::from(
            "no valid transcripts with length >= 40 bp",
        )));
    }
    let (cdf, hap_probs) = build_tx_sampling_cdf(&valid_txs, ase_truth, de_truth);
    let out = valid_txs
        .into_iter()
        .zip(traces)
        .zip(hap_probs)
        .map(
            |((tx, (h1_trace, h2_trace, phase_set)), hap_prob_h1)| PreparedTx {
                tx,
                h1_trace,
                h2_trace,
                hap_prob_h1,
                phase_set,
            },
        )
        .collect();
    Ok((out, cdf))
}

fn simulate_one_molecule(
    cfg: &SimConfig,
    reference: &ReferenceData,
    tx_table: (&[PreparedTx], &[f64]),
    editing_sites: &[RnaEditingSite],
    read_idx: usize,
) -> Result<MoleculeResult, SimError> {
    let (prepared, cdf) = tx_table;
    let mut rng = ChaCha8Rng::from_seed(derive_rng_seed(
        cfg.seed,
        "molecule",
        &cfg.sample_id,
        read_idx as u64,
    ));
    let u = ((usize_to_f64(read_idx) + rng.gen_range(0.08..0.92))
        / usize_to_f64(cfg.read_count.max(1)))
    .clamp(0.0, 1.0 - 1e-12);
    let tx_idx = cdf.partition_point(|&cum| cum <= u).min(prepared.len() - 1);
    let p_tx = &prepared[tx_idx];
    let chrom_seq = reference
        .chrom_seq(&p_tx.tx.chrom)
        .ok_or_else(|| SimError::InvalidInput(format!("missing chrom {}", p_tx.tx.chrom)))?;

    let hap = if rng.gen_bool(p_tx.hap_prob_h1.clamp(0.0, 1.0)) {
        Haplotype::H1
    } else {
        Haplotype::H2
    };
    let trace = match hap {
        Haplotype::H1 => &p_tx.h1_trace,
        Haplotype::H2 => &p_tx.h2_trace,
    };

    match cfg.read_mode {
        ReadMode::Sr => simulate_short_pair(
            &mut rng,
            cfg,
            p_tx,
            chrom_seq,
            (hap, trace, editing_sites, read_idx),
        ),
        ReadMode::OntCdna | ReadMode::OntDrna | ReadMode::Hifi => simulate_long_molecule(
            &mut rng,
            cfg,
            p_tx,
            chrom_seq,
            (hap, trace, editing_sites, read_idx),
        ),
    }
}

fn simulate_short_pair<R: Rng + ?Sized>(
    rng: &mut R,
    cfg: &SimConfig,
    p_tx: &PreparedTx,
    chrom_seq: &[u8],
    ctx: (Haplotype, &[TxBase], &[RnaEditingSite], usize),
) -> Result<MoleculeResult, SimError> {
    let (hap, trace, editing_sites, read_idx) = ctx;
    let qname = format!("{}:R{:06}", cfg.sample_id, read_idx + 1);
    let rlen = cfg.read_len.min(trace.len().div_euclid(2).max(30));
    let frag_len = f64_to_usize(sample_normal(rng, cfg.frag_len_mean, cfg.frag_len_sd))
        .clamp(rlen + 10, trace.len());
    let start_max = trace.len().saturating_sub(frag_len);
    let frag_start = if start_max == 0 {
        0
    } else {
        rng.gen_range(0..=start_max)
    };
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
        cfg.scenario == Some(ScenarioPreset::ShortDiscordantMates) && read_idx % 5 == 0;
    let (aln1, aln2) = compose_mate_alignments(
        &qname,
        (&r1_steps, &r2_steps),
        chrom_seq,
        p_tx,
        (hap, discordant),
    )?;
    let edited_cnt = ed_hits.iter().filter(|(_, edited)| *edited).count();
    let row = build_pair_truth_row(
        &qname,
        cfg,
        p_tx,
        (&aln1, Some(&aln2)),
        (hap, edited_cnt, 0),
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

fn make_aln_meta(
    qname: &str,
    p_tx: &PreparedTx,
    hap: Haplotype,
    mate_spec: (u16, &str, Option<usize>, i32),
) -> AlignmentMeta {
    let (flag, rnext, pnext_0b, tlen) = mate_spec;
    AlignmentMeta {
        qname: String::from(qname),
        flag,
        chrom: p_tx.tx.chrom.clone(),
        rnext: String::from(rnext),
        pnext_0b,
        tlen,
        xs_strand: p_tx.tx.strand,
        hp: hap.hp_tag(),
        ps: p_tx.phase_set,
        tx_id: p_tx.tx.tx_id.clone(),
        gene_id: p_tx.tx.gene_id.clone(),
    }
}

fn compose_mate_alignments(
    qname: &str,
    mates: (&[ReadBaseStep], &[ReadBaseStep]),
    chrom_seq: &[u8],
    p_tx: &PreparedTx,
    flags: (Haplotype, bool),
) -> Result<(TruthAlignment, TruthAlignment), SimError> {
    let (r1_steps, r2_steps) = mates;
    let (hap, discordant) = flags;
    let r1_pos = r1_steps.iter().find_map(|s| s.ref_pos_0b).unwrap_or(0);
    let r2_pos = r2_steps.iter().find_map(|s| s.ref_pos_0b).unwrap_or(0);
    let tlen =
        i32::try_from(r2_pos.saturating_add(r2_steps.len()).saturating_sub(r1_pos)).unwrap_or(300);
    let flag_proper = if discordant { 0u16 } else { 0x2u16 };
    let m1 = make_aln_meta(
        qname,
        p_tx,
        hap,
        (0x1 | flag_proper | 0x20 | 0x40, "=", Some(r2_pos), tlen),
    );
    let m2 = make_aln_meta(
        qname,
        p_tx,
        hap,
        (0x1 | flag_proper | 0x10 | 0x80, "=", Some(r1_pos), -tlen),
    );
    let aln1 = compose_and_verify_alignment(r1_steps, chrom_seq, &p_tx.tx.exons, m1)?;
    let aln2 = compose_and_verify_alignment(r2_steps, chrom_seq, &p_tx.tx.exons, m2)?;
    Ok((aln1, aln2))
}

fn build_pair_truth_row(
    qname: &str,
    cfg: &SimConfig,
    p_tx: &PreparedTx,
    mate_pair: (&TruthAlignment, Option<&TruthAlignment>),
    meta: (Haplotype, usize, u16),
) -> TruthReadRow {
    let (first_aln, second_aln) = mate_pair;
    let (hap, edited_loci_count, trunc_permille) = meta;
    TruthReadRow {
        qname: String::from(qname),
        sample_id: cfg.sample_id.clone(),
        gene_id: p_tx.tx.gene_id.clone(),
        tx_id: p_tx.tx.tx_id.clone(),
        chrom: p_tx.tx.chrom.clone(),
        strand: p_tx.tx.strand,
        haplotype: hap.hp_tag(),
        phase_set: p_tx.phase_set,
        r1_pos_0b: first_aln.pos_0b,
        r1_cigar: format_cigar(&first_aln.cigar),
        r1_nm: first_aln.nm,
        r2_pos_0b: second_aln.map(|a| a.pos_0b),
        r2_cigar: second_aln.map_or_else(|| String::from("*"), |a| format_cigar(&a.cigar)),
        r2_nm: second_aln.map_or(0, |a| a.nm),
        event_kind: p_tx.tx.event_kind,
        edited_loci_count,
        trunc_permille,
    }
}

fn simulate_long_molecule<R: Rng + ?Sized>(
    rng: &mut R,
    cfg: &SimConfig,
    p_tx: &PreparedTx,
    chrom_seq: &[u8],
    ctx: (Haplotype, &[TxBase], &[RnaEditingSite], usize),
) -> Result<MoleculeResult, SimError> {
    let (hap, trace, editing_sites, read_idx) = ctx;
    let qname = format!("{}:L{:06}", cfg.sample_id, read_idx + 1);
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
    append_polya_soft_clip(rng, &mut steps, p_tx.tx.strand, cfg.read_mode);

    let flag = if p_tx.tx.strand == Strand::Minus {
        0x10
    } else {
        0
    };
    let meta = make_aln_meta(&qname, p_tx, hap, (flag, "*", None, 0));
    let aln = compose_and_verify_alignment(&steps, chrom_seq, &p_tx.tx.exons, meta)?;
    let edited_cnt = ed_hits.iter().filter(|(_, edited)| *edited).count();
    let row = build_pair_truth_row(
        &qname,
        cfg,
        p_tx,
        (&aln, None),
        (hap, edited_cnt, trunc_permille),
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

fn select_long_read_span<R: Rng + ?Sized>(
    rng: &mut R,
    mode: ReadMode,
    tx_len: usize,
    strand: Strand,
) -> (usize, usize, u16) {
    if mode == ReadMode::OntDrna {
        let trunc_frac = sample_drna_truncation_fraction(rng);
        let keep_len = f64_to_usize((1.0 - trunc_frac) * usize_to_f64(tx_len)).clamp(60, tx_len);
        let actual_trunc = 1.0 - (usize_to_f64(keep_len) / usize_to_f64(tx_len));
        let permille = u16::try_from(f64_to_usize((actual_trunc * 1000.0).round())).unwrap_or(0);
        return match strand {
            Strand::Plus => (tx_len - keep_len, tx_len, permille),
            Strand::Minus => (0, keep_len, permille),
        };
    }
    let target = f64_to_usize(sample_lognormal(rng, 6.25, 0.25)).clamp(80, tx_len);
    let max_start = tx_len.saturating_sub(target);
    let start = if max_start == 0 {
        0
    } else {
        rng.gen_range(0..=max_start)
    };
    (start, start + target, 0)
}

fn append_polya_soft_clip<R: Rng + ?Sized>(
    rng: &mut R,
    steps: &mut Vec<ReadBaseStep>,
    strand: Strand,
    mode: ReadMode,
) {
    let polya_len = sample_polya_len(rng).min(24);
    let qual = match mode {
        ReadMode::OntDrna | ReadMode::OntCdna => b'5',
        ReadMode::Sr | ReadMode::Hifi => b'I',
    };
    let tail_step = |base: u8| ReadBaseStep {
        ref_pos_0b: None,
        base,
        qual,
        is_soft_clip: true,
    };
    match strand {
        Strand::Plus => steps.extend(std::iter::repeat_n(tail_step(b'A'), polya_len)),
        Strand::Minus => {
            let mut prefix: Vec<ReadBaseStep> =
                std::iter::repeat_n(tail_step(b'T'), polya_len).collect();
            prefix.append(steps);
            *steps = prefix;
        }
    }
}

fn mutate_slice_to_steps<R: Rng + ?Sized>(
    rng: &mut R,
    cfg: &SimConfig,
    slice: &[TxBase],
    editing_sites: &[RnaEditingSite],
    ed_hits: &mut Vec<(usize, bool)>,
) -> Vec<ReadBaseStep> {
    let mut out = Vec::with_capacity(slice.len() + 8);
    let total = slice.len();
    let mut skip_del = 0usize;
    for (idx, item) in slice.iter().enumerate() {
        if skip_del > 0 && idx + 3 < total && item.ref_pos_0b.is_some() {
            skip_del -= 1;
            continue;
        }
        let at_end = idx < 4 || idx + 6 >= total;
        let hp_mult = if is_homopolymer_context(slice, idx) {
            cfg.homopolymer_indel_multiplier
        } else {
            1.0
        };
        if !at_end && item.ref_pos_0b.is_some() && rng.gen_range(0.0..1.0) < cfg.del_rate * hp_mult
        {
            skip_del = sample_empirical_indel_len(rng) - 1;
            continue;
        }
        let mut base = item.base;
        if let Some(ed_idx) = item.editing_site_idx {
            let edited = rng.gen_range(0.0..1.0) < editing_sites[ed_idx].phi_truth;
            if edited {
                base = editing_sites[ed_idx].edited_base;
            }
            ed_hits.push((ed_idx, edited));
        }
        if rng.gen_range(0.0..1.0) < cfg.sub_rate {
            base = substitute_base(base, rng.gen_range(0..3));
        }
        let qual = sample_phred_ascii(rng, cfg.read_mode, idx, total);
        out.push(ReadBaseStep {
            ref_pos_0b: item.ref_pos_0b,
            base,
            qual,
            is_soft_clip: false,
        });
        if !at_end && rng.gen_range(0.0..1.0) < cfg.ins_rate * hp_mult {
            let ins_len = sample_empirical_indel_len(rng);
            for _ in 0..ins_len {
                out.push(ReadBaseStep {
                    ref_pos_0b: None,
                    base,
                    qual,
                    is_soft_clip: false,
                });
            }
        }
    }
    if out.iter().all(|s| s.ref_pos_0b.is_none()) && !slice.is_empty() {
        out.push(ReadBaseStep {
            ref_pos_0b: slice[0].ref_pos_0b,
            base: slice[0].base,
            qual: b'I',
            is_soft_clip: false,
        });
    }
    out
}

fn is_homopolymer_context(slice: &[TxBase], idx: usize) -> bool {
    idx + 4 <= slice.len()
        && slice[idx + 1..idx + 4]
            .iter()
            .all(|t| t.base == slice[idx].base)
}

const fn substitute_base(base: u8, choice: u8) -> u8 {
    match (base, choice % 3) {
        (b'A', 0) | (b'G' | b'T', 1) => b'C',
        (b'A', 1) | (b'C', 0) | (b'T', 2) => b'G',
        (b'A' | b'C', _) | (b'G', 2) => b'T',
        _ => b'A',
    }
}

fn to_fastq_record(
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

fn assemble_run_output(
    cfg: &SimConfig,
    reference: ReferenceData,
    variants: Vec<PhasedVariant>,
    tables: (
        &mut [RnaEditingSite],
        &mut [GeneAseTruth],
        Vec<DifferentialGeneTruth>,
    ),
    molecules: Vec<MoleculeResult>,
) -> SimRunOutput {
    let (editing_sites, gene_ase_rows, de_truth) = tables;
    let mut r1_fastq = Vec::with_capacity(molecules.len());
    let mut r2_fastq = Vec::new();
    let mut alignments = Vec::with_capacity(molecules.len() * 2);
    let mut truth_reads = Vec::with_capacity(molecules.len());

    for mol in molecules {
        for (site_idx, edited) in mol.edited_site_hits {
            if let Some(site) = editing_sites.get_mut(site_idx) {
                site.total_reads += 1;
                if edited {
                    site.edited_reads += 1;
                }
            }
        }
        if let Some(gene_row) = gene_ase_rows
            .iter_mut()
            .find(|g| g.gene_id == mol.row.gene_id)
        {
            if mol.row.haplotype == 1 {
                gene_row.h1_reads += 1;
            } else {
                gene_row.h2_reads += 1;
            }
        }
        r1_fastq.push(mol.r1_fq);
        if let Some(r2) = mol.r2_fq {
            r2_fastq.push(r2);
        }
        alignments.extend(mol.alns);
        truth_reads.push(mol.row);
    }

    let (junction_truth, splice_asj_rows) = build_junction_and_asj_tables(&reference, &alignments);
    let outlier_truth = build_cohort_outliers(cfg, &junction_truth);

    SimRunOutput {
        reference,
        r1_fastq,
        r2_fastq,
        alignments,
        truth_reads,
        variants,
        editing_sites: editing_sites.to_vec(),
        ase_truth: gene_ase_rows.to_vec(),
        asj_truth: splice_asj_rows,
        junction_truth,
        outlier_truth,
        de_truth,
    }
}

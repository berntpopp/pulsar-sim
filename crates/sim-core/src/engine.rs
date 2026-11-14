//! Single streaming simulation engine: plan once, emit molecules in ordered parallel chunks.

use std::collections::{HashMap, HashSet};

use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
use rayon::prelude::*;

use crate::cigar::extract_cigar_introns;
use crate::cohort::{
    append_noise_junctions, build_de_truth, build_junction_and_asj_tables, build_tx_sampling_cdf,
};
use crate::config::{ReadMode, SimConfig, SimError, derive_rng_seed};
use crate::event_apply::apply_events;
use crate::events::{
    DogTruth, EventOutcome, EventSpec, EventTruth, finalize_events, merge_causal_variants,
};
use crate::expression::{ExprUnits, ExpressionPlan, TpmTable, baseline_expression};
use crate::fusion::{FusionModel, FusionTruth};
use crate::fusion_lift::{lift_molecule, support};
use crate::genome::{ReferenceData, SpliceEventKind, build_synthetic_reference};
use crate::haplotype::{
    DifferentialGeneTruth, GeneAseTruth, Haplotype, PhasedVariant, RnaEditingSite, TxBase,
    build_gene_ase_priors, build_haplotype_transcript, synthesize_editing_sites,
    synthesize_phased_variants,
};
use crate::library::{sequence_molecule, sequence_short};
use crate::math::usize_to_f64;
use crate::molecules::{SampledMolecule, build_dog_window, build_pre_mrna_window, sample_molecule};
use crate::read_gen::{MoleculeResult, PreparedTx, SimRunOutput, prepare_one, prepare_transcripts};
use crate::sites::SiteIndex;
use crate::splice_noise::noisy_tx;
use crate::trace_window::LazyTrace;

/// Molecules simulated per ordered parallel chunk (bounds peak memory independent of `read_count`).
pub const CHUNK_MOLECULES: usize = 1 << 15;

/// Immutable per-sample plan: reference, haplotypes, truth priors, and the sampling table.
#[derive(Debug)]
pub struct RunPlan {
    /// Reference genome and (event-injected) transcript annotation.
    pub reference: ReferenceData,
    /// Phased germline variants.
    pub variants: Vec<PhasedVariant>,
    /// RNA editing sites (excluded from variants).
    pub editing_sites: Vec<RnaEditingSite>,
    /// Per-gene allelic expression priors.
    pub ase_truth: Vec<GeneAseTruth>,
    /// Per-gene expression / DE truth.
    pub de_truth: Vec<DifferentialGeneTruth>,
    /// Applied `[[event]]` specs (truth rows, causal variants, `DoG` regions).
    pub events: EventOutcome,
    pub(crate) prepared: Vec<PreparedTx>,
    pub(crate) cdf: Vec<f64>,
    pub(crate) site_index: SiteIndex,
    chrom_idx: HashMap<String, usize>,
}

impl RunPlan {
    pub(crate) fn chrom_seq(&self, name: &str) -> Option<&[u8]> {
        self.chrom_idx
            .get(name)
            .map(|&i| self.reference.chroms[i].seq.as_slice())
    }

    /// Expected molecules of transcript `idx` in this run (`read_count x` its sampling probability).
    pub(crate) fn expected_molecules(&self, cfg: &SimConfig, idx: usize) -> f64 {
        let hi = self.cdf.get(idx).copied().unwrap_or(0.0);
        let lo = idx
            .checked_sub(1)
            .and_then(|i| self.cdf.get(i))
            .copied()
            .unwrap_or(0.0);
        let total = self
            .cdf
            .last()
            .copied()
            .unwrap_or(1.0)
            .max(f64::MIN_POSITIVE);
        (hi - lo) / total * usize_to_f64(cfg.read_count)
    }

    pub(crate) fn trace(&self, p_tx: &PreparedTx, hap: Haplotype) -> Vec<TxBase> {
        let seq = self.chrom_seq(&p_tx.tx.chrom).unwrap_or(&[]);
        let sites = (&*self.variants, &*self.editing_sites, &self.site_index);
        build_haplotype_transcript(&p_tx.tx, seq, hap, sites)
    }

    /// Replace the sampling table with one built from a per-sample expression plan.
    ///
    /// Event expectations (`expected_aaf`, overridden `pi_truth`) are recomputed from the new table.
    pub fn set_expression(&mut self, cfg: &SimConfig, expr: &ExpressionPlan) {
        // Restore event `pi` priors: `set_expectations` overwrote them with realised fractions.
        self.events.override_ase(&mut self.ase_truth);
        let (cdf, hap_probs) = build_tx_sampling_cdf(cfg, &self.prepared, &self.ase_truth, expr);
        for (p, hp) in self.prepared.iter_mut().zip(hap_probs) {
            p.hap_prob_h1 = hp;
        }
        self.cdf = cdf;
        self.events
            .set_expectations(&self.prepared, &self.cdf, &mut self.ase_truth);
    }
}

impl RunPlan {
    /// Fork a plan with `specs` (a sample's private `[[event]]`s) applied on top of this plan's
    /// events. The chromosome sequences are *moved* into the fork (no genome copy) and must be
    /// returned with [`RunPlan::rejoin`]; transcripts untouched by the private events and their
    /// causal variants reuse their prepared entries. `genotype` (a cohort sample's own phased
    /// variants) replaces the plan's germline variants: editing sites on them are dropped and every
    /// transcript is re-prepared. Call [`RunPlan::set_expression`] before streaming the fork.
    pub fn fork_with_events(
        &mut self,
        cfg: &SimConfig,
        specs: &[EventSpec],
        genotype: Option<Vec<PhasedVariant>>,
    ) -> Result<Self, SimError> {
        let mut reference = ReferenceData {
            chroms: std::mem::take(&mut self.reference.chroms),
            transcripts: self.reference.transcripts.clone(),
            cds: std::mem::take(&mut self.reference.cds),
        };
        let ev_cfg = SimConfig {
            event: specs.to_vec(),
            ..cfg.clone()
        };
        let private = match apply_events(&ev_cfg, &mut reference) {
            Ok(p) => p,
            Err(e) => {
                self.reference.chroms = reference.chroms;
                self.reference.cds = reference.cds;
                return Err(e);
            }
        };
        let regenotyped = genotype.is_some();
        let (variants, editing_sites) = self.fork_sites(genotype, &private.causal);
        let site_index = SiteIndex::new(&variants, &editing_sites);
        let mut ase_truth = self.ase_truth.clone();
        private.override_ase(&mut ase_truth);
        let sites = (&*variants, &*editing_sites, &site_index);
        let prepared = if regenotyped {
            prepare_transcripts(&reference, sites)
        } else {
            Ok(self.reprepare(&reference, &private.causal, sites))
        };
        let mut prepared = match prepared {
            Ok(p) => p,
            Err(e) => {
                self.reference.chroms = reference.chroms;
                return Err(e);
            }
        };
        let events = self.events.extended(private);
        attach_events(&mut prepared, &events);
        Ok(Self {
            reference,
            variants,
            editing_sites,
            ase_truth,
            de_truth: self.de_truth.clone(),
            events,
            prepared,
            cdf: Vec::new(),
            site_index,
            chrom_idx: self.chrom_idx.clone(),
        })
    }

    /// A fork's variants (`genotype` or this plan's, plus causal ones) and editing sites not at a new variant.
    fn fork_sites(
        &self,
        genotype: Option<Vec<PhasedVariant>>,
        causal: &[PhasedVariant],
    ) -> (Vec<PhasedVariant>, Vec<RnaEditingSite>) {
        let regenotyped = genotype.is_some();
        let base = genotype.map_or_else(
            || self.variants.clone(),
            |g| merge_causal_variants(g, &self.events.causal),
        );
        let variants = merge_causal_variants(base, causal);
        let new = if regenotyped { &variants } else { causal };
        let blocked: HashSet<(&str, usize)> =
            new.iter().map(|v| (v.chrom.as_str(), v.pos_0b)).collect();
        let editing_sites = self
            .editing_sites
            .iter()
            .filter(|e| !blocked.contains(&(e.chrom.as_str(), e.pos_0b)))
            .cloned()
            .collect();
        (variants, editing_sites)
    }

    /// Take back the chromosome sequences (and CDS map) lent to a [`RunPlan::fork_with_events`] fork.
    pub fn rejoin(&mut self, fork: Self) {
        self.reference.chroms = fork.reference.chroms;
        self.reference.cds = fork.reference.cds;
    }

    /// Prepared transcripts for a forked `reference`: reuse entries whose transcript is unchanged
    /// and does not overlap a new causal variant; prepare the rest.
    fn reprepare(
        &self,
        reference: &ReferenceData,
        causal: &[PhasedVariant],
        sites: (&[PhasedVariant], &[RnaEditingSite], &SiteIndex),
    ) -> Vec<PreparedTx> {
        let shared: HashMap<&str, &PreparedTx> = self
            .prepared
            .iter()
            .map(|p| (p.tx.tx_id.as_str(), p))
            .collect();
        let touched = |tx: &crate::genome::Transcript| {
            let (start, end) = (
                tx.exons.first().map_or(0, |e| e.start_0b),
                tx.exons.last().map_or(0, |e| e.end_0b),
            );
            causal
                .iter()
                .any(|c| c.chrom == tx.chrom && c.pos_0b < end && start < c.pos_0b + c.ref_len())
        };
        reference
            .transcripts
            .iter()
            .enumerate()
            .filter_map(|(idx, tx)| {
                let same = self.reference.transcripts.get(idx) == Some(tx) && !touched(tx);
                if same {
                    shared.get(tx.tx_id.as_str()).map(|p| (*p).clone())
                } else {
                    prepare_one(reference, idx, sites)
                }
            })
            .collect()
    }
}

/// `DoG` decay lengths, and fused transcripts (virtual contig, full length for sampling weights).
fn attach_events(prepared: &mut [PreparedTx], events: &EventOutcome) {
    for p in prepared {
        p.dog_decay_len = events.dog_decay(&p.tx.tx_id);
        if let Some(m) = events.fusion(&p.tx.tx_id) {
            p.tx = m.vtx.clone();
        }
    }
}

/// Build the per-sample plan (reference, variants, editing, priors, transcript sampling table).
///
/// `external_tpm` (gene or transcript id -> TPM) replaces the default log-normal baseline.
pub fn plan_run(
    cfg: &SimConfig,
    external_ref: Option<ReferenceData>,
    external_vars: Option<Vec<PhasedVariant>>,
    external_tpm: Option<&TpmTable>,
) -> Result<RunPlan, SimError> {
    cfg.validate()?;
    let mut reference = external_ref.unwrap_or_else(|| build_synthetic_reference(cfg));
    let base_vars = external_vars.unwrap_or_else(|| synthesize_phased_variants(cfg, &reference));
    let events = apply_events(cfg, &mut reference)?;
    let variants = merge_causal_variants(base_vars, &events.causal);
    let editing_sites = synthesize_editing_sites(cfg, &reference, &variants);
    let mut ase_truth = build_gene_ase_priors(cfg, &reference);
    events.override_ase(&mut ase_truth);
    let (baseline, tx_scale) = baseline_expression(cfg, &reference, external_tpm);
    let de_truth = build_de_truth(cfg, &reference, &variants, &ase_truth, &baseline);
    let site_index = SiteIndex::new(&variants, &editing_sites);
    let mut prepared = prepare_transcripts(&reference, (&variants, &editing_sites, &site_index))?;
    attach_events(&mut prepared, &events);
    let chrom_idx = reference
        .chroms
        .iter()
        .enumerate()
        .map(|(i, c)| (c.name.clone(), i))
        .collect();
    let expr = ExpressionPlan {
        units: ExprUnits::Tpm,
        gene_weight: de_truth
            .iter()
            .map(|d| (d.gene_id.clone(), d.case_tpm))
            .collect(),
        tx_scale,
    };
    let mut plan = RunPlan {
        reference,
        variants,
        editing_sites,
        ase_truth,
        de_truth,
        events,
        prepared,
        cdf: Vec::new(),
        site_index,
        chrom_idx,
    };
    plan.set_expression(cfg, &expr);
    Ok(plan)
}

/// Streaming per-sample truth counters accumulated chunk by chunk.
#[derive(Debug, Default)]
pub struct RunTally {
    /// Total molecules emitted.
    pub molecules: usize,
    /// Total alignment records emitted.
    pub alignments: usize,
    editing: Vec<(usize, usize)>,
    gene_hap: HashMap<String, (usize, usize)>,
    tx_hap: HashMap<String, (usize, usize)>,
    junction_hap: HashMap<(String, usize, usize), (usize, usize)>,
    /// Junctions seen in splicing-noise molecules -> `(gene_id, tx_id, strand)`.
    noise_jx: HashMap<(String, usize, usize), (String, String, crate::genome::Strand)>,
    /// Fusion transcript -> `(split reads, spanning pairs)`.
    fusion_support: HashMap<String, (usize, usize)>,
}

impl RunTally {
    /// Molecules (fragments / long reads, PCR duplicates included) originating from `gene_id`.
    #[must_use]
    pub fn gene_molecules(&self, gene_id: &str) -> usize {
        self.gene_hap.get(gene_id).map_or(0, |&(h1, h2)| h1 + h2)
    }

    /// Alignment records spliced across intron `[start_0b, end_0b)` on `chrom`.
    #[must_use]
    pub fn junction_reads(&self, chrom: &str, start_0b: usize, end_0b: usize) -> usize {
        self.junction_hap
            .get(&(String::from(chrom), start_0b, end_0b))
            .map_or(0, |&(h1, h2)| h1 + h2)
    }

    /// Remember the junctions of a splicing-noise molecule for its `truth_junctions.tsv` rows.
    fn record_noise(&mut self, mol: &MoleculeResult) {
        if mol.row.event_kind != SpliceEventKind::SplicingNoise {
            return;
        }
        for aln in &mol.alns {
            for (s, e) in extract_cigar_introns(aln.pos_0b, &aln.cigar) {
                self.noise_jx
                    .entry((aln.chrom.clone(), s, e))
                    .or_insert_with(|| {
                        (
                            mol.row.gene_id.clone(),
                            mol.row.tx_id.clone(),
                            mol.row.strand,
                        )
                    });
            }
        }
    }

    fn absorb(&mut self, chunk: &[MoleculeResult]) {
        for mol in chunk {
            self.molecules += 1;
            for &(site, edited) in &mol.edited_site_hits {
                if let Some(slot) = self.editing.get_mut(site) {
                    slot.1 += 1;
                    slot.0 += usize::from(edited);
                }
            }
            bump_key(&mut self.gene_hap, &mol.row.gene_id, mol.row.haplotype);
            bump_key(&mut self.tx_hap, &mol.row.tx_id, mol.row.haplotype);
            self.record_noise(mol);
            if mol.row.event_kind == SpliceEventKind::Fusion {
                let (split, spanning) = support(&mol.alns);
                let slot = self
                    .fusion_support
                    .entry(mol.row.tx_id.clone())
                    .or_default();
                (slot.0, slot.1) = (slot.0 + split, slot.1 + spanning);
            }
            for aln in &mol.alns {
                self.alignments += 1;
                for (s, e) in extract_cigar_introns(aln.pos_0b, &aln.cigar) {
                    let j = self
                        .junction_hap
                        .entry((aln.chrom.clone(), s, e))
                        .or_default();
                    bump(j, aln.hp);
                }
            }
        }
    }
}

/// `bump` the counter for `key`, allocating the key only the first time it is seen.
fn bump_key(map: &mut HashMap<String, (usize, usize)>, key: &str, hp: u8) {
    if let Some(slot) = map.get_mut(key) {
        bump(slot, hp);
    } else {
        let mut slot = (0, 0);
        bump(&mut slot, hp);
        map.insert(String::from(key), slot);
    }
}

const fn bump(slot: &mut (usize, usize), hp: u8) {
    if hp == 2 {
        slot.1 += 1;
    } else {
        slot.0 += 1;
    }
}

/// Per-sample truth tables finalized from a plan and its streaming tally.
#[derive(Debug, Clone, PartialEq)]
pub struct RunTruth {
    /// Editing sites with observed edited/total read counts.
    pub editing_sites: Vec<RnaEditingSite>,
    /// Gene ASE priors with observed `H1`/`H2` molecule counts.
    pub ase_truth: Vec<GeneAseTruth>,
    /// Allele-specific junction table.
    pub asj_truth: Vec<crate::haplotype::AsjTruth>,
    /// Junction truth table.
    pub junction_truth: Vec<crate::haplotype::JunctionTruth>,
    /// Splicing outlier truth table.
    pub outlier_truth: Vec<crate::haplotype::SpliceOutlierTruth>,
    /// Biological event truth with observed haplotype molecule counts.
    pub event_truth: Vec<EventTruth>,
    /// Downstream-of-gene readthrough truth.
    pub dog_truth: Vec<DogTruth>,
    /// Gene fusion truth with observed molecules and junction support.
    pub fusion_truth: Vec<FusionTruth>,
}

/// Simulate one molecule from the plan (pure function of `(cfg.seed, sample_id, mol_idx)`).
/// Redraws allowed for a molecule whose read cannot be anchored to the reference.
const MAX_ANCHOR_ATTEMPTS: u64 = 16;

/// Simulate one molecule, redrawing its sequencing randomness and fragment position when a read
/// lies wholly inside inserted haplotype sequence (attempt 0 keeps the original seed).
fn simulate_molecule(
    cfg: &SimConfig,
    plan: &RunPlan,
    mol: &SampledMolecule,
) -> Result<MoleculeResult, SimError> {
    let mut last = None;
    for attempt in 0..MAX_ANCHOR_ATTEMPTS {
        let item = (mol.mol_idx as u64) ^ (attempt << 48);
        let mut rng =
            ChaCha8Rng::from_seed(derive_rng_seed(cfg.seed, "seq_mol", &cfg.sample_id, item));
        let moved;
        let m = if attempt == 0 {
            mol
        } else {
            moved = SampledMolecule {
                rel_start_permille: rng.gen_range(0..=1000),
                ..mol.clone()
            };
            &moved
        };
        match simulate_molecule_once(cfg, plan, m, &mut rng) {
            Err(SimError::UnanchoredRead(q)) => last = Some(q),
            other => return other,
        }
    }
    Err(SimError::UnanchoredRead(last.unwrap_or_default()))
}

fn simulate_molecule_once(
    cfg: &SimConfig,
    plan: &RunPlan,
    mol: &SampledMolecule,
    rng: &mut ChaCha8Rng,
) -> Result<MoleculeResult, SimError> {
    let base_ptx = &plan.prepared[mol.tx_idx.min(plan.prepared.len() - 1)];
    let partner = mol
        .chimera_partner_tx_idx
        .and_then(|i| plan.prepared.get(i))
        .map(|p| plan.trace(p, Haplotype::H1));
    if let Some(model) = (base_ptx.tx.event_kind == SpliceEventKind::Fusion)
        .then(|| plan.events.fusion(&base_ptx.tx.tx_id))
        .flatten()
    {
        return simulate_fusion(cfg, plan, model, (base_ptx, mol, partner.as_deref()), rng);
    }
    let chrom_seq = plan
        .chrom_seq(&base_ptx.tx.chrom)
        .ok_or_else(|| SimError::InvalidInput(format!("missing chrom {}", base_ptx.tx.chrom)))?;
    let pre_ptx;
    let active = if let Some(decay_len) = base_ptx.dog_decay_len {
        pre_ptx = build_dog_window(cfg, base_ptx, mol, decay_len);
        &pre_ptx
    } else if mol.is_pre_mrna {
        pre_ptx = build_pre_mrna_window(cfg, base_ptx, mol, chrom_seq.len());
        &pre_ptx
    } else if let Some(noisy) = noisy_tx(
        rng,
        cfg,
        plan.expected_molecules(cfg, mol.tx_idx),
        base_ptx,
        chrom_seq,
    ) {
        pre_ptx = noisy;
        &pre_ptx
    } else {
        base_ptx
    };
    if cfg.read_mode == ReadMode::Sr {
        // A fragment reads a few hundred bases: build only that window of the haplotype trace.
        let sites = (&*plan.variants, &*plan.editing_sites, &plan.site_index);
        let trace = LazyTrace::new(&active.tx, chrom_seq, mol.haplotype, sites);
        return sequence_short(
            rng,
            cfg,
            active,
            chrom_seq,
            (mol, &trace, &plan.editing_sites),
        );
    }
    let trace = plan.trace(active, mol.haplotype);
    let ctx = (
        mol,
        trace.as_slice(),
        partner.as_deref(),
        &*plan.editing_sites,
    );
    sequence_molecule(rng, cfg, active, chrom_seq, ctx)
}

/// Sequence a fusion molecule on its virtual contig, then lift the reads to the genome.
fn simulate_fusion(
    cfg: &SimConfig,
    plan: &RunPlan,
    model: &FusionModel,
    ctx: (&PreparedTx, &SampledMolecule, Option<&[TxBase]>),
    rng: &mut ChaCha8Rng,
) -> Result<MoleculeResult, SimError> {
    let (vptx, mol, partner) = ctx;
    let seq_of = |c: &str| plan.chrom_seq(c);
    let sites = (&*plan.variants, &*plan.editing_sites, &plan.site_index);
    let trace = model.trace(&seq_of, mol.haplotype, sites);
    let ctx = (mol, trace.as_slice(), partner, &*plan.editing_sites);
    let virt = sequence_molecule(rng, cfg, vptx, &model.vseq, ctx)?;
    lift_molecule(model, &seq_of, virt)
}

/// Stream all molecules in ordered chunks to `sink`; output is identical for any thread count.
///
/// Chunk `k + 1` is generated while chunk `k` is tallied and written, on the same pool.
pub fn stream_run<F>(cfg: &SimConfig, plan: &RunPlan, mut sink: F) -> Result<RunTally, SimError>
where
    F: FnMut(&[MoleculeResult]) -> Result<(), SimError> + Send,
{
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(cfg.threads.max(1))
        .build()
        .map_err(|e| SimError::InvalidInput(format!("rayon pool init failed: {e}")))?;
    let mut tally = RunTally {
        editing: vec![(0, 0); plan.editing_sites.len()],
        ..RunTally::default()
    };
    let generate = |start: usize| -> Result<Vec<MoleculeResult>, SimError> {
        let end = (start + CHUNK_MOLECULES).min(cfg.read_count);
        (start..end)
            .into_par_iter()
            .map(|idx| {
                simulate_molecule(
                    cfg,
                    plan,
                    &sample_molecule(cfg, &plan.cdf, &plan.prepared, idx),
                )
            })
            .collect()
    };
    pool.install(|| {
        let mut ready: Option<Vec<MoleculeResult>> = None;
        let mut start = 0usize;
        loop {
            let (next, written) = rayon::join(
                || {
                    (start < cfg.read_count)
                        .then(|| generate(start))
                        .transpose()
                },
                || {
                    ready.take().map_or(Ok(()), |chunk| {
                        tally.absorb(&chunk);
                        sink(&chunk)
                    })
                },
            );
            written?;
            ready = next?;
            if ready.is_none() {
                return Ok(tally);
            }
            start += CHUNK_MOLECULES;
        }
    })
}

/// Finalize truth tables from the plan priors and the observed streaming tally.
#[must_use]
pub fn finalize_truth(cfg: &SimConfig, plan: &RunPlan, tally: &RunTally) -> RunTruth {
    let mut editing_sites = plan.editing_sites.clone();
    for (site, &(edited, total)) in editing_sites.iter_mut().zip(&tally.editing) {
        site.edited_reads = edited;
        site.total_reads = total;
    }
    let mut ase_truth = plan.ase_truth.clone();
    for g in &mut ase_truth {
        if let Some(&(h1, h2)) = tally.gene_hap.get(&g.gene_id) {
            g.h1_reads = h1;
            g.h2_reads = h2;
        }
    }
    let (mut junction_truth, asj_rows) =
        build_junction_and_asj_tables(&plan.reference, &tally.junction_hap);
    append_noise_junctions(
        &plan.reference,
        &mut junction_truth,
        &tally.noise_jx,
        &tally.junction_hap,
    );
    let (event_truth, dog_truth) = finalize_events(&plan.events, &tally.tx_hap, &tally.gene_hap);
    RunTruth {
        event_truth,
        dog_truth,
        fusion_truth: finalize_fusions(cfg, plan, tally),
        editing_sites,
        ase_truth,
        asj_truth: asj_rows,
        junction_truth,
        // Outliers are a cohort concept: rows live in `cohort/truth_*_outliers.tsv`, never per sample.
        outlier_truth: Vec::new(),
    }
}

fn finalize_fusions(cfg: &SimConfig, plan: &RunPlan, tally: &RunTally) -> Vec<FusionTruth> {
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

/// Execute a complete simulation run in memory (small runs, tests, scoring fixtures).
pub fn simulate_run(
    cfg: &SimConfig,
    external_ref: Option<ReferenceData>,
    external_vars: Option<Vec<PhasedVariant>>,
) -> Result<SimRunOutput, SimError> {
    let plan = plan_run(cfg, external_ref, external_vars, None)?;
    let mut out = SimRunOutput::empty(&plan);
    let tally = stream_run(cfg, &plan, |chunk| {
        out.extend_from_chunk(chunk);
        Ok(())
    })?;
    out.set_truth(finalize_truth(cfg, &plan, &tally));
    Ok(out)
}

/// Simulate matched runs across several platforms from the **same** biological molecules.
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
    modes
        .iter()
        .map(|&mode| {
            let cfg = base_cfg.with_platform(mode);
            simulate_run(&cfg, Some(reference.clone()), Some(variants.clone())).map(|o| (mode, o))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cigar::verify_read_invariant;

    #[test]
    fn reads_inside_large_insertions_are_redrawn_not_fatal() {
        let mut cfg = SimConfig::for_mode(ReadMode::Sr);
        cfg.read_count = 3000;
        cfg.read_len = 50;
        cfg.frag_len_mean = 120.0;
        cfg.frag_len_sd = 10.0;
        let reference = build_synthetic_reference(&cfg);
        let tx = reference
            .transcripts
            .iter()
            .max_by_key(|t| t.exons.iter().map(|e| e.len()).max())
            .expect("tx");
        let exon = tx.exons.iter().max_by_key(|e| e.len()).expect("exon");
        let pos = exon.start_0b + (exon.len() >> 1);
        let seq = reference.chrom_seq(&tx.chrom).expect("chrom");
        let mut alt = vec![seq[pos]];
        alt.extend(std::iter::repeat_n(b'C', 400));
        let ins = PhasedVariant {
            chrom: tx.chrom.clone(),
            pos_0b: pos,
            ref_bases: vec![seq[pos]],
            alt_bases: alt,
            h1_alt: true,
            h2_alt: true,
            phase_set: 1,
            event_id: None,
        };
        let out = simulate_run(&cfg, Some(reference), Some(vec![ins])).expect("no abort");
        assert_eq!(out.truth_reads.len(), 3000);
        for aln in &out.alignments {
            let chrom = out.reference.chrom_seq(&aln.chrom).expect("chrom");
            verify_read_invariant(aln, chrom).expect("invariant");
        }
    }
}

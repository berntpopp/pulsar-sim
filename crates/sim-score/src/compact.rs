//! 1-pass compact candidate arena (`40 B/rec` + flat `qnames`/`cigar_ops`) and streamed truth
//! evaluation for `pulsar-sim score` (`< 3.0 GiB` RSS on 10M PE, 17/17 metrics bit-identical).

use std::collections::HashMap;
use std::path::Path;

use sim_core::math::{spearman_rho, usize_to_f64};
use sim_core::{
    CigarOp, PhasedVariant, SimError, TruthAlignment, cigar_ref_span, extract_cigar_introns,
};
use sim_io::{BamView, LoadedTruthBundle};

use crate::cand_arena::{CandArena, CandRec, decode_u32_cigar};
use crate::junction_set::eval_junction_counts;
use crate::stratified::{DepthTracker, compute_stratified};
use crate::{
    ScoreReport, compute_block_n50, eval_editing_fpr, eval_variants, extract_cigar_indels,
    f1_from_pr, read_cigar_base_accuracy_parts, same_indel_event, same_locus_parts,
    vote_indel_at_pos, vote_snvs_in_span_seq,
};

#[derive(Default)]
struct Chroms {
    ids: HashMap<String, u32>,
}

impl Chroms {
    fn intern(&mut self, name: &str) -> u32 {
        if let Some(&id) = self.ids.get(name) {
            return id;
        }
        let id = u32::try_from(self.ids.len()).unwrap_or(u32::MAX);
        self.ids.insert(String::from(name), id);
        id
    }

    fn get(&self, name: &str) -> Option<u32> {
        self.ids.get(name).copied()
    }
}

struct PhaseObs {
    chrom: u32,
    ps: u32,
    pos: u32,
    concordant: bool,
}

#[derive(Default)]
struct TruthTallies {
    n_truth: usize,
    tp_map: usize,
    cigar_acc_sum: f64,
    nm_diff_sum: f64,
    t_int_hit: usize,
    t_int_all: usize,
    c_int_hit: usize,
    c_int_all: usize,
    indel_matched: usize,
    indel_total: usize,
}

/// Streaming single-pass scorer shared by `score_from_paths` and `score_bundle`.
pub(crate) struct CompactScorer<'a> {
    truth: &'a LoadedTruthBundle,
    cand_vars: Option<&'a [PhasedVariant]>,
    chroms: Chroms,
    vars_by_cid: Vec<Vec<&'a PhasedVariant>>,
    cand_arena: CandArena,
    has_explicit_hp2: bool,
    cand_juncs: HashMap<(u32, usize, usize), usize>,
    truth_juncs: HashMap<(u32, usize, usize), usize>,
    asj_explicit: HashMap<(u32, usize, usize), (usize, usize)>,
    asj_inferred: HashMap<(u32, usize, usize), (usize, usize)>,
    ase_explicit: HashMap<String, (usize, usize)>,
    ase_inferred: HashMap<String, (usize, usize)>,
    ase_from_truth: HashMap<String, (usize, usize)>,
    phase_obs: Vec<PhaseObs>,
    block_spans: HashMap<(u32, u32), (usize, usize)>,
    tallies: TruthTallies,
    depths: DepthTracker,
    t_cigar_buf: Vec<CigarOp>,
    c_cigar_buf: Vec<CigarOp>,
}

impl<'a> CompactScorer<'a> {
    pub(crate) fn new(
        truth: &'a LoadedTruthBundle,
        cand_vars: Option<&'a [PhasedVariant]>,
    ) -> Self {
        let mut chroms = Chroms::default();
        for v in truth.variants.iter().chain(cand_vars.into_iter().flatten()) {
            chroms.intern(&v.chrom);
        }
        for j in &truth.junction_truth {
            chroms.intern(&j.chrom);
        }
        for j in &truth.asj_truth {
            chroms.intern(&j.chrom);
        }
        let n_chroms = chroms.ids.len();
        let mut vars_by_cid: Vec<Vec<&'a PhasedVariant>> = vec![Vec::new(); n_chroms];
        for v in cand_vars.unwrap_or(&truth.variants) {
            if let Some(cid) = chroms.get(&v.chrom) {
                vars_by_cid[cid as usize].push(v);
            }
        }
        for list in &mut vars_by_cid {
            list.sort_unstable_by_key(|v| v.pos_0b);
        }
        let depths = DepthTracker::new(n_chroms, &truth.variants, cand_vars, |c| chroms.get(c));
        Self {
            truth,
            cand_vars,
            chroms,
            vars_by_cid,
            cand_arena: CandArena::default(),
            has_explicit_hp2: false,
            cand_juncs: HashMap::new(),
            truth_juncs: HashMap::new(),
            asj_explicit: HashMap::new(),
            asj_inferred: HashMap::new(),
            ase_explicit: HashMap::new(),
            ase_inferred: HashMap::new(),
            ase_from_truth: HashMap::new(),
            phase_obs: Vec::new(),
            block_spans: HashMap::new(),
            tallies: TruthTallies::default(),
            depths,
            t_cigar_buf: Vec::with_capacity(16),
            c_cigar_buf: Vec::with_capacity(16),
        }
    }

    pub(crate) fn push_cand(&mut self, view: &BamView<'_>) {
        if view.hp == 2 {
            self.has_explicit_hp2 = true;
        }
        if view.flag & 0x904 != 0 {
            return;
        }
        let cid = self.chroms.intern(view.chrom);
        let inferred_hp = self
            .vars_by_cid
            .get(cid as usize)
            .filter(|v| !v.is_empty() && !view.seq.is_empty())
            .map_or(0, |cv| {
                infer_hp_u32(view.pos_0b, view.cigar_u32, view.seq, cv)
            });
        self.cand_arena.insert(view, cid, inferred_hp);
        for_each_intron_u32(view.pos_0b, view.cigar_u32, |s, e| {
            *self.cand_juncs.entry((cid, s, e)).or_default() += 1;
            bump_hp_key(&mut self.asj_explicit, (cid, s, e), view.hp);
            bump_hp_key(&mut self.asj_inferred, (cid, s, e), inferred_hp);
        });
        if view.flag & 0x80 == 0 && !view.gene_id.is_empty() {
            bump_hp_str(&mut self.ase_explicit, view.gene_id, view.hp);
            bump_hp_str(&mut self.ase_inferred, view.gene_id, inferred_hp);
        }
    }

    pub(crate) fn push_truth(&mut self, view: &BamView<'_>) {
        if view.flag & 0x900 != 0 {
            return;
        }
        let cid = self.chroms.intern(view.chrom);
        decode_u32_cigar(view.cigar_u32, &mut self.t_cigar_buf);
        if view.flag & 0x4 == 0 {
            for (s, e) in extract_cigar_introns(view.pos_0b, &self.t_cigar_buf) {
                *self.truth_juncs.entry((cid, s, e)).or_default() += 1;
            }
            self.depths
                .add_alignment(cid, view.pos_0b, &self.t_cigar_buf);
        }
        self.tallies.n_truth += 1;
        let t_int = extract_cigar_introns(view.pos_0b, &self.t_cigar_buf);
        let t_indels = extract_cigar_indels(view.pos_0b, &self.t_cigar_buf);
        self.tallies.t_int_all += t_int.len();
        self.tallies.indel_total += t_indels.len();
        let Some(c) = self.cand_arena.get(view.qname, view.flag & 0xC0) else {
            self.tallies.nm_diff_sum += f64::from(view.nm.max(1));
            return;
        };
        self.cand_arena.decode_cigar_into(c, &mut self.c_cigar_buf);
        let c_pos = c.pos_0b as usize;
        if same_locus_parts(
            (cid, view.pos_0b, &self.t_cigar_buf),
            (c.chrom_id, c_pos, &self.c_cigar_buf),
        ) {
            self.tallies.tp_map += 1;
        }
        self.tallies.cigar_acc_sum += read_cigar_base_accuracy_parts(
            (cid, view.pos_0b, &self.t_cigar_buf),
            (c.chrom_id, c_pos, &self.c_cigar_buf),
        );
        self.tallies.nm_diff_sum += f64::from(c.nm.abs_diff(view.nm));
        if c.chrom_id == cid {
            let c_int = extract_cigar_introns(c_pos, &self.c_cigar_buf);
            self.tallies.c_int_all += c_int.len();
            self.tallies.t_int_hit += t_int.iter().filter(|i| c_int.contains(i)).count();
            self.tallies.c_int_hit += c_int.iter().filter(|i| t_int.contains(i)).count();
            if !t_indels.is_empty() {
                let c_indels = extract_cigar_indels(c_pos, &self.c_cigar_buf);
                self.tallies.indel_matched += t_indels
                    .iter()
                    .filter(|ti| c_indels.iter().any(|ci| same_indel_event(ti, ci)))
                    .count();
            }
        }
        let c_hp = c.effective_hp(self.has_explicit_hp2);
        self.record_phasing_and_ase(view, cid, c, c_hp);
    }

    fn record_phasing_and_ase(&mut self, view: &BamView<'_>, cid: u32, c: CandRec, c_hp: u8) {
        let c_ps = if self.has_explicit_hp2 { c.ps } else { view.ps };
        if c_hp != 0 {
            self.phase_obs.push(PhaseObs {
                chrom: cid,
                ps: view.ps,
                pos: u32::try_from(view.pos_0b).unwrap_or(u32::MAX),
                concordant: c_hp == view.hp,
            });
            if c_ps != 0 {
                let start = c.pos_0b as usize;
                let end = start + cigar_ref_span(&self.c_cigar_buf).max(1);
                let b = self
                    .block_spans
                    .entry((c.chrom_id, c_ps))
                    .or_insert((start, end));
                b.0 = b.0.min(start);
                b.1 = b.1.max(end);
            }
        }
        if !c.has_zg() && !c.is_r2() && c.chrom_id == cid {
            bump_hp_str(&mut self.ase_from_truth, view.gene_id, c_hp);
        }
    }

    fn mapping_metrics(&self) -> (f64, f64, f64, f64, f64) {
        if self.tallies.n_truth == 0 {
            return (1.0, 1.0, 1.0, 1.0, 0.0);
        }
        let n = usize_to_f64(self.tallies.n_truth);
        let p = usize_to_f64(self.tallies.tp_map) / usize_to_f64(self.cand_arena.len().max(1));
        let r = usize_to_f64(self.tallies.tp_map) / n;
        (
            p,
            r,
            f1_from_pr(p, r),
            self.tallies.cigar_acc_sum / n,
            self.tallies.nm_diff_sum / n,
        )
    }

    pub(crate) fn finish(mut self, fasta_path: Option<&Path>) -> Result<ScoreReport, SimError> {
        let (mapping_precision, mapping_recall, mapping_f1, base_cigar_accuracy, edit_diff) =
            self.mapping_metrics();
        let (exact_junc_f1, tol_junc_f1) =
            eval_junction_counts(&self.truth_juncs, &self.cand_juncs);
        let ratio = |a: usize, b: usize| {
            if b == 0 {
                1.0
            } else {
                usize_to_f64(a) / usize_to_f64(b)
            }
        };
        let (snp_f1, indel_f1) = self
            .cand_vars
            .map(|cv| eval_variants(&self.truth.variants, cv))
            .unzip();
        let editing_fpr = self
            .cand_vars
            .map(|cv| eval_editing_fpr(&self.truth.editing_sites, cv));
        let (mec_switch_error, phase_block_n50) =
            finish_phasing(&mut self.phase_obs, self.block_spans);
        let (ase_spearman_r, asj_f1) = finish_ase_asj(
            self.truth,
            &self.chroms,
            self.has_explicit_hp2,
            (self.ase_explicit, self.ase_inferred, self.ase_from_truth),
            (self.asj_explicit, self.asj_inferred),
        );
        let sj_bounds =
            build_sj_bounds(&self.truth_juncs, &self.truth.junction_truth, &self.chroms);
        let stratified = compute_stratified(
            &self.truth.variants,
            self.cand_vars,
            &self.depths,
            &sj_bounds,
            (&|c| self.chroms.get(c), fasta_path),
        )?;
        Ok(ScoreReport {
            mapping_precision,
            mapping_recall,
            mapping_f1,
            base_cigar_accuracy,
            edit_diff,
            junction_f1_0bp: exact_junc_f1,
            junction_f1_10bp: tol_junc_f1,
            read_junction_recall_0bp: ratio(self.tallies.t_int_hit, self.tallies.t_int_all),
            read_junction_precision_0bp: ratio(self.tallies.c_int_hit, self.tallies.c_int_all),
            snp_f1,
            indel_f1,
            cigar_indel_recall: ratio(self.tallies.indel_matched, self.tallies.indel_total),
            editing_fpr,
            mec_switch_error,
            phase_block_n50,
            ase_spearman_r,
            asj_f1,
            stratified: Some(stratified),
        })
    }
}

/// Convert an in-memory `TruthAlignment` into a borrowed `BamView` for [`CompactScorer`].
pub(crate) fn push_alignment(
    aln: &TruthAlignment,
    cigar_buf: &mut Vec<u32>,
    mut f: impl FnMut(&BamView<'_>),
) {
    cigar_buf.clear();
    cigar_buf.extend(aln.cigar.iter().map(|op| {
        let len = u32::try_from(op.len()).unwrap_or(u32::MAX >> 4);
        (len << 4) | op.bam_op_code()
    }));
    f(&BamView {
        qname: aln.qname.as_bytes(),
        ref_id: -1,
        chrom: &aln.chrom,
        pos_0b: aln.pos_0b,
        flag: aln.flag,
        nm: aln.nm,
        hp: aln.hp,
        ps: aln.ps,
        gene_id: &aln.gene_id,
        cigar_u32: cigar_buf,
        seq: &aln.seq,
    });
}

fn infer_hp_u32(pos_0b: usize, cigar_u32: &[u32], seq: &[u8], chrom_vars: &[&PhasedVariant]) -> u8 {
    let (mut h1, mut h2, mut ref_pos, mut q_pos) = (0usize, 0usize, pos_0b, 0usize);
    for &v in cigar_u32 {
        let len = (v >> 4) as usize;
        match v & 0xf {
            0 | 7 | 8 => {
                vote_snvs_in_span_seq(seq, chrom_vars, (ref_pos, len, q_pos), (&mut h1, &mut h2));
                ref_pos += len;
                q_pos += len;
            }
            1 => {
                vote_indel_at_pos(ref_pos, chrom_vars, (&mut h1, &mut h2));
                q_pos += len;
            }
            2 => {
                vote_indel_at_pos(ref_pos, chrom_vars, (&mut h1, &mut h2));
                ref_pos += len;
            }
            3 => ref_pos += len,
            4 => q_pos += len,
            _ => {}
        }
    }
    match h1.cmp(&h2) {
        std::cmp::Ordering::Equal => 0,
        std::cmp::Ordering::Greater => 1,
        std::cmp::Ordering::Less => 2,
    }
}

fn for_each_intron_u32(pos_0b: usize, cigar_u32: &[u32], mut f: impl FnMut(usize, usize)) {
    let mut curr = pos_0b;
    for &v in cigar_u32 {
        let n = (v >> 4) as usize;
        match v & 0xf {
            0 | 2 | 7 | 8 => curr += n,
            3 => {
                f(curr, curr + n);
                curr += n;
            }
            _ => {}
        }
    }
}

fn bump_hp_key(
    map: &mut HashMap<(u32, usize, usize), (usize, usize)>,
    key: (u32, usize, usize),
    hp: u8,
) {
    if hp == 1 || hp == 2 {
        let c = map.entry(key).or_default();
        if hp == 1 { c.0 += 1 } else { c.1 += 1 }
    }
}

fn bump_hp_str(map: &mut HashMap<String, (usize, usize)>, key: &str, hp: u8) {
    if hp != 1 && hp != 2 {
        return;
    }
    if let Some(c) = map.get_mut(key) {
        if hp == 1 { c.0 += 1 } else { c.1 += 1 }
    } else {
        map.insert(String::from(key), if hp == 1 { (1, 0) } else { (0, 1) });
    }
}

fn finish_phasing(
    obs: &mut [PhaseObs],
    block_spans: HashMap<(u32, u32), (usize, usize)>,
) -> (f64, usize) {
    obs.sort_unstable_by_key(|x| (x.chrom, x.ps, x.pos));
    let (mut switches, mut transitions) = (0usize, 0usize);
    for w in obs.windows(2) {
        if w[0].chrom == w[1].chrom && w[0].ps == w[1].ps {
            transitions += 1;
            if w[0].concordant != w[1].concordant {
                switches += 1;
            }
        }
    }
    let switch_err = usize_to_f64(switches) / usize_to_f64(transitions.max(1));
    let mut spans: Vec<(u32, usize, usize)> = block_spans
        .into_iter()
        .map(|((_, ps), (a, b))| (ps, a, b))
        .collect();
    spans.sort_unstable();
    (switch_err, compute_block_n50(spans))
}

type AseMaps = (
    HashMap<String, (usize, usize)>,
    HashMap<String, (usize, usize)>,
    HashMap<String, (usize, usize)>,
);
type AsjMaps = (
    HashMap<(u32, usize, usize), (usize, usize)>,
    HashMap<(u32, usize, usize), (usize, usize)>,
);

fn finish_ase_asj(
    truth: &LoadedTruthBundle,
    chroms: &Chroms,
    has_explicit_hp2: bool,
    (gene_exp, gene_inf, gene_from_truth): AseMaps,
    (junc_exp, junc_inf): AsjMaps,
) -> (f64, f64) {
    let mut gene_counts = if has_explicit_hp2 { gene_exp } else { gene_inf };
    for (g, (h1, h2)) in gene_from_truth {
        let e = gene_counts.entry(g).or_default();
        e.0 += h1;
        e.1 += h2;
    }
    let t_ratios: Vec<f64> = truth
        .ase_truth
        .iter()
        .map(|g| usize_to_f64(g.h1_reads) / usize_to_f64((g.h1_reads + g.h2_reads).max(1)))
        .collect();
    let c_ratios: Vec<f64> = truth
        .ase_truth
        .iter()
        .map(|g| {
            let (h1, h2) = gene_counts.get(&g.gene_id).copied().unwrap_or_default();
            usize_to_f64(h1) / usize_to_f64((h1 + h2).max(1))
        })
        .collect();
    let asj_counts = if has_explicit_hp2 { junc_exp } else { junc_inf };
    let (mut tp, mut cand_sum, mut truth_sum) = (0usize, 0usize, 0usize);
    for row in &truth.asj_truth {
        let (h1, h2) = chroms
            .get(&row.chrom)
            .and_then(|cid| asj_counts.get(&(cid, row.intron_start_0b, row.intron_end_0b)))
            .copied()
            .unwrap_or_default();
        let direct = h1.min(row.h1_reads) + h2.min(row.h2_reads);
        let flipped = h2.min(row.h1_reads) + h1.min(row.h2_reads);
        tp += direct.max(flipped);
        cand_sum += h1 + h2;
        truth_sum += row.h1_reads + row.h2_reads;
    }
    let asj_f1 = if truth.asj_truth.is_empty() || (truth_sum == 0 && cand_sum == 0) {
        1.0
    } else {
        f1_from_pr(
            usize_to_f64(tp) / usize_to_f64(cand_sum.max(1)),
            usize_to_f64(tp) / usize_to_f64(truth_sum.max(1)),
        )
    };
    (spearman_rho(&t_ratios, &c_ratios), asj_f1)
}

fn build_sj_bounds(
    truth_juncs: &HashMap<(u32, usize, usize), usize>,
    junction_truth: &[sim_core::JunctionTruth],
    chroms: &Chroms,
) -> HashMap<u32, Vec<usize>> {
    let mut map: HashMap<u32, Vec<usize>> = HashMap::new();
    for &(cid, s, e) in truth_juncs.keys() {
        let v = map.entry(cid).or_default();
        v.push(s);
        v.push(e);
    }
    for j in junction_truth {
        if let Some(cid) = chroms.get(&j.chrom) {
            let v = map.entry(cid).or_default();
            v.push(j.intron_start_0b);
            v.push(j.intron_end_0b);
        }
    }
    for v in map.values_mut() {
        v.sort_unstable();
        v.dedup();
    }
    map
}

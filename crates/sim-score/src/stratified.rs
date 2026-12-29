//! Stratified variant evaluation (`dp8`, `near_sj`, `homopolymer_flank`) for `ScoreReport`.

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use serde::{Deserialize, Serialize};
use sim_core::{CigarOp, PhasedVariant, SimError};
use sim_io::{BgzfReader, io_err};

use crate::indel_norm::indel_subset_prf;
use crate::variant_subset_prf;

/// Truth depth threshold for the `dp8` callable-transcriptome stratum.
const DP8_MIN_DEPTH: u32 = 8;
/// Distance (bp) from any splice-junction boundary for the `near_sj` stratum.
const NEAR_SJ_WINDOW_BP: usize = 10;
/// Minimum identical-base run length for the `homopolymer_flank` stratum.
const HOMOPOLYMER_MIN_RUN: usize = 4;

/// Variant accuracy (`SNV` and short `indel`) restricted to one genomic stratum.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct VariantStratumScore {
    /// Truth SNVs in this stratum.
    pub n_truth_snp: usize,
    /// Candidate SNVs in this stratum.
    pub n_cand_snp: usize,
    /// SNV precision (`null` when no `--vcf` was scored).
    pub snp_precision: Option<f64>,
    /// SNV recall (`null` when no `--vcf` was scored).
    pub snp_recall: Option<f64>,
    /// SNV F1 (`null` when no `--vcf` was scored).
    pub snp_f1: Option<f64>,
    /// Truth short indels in this stratum.
    pub n_truth_indel: usize,
    /// Candidate short indels in this stratum.
    pub n_cand_indel: usize,
    /// Short-indel precision (`null` when no `--vcf` was scored).
    pub indel_precision: Option<f64>,
    /// Short-indel recall (`null` when no `--vcf` was scored).
    pub indel_recall: Option<f64>,
    /// Short-indel F1 (`null` when no `--vcf` was scored).
    pub indel_f1: Option<f64>,
}

/// Stratified variant evaluation buckets attached to [`crate::ScoreReport`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct StratifiedScore {
    /// Sites covered by `>= 8` primary truth alignments (`DP >= 8`).
    pub dp8: VariantStratumScore,
    /// Sites within `<= 10 bp` of any truth splice-junction boundary.
    pub near_sj: VariantStratumScore,
    /// Sites inside or immediately flanking a `>= 4 bp` reference homopolymer (`None` if no FASTA).
    pub homopolymer_flank: Option<VariantStratumScore>,
}

/// Per-chromosome sorted variant positions and accumulated truth primary coverage.
pub(crate) struct DepthTracker {
    sites: Vec<Vec<usize>>,
    depths: Vec<Vec<u32>>,
}

impl DepthTracker {
    pub(crate) fn new(
        n_chroms: usize,
        truth_vars: &[PhasedVariant],
        cand_vars: Option<&[PhasedVariant]>,
        chrom_id_of: impl Fn(&str) -> Option<u32>,
    ) -> Self {
        let mut sites = vec![Vec::new(); n_chroms];
        for v in truth_vars.iter().chain(cand_vars.into_iter().flatten()) {
            if let Some(cid) = chrom_id_of(&v.chrom) {
                sites[cid as usize].push(v.pos_0b);
            }
        }
        let mut depths = Vec::with_capacity(n_chroms);
        for s in &mut sites {
            s.sort_unstable();
            s.dedup();
            depths.push(vec![0u32; s.len()]);
        }
        Self { sites, depths }
    }

    pub(crate) fn add_alignment(&mut self, cid: u32, pos_0b: usize, cigar: &[CigarOp]) {
        let Some(sites) = self.sites.get(cid as usize) else {
            return;
        };
        if sites.is_empty() {
            return;
        }
        let depths = &mut self.depths[cid as usize];
        let (mut start, mut pos) = (pos_0b, pos_0b);
        for &op in cigar {
            match op {
                CigarOp::M(n) | CigarOp::D(n) => pos += n,
                CigarOp::N(n) => {
                    bump_block(sites, depths, start, pos);
                    pos += n;
                    start = pos;
                }
                CigarOp::I(_) | CigarOp::S(_) => {}
            }
        }
        bump_block(sites, depths, start, pos);
    }

    pub(crate) fn depth_at(&self, cid: u32, pos_0b: usize) -> u32 {
        let Some(sites) = self.sites.get(cid as usize) else {
            return 0;
        };
        sites
            .binary_search(&pos_0b)
            .map_or(0, |i| self.depths[cid as usize][i])
    }
}

fn bump_block(sites: &[usize], depths: &mut [u32], lo: usize, hi: usize) {
    if lo >= hi {
        return;
    }
    let mut i = sites.partition_point(|&p| p < lo);
    while i < sites.len() && sites[i] < hi {
        depths[i] = depths[i].saturating_add(1);
        i += 1;
    }
}

type ChromLookup<'a> = &'a dyn Fn(&str) -> Option<u32>;
type ChromQueries<'a> = HashMap<&'a str, Vec<(usize, usize, usize)>>;
type ChromMaxEnds<'a> = HashMap<&'a str, Vec<usize>>;

/// Build the full [`StratifiedScore`] from truth/candidate variants, depth tracker, splice
/// boundaries, and optional streaming reference FASTA path.
pub(crate) fn compute_stratified(
    truth_vars: &[PhasedVariant],
    cand_vars: Option<&[PhasedVariant]>,
    depths: &DepthTracker,
    sj_bounds: &HashMap<u32, Vec<usize>>,
    ctx: (ChromLookup<'_>, Option<&Path>),
) -> Result<StratifiedScore, SimError> {
    let (chrom_id_of, fasta_path) = ctx;
    let is_dp8 = |v: &PhasedVariant| {
        chrom_id_of(&v.chrom).is_some_and(|cid| depths.depth_at(cid, v.pos_0b) >= DP8_MIN_DEPTH)
    };
    let is_near_sj = |v: &PhasedVariant| {
        chrom_id_of(&v.chrom).is_some_and(|cid| near_boundary(sj_bounds, cid, v))
    };
    let dp8 = score_stratum(truth_vars, cand_vars, is_dp8);
    let near_sj = score_stratum(truth_vars, cand_vars, is_near_sj);
    let homopolymer_flank = match fasta_path {
        Some(path) if path.exists() => {
            Some(score_homopolymer_stratum(path, truth_vars, cand_vars)?)
        }
        _ => None,
    };
    Ok(StratifiedScore {
        dp8,
        near_sj,
        homopolymer_flank,
    })
}

fn near_boundary(sj_bounds: &HashMap<u32, Vec<usize>>, cid: u32, v: &PhasedVariant) -> bool {
    let Some(bounds) = sj_bounds.get(&cid) else {
        return false;
    };
    let v_lo = v.pos_0b.saturating_sub(NEAR_SJ_WINDOW_BP);
    let v_hi = v
        .pos_0b
        .saturating_add(v.ref_len().saturating_sub(1))
        .saturating_add(NEAR_SJ_WINDOW_BP);
    let idx = bounds.partition_point(|&b| b < v_lo);
    bounds.get(idx).is_some_and(|&b| b <= v_hi)
}

fn score_stratum(
    truth_vars: &[PhasedVariant],
    cand_vars: Option<&[PhasedVariant]>,
    pred: impl Fn(&PhasedVariant) -> bool,
) -> VariantStratumScore {
    let t_sub: Vec<&PhasedVariant> = truth_vars.iter().filter(|v| pred(v)).collect();
    let c_sub: Option<Vec<&PhasedVariant>> =
        cand_vars.map(|cv| cv.iter().filter(|v| pred(v)).collect());
    score_variant_slices(&t_sub, c_sub.as_deref())
}

fn score_variant_slices(
    t_sub: &[&PhasedVariant],
    c_sub: Option<&[&PhasedVariant]>,
) -> VariantStratumScore {
    let t_snps: Vec<&PhasedVariant> = t_sub.iter().copied().filter(|v| v.is_snv()).collect();
    let t_indels: Vec<&PhasedVariant> = t_sub.iter().copied().filter(|v| !v.is_snv()).collect();
    let (n_cand_snp, snp_prf, n_cand_indel, indel_prf) = if let Some(cv) = c_sub {
        let c_snps: Vec<&PhasedVariant> = cv.iter().copied().filter(|v| v.is_snv()).collect();
        let c_indels: Vec<&PhasedVariant> = cv.iter().copied().filter(|v| !v.is_snv()).collect();
        (
            c_snps.len(),
            Some(variant_subset_prf(&t_snps, &c_snps)),
            c_indels.len(),
            Some(indel_subset_prf(&t_indels, &c_indels)),
        )
    } else {
        (0, None, 0, None)
    };
    VariantStratumScore {
        n_truth_snp: t_snps.len(),
        n_cand_snp,
        snp_precision: snp_prf.map(|x| x.0),
        snp_recall: snp_prf.map(|x| x.1),
        snp_f1: snp_prf.map(|x| x.2),
        n_truth_indel: t_indels.len(),
        n_cand_indel,
        indel_precision: indel_prf.map(|x| x.0),
        indel_recall: indel_prf.map(|x| x.1),
        indel_f1: indel_prf.map(|x| x.2),
    }
}

fn score_homopolymer_stratum(
    fasta_path: &Path,
    truth_vars: &[PhasedVariant],
    cand_vars: Option<&[PhasedVariant]>,
) -> Result<VariantStratumScore, SimError> {
    let n_t = truth_vars.len();
    let all: Vec<&PhasedVariant> = truth_vars
        .iter()
        .chain(cand_vars.into_iter().flatten())
        .collect();
    if all.is_empty() {
        return Ok(score_variant_slices(&[], cand_vars.map(|_| &[][..])));
    }
    let flags = classify_homopolymer_flanks(fasta_path, &all)?;
    let t_sub: Vec<&PhasedVariant> = truth_vars
        .iter()
        .enumerate()
        .filter(|&(i, _)| flags[i])
        .map(|(_, v)| v)
        .collect();
    let c_sub: Option<Vec<&PhasedVariant>> = cand_vars.map(|cv| {
        cv.iter()
            .enumerate()
            .filter(|&(i, _)| flags[n_t + i])
            .map(|(_, v)| v)
            .collect()
    });
    Ok(score_variant_slices(&t_sub, c_sub.as_deref()))
}

/// Streaming single-pass FASTA homopolymer classifier (`~1 MiB` RAM regardless of genome size).
///
/// Marks variant `i` as `true` iff any `>= 4 bp` identical `A/C/G/T` run `[run_s, run_e)` on its
/// chromosome overlaps or immediately flanks `[pos_0b, pos_0b + ref_len)`.
pub(crate) fn classify_homopolymer_flanks(
    fasta_path: &Path,
    vars: &[&PhasedVariant],
) -> Result<Vec<bool>, SimError> {
    let mut by_chrom: HashMap<&str, Vec<(usize, usize, usize)>> = HashMap::new();
    for (idx, v) in vars.iter().enumerate() {
        by_chrom
            .entry(v.chrom.as_str())
            .or_default()
            .push((v.pos_0b, v.pos_0b + v.ref_len(), idx));
    }
    let mut prefix_max: HashMap<&str, Vec<usize>> = HashMap::with_capacity(by_chrom.len());
    for (&chrom, qs) in &mut by_chrom {
        qs.sort_unstable_by_key(|&(s, e, _)| (s, e));
        let mut mx = 0usize;
        prefix_max.insert(
            chrom,
            qs.iter()
                .map(|&(_, e, _)| {
                    mx = mx.max(e);
                    mx
                })
                .collect(),
        );
    }
    let mut file = BufReader::with_capacity(
        1 << 20,
        File::open(fasta_path).map_err(|e| io_err(fasta_path, e))?,
    );
    let gz = file
        .fill_buf()
        .map_err(|e| io_err(fasta_path, e))?
        .starts_with(&[0x1f, 0x8b]);
    let mut rd: Box<dyn BufRead> = if gz {
        Box::new(BufReader::with_capacity(1 << 20, BgzfReader::new(file)))
    } else {
        Box::new(file)
    };
    let mut hits = vec![false; vars.len()];
    let mut line = String::new();
    let mut state = RunScanner::default();
    let mut active_chrom = String::new();
    while rd.read_line(&mut line).map_err(|e| io_err(fasta_path, e))? > 0 {
        let trimmed = line.trim();
        if let Some(hdr) = trimmed.strip_prefix('>') {
            state.flush(&active_chrom, &by_chrom, &prefix_max, &mut hits);
            active_chrom.clear();
            active_chrom.push_str(hdr.split_whitespace().next().unwrap_or(""));
            state = RunScanner::default();
        } else if !trimmed.is_empty() && by_chrom.contains_key(active_chrom.as_str()) {
            state.scan_bytes(
                trimmed.as_bytes(),
                &active_chrom,
                (&by_chrom, &prefix_max),
                &mut hits,
            );
        }
        line.clear();
    }
    state.flush(&active_chrom, &by_chrom, &prefix_max, &mut hits);
    Ok(hits)
}

#[derive(Default)]
struct RunScanner {
    pos: usize,
    run_base: u8,
    run_start: usize,
    run_len: usize,
    cursor: usize,
}

impl RunScanner {
    fn scan_bytes(
        &mut self,
        bytes: &[u8],
        chrom: &str,
        (by_chrom, prefix_max): (&ChromQueries<'_>, &ChromMaxEnds<'_>),
        hits: &mut [bool],
    ) {
        let (qs, pmax) = (&by_chrom[chrom], &prefix_max[chrom]);
        for &raw in bytes {
            let b = raw.to_ascii_uppercase();
            if matches!(b, b'A' | b'C' | b'G' | b'T') && b == self.run_base {
                self.run_len += 1;
            } else {
                self.mark_run(qs, pmax, hits);
                self.run_base = if matches!(b, b'A' | b'C' | b'G' | b'T') {
                    b
                } else {
                    0
                };
                self.run_start = self.pos;
                self.run_len = usize::from(self.run_base != 0);
            }
            self.pos += 1;
        }
    }

    fn flush(
        &mut self,
        chrom: &str,
        by_chrom: &ChromQueries<'_>,
        prefix_max: &ChromMaxEnds<'_>,
        hits: &mut [bool],
    ) {
        if let (Some(qs), Some(pmax)) = (by_chrom.get(chrom), prefix_max.get(chrom)) {
            self.mark_run(qs, pmax, hits);
        }
    }

    fn mark_run(&mut self, qs: &[(usize, usize, usize)], pmax: &[usize], hits: &mut [bool]) {
        if self.run_len < HOMOPOLYMER_MIN_RUN {
            return;
        }
        let (rs, re) = (self.run_start, self.pos);
        while self.cursor < qs.len() && pmax[self.cursor] < rs {
            self.cursor += 1;
        }
        let mut i = self.cursor;
        while i < qs.len() && qs[i].0 <= re {
            if qs[i].1 >= rs {
                hits[qs[i].2] = true;
            }
            i += 1;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn streaming_homopolymer_classifier_crosses_line_breaks_and_checks_flanks() {
        let dir = std::env::temp_dir().join("pulsar_sim_hp_stratum");
        std::fs::create_dir_all(&dir).expect("dir");
        let fa = dir.join("ref.fa");
        // Line 1 (10 bp): ACGTAAAACG  -> AAAA at [4, 8)
        // Line 2 (10 bp): TTTTTGCAAA  -> TTTTT at [10, 15), AAA at [17, 20)
        // Line 3 (6 bp):  ACGTCC      -> A at 20 extends AAA at [17, 20) to AAAA at [17, 21)!
        std::fs::write(&fa, ">chr1\nACGTAAAACG\nTTTTTGCAAA\nACGTCC\n").expect("fa");
        let mk = |pos| PhasedVariant {
            chrom: String::from("chr1"),
            pos_0b: pos,
            ref_bases: vec![b'C'],
            alt_bases: vec![b'G'],
            h1_alt: true,
            h2_alt: false,
            phase_set: 1,
            event_id: None,
        };
        let vs = [
            mk(0),  // far from homopolymer -> false
            mk(3),  // immediately left of AAAA [4,8) -> true (v_end == 4 >= rs)
            mk(5),  // inside AAAA [4,8) -> true
            mk(8),  // immediately right of AAAA [4,8) -> true (v_start == 8 <= re)
            mk(9),  // immediately left of TTTTT [10,15) -> true
            mk(16), // immediately left of cross-line AAAA [17,21) -> true
            mk(22), // far -> false
        ];
        let refs: Vec<&PhasedVariant> = vs.iter().collect();
        let flags = classify_homopolymer_flanks(&fa, &refs).expect("classify");
        assert_eq!(flags, vec![false, true, true, true, true, true, false]);
        let _ = std::fs::remove_dir_all(&dir);
    }
}

//! VCF v4.3 parser and streaming writer (`truth_variants.vcf`).

use std::fs::File;
use std::io::{self, BufWriter, Seek, SeekFrom, Write};
use std::path::Path;

use rayon::prelude::*;
use sim_core::{FusionTruth, PhasedVariant, SimError, derive_rng_seed};

use crate::io_err;
use crate::parsers::for_each_chunk;

/// Parse a phased VCF (or `.vcf.gz`) file into `Vec<PhasedVariant>`.
pub fn parse_vcf_file(path: impl AsRef<Path>) -> Result<Vec<PhasedVariant>, SimError> {
    let mut out = Vec::new();
    for_each_chunk(path.as_ref(), |block| {
        // Parse lines in parallel; report the first bad line in file order.
        let rows: Vec<Result<Vec<PhasedVariant>, SimError>> = block
            .par_lines()
            .map(|l| {
                let mut v = Vec::new();
                vcf_line(l, 9, &mut v).map(|()| v)
            })
            .collect();
        for row in rows {
            out.extend(row?);
        }
        Ok(())
    })?;
    Ok(out)
}

/// Parse single-sample VCF lines into `Vec<PhasedVariant>`.
///
/// Phased `GT` (`a|b`) is honoured with its `PS`; unphased hets (`a/b`) are assigned to a
/// haplotype by a deterministic hash of `(CHROM, POS)` and get their own phase set (`POS`).
/// Multi-allelic records emit one variant per carried ALT; symbolic / missing alleles are skipped.
pub fn parse_vcf_str(raw: &str) -> Result<Vec<PhasedVariant>, SimError> {
    parse_vcf_column(raw, None)
}

/// Parse the `sample` column of a multi-sample VCF (`None`: the first sample) as [`parse_vcf_str`].
pub fn parse_vcf_column(raw: &str, sample: Option<&str>) -> Result<Vec<PhasedVariant>, SimError> {
    let mut col = 9;
    let mut out = Vec::new();
    for line in raw.lines() {
        let trimmed = line.trim();
        if trimmed.starts_with("#CHROM") {
            if let Some(name) = sample {
                col = trimmed
                    .split('\t')
                    .skip(9)
                    .position(|c| c == name)
                    .map(|i| i + 9)
                    .ok_or_else(|| SimError::InvalidInput(format!("VCF has no sample '{name}'")))?;
            }
            continue;
        }
        vcf_line(line, col, &mut out)?;
    }
    Ok(out)
}

fn vcf_line(line: &str, col: usize, out: &mut Vec<PhasedVariant>) -> Result<(), SimError> {
    let trimmed = line.trim();
    if trimmed.is_empty() || trimmed.starts_with('#') {
        return Ok(());
    }
    let cols: Vec<&str> = trimmed.split('\t').collect();
    if cols.len() <= col {
        return Err(SimError::InvalidInput(format!(
            "invalid VCF line: {trimmed}"
        )));
    }
    if matches!(cols[6], "PASS" | ".") {
        out.extend(parse_vcf_record(&cols, col));
    }
    Ok(())
}

/// The variants sample column `col` carries in one VCF record.
pub(crate) fn parse_vcf_record(cols: &[&str], col: usize) -> Vec<PhasedVariant> {
    let pos_1b: usize = cols[1].parse().unwrap_or(1);
    let field = |key: &str| {
        let i = cols[8].split(':').position(|k| k == key)?;
        cols.get(col)?.split(':').nth(i)
    };
    let gt = field("GT").unwrap_or("0|1");
    let phased = !gt.contains('/');
    let alleles: Vec<Option<usize>> = gt.split(['|', '/']).map(|a| a.parse().ok()).collect();
    let (Some(&Some(mut a1)), Some(&Some(mut a2))) = (alleles.first(), alleles.last()) else {
        return Vec::new();
    };
    let mut phase_set: u32 = field("PS").and_then(|s| s.parse().ok()).unwrap_or(1);
    if !phased && a1 != a2 {
        if derive_rng_seed(0, "vcf_unphased", cols[0], pos_1b as u64)[0] & 1 == 1 {
            std::mem::swap(&mut a1, &mut a2);
        }
        phase_set = u32::try_from(pos_1b).unwrap_or(u32::MAX);
    }
    let event_id = cols[7]
        .split(';')
        .find_map(|kv| kv.strip_prefix("EVENT="))
        .map(String::from);
    let alts: Vec<&str> = cols[4].split(',').collect();
    let mut carried = vec![a1, a2];
    carried.dedup();
    carried
        .into_iter()
        .filter(|&k| k > 0)
        .filter_map(|k| {
            let alt = *alts.get(k - 1)?;
            if alt.is_empty() || alt.contains(['<', '*', '.']) {
                return None;
            }
            Some(PhasedVariant {
                chrom: String::from(cols[0]),
                pos_0b: pos_1b.saturating_sub(1),
                ref_bases: cols[3].as_bytes().to_vec(),
                alt_bases: alt.as_bytes().to_vec(),
                h1_alt: a1 == k,
                h2_alt: a2 == k,
                phase_set,
                event_id: event_id.clone(),
            })
        })
        .collect()
}

fn format_vcf_header(sample_id: &str, has_fusions: bool) -> String {
    let mut h = String::from(
        "##fileformat=VCFv4.3\n##source=pulsar-sim\n\
         ##INFO=<ID=EVENT,Number=1,Type=String,Description=\"Simulated biological event implemented by this causal variant (truth_events.tsv)\">\n",
    );
    if has_fusions {
        h.push_str(
            "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type of structural variant\">\n",
        );
        h.push_str("##INFO=<ID=MATEID,Number=.,Type=String,Description=\"ID of mate breakend\">\n");
    }
    h.push_str("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Phased Genotype\">\n");
    h.push_str("##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase Set\">\n");
    h.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t");
    h.push_str(sample_id);
    h.push('\n');
    h
}

/// Write phased germline variants to a VCF v4.3 file (`truth_variants.vcf`).
///
/// Causal event variants carry the event id in both `ID` and `INFO/EVENT`.
pub fn write_vcf_file(
    path: impl AsRef<Path>,
    sample_id: &str,
    variants: &[PhasedVariant],
    fusions: &[FusionTruth],
) -> Result<(), SimError> {
    write_vcf_file_offset(path, sample_id, variants, fusions).map(|_| ())
}

/// Like [`write_vcf_file`], returning the byte offset immediately after the `#CHROM` header line
/// so cohort samples sharing identical variant sites can copy the body in 1 pass.
pub(crate) fn write_vcf_file_offset(
    path: impl AsRef<Path>,
    sample_id: &str,
    variants: &[PhasedVariant],
    fusions: &[FusionTruth],
) -> Result<u64, SimError> {
    let p = path.as_ref();
    let write = || -> io::Result<u64> {
        let mut out = BufWriter::with_capacity(1 << 20, File::create(p)?);
        let header = format_vcf_header(sample_id, !fusions.is_empty());
        out.write_all(header.as_bytes())?;
        let body_offset = header.len() as u64;
        let mut bnds = bnd_lines(variants, fusions);
        bnds.reverse();
        for (i, v) in variants.iter().enumerate() {
            while let Some((_, line)) = bnds.pop_if(|b| b.0 <= i) {
                out.write_all(line.as_bytes())?;
            }
            write!(out, "{}\t{}\t", v.chrom, v.pos_0b + 1)?;
            if let Some(ev) = &v.event_id {
                write!(out, "{ev}\t")?;
            } else {
                out.write_all(b".\t")?;
            }
            out.write_all(&v.ref_bases)?;
            out.write_all(b"\t")?;
            out.write_all(&v.alt_bases)?;
            out.write_all(b"\t60\tPASS\t")?;
            if let Some(ev) = &v.event_id {
                write!(out, "EVENT={ev}")?;
            } else {
                out.write_all(b".")?;
            }
            writeln!(
                out,
                "\tGT:PS\t{}|{}:{}",
                u8::from(v.h1_alt),
                u8::from(v.h2_alt),
                v.phase_set
            )?;
        }
        for (_, line) in bnds.into_iter().rev() {
            out.write_all(line.as_bytes())?;
        }
        out.flush()?;
        Ok(body_offset)
    };
    write().map_err(|e| io_err(p, e))
}

/// Write a cohort sample's VCF header and stream-copy the shared variant body from `src_path`
/// starting at `body_offset` (`copy_file_range` on Linux, byte-identical to `write_vcf_file`).
pub(crate) fn copy_vcf_body(
    dst_path: &Path,
    sample_id: &str,
    has_fusions: bool,
    src_path: &Path,
    body_offset: u64,
) -> Result<(), SimError> {
    let header = format_vcf_header(sample_id, has_fusions);
    let mut dst = File::create(dst_path).map_err(|e| io_err(dst_path, e))?;
    dst.write_all(header.as_bytes())
        .map_err(|e| io_err(dst_path, e))?;
    let mut src = File::open(src_path).map_err(|e| io_err(src_path, e))?;
    src.seek(SeekFrom::Start(body_offset))
        .map_err(|e| io_err(src_path, e))?;
    io::copy(&mut src, &mut dst).map_err(|e| io_err(dst_path, e))?;
    Ok(())
}

/// VCF 4.3 `BND` lines of each fusion's causal SV with the index of the first variant they precede
/// (same chromosome, larger position; else after that chromosome's last variant), sorted.
fn bnd_lines(variants: &[PhasedVariant], fusions: &[FusionTruth]) -> Vec<(usize, String)> {
    let mut out = Vec::new();
    for f in fusions {
        let gt = if f.haplotype == 2 { "0|1" } else { "1|0" };
        let ids = [format!("{}_5", f.event_id), format!("{}_3", f.event_id)];
        for (k, (chrom, pos_0b, ref_b, alt)) in f.bnd_records().into_iter().enumerate() {
            let same = |v: &PhasedVariant| v.chrom == chrom;
            let at = variants
                .iter()
                .position(|v| same(v) && v.pos_0b > pos_0b)
                .or_else(|| variants.iter().rposition(same).map(|i| i + 1))
                .unwrap_or(variants.len());
            let line = format!(
                "{chrom}\t{}\t{}\t{}\t{alt}\t60\tPASS\tSVTYPE=BND;MATEID={};EVENT={}\tGT:PS\t{gt}:{}\n",
                pos_0b + 1,
                ids[k],
                char::from(ref_b),
                ids[1 - k],
                f.event_id,
                pos_0b + 1
            );
            out.push((at, line));
        }
    }
    out.sort();
    out
}

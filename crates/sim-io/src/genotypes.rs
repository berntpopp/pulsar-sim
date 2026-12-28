//! Cohort genotypes: per-sample phased variants from a multi-sample VCF (`genotype_vcf`), the cis-QTL
//! table (`qtl_tsv`), and `cohort/truth_qtl.tsv`.

use std::collections::HashMap;
use std::fmt::Write as _;
use std::path::Path;

use sim_core::{
    CohortDesign, CohortGenotypes, CohortPlan, PhasedVariant, Qtl, QtlKind, SimError,
    winners_curse_z,
};

use crate::parsers::{for_each_chunk, parse_vcf_record, read_text_file};

/// Phased variants of panel sample `sample` in the VCF at `path` (streamed in chunks).
pub fn parse_vcf_sample(
    path: impl AsRef<Path>,
    sample: &str,
) -> Result<Vec<PhasedVariant>, SimError> {
    let mut col: Option<usize> = None;
    let mut out = Vec::new();
    for_each_chunk(path.as_ref(), |block| {
        for line in block.lines() {
            let trimmed = line.trim();
            if trimmed.starts_with("#CHROM") {
                col = Some(
                    trimmed
                        .split('\t')
                        .skip(9)
                        .position(|c| c == sample)
                        .map(|i| i + 9)
                        .ok_or_else(|| {
                            SimError::InvalidInput(format!("VCF has no sample '{sample}'"))
                        })?,
                );
                continue;
            }
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            let c = col.unwrap_or(9);
            let cols: Vec<&str> = trimmed.split('\t').collect();
            if cols.len() <= c {
                return Err(SimError::InvalidInput(format!(
                    "invalid VCF line: {trimmed}"
                )));
            }
            if matches!(cols[6], "PASS" | ".") {
                out.extend(parse_vcf_record(&cols, c));
            }
        }
        Ok(())
    })?;
    if col.is_none() {
        return Err(SimError::InvalidInput(format!(
            "VCF has no sample '{sample}'"
        )));
    }
    Ok(out)
}

/// `chrom_pos_ref_alt[_b38]` (`GTEx` style) -> `(chrom, pos_1b, ref, alt)`.
fn variant_key(id: &str) -> Option<(String, usize, String, String)> {
    let f: Vec<&str> = id.split('_').collect();
    let [chrom, pos, ref_a, alt, ..] = f[..] else {
        return None;
    };
    Some((
        chrom.to_owned(),
        pos.parse().ok()?,
        ref_a.to_owned(),
        alt.to_owned(),
    ))
}

/// Parse a QTL table: header line, then `kind gene_id variant_id effect tx_id` (`tx_id` `.` for eQTLs).
/// With `winners_curse`, eQTL rows also need `z` and `z_threshold` (selection `|z| >= z_threshold`) and
/// their effect is scaled by `winners_curse_z(z, z_threshold) / z`.
pub fn parse_qtl_tsv(raw: &str, winners_curse: bool) -> Result<Vec<Qtl>, SimError> {
    let bad = |m: String| SimError::InvalidInput(format!("qtl_tsv: {m}"));
    let mut out = Vec::new();
    for line in raw.lines().skip(1).filter(|l| !l.trim().is_empty()) {
        let c: Vec<&str> = line.split('\t').collect();
        let [kind, gene, var, effect, tx, ..] = c[..] else {
            return Err(bad(format!("need 5 columns: '{line}'")));
        };
        let kind = match kind {
            "eqtl" => QtlKind::Eqtl,
            "sqtl" => QtlKind::Sqtl,
            k => return Err(bad(format!("kind must be eqtl or sqtl, got '{k}'"))),
        };
        let mut effect: f64 = effect
            .parse()
            .map_err(|_| bad(format!("bad effect '{effect}'")))?;
        if winners_curse && kind == QtlKind::Eqtl {
            effect *=
                shrink_factor(&c).ok_or_else(|| bad(format!("need z, z_threshold: '{line}'")))?;
        }
        let tx_id = (tx != ".").then(|| tx.to_owned());
        let ok = effect.is_finite()
            && variant_key(var).is_some()
            && match kind {
                QtlKind::Eqtl => effect.abs() <= 10.0,
                QtlKind::Sqtl => effect.abs() <= 1.0 && tx_id.is_some(),
            };
        if !ok {
            return Err(bad(format!(
                "need variant chrom_pos_ref_alt, |log2 aFC| <= 10, sQTL |delta psi| <= 1 with tx_id: '{line}'"
            )));
        }
        out.push(Qtl {
            kind,
            gene_id: gene.to_owned(),
            variant_id: var.to_owned(),
            effect,
            tx_id,
        });
    }
    Ok(out)
}

/// `winners_curse_z(z, c) / z` from columns 6-7 (`z`, `z_threshold`); `None` when missing or invalid.
fn shrink_factor(c: &[&str]) -> Option<f64> {
    let z: f64 = c.get(5)?.trim().parse().ok()?;
    let thr: f64 = c.get(6)?.trim().parse().ok()?;
    (z.is_finite() && z != 0.0 && thr.is_finite() && thr >= 0.0)
        .then(|| winners_curse_z(z, thr) / z)
}

fn parse_sample_cols(line: &str, samples: &[String]) -> Result<Vec<usize>, SimError> {
    let names: Vec<&str> = line.trim().split('\t').collect();
    samples
        .iter()
        .map(|s| {
            names
                .iter()
                .skip(9)
                .position(|n| n == s)
                .map(|i| i + 9)
                .ok_or_else(|| SimError::InvalidInput(format!("genotype_vcf has no sample '{s}'")))
        })
        .collect()
}

/// QTL genotypes of every cohort sample (`None` without `genotype_vcf`). QTLs whose lead variant is
/// not in the VCF are dropped (absent is not the same as homozygous reference).
pub fn load_cohort_genotypes(design: &CohortDesign) -> Result<Option<CohortGenotypes>, SimError> {
    let Some(vcf) = &design.genotype_vcf else {
        return Ok(None);
    };
    let mut qtls = match &design.qtl_tsv {
        Some(p) => parse_qtl_tsv(&read_text_file(p)?, design.eqtl_winners_curse)?,
        None => Vec::new(),
    };
    let mut want: HashMap<(String, usize), Vec<usize>> = HashMap::new();
    for (k, q) in qtls.iter().enumerate() {
        if let Some((c, p, ..)) = variant_key(&q.variant_id) {
            want.entry((c, p)).or_default().push(k);
        }
    }
    let mut cols: Option<Vec<usize>> = None;
    let mut found: Vec<Option<Vec<(bool, bool)>>> = vec![None; qtls.len()];
    for_each_chunk(vcf, |block| {
        for line in block.lines() {
            if line.starts_with("#CHROM") {
                cols = Some(parse_sample_cols(line, &design.genotype_samples)?);
            } else if !line.starts_with('#')
                && let Some(sample_cols) = cols.as_deref()
            {
                scan_qtl_line(line, sample_cols, &qtls, &want, &mut found);
            }
        }
        Ok(())
    })?;
    let Some(sample_cols) = cols else {
        return Err(SimError::InvalidInput(String::from(
            "genotype_vcf has no #CHROM header",
        )));
    };
    let mut haps = vec![Vec::new(); sample_cols.len()];
    let mut it = found.into_iter();
    qtls.retain(|_| match it.next().flatten() {
        Some(gt) => {
            haps.iter_mut().zip(gt).for_each(|(h, g)| h.push(g));
            true
        }
        None => false,
    });
    Ok(Some(CohortGenotypes {
        panel_ids: design.genotype_samples.clone(),
        qtls,
        haps,
    }))
}

fn scan_qtl_line(
    line: &str,
    cols: &[usize],
    qtls: &[Qtl],
    want: &HashMap<(String, usize), Vec<usize>>,
    found: &mut [Option<Vec<(bool, bool)>>],
) {
    let f: Vec<&str> = line.splitn(3, '\t').collect();
    let Some(ks) = f
        .get(1)
        .and_then(|p| p.parse().ok())
        .and_then(|p: usize| want.get(&(f[0].to_owned(), p)))
    else {
        return;
    };
    let rec: Vec<&str> = line.split('\t').collect();
    for &k in ks {
        let Some((_, _, r, a)) = variant_key(&qtls[k].variant_id) else {
            continue;
        };
        if rec.get(3) != Some(&r.as_str())
            || !rec
                .get(4)
                .is_some_and(|alts| alts.split(',').any(|x| x == a))
        {
            continue;
        }
        let hap = |col: usize| {
            parse_vcf_record(&rec, col)
                .iter()
                .find(|v| v.alt_bases == a.as_bytes())
                .map_or((false, false), |v| (v.h1_alt, v.h2_alt))
        };
        found[k] = Some(cols.iter().map(|&c| hap(c)).collect());
    }
}

/// `cohort/truth_qtl.tsv`: one row per applied QTL, phased genotype (`H1|H2` alt dosage) per sample.
#[must_use]
pub fn truth_qtl_tsv(cohort: &CohortPlan, g: &CohortGenotypes) -> String {
    let mut out = String::from("kind\tgene_id\tvariant_id\teffect\ttx_id");
    for s in &cohort.samples {
        let _ = write!(out, "\t{}", s.sample_id);
    }
    out.push('\n');
    for (k, q) in g.qtls.iter().enumerate() {
        let kind = if q.kind == QtlKind::Eqtl {
            "eqtl"
        } else {
            "sqtl"
        };
        let tx = q.tx_id.as_deref().unwrap_or(".");
        let _ = write!(
            out,
            "{kind}\t{}\t{}\t{:.4}\t{tx}",
            q.gene_id, q.variant_id, q.effect
        );
        for row in &g.haps {
            let (a, b) = row.get(k).copied().unwrap_or_default();
            let _ = write!(out, "\t{}|{}", u8::from(a), u8::from(b));
        }
        out.push('\n');
    }
    out
}

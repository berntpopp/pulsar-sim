//! H14 Rust arm: PULSAR `splicing::recompute_cohort_beta_binomial` (fix/gh-vcf-splice-333-345 4ce17be)
//! on `fraser.tsv` tables. Usage: h14-rust-arm <paths.txt> <min_delta> <max_fdr> > outliers.tsv
//! Rows are rebuilt from fraser.tsv: donor/acceptor split sums = the sample's split reads at the two
//! intron ends, unsplit_donor = u_nonsplit (the file does not split it by side), jaccard as written.
use std::collections::HashMap;
use std::io::{BufRead, BufReader, Write};

use pulsar_core::splicing::{
    Fraser2JaccardRow, Fraser2OutlierConfig, PackedJunctionKey, SpliceStrand,
    recompute_cohort_beta_binomial,
};

const CHROMS: [&str; 24] = [
    "chr1", "chr2", "chr3", "chr4", "chr5", "chr6", "chr7", "chr8", "chr9", "chr10", "chr11",
    "chr12", "chr13", "chr14", "chr15", "chr16", "chr17", "chr18", "chr19", "chr20", "chr21",
    "chr22", "chrX", "chrY",
];

type Raw = (u8, u32, u32, SpliceStrand, u32, u32, f64);

fn parse(line: &str) -> Option<Raw> {
    let f: Vec<&str> = line.split('\t').collect();
    let name = *f.get(1)?;
    let c = CHROMS.iter().position(|x| *x == name)? as u8 + 1;
    let strand = match *f.get(4)? {
        "+" => SpliceStrand::Forward,
        "-" => SpliceStrand::Reverse,
        _ => SpliceStrand::Unknown,
    };
    Some((c, f[2].parse().ok()?, f[3].parse().ok()?, strand, f[5].parse().ok()?, f[6].parse().ok()?, f[8].parse().ok()?))
}

fn read_sample(path: &str) -> std::io::Result<Vec<Fraser2JaccardRow>> {
    let raw: Vec<Raw> = BufReader::new(std::fs::File::open(path)?)
        .lines()
        .skip(1)
        .filter_map(|l| l.ok().and_then(|l| parse(&l)))
        .collect();
    let (mut ds, mut as_) = (HashMap::new(), HashMap::new());
    for r in &raw {
        *ds.entry((r.0, r.1)).or_insert(0u32) += r.4;
        *as_.entry((r.0, r.2)).or_insert(0u32) += r.4;
    }
    let mut rows: Vec<Fraser2JaccardRow> = raw
        .iter()
        .filter_map(|r| {
            Some(Fraser2JaccardRow {
                key: PackedJunctionKey::new(r.0, r.1, r.2, r.3)?,
                split_count: r.4,
                h1_alt_count: 0,
                h2_ref_count: 0,
                donor_split_sum: ds[&(r.0, r.1)],
                acceptor_split_sum: as_[&(r.0, r.2)],
                unsplit_donor: r.5,
                unsplit_acceptor: 0,
                jaccard: r.6,
            })
        })
        .collect();
    rows.sort_unstable_by_key(|r| r.key);
    rows.dedup_by_key(|r| r.key);
    Ok(rows)
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<String> = std::env::args().collect();
    let paths: Vec<String> = std::fs::read_to_string(a.get(1).ok_or("paths.txt")?)?
        .lines()
        .map(str::to_owned)
        .collect();
    let cohort = paths.iter().map(|p| read_sample(p)).collect::<Result<Vec<_>, _>>()?;
    let cfg = Fraser2OutlierConfig {
        min_delta_jaccard: a.get(2).ok_or("min_delta")?.parse()?,
        max_fdr: a.get(3).ok_or("max_fdr")?.parse()?,
        ..Fraser2OutlierConfig::default()
    };
    let (unique, calls) = recompute_cohort_beta_binomial(&cohort, &cfg);
    let mut out = std::io::BufWriter::new(std::io::stdout().lock());
    writeln!(out, "# unique_junctions={unique}")?;
    writeln!(out, "si\tchrom\ta\tb\tsplit\tdenom\tdelta\tz\tp\tpadj")?;
    for o in calls {
        let k = o.row.key;
        writeln!(out, "{}\t{}\t{}\t{}\t{}\t{}\t{:.5}\t{:.3}\t{:.3e}\t{:.3e}", o.sample_idx,
            CHROMS[usize::from(k.chrom_id()) - 1], k.donor_pos(), k.acceptor_pos(), o.row.split_count,
            o.total_denom, o.delta_jaccard, o.z_score, o.p_value, o.padj_fdr)?;
    }
    Ok(())
}

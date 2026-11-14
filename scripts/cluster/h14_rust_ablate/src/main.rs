//! H14 ablation of the PULSAR junction-outlier screen (Amendment 4/4b of results/H14_junction_threshold.md).
//!
//! Usage: h14-rust-ablate <paths.txt> <switches> <keep_p> <print_p> [<basis_paths.txt>] > cells.tsv
//! switches: comma list of q=<0..4>|q=N (N-adaptive), loo=0|1, rhoM=0|1, mu=0|1 (pooled), mask=0|1, cov=<min denom>;
//! gate=<λ/trace acceptance, default 0.15; exploratory>; omitted = PULSAR default (q=4, loo=1, rhoM=0, mu=0, mask=0, cov=10). Rows: every tested cell with p <= print_p,
//! or global / per-sample BH padj <= 0.2 (padj exact for p <= keep_p). `basis_paths.txt`: fit the confounder basis
//! on these tables instead (same sample order; leakage check). fraser.tsv parsing as h14_rust_arm.
mod ablate;
mod screen;

use std::collections::HashMap;
use std::io::{BufRead, BufReader, Write};

use pulsar_core::splicing::{Fraser2JaccardRow, Fraser2OutlierConfig, PackedJunctionKey, SpliceStrand};

use ablate::{Ablate, Cell};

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

fn read_cohort(list: &str) -> Result<Vec<Vec<Fraser2JaccardRow>>, Box<dyn std::error::Error>> {
    let paths: Vec<String> = std::fs::read_to_string(list)?.lines().map(str::to_owned).collect();
    Ok(paths.iter().map(|p| read_sample(p)).collect::<Result<Vec<_>, _>>()?)
}

fn switches(spec: &str, n: usize) -> Result<(Ablate, u32), Box<dyn std::error::Error>> {
    let (mut ab, mut cov) = (Ablate::default(), 10u32);
    for kv in spec.split(',').filter(|s| !s.is_empty() && *s != "default") {
        let (k, v) = kv.split_once('=').ok_or("switch k=v")?;
        match k {
            "q" if v == "N" => ab.max_rank = (n / 20).saturating_sub(1).min(4),
            "q" => ab.max_rank = v.parse()?,
            "loo" => ab.loo = v == "1",
            "rhoM" => ab.rho_m = v == "1",
            "mu" => ab.mu_pooled = v == "1",
            "mask" => ab.mask = v == "1",
            "cov" => cov = v.parse()?,
            "gate" => ab.frac_gate = v.parse()?,
            _ => return Err(format!("unknown switch {k}").into()),
        }
    }
    Ok((ab, cov))
}

/// BH adjusted p over `idx` (cells sorted by p) with `m` tests.
fn bh(cells: &[Cell], idx: &[usize], m: f64, out: &mut [f64]) {
    let mut prev = 1.0_f64;
    for (r, &i) in idx.iter().enumerate().rev() {
        prev = prev.min((cells[i].p * m / (r + 1) as f64).min(1.0));
        out[i] = prev;
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<String> = std::env::args().collect();
    let cohort = read_cohort(a.get(1).ok_or("paths.txt")?)?;
    let (ab, cov) = switches(a.get(2).ok_or("switches")?, cohort.len())?;
    let keep_p: f64 = a.get(3).ok_or("keep_p")?.parse()?;
    let print_p: f64 = a.get(4).ok_or("print_p")?.parse()?;
    let cfg = Fraser2OutlierConfig { min_coverage: cov, ..Fraser2OutlierConfig::default() };
    let basis = match a.get(5) {
        Some(l) => Some(screen::cohort_basis(&read_cohort(l)?, &cfg, ab.max_rank, ab.frac_gate)),
        None => None,
    };
    let out = screen::screen(&cohort, &cfg, &ab, basis, keep_p);
    let cells = &out.cells;
    let mut order: Vec<usize> = (0..cells.len()).collect();
    order.sort_unstable_by(|&x, &y| {
        cells[x].p.total_cmp(&cells[y].p).then((cells[x].si, cells[x].key).cmp(&(cells[y].si, cells[y].key)))
    });
    let total: u64 = out.tested_per_sample.iter().sum();
    let (mut pg, mut ps) = (vec![1.0; cells.len()], vec![1.0; cells.len()]);
    bh(cells, &order, total.max(cells.len() as u64) as f64, &mut pg);
    let mut by_s: Vec<Vec<usize>> = vec![Vec::new(); cohort.len()];
    for &i in &order {
        by_s[cells[i].si as usize].push(i);
    }
    for (s, idx) in by_s.iter().enumerate() {
        bh(cells, idx, (out.tested_per_sample[s].max(idx.len() as u64)) as f64, &mut ps);
    }
    let mut w = std::io::BufWriter::new(std::io::stdout().lock());
    writeln!(w, "# switches={ab:?} cov={cov} basis_rank={} unique_junctions={} tested={total}", out.basis_rank, out.unique)?;
    let tps: Vec<String> = out.tested_per_sample.iter().map(u64::to_string).collect();
    writeln!(w, "# tested_per_sample={}", tps.join(","))?;
    writeln!(w, "si\tchrom\ta\tb\tstrand\tsplit\tdenom\tj\tmu\tdelta\trho\tp\tpadj\tpadj_s")?;
    for &i in &order {
        let c = cells[i];
        if c.p > print_p && pg[i] > 0.2 && ps[i] > 0.2 {
            continue;
        }
        let k = c.key;
        let st = match k.strand() { SpliceStrand::Forward => '+', SpliceStrand::Reverse => '-', _ => '.' };
        writeln!(w, "{}\t{}\t{}\t{}\t{st}\t{}\t{}\t{:.5}\t{:.5}\t{:.5}\t{:.4e}\t{:.4e}\t{:.4e}\t{:.4e}", c.si,
            CHROMS[usize::from(k.chrom_id()) - 1], k.donor_pos(), k.acceptor_pos(), c.k, c.denom, c.j, c.mu,
            c.delta, c.rho, c.p, pg[i], ps[i])?;
    }
    Ok(())
}

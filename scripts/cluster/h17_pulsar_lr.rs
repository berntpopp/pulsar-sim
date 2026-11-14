//! H17 harness (PULSAR `examples/`): run PULSAR v0.18.1's long-read split-chain fusion detector
//! (`splice_refine::refine_long_cohort_splicing`; the `pulsar align` CLI discards its report) and
//! write breakpoint clusters (+-10 bp) with >= 2 supporting reads as headed BEDPE for `pulsar-sim score-fusions`.
//!
//!   cp h17_pulsar_lr.rs <PULSAR checkout @ 0c0b7a1>/crates/pulsar-cli/examples/
//!   cargo run --release -p pulsar-cli --example h17_pulsar_lr -- <fa> <gtf> <pidx> <reads.fq.gz> <preset> <out.bedpe>

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::Path;

use pulsar_core::aligner_long::align_long_read;
use pulsar_core::aligner_long_seed::LongSeedIndex;
use pulsar_core::config::{PulsarConfig, PulsarPreset};
use pulsar_core::splice_refine::refine_long_cohort_splicing;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<String> = std::env::args().collect();
    let [_, fa, gtf, pidx, reads, preset, out] = a.as_slice() else {
        return Err("usage: <fa> <gtf> <pidx> <reads.fq.gz> <preset> <out.bedpe>".into());
    };
    let mut loaded = pulsar_eval::load_or_build_spliced_index_with_mode(
        Path::new(fa),
        Some(Path::new(gtf)),
        None,
        Some(Path::new(pidx)),
        (true, true),
    )?;
    let dense = LongSeedIndex::build(&loaded.index, &loaded.txs);
    loaded.index.long_seeds = (!dense.is_empty()).then_some(dense);
    let cfg = PulsarConfig::from_preset(PulsarPreset::parse(preset).ok_or("bad preset")?).align;
    let recs = pulsar_io::fastq::read_long_fastq(Path::new(reads), None)?;
    let seqs: Vec<&[u8]> = recs.iter().map(|r| r.seq.as_slice()).collect();
    // pulsar-cli has no rayon dependency: align in scoped-thread chunks (input order kept).
    let threads = std::thread::available_parallelism().map_or(8, usize::from);
    let chunk = seqs.len().div_ceil(threads).max(1);
    let mut alns = Vec::with_capacity(seqs.len());
    std::thread::scope(|sc| {
        let jobs: Vec<_> = seqs
            .chunks(chunk)
            .map(|c| sc.spawn(|| c.iter().map(|&s| align_long_read(&loaded.index, s, &cfg)).collect::<Vec<_>>()))
            .collect();
        for j in jobs {
            alns.extend(j.join().unwrap_or_default());
        }
    });
    let report = refine_long_cohort_splicing(&loaded.index, &seqs, &mut alns, &cfg);
    let name = |id: u8| loaded.index.chroms.get(usize::from(id)).map_or("?", |c| c.name.as_str());
    let mut pairs: BTreeMap<(u8, u32, u8, u32), usize> = BTreeMap::new();
    for f in &report.fusions {
        *pairs
            .entry((f.chrom_a, f.breakpoint_a_0b, f.chrom_b, f.breakpoint_b_0b))
            .or_default() += 1;
    }
    // Long-read breakpoints scatter by a few bases: merge pairs within 10 bp (both sides) of a
    // cluster's first pair, then keep clusters with >= 2 reads.
    let mut clusters: Vec<((u8, u32, u8, u32), usize)> = Vec::new();
    for (k, n) in pairs {
        match clusters.iter_mut().find(|(c, _)| {
            c.0 == k.0 && c.2 == k.2 && c.1.abs_diff(k.1) <= 10 && c.3.abs_diff(k.3) <= 10
        }) {
            Some(c) => c.1 += n,
            None => clusters.push((k, n)),
        }
    }
    let mut tsv = String::from("chrom1\tstart1\tend1\tchrom2\tstart2\tend2\treads\n");
    for ((ca, pa, cb, pb), n) in clusters.into_iter().filter(|&(_, n)| n >= 2) {
        let _ = writeln!(tsv, "{}\t{pa}\t{}\t{}\t{pb}\t{}\t{n}", name(ca), pa + 1, name(cb), pb + 1);
    }
    std::fs::write(out, tsv)?;
    eprintln!("{} split candidates, {} reads", report.fusions.len(), seqs.len());
    Ok(())
}

//! Streaming per-sample output writer: FASTQ(.gz), truth BAM (+ optional SAM), `truth_reads.tsv`.
//!
//! Every file is SHA-256 hashed while written so provenance never re-reads large outputs.

use std::collections::{BTreeMap, HashMap};
use std::fmt::Write as _;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::PathBuf;

use rayon::prelude::*;
use sha2::{Digest, Sha256};
use sim_core::{
    FastqRecord, MoleculeResult, ReferenceData, SimConfig, SimError, TruthAlignment, TruthReadRow,
    hex_encode,
};

use crate::bam::{BGZF_EOF, encode_bam_header, encode_bam_record, write_bgzf_blocks};
use crate::io_err;
use crate::sam_bam::{render_sam_header, render_sam_record};

struct HashedFile {
    path: PathBuf,
    out: BufWriter<File>,
    sha: Sha256,
    bgzf: bool,
}

impl HashedFile {
    fn create(path: PathBuf, bgzf: bool) -> Result<Self, SimError> {
        let file = File::create(&path).map_err(|e| io_err(&path, e))?;
        Ok(Self {
            out: BufWriter::with_capacity(1 << 20, file),
            sha: Sha256::new(),
            path,
            bgzf,
        })
    }

    fn put(&mut self, data: &[u8]) -> Result<(), SimError> {
        let res = if self.bgzf {
            let mut tee = Tee(&mut self.out, &mut self.sha);
            write_bgzf_blocks(&mut tee, data)
        } else {
            self.sha.update(data);
            self.out.write_all(data)
        };
        res.map_err(|e| io_err(&self.path, e))
    }

    fn finish(mut self) -> Result<(String, String), SimError> {
        if self.bgzf {
            self.sha.update(BGZF_EOF);
            self.out
                .write_all(&BGZF_EOF)
                .map_err(|e| io_err(&self.path, e))?;
        }
        self.out.flush().map_err(|e| io_err(&self.path, e))?;
        let name = self
            .path
            .file_name()
            .map_or_else(String::new, |n| n.to_string_lossy().into_owned());
        Ok((name, hex_encode(&self.sha.finalize())))
    }
}

struct Tee<'a>(&'a mut BufWriter<File>, &'a mut Sha256);

impl Write for Tee<'_> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.1.update(buf);
        self.0.write_all(buf).map(|()| buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        self.0.flush()
    }
}

/// Streaming writer for one simulated sample directory.
pub struct RunWriter {
    r1: HashedFile,
    r2: Option<HashedFile>,
    bam: HashedFile,
    sam: Option<HashedFile>,
    reads_tsv: HashedFile,
    ref_ids: HashMap<String, i32>,
}

impl std::fmt::Debug for RunWriter {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("RunWriter").finish_non_exhaustive()
    }
}

const TRUTH_READS_HEADER: &str = "qname\tsample_id\tgene_id\ttx_id\tchrom\tstrand\thaplotype\tphase_set\tr1_pos_0b\tr1_cigar\tr1_nm\tr2_pos_0b\tr2_cigar\tr2_nm\tevent_kind\tedited_loci_count\ttrunc_permille\tartifact\n";

impl RunWriter {
    /// Create `R1.fq[.gz]`, `R2.fq[.gz]` (paired short reads), `truth.bam`, optional `truth.sam`.
    pub fn create(cfg: &SimConfig, reference: &ReferenceData) -> Result<Self, SimError> {
        let dir = &cfg.out_dir;
        std::fs::create_dir_all(dir).map_err(|e| io_err(dir, e))?;
        let ext = if cfg.fastq_gz { "fq.gz" } else { "fq" };
        let paired = cfg.paired && cfg.read_mode == sim_core::ReadMode::Sr;
        let header = render_sam_header(&cfg.sample_id, cfg.read_mode, &reference.chroms);
        let mut w = Self {
            r1: HashedFile::create(dir.join(format!("R1.{ext}")), cfg.fastq_gz)?,
            r2: paired
                .then(|| HashedFile::create(dir.join(format!("R2.{ext}")), cfg.fastq_gz))
                .transpose()?,
            bam: HashedFile::create(dir.join("truth.bam"), true)?,
            sam: cfg
                .write_sam
                .then(|| HashedFile::create(dir.join("truth.sam"), false))
                .transpose()?,
            reads_tsv: HashedFile::create(dir.join("truth_reads.tsv"), false)?,
            ref_ids: reference
                .chroms
                .iter()
                .enumerate()
                .map(|(i, c)| (c.name.clone(), i32::try_from(i).unwrap_or(i32::MAX)))
                .collect(),
        };
        w.bam.put(&encode_bam_header(&header, &reference.chroms))?;
        if let Some(sam) = &mut w.sam {
            sam.put(header.as_bytes())?;
        }
        w.reads_tsv.put(TRUTH_READS_HEADER.as_bytes())?;
        Ok(w)
    }

    /// Append one ordered chunk of streamed molecules.
    pub fn write_chunk(&mut self, chunk: &[MoleculeResult]) -> Result<(), SimError> {
        let r1: Vec<&FastqRecord> = chunk.iter().map(|m| &m.r1_fq).collect();
        let r2: Vec<&FastqRecord> = chunk.iter().filter_map(|m| m.r2_fq.as_ref()).collect();
        let alns: Vec<&TruthAlignment> = chunk.iter().flat_map(|m| &m.alns).collect();
        let rows: Vec<&TruthReadRow> = chunk.iter().map(|m| &m.row).collect();
        self.write_parts(&r1, &r2, &alns, &rows)
    }

    /// Append records given as parallel slices (in-memory runs share the streaming encoders).
    pub fn write_parts(
        &mut self,
        r1: &[&FastqRecord],
        r2: &[&FastqRecord],
        alns: &[&TruthAlignment],
        rows: &[&TruthReadRow],
    ) -> Result<(), SimError> {
        self.r1.put(&encode_fastq(r1))?;
        if let Some(f) = &mut self.r2 {
            f.put(&encode_fastq(r2))?;
        }
        let ids: HashMap<&str, i32> = self.ref_ids.iter().map(|(k, &v)| (k.as_str(), v)).collect();
        let mut bam = Vec::with_capacity(alns.len() * 400);
        for aln in alns {
            encode_bam_record(aln, &ids, &mut bam)?;
        }
        self.bam.put(&bam)?;
        if let Some(sam) = &mut self.sam {
            let text: String = alns
                .par_iter()
                .map(|a| {
                    let mut s = String::with_capacity(512);
                    render_sam_record(a, &mut s);
                    s
                })
                .collect();
            sam.put(text.as_bytes())?;
        }
        let mut tsv = String::with_capacity(rows.len() * 160);
        for r in rows {
            render_truth_read_row(r, &mut tsv);
        }
        self.reads_tsv.put(tsv.as_bytes())
    }

    /// Flush and close all files; returns `file_name -> sha256` for the provenance sidecar.
    pub fn finish(self) -> Result<BTreeMap<String, String>, SimError> {
        let mut digests = BTreeMap::new();
        for f in [
            Some(self.r1),
            self.r2,
            Some(self.bam),
            self.sam,
            Some(self.reads_tsv),
        ]
        .into_iter()
        .flatten()
        {
            let (name, sha) = f.finish()?;
            digests.insert(name, sha);
        }
        Ok(digests)
    }
}

fn encode_fastq(records: &[&FastqRecord]) -> Vec<u8> {
    let mut out = Vec::with_capacity(records.len() * 330);
    for rec in records {
        out.push(b'@');
        out.extend_from_slice(rec.name.as_bytes());
        out.push(b'\n');
        out.extend_from_slice(&rec.seq);
        out.extend_from_slice(b"\n+\n");
        out.extend_from_slice(&rec.qual);
        out.push(b'\n');
    }
    out
}

fn render_truth_read_row(r: &TruthReadRow, out: &mut String) {
    let r2_pos = r
        .r2_pos_0b
        .map_or_else(|| String::from("*"), |p| p.to_string());
    let _ = writeln!(
        out,
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
        r.qname,
        r.sample_id,
        r.gene_id,
        r.tx_id,
        r.chrom,
        r.strand.as_char(),
        r.haplotype,
        r.phase_set,
        r.r1_pos_0b,
        r.r1_cigar,
        r.r1_nm,
        r2_pos,
        r.r2_cigar,
        r.r2_nm,
        r.event_kind.as_str(),
        r.edited_loci_count,
        r.trunc_permille,
        r.artifact.as_str()
    );
}

// ponytail: re-hashes inputs per sample in cohort mode (~2 s per 3 GB FASTA); cache if that ever matters.
pub(crate) fn input_sha256(cfg: &SimConfig) -> Result<BTreeMap<String, String>, SimError> {
    let inputs = [
        ("fasta_path", &cfg.fasta_path),
        ("gtf_path", &cfg.gtf_path),
        ("vcf_path", &cfg.vcf_path),
        ("expression_tsv", &cfg.expression_tsv),
    ];
    let mut out = BTreeMap::new();
    for (key, path) in inputs {
        let Some(path) = path else { continue };
        let mut file = File::open(path).map_err(|e| io_err(path, e))?;
        let mut sha = Sha256::new();
        io::copy(&mut file, &mut sha).map_err(|e| io_err(path, e))?;
        out.insert(String::from(key), hex_encode(&sha.finalize()));
    }
    Ok(out)
}

#[cfg(test)]
mod input_hash_tests {
    use super::input_sha256;

    #[test]
    fn input_hash_tracks_file_content_not_path() {
        let path = std::env::temp_dir().join("pulsar_sim_io_input_hash.tsv");
        let cfg = sim_core::SimConfig {
            expression_tsv: Some(path.clone()),
            ..sim_core::SimConfig::default()
        };
        std::fs::write(&path, "GENE1\t10\n").expect("write");
        let a = input_sha256(&cfg).expect("hash");
        std::fs::write(&path, "GENE1\t20\n").expect("write");
        let b = input_sha256(&cfg).expect("hash");
        assert_eq!(a.keys().collect::<Vec<_>>(), ["expression_tsv"]);
        assert_ne!(a, b);
        assert_eq!(cfg.config_sha256().ok(), cfg.config_sha256().ok());
        let _ = std::fs::remove_file(&path);
    }
}

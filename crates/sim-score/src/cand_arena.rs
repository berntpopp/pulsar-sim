//! Compact 40-byte candidate record arena and open-addressed lookup table (`~68 B/rec` incl.
//! flat `qnames`, packed `cigar_ops`, and hash slots).

use sim_core::CigarOp;
use sim_io::BamView;

/// Compact 40-byte candidate record (`8B`-aligned, zero padding bytes).
#[derive(Clone, Copy)]
pub(crate) struct CandRec {
    qname_off: u64,
    cigar_off: u64,
    pub(crate) pos_0b: u32,
    cigar_len: u32,
    pub(crate) nm: u32,
    pub(crate) ps: u32,
    pub(crate) chrom_id: u32,
    qname_len: u16,
    hp: u8,
    /// bits `0..2` = `(flag & 0xC0) >> 6`, bit `2` = `has_zg`, bits `3..5` = `inferred_hp`.
    meta: u8,
}

const _: () = assert!(size_of::<CandRec>() == 40);

impl CandRec {
    pub(crate) const fn mate(self) -> u16 {
        ((self.meta & 0x3) as u16) << 6
    }

    pub(crate) const fn is_r2(self) -> bool {
        (self.meta & 0x2) != 0
    }

    pub(crate) const fn has_zg(self) -> bool {
        (self.meta & 0x4) != 0
    }

    pub(crate) const fn effective_hp(self, has_explicit_hp2: bool) -> u8 {
        if has_explicit_hp2 {
            self.hp
        } else {
            (self.meta >> 3) & 0x3
        }
    }
}

/// Open-addressed hash table over a flat `Vec<CandRec>` + byte/CIGAR arenas (exact key bytes).
#[derive(Default)]
pub(crate) struct CandArena {
    recs: Vec<CandRec>,
    qnames: Vec<u8>,
    cigar_ops: Vec<u32>,
    /// `0` = empty, else `rec_idx + 1`.
    table: Vec<u32>,
}

impl CandArena {
    pub(crate) fn len(&self) -> usize {
        self.recs.len()
    }

    pub(crate) fn insert(&mut self, view: &BamView<'_>, chrom_id: u32, inferred_hp: u8) {
        if (self.recs.len() + 1) * 10 >= self.table.len() * 7 {
            self.grow();
        }
        let mate = view.flag & 0xC0;
        let mask = self.table.len() - 1;
        let mut slot = hash_qname_mate(view.qname, mate) & mask;
        loop {
            let entry = self.table[slot];
            if entry == 0 {
                let rec = self.push_rec(view, chrom_id, inferred_hp);
                let idx = self.recs.len();
                self.recs.push(rec);
                self.table[slot] = u32::try_from(idx + 1).unwrap_or(u32::MAX);
                return;
            }
            let idx = (entry - 1) as usize;
            if self.matches(idx, view.qname, mate) {
                // Match `HashMap::collect()` last-wins semantics on duplicate primary records.
                let cigar_off = self.cigar_ops.len() as u64;
                self.cigar_ops.extend_from_slice(view.cigar_u32);
                let r = &mut self.recs[idx];
                r.cigar_off = cigar_off;
                r.cigar_len = u32::try_from(view.cigar_u32.len()).unwrap_or(u32::MAX);
                r.pos_0b = u32::try_from(view.pos_0b).unwrap_or(u32::MAX);
                r.nm = view.nm;
                r.ps = view.ps;
                r.chrom_id = chrom_id;
                r.hp = view.hp;
                r.meta = pack_meta(view.flag, !view.gene_id.is_empty(), inferred_hp);
                return;
            }
            slot = (slot + 1) & mask;
        }
    }

    fn push_rec(&mut self, view: &BamView<'_>, chrom_id: u32, inferred_hp: u8) -> CandRec {
        let qname_off = self.qnames.len() as u64;
        self.qnames.extend_from_slice(view.qname);
        let cigar_off = self.cigar_ops.len() as u64;
        self.cigar_ops.extend_from_slice(view.cigar_u32);
        CandRec {
            qname_off,
            cigar_off,
            pos_0b: u32::try_from(view.pos_0b).unwrap_or(u32::MAX),
            cigar_len: u32::try_from(view.cigar_u32.len()).unwrap_or(u32::MAX),
            nm: view.nm,
            ps: view.ps,
            chrom_id,
            qname_len: u16::try_from(view.qname.len()).unwrap_or(u16::MAX),
            hp: view.hp,
            meta: pack_meta(view.flag, !view.gene_id.is_empty(), inferred_hp),
        }
    }

    pub(crate) fn get(&self, qname: &[u8], mate: u16) -> Option<CandRec> {
        if self.table.is_empty() {
            return None;
        }
        let mask = self.table.len() - 1;
        let mut slot = hash_qname_mate(qname, mate) & mask;
        loop {
            let entry = self.table[slot];
            if entry == 0 {
                return None;
            }
            let idx = (entry - 1) as usize;
            if self.matches(idx, qname, mate) {
                return Some(self.recs[idx]);
            }
            slot = (slot + 1) & mask;
        }
    }

    fn matches(&self, idx: usize, qname: &[u8], mate: u16) -> bool {
        let r = self.recs[idx];
        if r.mate() != mate || usize::from(r.qname_len) != qname.len() {
            return false;
        }
        let off = usize::try_from(r.qname_off).unwrap_or(0);
        &self.qnames[off..off + qname.len()] == qname
    }

    fn grow(&mut self) {
        let new_cap = (self.table.len() * 2).max(1024);
        let mask = new_cap - 1;
        let mut table = vec![0u32; new_cap];
        for (idx, r) in self.recs.iter().enumerate() {
            let off = usize::try_from(r.qname_off).unwrap_or(0);
            let q = &self.qnames[off..off + usize::from(r.qname_len)];
            let mut slot = hash_qname_mate(q, r.mate()) & mask;
            while table[slot] != 0 {
                slot = (slot + 1) & mask;
            }
            table[slot] = u32::try_from(idx + 1).unwrap_or(u32::MAX);
        }
        self.table = table;
    }

    pub(crate) fn decode_cigar_into(&self, r: CandRec, out: &mut Vec<CigarOp>) {
        let off = usize::try_from(r.cigar_off).unwrap_or(0);
        let len = r.cigar_len as usize;
        decode_u32_cigar(&self.cigar_ops[off..off + len], out);
    }
}

const fn pack_meta(flag: u16, has_zg: bool, inferred_hp: u8) -> u8 {
    let mate = ((flag & 0xC0) >> 6) as u8;
    (mate & 0x3) | ((has_zg as u8) << 2) | ((inferred_hp & 0x3) << 3)
}

#[expect(
    clippy::cast_possible_truncation,
    reason = "hash truncation to usize for table index"
)]
fn hash_qname_mate(qname: &[u8], mate: u16) -> usize {
    let mut h = 0xcbf2_9ce4_8422_2325_u64 ^ u64::from(mate).wrapping_mul(0x9e37_79b9_7f4a_7c15);
    for &b in qname {
        h ^= u64::from(b);
        h = h.wrapping_mul(0x0000_0100_0000_01b3);
    }
    h ^= h >> 33;
    h = h.wrapping_mul(0xff51_afd7_ed55_8ccd);
    h ^= h >> 33;
    h as usize
}

pub(crate) fn decode_u32_cigar(ops: &[u32], out: &mut Vec<CigarOp>) {
    out.clear();
    for &v in ops {
        let n = (v >> 4) as usize;
        match v & 0xf {
            0 | 7 | 8 => out.push(CigarOp::M(n)),
            1 => out.push(CigarOp::I(n)),
            2 => out.push(CigarOp::D(n)),
            3 => out.push(CigarOp::N(n)),
            4 => out.push(CigarOp::S(n)),
            _ => {}
        }
    }
}

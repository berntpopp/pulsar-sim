//! Per-chromosome sorted indexes over phased variants and RNA editing sites (`O(log n)` lookups).

use std::collections::HashMap;

use crate::haplotype::{PhasedVariant, RnaEditingSite};

/// Sorted per-chromosome position index over variant and editing-site slices.
#[derive(Debug, Default)]
pub struct SiteIndex {
    variants: HashMap<String, Vec<(usize, usize)>>,
    editing: HashMap<String, Vec<(usize, usize)>>,
}

impl SiteIndex {
    /// Build `(pos_0b, slice_idx)` lists sorted by position for every chromosome.
    #[must_use]
    pub fn new(variants: &[PhasedVariant], editing: &[RnaEditingSite]) -> Self {
        let mut idx = Self::default();
        for (i, v) in variants.iter().enumerate() {
            idx.variants
                .entry(v.chrom.clone())
                .or_default()
                .push((v.pos_0b, i));
        }
        for (i, e) in editing.iter().enumerate() {
            idx.editing
                .entry(e.chrom.clone())
                .or_default()
                .push((e.pos_0b, i));
        }
        for list in idx.variants.values_mut().chain(idx.editing.values_mut()) {
            list.sort_unstable();
        }
        idx
    }

    /// Indices of variants starting in `[start_0b, end_0b)` on `chrom`, in position order.
    pub fn variants_in<'a>(
        &'a self,
        chrom: &str,
        start_0b: usize,
        end_0b: usize,
    ) -> impl Iterator<Item = (usize, usize)> + 'a {
        range_slice(self.variants.get(chrom), start_0b, end_0b)
            .iter()
            .copied()
    }

    /// Indices of editing sites in `[start_0b, end_0b)` on `chrom`, in position order.
    pub fn editing_in<'a>(
        &'a self,
        chrom: &str,
        start_0b: usize,
        end_0b: usize,
    ) -> impl Iterator<Item = (usize, usize)> + 'a {
        range_slice(self.editing.get(chrom), start_0b, end_0b)
            .iter()
            .copied()
    }
}

fn range_slice(list: Option<&Vec<(usize, usize)>>, start: usize, end: usize) -> &[(usize, usize)] {
    let Some(list) = list else {
        return &[];
    };
    let lo = list.partition_point(|&(p, _)| p < start);
    if lo == list.len() || list[lo].0 >= end {
        return &[];
    }
    let hi = lo + list[lo..].partition_point(|&(p, _)| p < end);
    &list[lo..hi]
}

//! A cis splice change (skipped exon, retained intron, moved splice site) acts on the pre-mRNA, so
//! every annotated isoform of the gene that uses the edited intron(s) carries it, not only the named
//! parent. Editing the parent alone dilutes the designed effect at the junction by the parent's
//! share of the gene (H11 ST7 exon skip: `psi_h1` 0.6 on a parent with ~1/3 of the exon's reads gave a
//! junction-level psi of ~0.2 and an intron Jaccard of 0.05, below any FRASER-style cutoff).

use crate::config::SimError;
use crate::event_apply::derived_tx;
use crate::event_ops::exons_valid;
use crate::events::EventSpec;
use crate::genome::{Exon, ReferenceData, SpliceEventKind, Transcript};

/// `(donor, acceptor)` intron, 0-based half-open.
pub(crate) type Intron = (usize, usize);

fn introns(ex: &[Exon]) -> Vec<Intron> {
    ex.windows(2)
        .map(|w| (w[0].end_0b, w[1].start_0b))
        .collect()
}

/// The intron run `(old, new)` that `edited` substitutes in `parent` (common ends removed).
pub(crate) fn intron_edit(parent: &[Exon], edited: &[Exon]) -> (Vec<Intron>, Vec<Intron>) {
    let (a, b) = (introns(parent), introns(edited));
    let p = a.iter().zip(&b).take_while(|(x, y)| x == y).count();
    let q = a[p..]
        .iter()
        .rev()
        .zip(b[p..].iter().rev())
        .take_while(|(x, y)| x == y)
        .count();
    (a[p..a.len() - q].to_vec(), b[p..b.len() - q].to_vec())
}

/// `exons` with the consecutive intron run `old` replaced by `new`; `None` if `exons` lacks it.
pub(crate) fn substitute_introns(
    exons: &[Exon],
    (old, new): (&[Intron], &[Intron]),
) -> Option<Vec<Exon>> {
    let ins = introns(exons);
    let i = (!old.is_empty())
        .then(|| ins.windows(old.len()).position(|w| w == old))
        .flatten()?;
    let mut cuts = vec![exons.first()?.start_0b];
    for &(d, a) in ins[..i].iter().chain(new).chain(&ins[i + old.len()..]) {
        cuts.extend([d, a]);
    }
    cuts.push(exons.last()?.end_0b);
    let out: Vec<Exon> = cuts
        .as_chunks::<2>()
        .0
        .iter()
        .map(|c| Exon {
            start_0b: c[0],
            end_0b: c[1],
        })
        .collect();
    exons_valid(&out).then_some(out)
}

/// Other annotated isoforms of `parent`'s gene that use the run `edit.0`, with their edited chains.
pub(crate) fn sibling_edits(
    reference: &ReferenceData,
    parent: &Transcript,
    edit: (&[Intron], &[Intron]),
) -> Vec<(usize, Vec<Exon>)> {
    reference
        .transcripts
        .iter()
        .enumerate()
        .filter(|(_, t)| {
            t.gene_id == parent.gene_id
                && t.tx_id != parent.tx_id
                && t.is_annotated
                && t.event_kind == SpliceEventKind::Annotated
        })
        .filter_map(|(i, t)| substitute_introns(&t.exons, edit).map(|ex| (i, ex)))
        .collect()
}

/// Move share `psi` of isoform `i` onto a copy with the edited exon chain; returns the copy's id.
pub(crate) fn derive_edited(
    reference: &mut ReferenceData,
    (i, exons): (usize, Vec<Exon>),
    spec: &EventSpec,
    kind: SpliceEventKind,
    psi: (f64, f64),
) -> Result<String, SimError> {
    let src = reference.transcripts[i].clone();
    let mut tx = derived_tx(reference, &src, spec, kind)?;
    tx.exons = exons;
    tx.psi_h1 = src.psi_h1 * psi.0;
    tx.psi_h2 = src.psi_h2 * psi.1;
    tx.baseline_psi = f64::midpoint(psi.0, psi.1) * src.baseline_psi;
    let p = &mut reference.transcripts[i];
    p.psi_h1 *= 1.0 - psi.0;
    p.psi_h2 *= 1.0 - psi.1;
    p.baseline_psi *= 1.0 - f64::midpoint(psi.0, psi.1);
    let id = tx.tx_id.clone();
    reference.transcripts.push(tx);
    Ok(id)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn chain(v: &[(usize, usize)]) -> Vec<Exon> {
        v.iter()
            .map(|&(start_0b, end_0b)| Exon { start_0b, end_0b })
            .collect()
    }

    #[test]
    fn skip_retention_and_shift_carry_over_to_isoforms_using_the_same_introns() {
        let parent = chain(&[(0, 100), (200, 300), (400, 500), (600, 700)]);
        // Sibling: other first and last exons, same middle exons and introns.
        let sib = chain(&[(50, 100), (200, 300), (400, 500), (600, 650)]);
        let other = chain(&[(0, 100), (250, 300), (400, 500)]); // different acceptor before exon 2
        let skip = chain(&[(0, 100), (200, 300), (600, 700)]);
        let edit = intron_edit(&parent, &skip);
        assert_eq!(edit, (vec![(300, 400), (500, 600)], vec![(300, 600)]));
        assert_eq!(
            substitute_introns(&sib, (&edit.0, &edit.1)),
            Some(chain(&[(50, 100), (200, 300), (600, 650)]))
        );
        let ir = chain(&[(0, 100), (200, 500), (600, 700)]);
        let edit = intron_edit(&parent, &ir);
        assert_eq!(edit, (vec![(300, 400)], vec![]));
        assert_eq!(
            substitute_introns(&other, (&edit.0, &edit.1)),
            Some(chain(&[(0, 100), (250, 500)]))
        );
        let a5 = chain(&[(0, 104), (200, 300), (400, 500), (600, 700)]);
        let edit = intron_edit(&parent, &a5);
        assert_eq!(edit, (vec![(100, 200)], vec![(104, 200)]));
        assert_eq!(substitute_introns(&other, (&edit.0, &edit.1)), None);
    }
}

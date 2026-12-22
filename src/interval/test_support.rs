//! Single-exon fixtures and a brute-force oracle shared by both interval backends.
use super::{IntersectOpts, StrandMode};
use crate::model::{Strand, Transcript};

pub(super) fn make_tx(chrom: &str, strand: Strand, start: u32, end: u32, name: &str) -> Transcript {
    crate::test_support::transcript(chrom, strand, name, &[(start, end)], &[])
}

pub(super) fn generated_tx(
    chrom: String,
    strand: Strand,
    start: u32,
    len: u32,
    name: String,
) -> Transcript {
    make_tx(&chrom, strand, start, start.saturating_add(len), &name)
}

pub(super) fn naive_pairs(
    a: &[Transcript],
    b: &[Transcript],
    opts: &IntersectOpts,
) -> Vec<(usize, usize)> {
    let mut out = Vec::new();
    for (ai, atx) in a.iter().enumerate() {
        for (bi, btx) in b.iter().enumerate() {
            if atx.chrom != btx.chrom {
                continue;
            }
            if opts.strand_mode == StrandMode::Match && atx.strand != btx.strand {
                continue;
            }
            let overlap = atx
                .tx_end
                .min(btx.tx_end)
                .get()
                .saturating_sub(atx.tx_start.max(btx.tx_start).get());
            if overlap == 0 {
                continue;
            }
            if let Some(min_overlap) = opts.min_overlap_bp {
                if overlap < min_overlap {
                    continue;
                }
            }
            out.push((ai, bi));
        }
    }
    out.sort_unstable();
    out
}

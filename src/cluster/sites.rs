//! Splice-site correction: where a boundary that too few reads share is moved to.
//!
//! Alignment places some splice junctions a few bases off. Junction clustering counts
//! how many reads share each splice site of a locus and moves every site with less than
//! the minimum support to a supported one within the correction offset. A read with a
//! site that has no supported site within the offset is set aside as rare.
//!
//! Two rules decide where a site goes:
//!
//! - **Its own kind.** A boundary where an intron starts is counted with, and corrected
//!   to, intron starts only, and likewise for intron ends. Pooled, a boundary could
//!   borrow support from the other end of a short exon or be moved onto it: the start
//!   of a nine-base exon seen six bases late went to the exon's end, and the read was
//!   lost.
//! - **The nearest.** Of the supported sites within the offset the nearest is taken,
//!   then the better supported, then the one that leaves the shorter intron. Read
//!   counting also prefers the isoform whose splice sites are nearest the read's, so
//!   clustering and counting agree about the site a read belongs to. The choice does
//!   not depend on the strand: the mirror image of a locus gets the mirror image of its
//!   corrections.
//!
//! Releases up to 0.3.2 pooled the two kinds and tried the supported site on the
//! right-hand side first, whatever its distance. A junction 3 bases from one annotated
//! site and 9 from another went to the farther one when that was on the right, and the
//! same locus on the other strand gave the opposite answer.
//!
//! Support is weighted as elsewhere in junction correction: one per read, and the
//! reference weight for an annotated site.

use std::cmp::Reverse;
use std::collections::HashMap;

/// Which end of an intron a boundary is, in genomic coordinates.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(crate) enum IntronSide {
    /// An exon ends and an intron starts.
    Start,
    /// An intron ends and the next exon starts.
    End,
}

impl IntronSide {
    const BOTH: [Self; 2] = [Self::Start, Self::End];

    /// The side of the boundary at `index` of a transcript's inner boundaries, which
    /// alternate from the end of the first exon.
    fn at(index: usize) -> Self {
        Self::BOTH[index % 2]
    }
}

/// Weighted support of every splice site of a locus, intron starts and intron ends
/// counted apart.
#[derive(Clone, Debug, Default)]
pub(crate) struct SiteSupport {
    /// Support by position, for [`IntronSide::Start`] and [`IntronSide::End`].
    sides: [HashMap<u32, u32>; 2],
}

/// Where each low-support site of a locus is moved to.
#[derive(Clone, Debug, Default)]
pub(crate) struct SiteCorrections {
    /// Per side: a low-support site and the supported site it is corrected to, or
    /// `None` when there is none within the offset. Supported sites are not listed.
    sides: [HashMap<u32, Option<u32>>; 2],
}

impl SiteSupport {
    /// Count the inner boundaries of one transcript with `weight`.
    ///
    /// `boundaries` are in genomic order from the end of the first exon to the start of
    /// the last, so that they alternate between intron starts and intron ends.
    pub(crate) fn add(&mut self, boundaries: &[u32], weight: u32) {
        for (index, &position) in boundaries.iter().enumerate() {
            *self.sides[index % 2].entry(position).or_insert(0) += weight;
        }
    }

    /// The correction of every site with less than `min_support`.
    pub(crate) fn corrections(&self, min_support: u32, offset: u32) -> SiteCorrections {
        let mut corrections = SiteCorrections::default();
        for (index, sites) in self.sides.iter().enumerate() {
            let side = IntronSide::at(index);
            let mut supported: Vec<(u32, u32)> = sites
                .iter()
                .filter(|(_, support)| **support >= min_support)
                .map(|(site, support)| (*site, *support))
                .collect();
            supported.sort_unstable();
            for (&site, _) in sites.iter().filter(|(_, support)| **support < min_support) {
                corrections.sides[index].insert(site, nearest_site(site, side, &supported, offset));
            }
        }
        corrections
    }
}

/// The supported site a boundary at `position` is corrected to: the nearest within
/// `offset`, then the better supported, then the one that leaves the shorter intron.
///
/// `supported` lists the supported sites of the boundary's side as `(position, support)`
/// in ascending order.
fn nearest_site(
    position: u32,
    side: IntronSide,
    supported: &[(u32, u32)],
    offset: u32,
) -> Option<u32> {
    // Only the first supported site on each side of the position can be the nearest.
    let right = supported.partition_point(|(site, _)| *site < position);
    let left = right.checked_sub(1);
    left.into_iter()
        .chain((right < supported.len()).then_some(right))
        .map(|index| supported[index])
        .filter(|(site, _)| site.abs_diff(position) <= offset)
        .max_by_key(|&(site, support)| {
            let shortens_intron = match side {
                IntronSide::Start => site > position,
                IntronSide::End => site < position,
            };
            (Reverse(site.abs_diff(position)), support, shortens_intron)
        })
        .map(|(site, _)| site)
}

impl SiteCorrections {
    /// The inner boundaries of one transcript after correction, or `None` when one of
    /// them has no supported site within the offset.
    ///
    /// The result is not checked for order: two corrected boundaries may meet or cross.
    pub(crate) fn apply(&self, boundaries: &[u32]) -> Option<Vec<u32>> {
        boundaries
            .iter()
            .enumerate()
            .map(
                |(index, position)| match self.sides[index % 2].get(position) {
                    Some(corrected) => *corrected,
                    None => Some(*position),
                },
            )
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const MIN_SUPPORT: u32 = 5;
    const OFFSET: u32 = 10;

    /// Support from transcripts given as `(inner boundaries, weight)`.
    fn support(transcripts: &[(&[u32], u32)]) -> SiteSupport {
        let mut support = SiteSupport::default();
        for (boundaries, weight) in transcripts {
            support.add(boundaries, *weight);
        }
        support
    }

    fn corrected(transcripts: &[(&[u32], u32)], boundaries: &[u32]) -> Option<Vec<u32>> {
        support(transcripts)
            .corrections(MIN_SUPPORT, OFFSET)
            .apply(boundaries)
    }

    #[test]
    fn a_site_goes_to_the_nearer_supported_site_whichever_side_it_is_on() {
        // Intron starts at 200 and 212, both annotated; the intron ends at 500.
        let annotation: [(&[u32], u32); 2] = [(&[200, 500], 5), (&[212, 500], 5)];
        for (seen, expected) in [(203, 200), (209, 212), (201, 200), (211, 212)] {
            let mut transcripts = annotation.to_vec();
            let read = [seen, 500];
            transcripts.push((&read, 1));
            assert_eq!(
                corrected(&transcripts, &read),
                Some(vec![expected, 500]),
                "intron start seen at {seen}"
            );
        }
        // The same for intron ends, at 500 and 512.
        let annotation: [(&[u32], u32); 2] = [(&[200, 500], 5), (&[200, 512], 5)];
        for (seen, expected) in [(503, 500), (509, 512)] {
            let mut transcripts = annotation.to_vec();
            let read = [200, seen];
            transcripts.push((&read, 1));
            assert_eq!(
                corrected(&transcripts, &read),
                Some(vec![200, expected]),
                "intron end seen at {seen}"
            );
        }
    }

    #[test]
    fn a_nearer_site_is_taken_over_a_better_supported_one() {
        let transcripts: [(&[u32], u32); 3] =
            [(&[200, 500], 5), (&[212, 500], 400), (&[203, 500], 1)];
        assert_eq!(corrected(&transcripts, &[203, 500]), Some(vec![200, 500]));
    }

    #[test]
    fn of_two_equally_near_sites_the_better_supported_is_taken() {
        for (left, right, expected) in [(5, 6, 212), (6, 5, 200), (40, 7, 200)] {
            let transcripts: [(&[u32], u32); 3] =
                [(&[200, 500], left), (&[212, 500], right), (&[206, 500], 1)];
            assert_eq!(
                corrected(&transcripts, &[206, 500]),
                Some(vec![expected, 500]),
                "support {left} and {right}"
            );
        }
    }

    #[test]
    fn of_two_level_sites_the_one_leaving_the_shorter_intron_is_taken() {
        // An intron start between 200 and 212: the later start shortens the intron.
        let starts: [(&[u32], u32); 3] = [(&[200, 500], 5), (&[212, 500], 5), (&[206, 500], 1)];
        assert_eq!(corrected(&starts, &[206, 500]), Some(vec![212, 500]));
        // An intron end between 500 and 512: the earlier end shortens it.
        let ends: [(&[u32], u32); 3] = [(&[200, 500], 5), (&[200, 512], 5), (&[200, 506], 1)];
        assert_eq!(corrected(&ends, &[200, 506]), Some(vec![200, 500]));
    }

    #[test]
    fn a_boundary_is_not_moved_to_a_site_of_the_other_kind() {
        // A nine-base exon 400..409 between two introns. A read sees the exon start at
        // 406: three bases from the exon's end, six from its start.
        let annotation: (&[u32], u32) = (&[200, 400, 409, 600], 5);
        let read = [200, 406, 409, 600];
        assert_eq!(
            corrected(&[annotation, (&read, 1)], &read),
            Some(vec![200, 400, 409, 600])
        );
        // Without a supported intron end in reach, the intron start nearby is no help.
        let read = [200, 420, 430, 600];
        let far_annotation: (&[u32], u32) = (&[200, 300, 425, 600], 5);
        assert_eq!(corrected(&[far_annotation, (&read, 1)], &read), None);
    }

    #[test]
    fn support_is_counted_for_each_kind_apart() {
        // 300 is where an intron starts in three reads and where one ends in two: five
        // boundaries, but neither kind has the minimum support.
        let as_start: [u32; 2] = [300, 500];
        let as_end: [u32; 2] = [100, 300];
        let transcripts: [(&[u32], u32); 2] = [(&as_start, 3), (&as_end, 2)];
        assert_eq!(corrected(&transcripts, &as_start), None);
        assert_eq!(corrected(&transcripts, &as_end), None);
    }

    #[test]
    fn a_supported_site_is_left_where_it_is() {
        // Five reads share 203, three bases from an annotated site with more support.
        let transcripts: [(&[u32], u32); 2] = [(&[200, 500], 400), (&[203, 500], 5)];
        assert_eq!(corrected(&transcripts, &[203, 500]), Some(vec![203, 500]));
        assert_eq!(corrected(&transcripts, &[200, 500]), Some(vec![200, 500]));
    }

    #[test]
    fn the_offset_is_the_furthest_a_site_is_moved() {
        let annotation: (&[u32], u32) = (&[200, 500], 5);
        for (seen, expected) in [
            (210, Some(vec![200, 500])),
            (190, Some(vec![200, 500])),
            (211, None),
            (189, None),
        ] {
            let read = [seen, 500];
            assert_eq!(
                corrected(&[annotation, (&read, 1)], &read),
                expected,
                "{seen}"
            );
        }
    }

    #[test]
    fn a_site_hidden_behind_a_nearer_one_is_not_chosen() {
        // 200 has far more support, but 204 is the nearest supported site to 206.
        let transcripts: [(&[u32], u32); 3] =
            [(&[200, 500], 900), (&[204, 500], 5), (&[206, 500], 1)];
        assert_eq!(corrected(&transcripts, &[206, 500]), Some(vec![204, 500]));
    }

    #[test]
    fn the_mirror_image_of_a_locus_gets_the_mirror_image_of_its_corrections() {
        const AXIS: u32 = 10_000;
        let mirror = |boundaries: &[u32]| -> Vec<u32> {
            boundaries.iter().rev().map(|b| AXIS - b).collect()
        };
        // Deterministic pseudo-random loci with close, unevenly supported sites.
        let mut state: u64 = 0x9E37_79B9_7F4A_7C15;
        let mut next = |bound: u32| -> u32 {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            ((state >> 33) % u64::from(bound)) as u32
        };
        for _ in 0..200 {
            let transcripts: Vec<(Vec<u32>, u32)> = (0..12)
                .map(|_| {
                    let start = 1000 + next(24);
                    let end = 2000 + next(24);
                    (vec![start, end], 1 + next(7))
                })
                .collect();
            let plus: Vec<(&[u32], u32)> = transcripts
                .iter()
                .map(|(boundaries, weight)| (boundaries.as_slice(), *weight))
                .collect();
            let mirrored: Vec<(Vec<u32>, u32)> = transcripts
                .iter()
                .map(|(boundaries, weight)| (mirror(boundaries), *weight))
                .collect();
            let minus: Vec<(&[u32], u32)> = mirrored
                .iter()
                .map(|(boundaries, weight)| (boundaries.as_slice(), *weight))
                .collect();
            for (boundaries, _) in &transcripts {
                let forward = corrected(&plus, boundaries);
                let backward = corrected(&minus, &mirror(boundaries));
                assert_eq!(
                    forward.as_deref().map(mirror),
                    backward,
                    "boundaries {boundaries:?} in {transcripts:?}"
                );
            }
        }
    }
}

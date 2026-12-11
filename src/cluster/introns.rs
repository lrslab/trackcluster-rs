//! Nearby introns: one intron seen imprecisely, or two.
//!
//! Junction clustering treats splice junctions within the correction offset as the same
//! junction, which collapses the copies of an intron that alignment leaves a few bases
//! off. It also erased a real alternative splice site a few bases from another one: reads
//! of the alternative were merged into the isoform with the other site.
//!
//! What tells the two cases apart is how many reads carry exactly the same intron.
//! Misplaced copies are rare next to the intron they are copies of, and where no intron
//! is real (gaps in a 3' UTR) nearly every read has its own. An alternative splice site
//! gives one exact intron in many reads. So:
//!
//! - **A weak intron is corrected.** An intron in fewer reads than the minimum support,
//!   or in fewer than [`INDEPENDENT_INTRON_FRACTION`] of the reads of a better-supported
//!   intron within the offset at both ends, is rewritten to that intron
//!   ([`IntronSupport::correction_candidates`]). Annotated introns are left alone, and no intron
//!   is moved further than the offset.
//! - **A supported intron is compared exactly.** An intron that has at least the minimum
//!   support after that correction stands on its own: an isoform with it is not merged
//!   into an isoform with a different intron, however close
//!   ([`IntronSupport::keeps_apart`]). Introns below it are still merged within the
//!   offset, as before.
//!
//! Support is weighted as in junction correction: one per read, and the reference weight
//! for an annotated intron.

use std::cmp::Ordering;
use std::collections::{HashMap, HashSet};

use crate::model::Strand;

/// Least share of a better-supported nearby intron's support that an intron needs to
/// stand on its own.
///
/// One base-level misplacement of a junction is seen in a few percent of reads at most;
/// an alternative splice site used by a tenth of the molecules is not noise.
pub(crate) const INDEPENDENT_INTRON_FRACTION: f64 = 0.1;

/// A single read never establishes an intron of its own next to another, whatever the
/// minimum support is set to.
const MIN_INDEPENDENT_SUPPORT: u32 = 2;

/// An intron as `(start, end)` with `start < end`.
pub(crate) type Intron = (u32, u32);

/// The introns of a junction list (the splice-junction boundaries of a transcript, two
/// per intron, in either genomic order).
pub(crate) fn introns_of(junctions: &[u32]) -> impl Iterator<Item = Intron> + '_ {
    junctions
        .chunks_exact(2)
        .map(|pair| (pair[0].min(pair[1]), pair[0].max(pair[1])))
}

/// How many reads carry each exact intron of a locus.
#[derive(Clone, Debug, Default)]
pub(crate) struct IntronSupport {
    support: HashMap<Intron, u32>,
    annotated: HashSet<Intron>,
    min_support: u32,
}

impl IntronSupport {
    /// `min_support` is the junction correction minimum support.
    pub(crate) fn new(min_support: u32) -> Self {
        Self {
            support: HashMap::new(),
            annotated: HashSet::new(),
            min_support,
        }
    }

    /// Count a transcript's introns with `weight`; `annotated` marks a reference.
    pub(crate) fn add(&mut self, junctions: &[u32], weight: u32, annotated: bool) {
        for intron in introns_of(junctions) {
            *self.support.entry(intron).or_insert(0) += weight;
            if annotated {
                self.annotated.insert(intron);
            }
        }
    }

    fn support(&self, intron: Intron) -> u32 {
        self.support.get(&intron).copied().unwrap_or(0)
    }

    /// Reads a feature needs to stand on its own: the junction correction minimum
    /// support, and never fewer than two.
    pub(crate) fn independent_support(&self) -> u32 {
        self.min_support.max(MIN_INDEPENDENT_SUPPORT)
    }

    /// Whether enough reads carry exactly this intron for it to stand on its own.
    fn stands_alone(&self, intron: Intron) -> bool {
        self.support(intron) >= self.independent_support()
    }

    /// Whether a transcript with junctions `source` must stay apart from one with
    /// `target`, although every junction of one is within the offset of the other's.
    ///
    /// True when an intron of `source` stands on its own and `target` has a different
    /// intron in its place. The caller has matched the two lists junction by junction.
    pub(crate) fn keeps_apart(&self, source: &[u32], target: &[u32]) -> bool {
        introns_of(source)
            .zip(introns_of(target))
            .any(|(own, other)| own != other && self.stands_alone(own))
    }

    /// For each weak intron, candidate corrections from best to worst. Each read
    /// uses the first one within the offset of both its original splice sites.
    ///
    /// An intron's neighbours are the other introns whose two ends are each within
    /// `offset` of its own. It is weak when a neighbour has more support and the intron
    /// either lacks the minimum support or has less than
    /// [`INDEPENDENT_INTRON_FRACTION`] of that neighbour's support. Annotated introns
    /// are never weak. A weak intron is corrected to the best-supported such neighbour
    /// that is not weak itself, then the nearest, then the one that lies further 5' on
    /// `strand`; with none, it is left as it is, so no intron is moved further than the
    /// offset.
    ///
    /// The last key only settles an exact tie, and it follows the transcript, not the
    /// genome: the mirror image of a locus gets the mirror image of its corrections. A
    /// read with the donor of one intron and the acceptor of another, equally supported
    /// and equally near, went to one of them on the plus strand and to the other on the
    /// minus strand while the lower genomic coordinate decided.
    pub(crate) fn correction_candidates(
        &self,
        offset: u32,
        strand: Strand,
    ) -> HashMap<Intron, Vec<Intron>> {
        let mut by_start: Vec<Intron> = self.support.keys().copied().collect();
        by_start.sort_unstable();
        let neighbours = |intron: Intron| {
            let first = by_start.partition_point(|other| other.0.saturating_add(offset) < intron.0);
            by_start[first..]
                .iter()
                .copied()
                .take_while(move |other| other.0 <= intron.0.saturating_add(offset))
                .filter(move |other| *other != intron && other.1.abs_diff(intron.1) <= offset)
        };
        // Whether `intron` is a misplaced copy of `other`, by their support.
        let weak_against = |intron: Intron, other: Intron| {
            let (own, theirs) = (self.support(intron), self.support(other));
            theirs > own
                && (own < self.independent_support()
                    || f64::from(own) < INDEPENDENT_INTRON_FRACTION * f64::from(theirs))
        };

        let weak: HashSet<Intron> = by_start
            .iter()
            .copied()
            .filter(|&intron| {
                !self.annotated.contains(&intron)
                    && neighbours(intron).any(|other| weak_against(intron, other))
            })
            .collect();
        let distance =
            |a: Intron, b: Intron| u64::from(a.0.abs_diff(b.0)) + u64::from(a.1.abs_diff(b.1));
        weak.iter()
            .filter_map(|&intron| {
                let mut targets: Vec<_> = neighbours(intron)
                    .filter(|other| !weak.contains(other) && weak_against(intron, *other))
                    .collect();
                targets.sort_unstable_by(|a, b| {
                    self.support(*b)
                        .cmp(&self.support(*a))
                        .then_with(|| distance(*a, intron).cmp(&distance(*b, intron)))
                        .then_with(|| further_five_prime(*b, *a, strand))
                });
                (!targets.is_empty()).then_some((intron, targets))
            })
            .collect()
    }

    #[cfg(test)]
    fn corrections(&self, offset: u32, strand: Strand) -> HashMap<Intron, Intron> {
        self.correction_candidates(offset, strand)
            .into_iter()
            .map(|(source, targets)| (source, targets[0]))
            .collect()
    }
}

/// `Greater` when intron `a` lies further 5' than `b` on `strand`: by its donor, then by
/// its acceptor. Two different introns are never `Equal`.
///
/// An unknown strand is read as the plus strand, as elsewhere in junction clustering.
fn further_five_prime(a: Intron, b: Intron, strand: Strand) -> Ordering {
    match strand {
        Strand::Plus | Strand::Unknown => b.cmp(&a),
        Strand::Minus => (a.1, a.0).cmp(&(b.1, b.0)),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Support with `reads` copies of each read intron and the given annotated introns.
    fn support(min_support: u32, reads: &[(Intron, u32)], annotated: &[Intron]) -> IntronSupport {
        let mut support = IntronSupport::new(min_support);
        for &(intron, count) in reads {
            support.add(&[intron.0, intron.1], count, false);
        }
        for &intron in annotated {
            support.add(&[intron.0, intron.1], 5, true);
        }
        support
    }

    #[test]
    fn introns_are_read_from_either_junction_order() {
        let plus = [200, 300, 400, 500];
        let minus = [500, 400, 300, 200];
        assert_eq!(
            introns_of(&plus).collect::<Vec<_>>(),
            [(200, 300), (400, 500)]
        );
        assert_eq!(
            introns_of(&minus).collect::<Vec<_>>(),
            [(400, 500), (200, 300)]
        );
    }

    #[test]
    fn a_supported_alternative_intron_is_kept_apart_from_the_annotated_one() {
        // Eight reads use an acceptor 6 bases from the annotated one, which three use.
        let introns = support(5, &[((200, 306), 8), ((200, 300), 3)], &[(200, 300)]);
        assert!(introns.corrections(10, Strand::Plus).is_empty());
        assert!(introns.keeps_apart(&[200, 306], &[200, 300]));
        assert!(introns.keeps_apart(&[200, 300], &[200, 306]));
        // The same intron is never kept apart from itself.
        assert!(!introns.keeps_apart(&[200, 306], &[200, 306]));
    }

    #[test]
    fn a_rare_copy_of_a_well_supported_intron_is_corrected_to_it() {
        // 700 of 20,000 reads place the acceptor 4 bases off: enough reads for the
        // minimum support, but 3.5% of the intron they are copies of.
        let introns = support(
            5,
            &[((200, 300), 20_000), ((200, 304), 700), ((197, 300), 3)],
            &[],
        );
        let corrections = introns.corrections(10, Strand::Plus);
        assert_eq!(corrections.get(&(200, 304)), Some(&(200, 300)));
        assert_eq!(corrections.get(&(197, 300)), Some(&(200, 300)));
        assert_eq!(corrections.get(&(200, 300)), None);
    }

    #[test]
    fn an_intron_with_a_tenth_of_its_neighbours_support_stands() {
        let introns = support(
            5,
            &[((200, 300), 1000), ((200, 303), 100), ((200, 310), 99)],
            &[],
        );
        let corrections = introns.corrections(10, Strand::Plus);
        assert_eq!(corrections.get(&(200, 303)), None);
        assert_eq!(corrections.get(&(200, 310)), Some(&(200, 300)));
    }

    #[test]
    fn an_annotated_intron_is_never_corrected() {
        // The annotated acceptor is hardly used; the novel one 6 bases away is.
        let introns = support(5, &[((200, 306), 1000), ((200, 300), 3)], &[(200, 300)]);
        assert!(introns.corrections(10, Strand::Plus).is_empty());
        // Reads of the novel intron are not merged into the annotated isoform.
        assert!(introns.keeps_apart(&[200, 306], &[200, 300]));
    }

    #[test]
    fn an_intron_below_the_minimum_support_is_corrected_to_a_better_one_nearby() {
        let introns = support(5, &[((200, 300), 6), ((203, 300), 4), ((200, 330), 4)], &[]);
        let corrections = introns.corrections(10, Strand::Plus);
        assert_eq!(corrections.get(&(203, 300)), Some(&(200, 300)));
        // Nothing better within the offset at both ends: left for merging to judge.
        assert_eq!(corrections.get(&(200, 330)), None);
        assert!(!introns.keeps_apart(&[200, 330], &[200, 300]));
    }

    #[test]
    fn a_correction_never_moves_an_intron_further_than_the_offset() {
        // 215 is within the offset of 208 but not of 200, and 208 is itself a rare copy
        // of 200. Following the chain would move 215 by 15 bases, further than unique
        // counting accepts between a read and its isoform.
        let introns = support(
            5,
            &[((100, 200), 1000), ((100, 208), 30), ((100, 215), 2)],
            &[],
        );
        let corrections = introns.corrections(10, Strand::Plus);
        assert_eq!(corrections.get(&(100, 208)), Some(&(100, 200)));
        assert_eq!(corrections.get(&(100, 215)), None);

        // Within the offset of the intron that stands, it goes there directly.
        let introns = support(
            5,
            &[((100, 200), 1000), ((100, 205), 30), ((100, 209), 2)],
            &[],
        );
        let corrections = introns.corrections(10, Strand::Plus);
        assert_eq!(corrections.get(&(100, 205)), Some(&(100, 200)));
        assert_eq!(corrections.get(&(100, 209)), Some(&(100, 200)));
    }

    #[test]
    fn the_best_supported_candidate_wins_then_the_nearest() {
        let introns = support(
            5,
            &[
                ((100, 200), 50),
                ((100, 210), 60),
                ((100, 204), 1),
                ((300, 400), 9),
                ((300, 406), 9),
                ((300, 402), 1),
            ],
            &[],
        );
        let corrections = introns.corrections(10, Strand::Plus);
        assert_eq!(corrections.get(&(100, 204)), Some(&(100, 210)));
        assert_eq!(corrections.get(&(300, 402)), Some(&(300, 400)));
    }

    #[test]
    fn an_exact_tie_goes_to_the_same_intron_on_either_strand() {
        // A read with the donor of one intron and the acceptor of the other. Both are
        // annotated and unused, so equally supported, and both are three bases away.
        let mirror = |intron: Intron| (10_000 - intron.1, 10_000 - intron.0);
        let (upstream, downstream, read) = ((1200, 1400), (1203, 1403), (1200, 1403));
        let plus = support(5, &[(read, 1)], &[upstream, downstream]);
        assert_eq!(
            plus.corrections(10, Strand::Plus).get(&read),
            Some(&upstream)
        );
        let minus = support(
            5,
            &[(mirror(read), 1)],
            &[mirror(upstream), mirror(downstream)],
        );
        assert_eq!(
            minus.corrections(10, Strand::Minus).get(&mirror(read)),
            Some(&mirror(upstream)),
            "the mirror image of the locus gets the mirror image of the correction"
        );

        // Two introns shifted by the same distance to either side of the read's.
        let (upstream, downstream, read) = ((1197, 1397), (1203, 1403), (1200, 1400));
        let plus = support(5, &[(read, 1), (upstream, 7), (downstream, 7)], &[]);
        assert_eq!(
            plus.corrections(10, Strand::Plus).get(&read),
            Some(&upstream)
        );
        let minus = support(
            5,
            &[
                (mirror(read), 1),
                (mirror(upstream), 7),
                (mirror(downstream), 7),
            ],
            &[],
        );
        assert_eq!(
            minus.corrections(10, Strand::Minus).get(&mirror(read)),
            Some(&mirror(upstream))
        );
    }

    #[test]
    fn single_reads_never_stand_alone() {
        // With a minimum support of one, two reads a few bases apart are still one
        // intron seen twice.
        let introns = support(1, &[((150, 200), 1), ((154, 204), 1)], &[]);
        assert!(introns.corrections(5, Strand::Plus).is_empty());
        assert!(!introns.keeps_apart(&[150, 200], &[154, 204]));
        let twice = support(1, &[((150, 200), 2), ((154, 204), 2)], &[]);
        assert!(twice.keeps_apart(&[150, 200], &[154, 204]));
    }

    #[test]
    fn only_introns_within_the_offset_at_both_ends_are_candidates() {
        let introns = support(
            5,
            &[((100, 200), 1000), ((100, 211), 3), ((89, 200), 3)],
            &[],
        );
        assert!(introns.corrections(10, Strand::Plus).is_empty());
        assert_eq!(introns.corrections(11, Strand::Plus).len(), 2);
    }
}

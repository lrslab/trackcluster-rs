//! Isoform ends voted by the reads that reach them, and the sites at which reads end.
//!
//! An isoform made from reads used to keep the ends of its longest read, so a single
//! read that ran on, upstream of the transcription start or past the poly(A) site, set
//! where the isoform began or ended. The ends are now voted on by the isoform's member
//! reads, as [trackclusterTU](https://github.com/lrslab/trackclusterTU) sets the ends of a
//! bacterial transcript unit:
//!
//! - **Only full-length reads vote.** A read votes when it is a complete copy of the
//!   isoform: for a spliced isoform, it has the isoform's whole intron chain, so its 5'
//!   end lies in the first exon and its 3' end in the last; for an isoform without
//!   introns, its span overlaps the longest read's by at least [`CORE_SPAN_JACCARD`].
//!   Truncated reads and fragments stay members but do not move an end: where a
//!   truncated read starts says nothing about where its transcript starts.
//! - **Each end is the coordinate most voters share** ([`voted_end`]). Among equally
//!   frequent coordinates the one nearest the median wins, then the outer one.
//! - **A protected end is not voted.** Clustering keeps an isoform apart for its own 3'
//!   end (or, with SL evidence, its own 5' end) only when enough reads end together
//!   there, at a site ([`end_sites`]). That end lies on the centre of the site, the
//!   coordinate most reads of the pile share, so it stays as far from the end it was
//!   kept apart from as clustering requires, and unique counting can still tell the
//!   two isoforms apart by where reads end. A vote among all member reads could move
//!   it toward a busier end nearby.
//!
//! Reads are compared by those sites, not by where one read happens to end: the reads
//! of one transcript end pile up around it, and the read that reaches furthest lies at
//! the edge of its pile.

use std::collections::{BTreeMap, HashMap};

use crate::model::{Coord, Interval, Strand, Transcript};

/// Span overlap with the longest read (intersection over union) from which a read
/// without introns is a full copy of an isoform without introns and votes on its ends.
///
/// trackclusterTU's default `--span-jaccard-threshold`.
pub(crate) const CORE_SPAN_JACCARD: f64 = 0.95;

/// What a read shows about an isoform's ends: its span and splice junctions.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct ReadShape {
    /// Genomic start (inclusive).
    pub(crate) start: u32,
    /// Genomic end (exclusive).
    pub(crate) end: u32,
    /// Splice-junction boundaries, as junction clustering compares them.
    pub(crate) junctions: Vec<u32>,
}

impl ReadShape {
    fn lowest_junction(&self) -> Option<u32> {
        self.junctions.iter().copied().min()
    }

    fn highest_junction(&self) -> Option<u32> {
        self.junctions.iter().copied().max()
    }

    fn five_prime(&self, strand: Strand) -> u32 {
        match strand {
            Strand::Plus | Strand::Unknown => self.start,
            Strand::Minus => self.end,
        }
    }

    fn three_prime(&self, strand: Strand) -> u32 {
        match strand {
            Strand::Plus | Strand::Unknown => self.end,
            Strand::Minus => self.start,
        }
    }
}

/// Ends that clustering kept an isoform apart for.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct ProtectedEnds {
    pub(crate) five_prime: bool,
    pub(crate) three_prime: bool,
}

/// Whether the outer of two coordinates, the one that makes a transcript longer, is the
/// lower one: for a 5' end on the plus strand and a 3' end on the minus strand. Unknown
/// strand is ordered like the plus strand.
fn outer_is_lower(strand: Strand, five_prime: bool) -> bool {
    matches!(
        (strand, five_prime),
        (Strand::Plus | Strand::Unknown, true) | (Strand::Minus, false)
    )
}

/// The coordinate most voters share.
///
/// This is trackclusterTU's modal consensus endpoint. Among equally frequent
/// coordinates the one nearest the median wins, so that scattered ends cannot pull the
/// result to an extreme; with an even number of voters the median is the lower one in
/// transcription direction. A remaining tie goes to the outer coordinate, the one that
/// makes the transcript longer. Unknown strand is ordered like the plus strand.
pub(crate) fn voted_end(
    mut coordinates: Vec<u32>,
    strand: Strand,
    five_prime: bool,
) -> Option<u32> {
    if coordinates.is_empty() {
        return None;
    }
    match strand {
        Strand::Plus | Strand::Unknown => coordinates.sort_unstable(),
        Strand::Minus => coordinates.sort_unstable_by(|a, b| b.cmp(a)),
    }
    let median = coordinates[(coordinates.len() - 1) / 2];
    let outer_is_lower = outer_is_lower(strand, five_prime);

    let mut best: Option<(usize, u32)> = None;
    for run in coordinates.chunk_by(|a, b| a == b) {
        let (count, coordinate) = (run.len(), run[0]);
        let better = best.is_none_or(|(best_count, best_coordinate)| {
            count
                .cmp(&best_count)
                .then_with(|| {
                    median
                        .abs_diff(best_coordinate)
                        .cmp(&median.abs_diff(coordinate))
                })
                .then_with(|| {
                    if outer_is_lower {
                        best_coordinate.cmp(&coordinate)
                    } else {
                        coordinate.cmp(&best_coordinate)
                    }
                })
                .is_gt()
        });
        if better {
            best = Some((count, coordinate));
        }
    }
    best.map(|(_, coordinate)| coordinate)
}

fn span_jaccard(left: &ReadShape, right: &ReadShape) -> f64 {
    let overlap = left
        .end
        .min(right.end)
        .saturating_sub(left.start.max(right.start));
    let union = left.end.max(right.end) - left.start.min(right.start);
    if union == 0 {
        return 0.0;
    }
    f64::from(overlap) / f64::from(union)
}

fn same_junctions(left: &[u32], right: &[u32], offset: u32) -> bool {
    left.len() == right.len()
        && left
            .iter()
            .zip(right)
            .all(|(left, right)| left.abs_diff(*right) <= offset)
}

/// Whether `member` is a complete copy of `isoform` and so votes on its ends.
///
/// A spliced member must have the isoform's whole intron chain and both ends in the
/// isoform's terminal exons. A member without introns must overlap the span of an
/// isoform without introns by at least [`CORE_SPAN_JACCARD`].
fn is_full_length(member: &ReadShape, isoform: &ReadShape, junction_offset: u32) -> bool {
    match (isoform.lowest_junction(), isoform.highest_junction()) {
        (Some(lowest), Some(highest)) => {
            same_junctions(&member.junctions, &isoform.junctions, junction_offset)
                && member.start < lowest
                && member.end > highest
        }
        _ => member.junctions.is_empty() && span_jaccard(member, isoform) >= CORE_SPAN_JACCARD,
    }
}

/// Voted genomic span `(start, end)` of an isoform made from reads.
///
/// `isoform` is the isoform as clustering left it, with the ends of its longest read;
/// `members` are all of its member reads, the longest one included. Reads are full
/// length when their splice junctions are within `junction_offset` of the isoform's. A
/// protected end, and an end without voters, keeps its coordinate here; clustering
/// puts a protected end on the centre of its site. The result always leaves every exon
/// non-empty.
///
/// `five_prime_within` limits the 5' vote to the reads that start in that range of
/// genomic positions, both ends included. Clustering gives it for an isoform that it
/// kept apart for where its reads start (an alternative start): the reads that start
/// there say where the isoform starts, and the truncated ones pooled with them do not.
pub(crate) fn vote_ends<'a>(
    isoform: &ReadShape,
    strand: Strand,
    members: impl IntoIterator<Item = &'a ReadShape>,
    protected: ProtectedEnds,
    five_prime_within: Option<(u32, u32)>,
    junction_offset: u32,
) -> (u32, u32) {
    let mut five_prime = Vec::new();
    let mut three_prime = Vec::new();
    for member in members {
        if !is_full_length(member, isoform, junction_offset) {
            continue;
        }
        let position = member.five_prime(strand);
        if !protected.five_prime
            && five_prime_within.is_none_or(|(low, high)| (low..=high).contains(&position))
        {
            five_prime.push(position);
        }
        if !protected.three_prime {
            three_prime.push(member.three_prime(strand));
        }
    }

    let five_prime =
        voted_end(five_prime, strand, true).unwrap_or_else(|| isoform.five_prime(strand));
    let three_prime =
        voted_end(three_prime, strand, false).unwrap_or_else(|| isoform.three_prime(strand));
    let (start, end) = match strand {
        Strand::Plus | Strand::Unknown => (five_prime, three_prime),
        Strand::Minus => (three_prime, five_prime),
    };
    // Full-length voters of a spliced isoform end in its terminal exons, so this holds
    // there by construction; it guards an isoform without introns.
    if start < end {
        (start, end)
    } else {
        (isoform.start, isoform.end)
    }
}

/// How the ends of the reads of one splice chain are grouped into sites.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct SiteRule {
    /// Reads that end within this distance of a coordinate make up the pile around it.
    pub(crate) cluster_offset: u32,
    /// The fewest reads a pile needs to be a site.
    pub(crate) min_support: usize,
    /// An end within this distance of the centre of a site is an end at that site.
    pub(crate) site_offset: u32,
}

/// The sites at which the reads of one splice chain end ([`end_sites`]).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct EndSites {
    /// For every coordinate that was searched, the centre of its site, if it has one.
    searched: HashMap<u32, Option<u32>>,
    /// The centre of every site, with the reads of the pile it was found by.
    centres: BTreeMap<u32, usize>,
    site_offset: u32,
    /// Whether the outer of two coordinates is the lower one: for 5' ends on the plus
    /// strand and 3' ends on the minus strand.
    outer_is_lower: bool,
}

impl EndSites {
    /// The centre of the site at which a read with its end at `position` ends.
    ///
    /// For a coordinate that was searched this is the site its reads were given. Any
    /// other position lies at the strongest site that has it within `site_offset` of
    /// its centre: the one found by the largest pile, between equals the nearer one,
    /// then the outer one.
    pub(crate) fn at(&self, position: u32) -> Option<u32> {
        if let Some(site) = self.searched.get(&position) {
            return *site;
        }
        self.centres
            .range(
                position.saturating_sub(self.site_offset)
                    ..=position.saturating_add(self.site_offset),
            )
            .max_by(|(&left, left_reads), (&right, right_reads)| {
                left_reads
                    .cmp(right_reads)
                    .then_with(|| right.abs_diff(position).cmp(&left.abs_diff(position)))
                    .then_with(|| {
                        if self.outer_is_lower {
                            right.cmp(&left)
                        } else {
                            left.cmp(&right)
                        }
                    })
            })
            .map(|(&centre, _)| centre)
    }

    /// The centres of the sites, in ascending order.
    #[cfg(test)]
    fn centres(&self) -> Vec<u32> {
        self.centres.keys().copied().collect()
    }
}

/// The sites at which the reads of one splice chain end, from where most of them end.
///
/// `reads_at` gives the number of reads that end at each coordinate: 3' ends, or 5' ends
/// when `five_prime` is set. Sites are found strongest first:
///
/// 1. Of the coordinates not yet dealt with, take the one with the most such reads
///    within `cluster_offset` of it: the reads there are a pile. Between equals, the
///    one with more reads within `site_offset` wins, then the one with more reads on
///    it, then the outer one.
/// 2. Stop when the pile has fewer than `min_support` reads.
/// 3. A pile on the slope of a site found earlier is not a site. When a coordinate
///    already dealt with, within `cluster_offset` of this one, has more reads already
///    dealt with within `cluster_offset` of it than the pile has reads, the reads only
///    thin out here from that site: the reads on this coordinate end at no site.
/// 4. Otherwise the centre of the site is the coordinate most reads of the pile share
///    ([`voted_end`]), and every coordinate not yet dealt with within `site_offset` of
///    the centre belongs to the site.
///
/// Reads count for one site only, so the edge of a large pile does not lend its reads
/// to a second site beside it, and the centres of two sites are always more than
/// `site_offset` apart. One read at the far end of a pile no longer decides what the
/// pile is compared with. The result is the same for a gene and for its mirror image
/// on the other strand.
pub(crate) fn end_sites(
    reads_at: &BTreeMap<u32, usize>,
    strand: Strand,
    five_prime: bool,
    rule: SiteRule,
) -> EndSites {
    let coordinates: Vec<(u32, usize)> = reads_at
        .iter()
        .filter(|(_, &reads)| reads > 0)
        .map(|(&coordinate, &reads)| (coordinate, reads))
        .collect();
    let mut sites = EndSites {
        searched: HashMap::with_capacity(coordinates.len()),
        centres: BTreeMap::new(),
        site_offset: rule.site_offset,
        outer_is_lower: outer_is_lower(strand, five_prime),
    };
    // Coordinates further apart than this share neither a pile nor a site, so each
    // stretch of coordinates is searched by itself.
    let reach = rule.cluster_offset.saturating_add(rule.site_offset);
    let mut begin = 0;
    for end in 1..=coordinates.len() {
        if end == coordinates.len() || coordinates[end].0 - coordinates[end - 1].0 > reach {
            sites_in_stretch(
                &coordinates[begin..end],
                strand,
                five_prime,
                rule,
                &mut sites,
            );
            begin = end;
        }
    }
    sites
}

/// For every coordinate, the reads on the coordinates marked in `counted` within
/// `offset` of it. `coordinates` are in ascending order.
fn reads_within(coordinates: &[(u32, usize)], counted: &[bool], offset: u32) -> Vec<usize> {
    // `through[k]` counted reads lie on the first `k` coordinates.
    let mut through = Vec::with_capacity(coordinates.len() + 1);
    through.push(0usize);
    for (&(_, reads), &counted) in coordinates.iter().zip(counted) {
        let before = *through.last().expect("starts with zero");
        through.push(before + if counted { reads } else { 0 });
    }
    let (mut left, mut right) = (0usize, 0usize);
    coordinates
        .iter()
        .map(|&(coordinate, _)| {
            while coordinates[left].0.saturating_add(offset) < coordinate {
                left += 1;
            }
            while right < coordinates.len()
                && coordinates[right].0 <= coordinate.saturating_add(offset)
            {
                right += 1;
            }
            through[right] - through[left]
        })
        .collect()
}

fn sites_in_stretch(
    coordinates: &[(u32, usize)],
    strand: Strand,
    five_prime: bool,
    rule: SiteRule,
    sites: &mut EndSites,
) {
    let outer_is_lower = sites.outer_is_lower;
    // Not yet at a site and not yet found to lie on a slope.
    let mut open = vec![true; coordinates.len()];
    loop {
        let pile = reads_within(coordinates, &open, rule.cluster_offset);
        let wide = reads_within(coordinates, &open, rule.site_offset);
        let strongest = (0..coordinates.len())
            .filter(|&idx| open[idx])
            .max_by(|&a, &b| {
                pile[a]
                    .cmp(&pile[b])
                    .then(wide[a].cmp(&wide[b]))
                    .then(coordinates[a].1.cmp(&coordinates[b].1))
                    .then_with(|| {
                        if outer_is_lower {
                            coordinates[b].0.cmp(&coordinates[a].0)
                        } else {
                            coordinates[a].0.cmp(&coordinates[b].0)
                        }
                    })
            });
        let Some(strongest) = strongest.filter(|&idx| pile[idx] >= rule.min_support) else {
            break;
        };
        let here = coordinates[strongest].0;
        // The reads that are dealt with, around every coordinate: what the sites found
        // so far, and their slopes, hold there without the reads of this pile.
        let dealt_with: Vec<bool> = open.iter().map(|open| !open).collect();
        let settled = reads_within(coordinates, &dealt_with, rule.cluster_offset);
        let on_a_slope = (0..coordinates.len()).any(|idx| {
            dealt_with[idx]
                && coordinates[idx].0.abs_diff(here) <= rule.cluster_offset
                && settled[idx] > pile[strongest]
        });
        if on_a_slope {
            open[strongest] = false;
            sites.searched.insert(here, None);
            continue;
        }
        let ends: Vec<u32> = coordinates
            .iter()
            .zip(&open)
            .filter(|(&(coordinate, _), &open)| {
                open && coordinate.abs_diff(here) <= rule.cluster_offset
            })
            .flat_map(|(&(coordinate, reads), _)| std::iter::repeat_n(coordinate, reads))
            .collect();
        let centre = voted_end(ends, strand, five_prime).expect("a pile holds its own reads");
        sites.centres.insert(centre, pile[strongest]);
        for (idx, &(coordinate, _)) in coordinates.iter().enumerate() {
            if open[idx] && coordinate.abs_diff(centre) <= rule.site_offset {
                open[idx] = false;
                sites.searched.insert(coordinate, Some(centre));
            } else if coordinate.abs_diff(here) <= rule.cluster_offset {
                // This coordinate contributed to the vote even if it lies outside
                // the membership window. Its reads cannot establish another site.
                open[idx] = false;
            }
        }
    }
    for &(coordinate, _) in coordinates {
        if !sites.searched.contains_key(&coordinate) {
            // A spent vote may still lie at a separately supported site's centre.
            let site = sites.at(coordinate);
            sites.searched.insert(coordinate, site);
        }
    }
}

/// Move a transcript's ends to `start` and `end`, keeping its exons and thick span
/// consistent.
///
/// The first exon starts at `start` and the last ends at `end`; the caller keeps every
/// exon non-empty. A thick span that ran to a transcript end follows it; otherwise it
/// is clipped to the new span. An empty thick span, which says that there is no coding
/// region, stays empty: its two coordinates move together. The legacy `0, 0` thick
/// sentinel is left alone.
pub(crate) fn set_transcript_ends(tx: &mut Transcript, start: u32, end: u32) {
    let (old_start, old_end) = (tx.tx_start, tx.tx_end);
    let (start, end) = (Coord::new(start), Coord::new(end));
    let last = tx.exons.len() - 1;
    tx.exons[0] = Interval {
        start,
        end: tx.exons[0].end,
    };
    tx.exons[last] = Interval {
        start: tx.exons[last].start,
        end,
    };
    debug_assert!(tx.exons.iter().all(|exon| !exon.is_empty()));
    tx.tx_start = start;
    tx.tx_end = end;

    let sentinel = tx.thick_start.get() == 0 && tx.thick_end.get() == 0;
    if sentinel {
        return;
    }
    if tx.thick_start == tx.thick_end {
        // Moved one coordinate at a time, an empty span at an end that moves outward
        // became the stretch between the old end and the new one: a coding region
        // that no input has.
        let at = if tx.thick_start == old_start {
            start
        } else if tx.thick_start == old_end {
            end
        } else {
            tx.thick_start.clamp(start, end)
        };
        tx.thick_start = at;
        tx.thick_end = at;
        return;
    }
    tx.thick_start = if tx.thick_start == old_start {
        start
    } else {
        tx.thick_start.clamp(start, end)
    };
    tx.thick_end = if tx.thick_end == old_end {
        end
    } else {
        tx.thick_end.clamp(start, end)
    };
}

#[cfg(test)]
mod tests {
    use super::*;

    const JUNCTION_OFFSET: u32 = 10;

    #[test]
    fn a_pile_can_support_only_one_site_even_with_exact_membership() {
        let positions = (500..506).map(|end| (end, 1)).collect();
        for strand in [Strand::Plus, Strand::Minus] {
            let sites = end_sites(
                &positions,
                strand,
                false,
                SiteRule {
                    cluster_offset: 10,
                    min_support: 5,
                    site_offset: 0,
                },
            );
            assert_eq!(sites.centres.len(), 1);
            let (&centre, &votes) = sites.centres.first_key_value().unwrap();
            assert_eq!(votes, 6);
            for &end in positions.keys() {
                assert_eq!(sites.at(end), (end == centre).then_some(centre));
            }
        }
    }

    fn shape(start: u32, end: u32, junctions: &[u32]) -> ReadShape {
        ReadShape {
            start,
            end,
            junctions: junctions.to_vec(),
        }
    }

    /// A plus-strand shape and its mirror image on the minus strand.
    fn mirror(shape: &ReadShape) -> ReadShape {
        const AXIS: u32 = 100_000;
        ReadShape {
            start: AXIS - shape.end,
            end: AXIS - shape.start,
            junctions: shape.junctions.iter().map(|j| AXIS - j).collect(),
        }
    }

    fn vote(isoform: &ReadShape, strand: Strand, members: &[ReadShape]) -> (u32, u32) {
        vote_ends(
            isoform,
            strand,
            members,
            ProtectedEnds::default(),
            None,
            JUNCTION_OFFSET,
        )
    }

    #[test]
    fn the_most_frequent_coordinate_wins() {
        assert_eq!(
            voted_end(vec![100, 120, 120, 130, 900], Strand::Plus, true),
            Some(120)
        );
        assert_eq!(voted_end(Vec::new(), Strand::Plus, true), None);
    }

    #[test]
    fn a_tie_goes_to_the_coordinate_nearest_the_median() {
        // Two each at 100 and 160; the median of the seven is 150.
        let coordinates = vec![100, 100, 150, 155, 160, 160, 170];
        assert_eq!(voted_end(coordinates, Strand::Plus, true), Some(160));
        // All different: the median itself, the lower one in transcription direction.
        assert_eq!(
            voted_end(vec![100, 110, 120, 130], Strand::Plus, true),
            Some(110)
        );
        assert_eq!(
            voted_end(vec![100, 110, 120, 130], Strand::Minus, true),
            Some(120)
        );
    }

    #[test]
    fn a_remaining_tie_goes_to_the_outer_coordinate() {
        // 100 and 120 are equally frequent and equally far from the median, 110.
        let coordinates = vec![100, 100, 110, 120, 120];
        assert_eq!(
            voted_end(coordinates.clone(), Strand::Plus, true),
            Some(100)
        );
        assert_eq!(
            voted_end(coordinates.clone(), Strand::Plus, false),
            Some(120)
        );
        assert_eq!(
            voted_end(coordinates.clone(), Strand::Minus, true),
            Some(120)
        );
        assert_eq!(voted_end(coordinates, Strand::Minus, false), Some(100));
    }

    #[test]
    fn one_long_read_no_longer_sets_the_start_of_a_spliced_isoform() {
        // The longest read starts 250 bases upstream of where the other reads start.
        let isoform = shape(750, 2005, &[1100, 1500]);
        let mut members = vec![isoform.clone()];
        for (start, end) in [
            (1000, 2000),
            (1000, 2000),
            (1000, 1990),
            (1005, 2000),
            (1012, 2003),
        ] {
            members.push(shape(start, end, &[1100, 1500]));
        }
        assert_eq!(vote(&isoform, Strand::Plus, &members), (1000, 2000));
    }

    #[test]
    fn truncated_reads_and_other_chains_do_not_vote() {
        let isoform = shape(1000, 2000, &[1100, 1500]);
        let mut members = vec![isoform.clone(), shape(1010, 1980, &[1100, 1500])];
        // Many 5'-truncated reads and fragments ending at 1950, and reads with a
        // junction more than the offset away.
        for _ in 0..20 {
            members.push(shape(1600, 1950, &[]));
            members.push(shape(1300, 1950, &[]));
            members.push(shape(1010, 1950, &[1100, 1530]));
        }
        // Junction boundaries may differ by the offset.
        members.push(shape(1010, 1980, &[1105, 1495]));
        assert_eq!(vote(&isoform, Strand::Plus, &members), (1010, 1980));
    }

    #[test]
    fn a_voter_must_end_in_the_terminal_exons() {
        // The junction offset would let a read starting at 1103 match the chain, but
        // its 5' end lies past the isoform's first exon.
        let isoform = shape(1000, 2000, &[1100, 1500]);
        let members = [
            isoform.clone(),
            shape(1103, 2000, &[1108, 1500]),
            shape(1103, 2000, &[1108, 1500]),
        ];
        assert_eq!(vote(&isoform, Strand::Plus, &members), (1000, 2000));
    }

    #[test]
    fn reads_without_introns_vote_when_they_span_the_longest_read() {
        // A degradation ladder: one read every 10 bases from 1000 to 1500, all ending
        // at 2000. Only reads within 5% of the longest one's span vote.
        let isoform = shape(1000, 2000, &[]);
        let members: Vec<ReadShape> = (0..=50)
            .map(|step| shape(1000 + step * 10, 2000, &[]))
            .collect();
        assert_eq!(vote(&isoform, Strand::Plus, &members), (1020, 2000));
        let mirrored: Vec<ReadShape> = members.iter().map(mirror).collect();
        assert_eq!(
            vote(&mirror(&isoform), Strand::Minus, &mirrored),
            (100_000 - 2000, 100_000 - 1020)
        );
    }

    #[test]
    fn a_protected_three_prime_end_is_kept() {
        // The isoform was kept apart for its 3' end at 2500. Most of its full-length
        // members end at the main site, 2000, and a few near 2500.
        let isoform = shape(1000, 2500, &[1100, 1500]);
        let mut members = vec![isoform.clone()];
        for _ in 0..30 {
            members.push(shape(1000, 2000, &[1100, 1500]));
        }
        for end in [2490, 2495, 2495, 2510] {
            members.push(shape(1000, end, &[1100, 1500]));
        }
        let protected = ProtectedEnds {
            five_prime: false,
            three_prime: true,
        };
        let kept = |isoform: &ReadShape, strand, members: &[ReadShape]| {
            vote_ends(isoform, strand, members, protected, None, JUNCTION_OFFSET)
        };
        assert_eq!(kept(&isoform, Strand::Plus, &members), (1000, 2500));
        let mirrored: Vec<ReadShape> = members.iter().map(mirror).collect();
        assert_eq!(
            kept(&mirror(&isoform), Strand::Minus, &mirrored),
            (100_000 - 2500, 100_000 - 1000)
        );
        // Unprotected, the end follows the reads.
        assert_eq!(vote(&isoform, Strand::Plus, &members), (1000, 2000));
    }

    #[test]
    fn a_protected_five_prime_end_is_kept_and_the_three_prime_end_voted() {
        let isoform = shape(1000, 2000, &[1100, 1500]);
        let mut members = vec![isoform.clone(), shape(1002, 1990, &[1100, 1500])];
        for _ in 0..10 {
            members.push(shape(1060, 1990, &[1100, 1500]));
        }
        let protected = ProtectedEnds {
            five_prime: true,
            three_prime: false,
        };
        assert_eq!(
            vote_ends(
                &isoform,
                Strand::Plus,
                &members,
                protected,
                None,
                JUNCTION_OFFSET
            ),
            (1000, 1990)
        );
        assert_eq!(vote(&isoform, Strand::Plus, &members), (1060, 1990));
    }

    #[test]
    fn the_five_prime_vote_can_be_limited_to_the_reads_of_one_start() {
        // Six reads start around 1000, and eight truncated reads of the same splice
        // chain all start at 1060.
        let isoform = shape(990, 2000, &[1100, 1500]);
        let mut members = vec![isoform.clone()];
        for start in [1000, 1002, 998, 1005, 1000, 996] {
            members.push(shape(start, 2000, &[1100, 1500]));
        }
        for _ in 0..8 {
            members.push(shape(1060, 2000, &[1100, 1500]));
        }
        let within = |isoform: &ReadShape, strand, members: &[ReadShape], range| {
            vote_ends(
                isoform,
                strand,
                members,
                ProtectedEnds::default(),
                Some(range),
                JUNCTION_OFFSET,
            )
        };
        // All of them voting, the truncated reads win.
        assert_eq!(vote(&isoform, Strand::Plus, &members), (1060, 2000));
        // Limited to the start, its most frequent coordinate wins; the 3' end is
        // voted by every read as before.
        assert_eq!(
            within(&isoform, Strand::Plus, &members, (996, 1005)),
            (1000, 2000)
        );
        let mirrored: Vec<ReadShape> = members.iter().map(mirror).collect();
        assert_eq!(
            within(
                &mirror(&isoform),
                Strand::Minus,
                &mirrored,
                (100_000 - 1005, 100_000 - 996)
            ),
            (100_000 - 2000, 100_000 - 1000)
        );
        // A range no read starts in leaves the end where clustering put it.
        assert_eq!(
            within(&isoform, Strand::Plus, &members, (900, 950)),
            (990, 2000)
        );
    }

    #[test]
    fn an_isoform_without_full_length_members_keeps_its_ends() {
        let isoform = shape(1000, 2000, &[1100, 1500]);
        let members = [
            shape(1600, 1950, &[]),
            shape(1300, 1950, &[1500]),
            shape(1010, 1950, &[1100, 1530]),
        ];
        assert_eq!(vote(&isoform, Strand::Plus, &members), (1000, 2000));
    }

    #[test]
    fn voting_is_the_same_on_both_strands_and_in_any_order() {
        let mut state = 0x2545_f491_4f6c_dd1d_u64;
        let mut next = |bound: u32| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state % u64::from(bound)) as u32
        };
        for _ in 0..200 {
            let spliced = next(2) == 0;
            let junctions: Vec<u32> = if spliced {
                vec![1200, 1600]
            } else {
                Vec::new()
            };
            let isoform = shape(1000 + next(40), 2000 + next(40), &junctions);
            let mut members = vec![isoform.clone()];
            for _ in 0..next(30) {
                let start = 990 + next(60);
                let end = 1960 + next(60);
                let member_junctions: Vec<u32> = if spliced && next(4) > 0 {
                    junctions.iter().map(|j| j + next(3)).collect()
                } else {
                    Vec::new()
                };
                members.push(shape(start, end, &member_junctions));
            }
            let plus = vote(&isoform, Strand::Plus, &members);

            let mut mirrored: Vec<ReadShape> = members.iter().map(mirror).collect();
            mirrored.reverse();
            let minus = vote(&mirror(&isoform), Strand::Minus, &mirrored);
            assert_eq!(minus, (100_000 - plus.1, 100_000 - plus.0));

            let mut shuffled = members.clone();
            shuffled.rotate_left(members.len() / 2);
            assert_eq!(vote(&isoform, Strand::Plus, &shuffled), plus);
        }
    }

    // ---- End sites -----------------------------------------------------------------

    const SITES: SiteRule = SiteRule {
        cluster_offset: 10,
        min_support: 5,
        site_offset: 50,
    };

    /// The sites of plus-strand 3' ends given as `(coordinate, reads)`.
    fn three_prime_sites(ends: &[(u32, usize)]) -> EndSites {
        end_sites(&ends.iter().copied().collect(), Strand::Plus, false, SITES)
    }

    #[test]
    fn a_site_is_centred_where_most_reads_end() {
        // Five reads run 27 bases past the coordinate most reads share, and four stop
        // 30 bases before it. Measured from the reads that reach furthest, the four
        // would be 57 bases away and an end of their own.
        let sites = three_prime_sites(&[(970, 4), (997, 9), (1000, 40), (1003, 12), (1027, 5)]);
        assert_eq!(sites.centres(), [1000]);
        for coordinate in [970, 997, 1000, 1003, 1027] {
            assert_eq!(sites.at(coordinate), Some(1000), "{coordinate}");
        }
    }

    #[test]
    fn an_end_beyond_the_site_offset_is_at_another_site_or_at_none() {
        let sites = three_prime_sites(&[(1000, 40), (1050, 1), (1051, 1), (1060, 6), (1125, 2)]);
        assert_eq!(sites.centres(), [1000, 1060]);
        // 50 bases from the centre is the same end, 51 is not.
        assert_eq!(sites.at(1050), Some(1000));
        assert_eq!(sites.at(1051), Some(1060));
        assert_eq!(sites.at(1060), Some(1060));
        // Two reads are not a pile.
        assert_eq!(sites.at(1125), None);
    }

    #[test]
    fn reads_count_for_one_site_only() {
        // The three reads at 1053 have six reads within 10 bases, but three of those
        // end at the site of the large pile. Three of their own are not a site.
        let sites = three_prime_sites(&[(1000, 100), (1048, 3), (1053, 3)]);
        assert_eq!(sites.centres(), [1000]);
        assert_eq!(sites.at(1048), Some(1000));
        assert_eq!(sites.at(1053), None);
    }

    #[test]
    fn the_strongest_pile_is_found_first() {
        // Forty reads spread over 20 coordinates, and eight on one coordinate 41 bases
        // on. The coordinate with the most reads on it is not where most reads end:
        // starting there would take half of the wide pile along.
        let mut ends: Vec<(u32, usize)> = (990..1010).map(|coordinate| (coordinate, 2)).collect();
        ends.push((1040, 8));
        let sites = three_prime_sites(&ends);
        assert_eq!(sites.centres(), [999]);
        assert_eq!(sites.at(1040), Some(999));
    }

    #[test]
    fn between_equal_piles_the_one_with_more_reads_around_it_is_first() {
        let sites = three_prime_sites(&[(800, 5), (840, 5), (880, 5)]);
        assert_eq!(sites.centres(), [840]);
        assert_eq!(sites.at(800), Some(840));
        assert_eq!(sites.at(880), Some(840));
        // Without the pile in the middle the other two are two ends.
        assert_eq!(
            three_prime_sites(&[(800, 5), (880, 5)]).centres(),
            [800, 880]
        );
    }

    #[test]
    fn the_thinning_edge_of_a_pile_is_not_a_site() {
        // The reads thin out steadily from the pile at 1000. Fifteen of them end more
        // than 50 bases from it, within 10 bases of 945, but more reads end around
        // every coordinate nearer the pile: they are its edge, not a second pile.
        let sites = three_prime_sites(&[
            (936, 1),
            (939, 2),
            (942, 3),
            (945, 4),
            (948, 5),
            (951, 6),
            (954, 7),
            (957, 8),
            (960, 9),
            (1000, 1000),
        ]);
        assert_eq!(sites.centres(), [1000]);
        for inside in [951, 954, 957, 960, 1000] {
            assert_eq!(sites.at(inside), Some(1000), "{inside}");
        }
        for beyond in [936, 939, 942, 945, 948] {
            assert_eq!(sites.at(beyond), None, "{beyond}");
        }
    }

    #[test]
    fn a_pile_that_rises_again_beside_a_site_is_a_site() {
        // Four reads lie at the edge of the pile at 1000, and 25 end around 945: more
        // than the edge holds beside them.
        let sites = three_prime_sites(&[
            (943, 5),
            (945, 20),
            (950, 1),
            (952, 1),
            (955, 2),
            (1000, 1000),
        ]);
        assert_eq!(sites.centres(), [945, 1000]);
        assert_eq!(sites.at(943), Some(945));
        assert_eq!(sites.at(950), Some(1000));

        // The reads of the pile itself are not held against it. Fifty reads on one
        // coordinate, 60 bases from the site, with two reads of the edge beside them:
        // a window around the edge read at 1050 covers the fifty as well.
        let sites = three_prime_sites(&[(1000, 1000), (1045, 1), (1050, 1), (1060, 50)]);
        assert_eq!(sites.centres(), [1000, 1060]);
        assert_eq!(sites.at(1060), Some(1060));
        assert_eq!(sites.at(1050), Some(1000));
    }

    #[test]
    fn fewer_reads_than_the_minimum_are_no_site() {
        let sites = three_prime_sites(&[(1000, 4)]);
        assert!(sites.centres().is_empty());
        assert_eq!(sites.at(1000), None);

        // Five within the cluster offset are one, centred where most of them end.
        let sites = three_prime_sites(&[(1000, 3), (1006, 2)]);
        assert_eq!(sites.centres(), [1000]);
        assert_eq!(sites.at(1006), Some(1000));
    }

    #[test]
    fn a_position_that_was_not_searched_lies_at_the_strongest_site_around_it() {
        let sites = three_prime_sites(&[(1000, 40), (1060, 6)]);
        assert_eq!(sites.centres(), [1000, 1060]);
        // Within 50 bases of both centres, and nearer the weaker one.
        assert_eq!(sites.at(1035), Some(1000));
        assert_eq!(sites.at(950), Some(1000));
        assert_eq!(sites.at(949), None);
        assert_eq!(sites.at(1100), Some(1060));
        assert_eq!(sites.at(1111), None);
    }

    /// Made-up ends: piles of different sizes and widths with single reads between.
    fn made_up_ends(seed: u64) -> BTreeMap<u32, usize> {
        let mut state = seed.wrapping_mul(0x9e37_79b9_7f4a_7c15) | 1;
        let mut next = |below: u64| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (state >> 33) % below
        };
        let mut reads_at = BTreeMap::new();
        let mut centre = 5_000u64;
        for _ in 0..(3 + next(5)) {
            centre += 20 + next(140);
            let width = 1 + next(12);
            for _ in 0..(1 + next(40)) {
                let coordinate = centre + next(2 * width + 1) - width;
                *reads_at.entry(coordinate as u32).or_default() += 1;
            }
            for _ in 0..next(6) {
                *reads_at.entry((centre + next(90)) as u32).or_default() += 1;
            }
        }
        reads_at
    }

    #[test]
    fn sites_are_the_same_on_the_other_strand_and_for_either_end() {
        const AXIS: u32 = 100_000;
        for seed in 0..200 {
            let reads_at = made_up_ends(seed);
            let mirrored: BTreeMap<u32, usize> = reads_at
                .iter()
                .map(|(&coordinate, &reads)| (AXIS - coordinate, reads))
                .collect();
            for five_prime in [false, true] {
                let plus = end_sites(&reads_at, Strand::Plus, five_prime, SITES);
                let minus = end_sites(&mirrored, Strand::Minus, five_prime, SITES);
                assert_eq!(
                    plus.centres(),
                    minus
                        .centres()
                        .iter()
                        .rev()
                        .map(|centre| AXIS - centre)
                        .collect::<Vec<_>>(),
                    "seed {seed} five_prime={five_prime}"
                );
                for position in 4_900..6_400 {
                    assert_eq!(
                        plus.at(position),
                        minus.at(AXIS - position).map(|centre| AXIS - centre),
                        "seed {seed} five_prime={five_prime} position {position}"
                    );
                }
                // Two centres are never within the site offset of each other.
                assert!(plus
                    .centres()
                    .windows(2)
                    .all(|pair| pair[1] - pair[0] > SITES.site_offset));
            }
        }
    }

    #[test]
    fn stretches_far_apart_are_searched_on_their_own_with_the_same_result() {
        for seed in 0..200 {
            let reads_at = made_up_ends(seed);
            let coordinates: Vec<(u32, usize)> = reads_at
                .iter()
                .map(|(&coordinate, &reads)| (coordinate, reads))
                .collect();
            let mut whole = EndSites {
                site_offset: SITES.site_offset,
                outer_is_lower: outer_is_lower(Strand::Plus, false),
                ..EndSites::default()
            };
            sites_in_stretch(&coordinates, Strand::Plus, false, SITES, &mut whole);
            let split = end_sites(&reads_at, Strand::Plus, false, SITES);
            assert_eq!(split.centres(), whole.centres(), "seed {seed}");
            assert_eq!(split.searched, whole.searched, "seed {seed}");
        }
    }

    fn transcript(exons: &[(u32, u32)], thick: (u32, u32)) -> Transcript {
        Transcript::new(
            "chr1".to_owned(),
            Strand::Plus,
            Coord::new(exons[0].0),
            Coord::new(exons.last().unwrap().1),
            "t".to_owned(),
            exons
                .iter()
                .map(|&(s, e)| Interval::new(Coord::new(s), Coord::new(e)).unwrap())
                .collect(),
            crate::model::Bed12Attrs {
                score: 0,
                thick_start: Coord::new(thick.0),
                thick_end: Coord::new(thick.1),
                item_rgb: "0".to_owned(),
                extra_fields: Vec::new(),
            },
        )
        .unwrap()
    }

    #[test]
    fn moving_the_ends_moves_the_terminal_exons_and_thick_span() {
        let mut tx = transcript(&[(750, 1100), (1500, 2005)], (750, 2005));
        set_transcript_ends(&mut tx, 1000, 2000);
        assert_eq!((tx.tx_start.get(), tx.tx_end.get()), (1000, 2000));
        assert_eq!(
            tx.exons
                .iter()
                .map(|e| (e.start.get(), e.end.get()))
                .collect::<Vec<_>>(),
            [(1000, 1100), (1500, 2000)]
        );
        assert_eq!((tx.thick_start.get(), tx.thick_end.get()), (1000, 2000));

        let mut coding = transcript(&[(750, 1100), (1500, 2005)], (800, 1900));
        set_transcript_ends(&mut coding, 1000, 2000);
        assert_eq!(
            (coding.thick_start.get(), coding.thick_end.get()),
            (1000, 1900)
        );

        let mut sentinel = transcript(&[(750, 2005)], (0, 0));
        set_transcript_ends(&mut sentinel, 1000, 2000);
        assert_eq!(
            (sentinel.thick_start.get(), sentinel.thick_end.get()),
            (0, 0)
        );
        assert_eq!(
            (sentinel.exons[0].start.get(), sentinel.exons[0].end.get()),
            (1000, 2000)
        );
    }

    #[test]
    fn an_empty_thick_span_stays_empty_when_an_end_moves_outward() {
        // BED12 writes "no coding region" as an empty thick span at the start or the
        // end of the record.
        let thick = |tx: &Transcript| (tx.thick_start.get(), tx.thick_end.get());

        let mut at_start = transcript(&[(1009, 1200), (1400, 2600)], (1009, 1009));
        set_transcript_ends(&mut at_start, 1000, 2650);
        assert_eq!(thick(&at_start), (1000, 1000));

        let mut at_end = transcript(&[(1009, 1200), (1400, 2600)], (2600, 2600));
        set_transcript_ends(&mut at_end, 1000, 2650);
        assert_eq!(thick(&at_end), (2650, 2650));

        let mut inside = transcript(&[(1009, 1200), (1400, 2600)], (1100, 1100));
        set_transcript_ends(&mut inside, 1150, 2500);
        assert_eq!(thick(&inside), (1150, 1150));
    }
}

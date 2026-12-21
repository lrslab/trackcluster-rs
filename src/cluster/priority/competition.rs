//! Compare an entire candidate with longer molecules on the same strand.
//! Each competing count refers to a *single* distinct chain. Adding up
//! support across unrelated alternatives can manufacture a strong parent.
use std::collections::HashMap;

use crate::model::{Interval, Strand};

const NEAR_DONOR: u32 = 20;

/// The flanking introns and every remaining intron must match exactly.
/// A missing first or last intron is an end truncation, handled separately.
pub(super) fn omits_internal(child: &[Interval], parent: &[Interval]) -> bool {
    if child.len() < 2 || parent.len() != child.len() + 1 || child[0] != parent[0] {
        return false;
    }
    let Some(i) = child.iter().zip(parent).position(|(a, b)| a != b) else {
        return false;
    };
    child[i..] == parent[i + 1..]
}

#[derive(Debug, Default, PartialEq, Eq)]
pub(super) struct Competition {
    pub longer5: usize,
    pub longer3: usize,
    pub longer_both: usize,
    pub skip_internal: usize,
    pub inside_exon: usize,
    pub at_donor: usize,
    /// A near donor on a parent with just one extra 3-prime intron.
    pub terminal3: usize,
    pub past_donor: usize,
}

impl Competition {
    fn extension(&mut self, start: bool, end: bool, count: usize) {
        let slot = match (start, end) {
            (true, true) => &mut self.longer_both,
            (true, false) => &mut self.longer5,
            (false, true) => &mut self.longer3,
            (false, false) => return,
        };
        *slot = (*slot).max(count);
    }

    fn position(&mut self, end: u32, donor: u32, strand: Strand, count: usize, single: bool) {
        let slot = if end.abs_diff(donor) <= NEAR_DONOR {
            if single {
                self.terminal3 = self.terminal3.max(count);
            }
            &mut self.at_donor
        } else if (end < donor) == (strand == Strand::Plus) {
            &mut self.inside_exon
        } else {
            &mut self.past_donor
        };
        *slot = (*slot).max(count);
    }
}

/// A locus here is one (chromosome, strand). Include annotated and unreported
/// molecules as witnesses even if the caller never placed them in its output.
#[derive(Default)]
pub(super) struct LongerIndex {
    counts: HashMap<Vec<Interval>, usize>,
    paths: Vec<(Vec<Interval>, usize)>,
    hits: HashMap<Interval, Vec<(usize, usize)>>,
}

impl LongerIndex {
    pub fn observe(&mut self, chain: &[Interval]) {
        if chain.len() < 2 {
            return;
        }
        if let Some(count) = self.counts.get_mut(chain) {
            *count += 1;
        } else {
            self.counts.insert(chain.to_vec(), 1);
        }
    }

    pub fn finalize(&mut self) {
        for (parent, count) in std::mem::take(&mut self.counts) {
            let id = self.paths.len();
            for (i, &iv) in parent.iter().enumerate() {
                self.hits.entry(iv).or_default().push((id, i));
            }
            self.paths.push((parent, count));
        }
    }

    pub fn query(&self, chain: &[Interval], strand: Strand, end: u32) -> Competition {
        let mut result = Competition::default();
        let Some(hits) = chain.first().and_then(|iv| self.hits.get(iv)) else {
            return result;
        };
        let n = chain.len();
        for &(id, i) in hits {
            let (parent, count) = &self.paths[id];
            let j = i + n;
            if parent.len() <= n {
                continue;
            }
            if parent.get(i..j) != Some(chain) {
                if i == 0 && omits_internal(chain, parent) {
                    result.skip_internal = result.skip_internal.max(*count);
                }
                continue;
            }
            let left = i != 0;
            let right = j < parent.len();
            if strand == Strand::Plus {
                result.extension(left, right, *count);
                if right {
                    result.position(
                        end,
                        parent[j].start.get(),
                        strand,
                        *count,
                        parent.len() == n + 1,
                    );
                }
            } else {
                result.extension(right, left, *count);
                if left {
                    result.position(
                        end,
                        parent[i - 1].end.get(),
                        strand,
                        *count,
                        parent.len() == n + 1,
                    );
                }
            }
        }
        result
    }
}

/// A near path changes exactly one genomic boundary, leaving every other
/// donor and acceptor intact. These observations never increment exact
/// support, and opposite shifts must affect the *same* coordinate.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(super) struct ShiftEvidence {
    pub reads: usize,
    pub peak: usize,
    pub paths: usize,
    pub bracketed: bool,
}

const MAX_SINGLE_SHIFT: u32 = 10;

fn single_shift(chain: &[Interval], other: &[Interval]) -> Option<(usize, u8)> {
    if chain.len() < 2 || chain.len() != other.len() {
        return None;
    }
    let i = chain.iter().zip(other).position(|(a, b)| a != b)?;
    if chain[i + 1..] != other[i + 1..] {
        return None;
    }
    let (a, b) = (chain[i], other[i]);
    let (axis, expected, observed) = if a.end == b.end {
        (0, a.start.get(), b.start.get())
    } else if a.start == b.start {
        (1, a.end.get(), b.end.get())
    } else {
        return None;
    };
    (expected.abs_diff(observed) <= MAX_SINGLE_SHIFT)
        .then_some((2 * i + axis, if observed < expected { 1 } else { 2 }))
}

impl LongerIndex {
    /// For a path with at least two introns, one of its two outer
    /// introns must remain identical. Probe the last only if the first
    /// changed, so paths carrying both anchors are visited just once.
    pub fn shifts(&self, chain: &[Interval]) -> ShiftEvidence {
        let mut evidence = ShiftEvidence::default();
        let n = chain.len();
        if n < 2 {
            return evidence;
        }
        let mut sides = HashMap::<usize, u8>::new();
        for anchor in [0, n - 1] {
            let Some(hits) = self.hits.get(&chain[anchor]) else {
                continue;
            };
            for &(id, offset) in hits {
                if offset != anchor {
                    continue;
                }
                let (path, count) = &self.paths[id];
                if path.len() != n || (anchor > 0 && path[0] == chain[0]) {
                    continue;
                }
                if let Some((index, direction)) = single_shift(chain, path) {
                    evidence.reads += *count;
                    evidence.peak = evidence.peak.max(*count);
                    evidence.paths += 1;
                    let side = sides.entry(index).or_default();
                    *side |= direction;
                    evidence.bracketed |= *side == 3;
                }
            }
        }
        evidence
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shifted_paths_are_counted_once_and_keep_their_axis() {
        let target = introns(&[30, 140, 260]);
        let changed = |i: usize, start: u32, end: u32| {
            let mut v = target.clone();
            v[i] = Interval::new(start.into(), end.into()).unwrap();
            v
        };
        let mut paths = LongerIndex::default();
        for _ in 0..4 {
            paths.observe(&changed(1, 135, 190));
        }
        paths.observe(&changed(1, 140, 197));
        paths.observe(&changed(0, 31, 80));
        paths.observe(&changed(2, 260, 300));
        // Ignore exact paths, simultaneous changes and distances beyond ten.
        paths.observe(&target);
        paths.observe(&changed(0, 29, 79));
        paths.observe(&changed(2, 260, 321));
        let mut two = changed(0, 31, 80);
        two[1] = changed(1, 141, 190)[1];
        paths.observe(&two);
        paths.observe(&introns(&[30, 140, 260, 400]));
        paths.finalize();
        assert_eq!(
            paths.shifts(&target),
            ShiftEvidence {
                reads: 7,
                paths: 4,
                peak: 4,
                bracketed: false,
            }
        );
        assert_eq!(paths.shifts(&target[..1]), ShiftEvidence::default());
        assert_eq!(paths.shifts(&[]), ShiftEvidence::default());
        paths.observe(&changed(1, 150, 190));
        paths.finalize();
        assert_eq!(
            paths.shifts(&target),
            ShiftEvidence {
                reads: 8,
                paths: 5,
                peak: 4,
                bracketed: true,
            }
        );
    }

    fn introns(starts: &[u32]) -> Vec<Interval> {
        starts
            .iter()
            .map(|&x| Interval::new(x.into(), (x + 50).into()).unwrap())
            .collect()
    }
    #[test]
    fn omission_requires_exact_interior_with_both_flanks() {
        let p = introns(&[100, 200, 300, 400]);
        assert!(omits_internal(&introns(&[100, 300, 400]), &p));
        assert!(omits_internal(&introns(&[100, 200, 400]), &p));
        for c in [
            &[100, 200, 300][..],
            &[200, 300, 400],
            &[100, 301, 400],
            &[100, 400],
            &[100],
            &[],
        ] {
            assert!(!omits_internal(&introns(c), &p));
        }
        let mut m = LongerIndex::default();
        m.observe(&p);
        m.observe(&p);
        m.finalize();
        let h = m.query(&introns(&[100, 300, 400]), Strand::Minus, 80);
        assert_eq!(
            h,
            Competition {
                skip_internal: 2,
                ..Default::default()
            }
        );
    }
    #[test]
    fn index_matches_exhaustive_deletions_and_subchains_on_both_strands() {
        // Use every nonempty subset of five possible introns. Include
        // overlapping alternatives that differ at exactly one position.
        let paths: Vec<_> = (1u32..32)
            .map(|mask| {
                introns(
                    &(0..5)
                        .filter(|i| mask & (1 << i) != 0)
                        .map(|i| (i + 1) * 100)
                        .collect::<Vec<_>>(),
                )
            })
            .collect();
        for p in &paths {
            let mut index = LongerIndex::default();
            index.observe(p);
            index.finalize();
            for x in &paths {
                for strand in [Strand::Plus, Strand::Minus] {
                    let mut expect = Competition::default();
                    if p.len() > x.len() {
                        let n = x.len();
                        if let Some(i) = p.windows(n).position(|w| w == x) {
                            let mut prefix = i > 0;
                            let mut suffix = i + n < p.len();
                            if strand == Strand::Minus {
                                std::mem::swap(&mut prefix, &mut suffix);
                            }
                            if prefix && suffix {
                                expect.longer_both = 1;
                            } else if prefix {
                                expect.longer5 = 1;
                            } else {
                                expect.longer3 = 1;
                            }
                            if suffix {
                                // Our query ends at the origin on plus and at
                                // the high-coordinate edge on minus.
                                expect.inside_exon = 1;
                            }
                        }
                        for i in 1..p.len() - 1 {
                            let mut skip = p.clone();
                            skip.remove(i);
                            if skip == *x {
                                expect.skip_internal = 1;
                            }
                        }
                    }
                    let end = if strand == Strand::Plus { 0 } else { 800 };
                    assert_eq!(index.query(x, strand, end), expect);
                }
            }
        }
    }

    #[test]
    fn terminal_count_requires_one_extra_splice_on_the_right_strand() {
        let mut idx = LongerIndex::default();
        let child = introns(&[300, 450]);
        for _ in 0..8 {
            idx.observe(&introns(&[300, 450, 600, 800]));
            idx.observe(&introns(&[100, 300, 450, 600]));
        }
        for _ in 0..3 {
            idx.observe(&introns(&[300, 450, 600]));
        }
        idx.observe(&introns(&[100, 300, 450]));
        idx.finalize();
        let x = idx.query(&child, Strand::Plus, 580);
        assert_eq!((x.at_donor, x.terminal3), (8, 3));
        assert_eq!(idx.query(&child, Strand::Plus, 579).terminal3, 0);
        let y = idx.query(&child, Strand::Minus, 170);
        assert_eq!((y.at_donor, y.terminal3), (8, 1));
        assert_eq!(idx.query(&child, Strand::Minus, 171).terminal3, 0);
    }

    #[test]
    fn count_strongest_single_parent_and_distinguish_direction() {
        let mut m = LongerIndex::default();
        let c = introns(&[300, 450]);
        for n in &[300, 300, 300, 302, 302] {
            m.observe(&introns(&[100, *n, 450]));
        }
        for _ in 0..2 {
            m.observe(&introns(&[140, 300, 450]));
        }
        m.observe(&introns(&[100, 300, 450, 600]));
        m.observe(&introns(&[300, 450, 600]));
        m.observe(&c);
        m.finalize();
        let p = m.query(&c, Strand::Plus, 580);
        assert_eq!(
            p,
            Competition {
                longer5: 3,
                longer3: 1,
                longer_both: 1,
                at_donor: 1,
                terminal3: 1,
                ..Default::default()
            }
        );
        assert_eq!(m.query(&c, Strand::Plus, 579).inside_exon, 1);
        assert_eq!(m.query(&c, Strand::Plus, 621).past_donor, 1);
        let q = m.query(&c, Strand::Minus, 170);
        assert_eq!(
            q,
            Competition {
                longer5: 1,
                longer3: 3,
                longer_both: 1,
                at_donor: 3,
                terminal3: 3,
                ..Default::default()
            }
        );
        assert_eq!(m.query(&c, Strand::Minus, 171).inside_exon, 3);
        assert_eq!(m.query(&c, Strand::Minus, 129).past_donor, 3);
        assert_eq!(m.query(&[], Strand::Plus, 99), Competition::default());
    }
}

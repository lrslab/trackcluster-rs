use thiserror::Error;

use super::Coord;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
/// A half-open interval `[start, end)` validated by [`Interval::new`].
///
/// Fields remain public for compatibility, so callers that mutate them directly
/// are responsible for preserving `start <= end`.
pub struct Interval {
    /// Inclusive start coordinate.
    pub start: Coord,
    /// Exclusive end coordinate.
    pub end: Coord,
}

#[derive(Error, Debug)]
/// Error returned when constructing an invalid interval.
pub enum IntervalError {
    /// The start coordinate is greater than the end coordinate.
    #[error("invalid interval: start {start} > end {end}")]
    StartAfterEnd {
        /// Supplied interval start.
        start: Coord,
        /// Supplied interval end.
        end: Coord,
    },
}

impl Interval {
    /// Construct a half-open interval, allowing an empty interval.
    pub fn new(start: Coord, end: Coord) -> Result<Self, IntervalError> {
        if start > end {
            return Err(IntervalError::StartAfterEnd { start, end });
        }
        Ok(Self { start, end })
    }

    /// Return the number of bases in the interval.
    pub fn len(self) -> u32 {
        self.end.get() - self.start.get()
    }

    /// Return whether the interval contains no bases.
    pub fn is_empty(self) -> bool {
        self.start == self.end
    }

    /// Return the number of bases shared with another half-open interval.
    pub fn overlap_len(self, other: Self) -> u32 {
        let start = std::cmp::max(self.start, other.start);
        let end = std::cmp::min(self.end, other.end);
        if start < end {
            end.get() - start.get()
        } else {
            0
        }
    }

    /// Return whether this interval shares at least one base with another.
    pub fn overlaps(self, other: Self) -> bool {
        self.overlap_len(other) > 0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn half_open_overlap_matches_shared_bases() {
        // All endpoint orderings, including touching and empty intervals.
        for origin in [0, u32::MAX - 6] {
            let mut intervals = Vec::new();
            for start in origin..=origin + 6 {
                for end in start..=origin + 6 {
                    intervals.push(Interval::new(Coord::new(start), Coord::new(end)).unwrap());
                }
            }
            for &a in &intervals {
                for &b in &intervals {
                    let bases = b.start.get()..b.end.get();
                    let shared = (a.start.get()..a.end.get())
                        .filter(|p| bases.contains(p))
                        .count() as u32;
                    assert_eq!(a.overlap_len(b), shared, "{a:?} and {b:?}");
                    assert_eq!(a.overlaps(b), shared != 0, "{a:?} and {b:?}");
                }
            }
        }
    }
}

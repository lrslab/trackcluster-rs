//! An opt-in exception to 5' truncation merging. Exact chains are read in
//! transcription order. This is not an exception to splice-site correction,
//! reference precedence, same-chain clustering or the downstream filters.
use super::{
    ends, five_prime_position, junction_positions, three_prime_position, Strand, Track, Transcript,
};
use std::collections::HashMap;

const MIN_EXACT: usize = 5;
const DOMINANCE: usize = 10;

#[derive(Default)]
struct Chain {
    annotated: bool,
    reads: usize,
    // Paired raw endpoints. A corrected read cannot vote for a new chain.
    exact: Vec<(u32, u32)>,
    extensions: usize,
    annotated_extension: bool,
    protected: bool,
}

impl Chain {
    fn protect(&self, strand: Strand, five: u32, three: u32, minimum: usize) -> bool {
        let n = self.exact.len();
        if self.annotated
            || self.annotated_extension
            || self.extensions == 0
            || n < minimum
            || self.extensions > n / DOMINANCE
        {
            return false;
        }
        // Both ends must agree on the SAME reads. Do not multiply marginal
        // support or infer an end from a read merged in another batch.
        let mode5 =
            ends::voted_end(self.exact.iter().map(|p| p.0).collect(), strand, true).unwrap();
        let mode3 =
            ends::voted_end(self.exact.iter().map(|p| p.1).collect(), strand, false).unwrap();
        let paired = self
            .exact
            .iter()
            .filter(|&&(a, b)| a.abs_diff(mode5) <= five && b.abs_diff(mode3) <= three)
            .count();
        paired >= minimum.max(n.div_ceil(2))
    }
}

/// Called once per strand-specific corrected locus, before duplicates are
/// coalesced or batches are made. All paths into a competing longer chain
/// count against protection, including corrected and distinct 5' extensions.
pub(super) fn freeze(
    tracks: &mut [Track],
    originals: &[Transcript],
    five: u32,
    three: u32,
    minimum: usize,
) {
    let minimum = minimum.max(MIN_EXACT);
    let Some(first) = tracks.first() else { return };
    let strand = first.tx.strand;
    if strand == Strand::Unknown || tracks.len() <= minimum {
        return;
    }
    let junctions: Vec<_> = tracks.iter().map(|t| junction_positions(&t.tx)).collect();
    let mut chains: HashMap<&[u32], Chain> = HashMap::new();
    for (t, key) in tracks.iter().zip(&junctions) {
        if key.is_empty() {
            continue;
        }
        let group = chains.entry(key.as_slice()).or_default();
        if t.is_reference() {
            group.annotated = true;
            continue;
        }
        debug_assert_eq!(t.subreads.len(), 1);
        let read = &originals[t.subreads.iter().next().expect("unmerged read").index];
        group.reads += 1;
        if read.intron_intervals().eq(t.tx.intron_intervals()) {
            if let (Some(start), Some(end)) =
                (five_prime_position(read), three_prime_position(read))
            {
                group.exact.push((start, end));
            }
        }
    }
    let containers: Vec<_> = chains
        .iter()
        .filter(|(key, _)| key.len() >= 4)
        .map(|(&key, g)| (key, g.reads, g.annotated))
        .collect();
    for (long, n, annotated) in containers {
        for offset in (2..long.len()).step_by(2) {
            if let Some(short) = chains.get_mut(&long[offset..]) {
                short.extensions += n;
                short.annotated_extension |= annotated;
            }
        }
    }
    for g in chains.values_mut() {
        g.protected = g.protect(strand, five, three, minimum);
    }
    for (t, key) in tracks.iter_mut().zip(&junctions) {
        t.terminal_support.supported_suffix =
            t.is_read() && chains.get(key.as_slice()).is_some_and(|g| g.protected);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn paired_endpoints_cannot_be_combined_from_different_reads() {
        let mut g = Chain {
            extensions: 1,
            ..Chain::default()
        };
        // Both modes on six of ten reads, but only two reads span both.
        g.exact = vec![(100, 600); 2];
        for i in 1..=4 {
            g.exact.push((100 + i * 40, 600));
            g.exact.push((100, 600 + i * 40));
        }
        assert!(!g.protect(Strand::Plus, 15, 10, 5));
        g.exact.extend(vec![(100, 600); 6]);
        assert!(g.protect(Strand::Plus, 15, 10, 5));
        g.annotated = true;
        assert!(!g.protect(Strand::Plus, 15, 10, 5));
    }
}

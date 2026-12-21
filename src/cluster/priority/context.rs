//! Index the visible annotation and eligible pre-correction reads. Coordinates
//! index local evidence only. Each namespace is specific to a contig and strand.
use std::collections::{HashMap, HashSet};

use crate::cluster::evidence::{Decision, Observer};
use crate::io::fasta::IndexedFasta;
use crate::model::{Interval, JunctionSignature, Strand, Transcript};

use super::competition::{omits_internal, LongerIndex};
use super::Group;

/// All end pairs are stored in transcription order.
#[derive(Clone, Copy, PartialEq, Eq, Hash)]
struct Ends(u32, u32);

impl Ends {
    fn of(tx: &Transcript) -> Self {
        let (five, three) = orient(tx.strand, tx.tx_start.get(), tx.tx_end.get());
        Self(five, three)
    }
}

fn orient<T>(strand: Strand, left: T, right: T) -> (T, T) {
    if strand == Strand::Plus {
        (left, right)
    } else {
        (right, left)
    }
}

#[derive(Default)]
struct SpliceSite {
    reads: usize,
    partners: Vec<u32>,
}

impl SpliceSite {
    fn annotate(&mut self, other: u32) {
        if !self.partners.contains(&other) {
            self.partners.push(other);
        }
    }
}

#[derive(Default)]
struct Intron {
    reads: usize,
    occurrences: Vec<(usize, usize)>,
    guide_starts: Vec<u32>,
    guide_ends: Vec<u32>,
    read_starts: Vec<u32>,
    read_ends: Vec<u32>,
}

#[derive(Default)]
struct Pair {
    reads: usize,
    known: bool,
}

#[derive(Default)]
struct Locus {
    longer: LongerIndex,
    guide: Vec<Vec<Interval>>,
    introns: HashMap<Interval, Intron>,
    left: HashMap<u32, SpliceSite>,
    right: HashMap<u32, SpliceSite>,
    pairs: HashMap<(Interval, Interval), Pair>,
    full: HashMap<Vec<Interval>, Vec<Ends>>,
}

#[derive(Default)]
pub(super) struct ContextIndex {
    loci: HashMap<String, HashMap<Strand, Locus>>,
    pub(super) supplemental: HashSet<JunctionSignature>,
}

impl ContextIndex {
    fn locus(&mut self, key: &JunctionSignature) -> &mut Locus {
        if !self.loci.contains_key(&key.chrom) {
            self.loci.insert(key.chrom.clone(), HashMap::new());
        }
        self.loci
            .get_mut(&key.chrom)
            .unwrap()
            .entry(key.strand)
            .or_default()
    }
    pub(super) fn finalize(&mut self) {
        for strands in self.loci.values_mut() {
            for locus in strands.values_mut() {
                locus.longer.finalize();
                for intron in locus.introns.values_mut() {
                    intron.read_starts.sort_unstable();
                    intron.read_ends.sort_unstable();
                }
            }
        }
    }
}

impl Observer for ContextIndex {
    fn use_as_parent(&self, key: &JunctionSignature) -> bool {
        !self.supplemental.contains(key)
    }
    fn reference(&mut self, tx: &Transcript, key: &JunctionSignature) {
        let locus = self.locus(key);
        let id = locus.guide.len();
        locus.guide.push(key.introns.clone());
        for (index, &iv) in key.introns.iter().enumerate() {
            let (a, b) = (iv.start.get(), iv.end.get());
            locus.left.entry(a).or_default().annotate(b);
            locus.right.entry(b).or_default().annotate(a);
            locus
                .introns
                .entry(iv)
                .or_default()
                .occurrences
                .push((id, index));
        }
        for pair in key.introns.windows(2) {
            locus.pairs.entry((pair[0], pair[1])).or_default().known = true;
        }
        let (first, last) = outer(key);
        let Ends(start, end) = Ends::of(tx);
        locus
            .introns
            .get_mut(first)
            .unwrap()
            .guide_starts
            .push(start);
        locus.introns.get_mut(last).unwrap().guide_ends.push(end);
    }

    fn read(&mut self, tx: &Transcript, key: &JunctionSignature, candidate: bool) {
        if key.introns.is_empty() {
            return;
        }
        let locus = self.locus(key);
        locus.longer.observe(&key.introns);
        for &iv in &key.introns {
            locus.left.entry(iv.start.get()).or_default().reads += 1;
            locus.right.entry(iv.end.get()).or_default().reads += 1;
            locus.introns.entry(iv).or_default().reads += 1;
        }
        for pair in key.introns.windows(2) {
            locus.pairs.entry((pair[0], pair[1])).or_default().reads += 1;
        }
        let (first, last) = outer(key);
        let ends = Ends::of(tx);
        locus
            .introns
            .get_mut(first)
            .unwrap()
            .read_starts
            .push(ends.0);
        locus.introns.get_mut(last).unwrap().read_ends.push(ends.1);
        if candidate {
            if let Some(matches) = locus.full.get_mut(&key.introns) {
                matches.push(ends);
            } else {
                locus.full.insert(key.introns.clone(), vec![ends]);
            }
        }
    }
}

fn outer(key: &JunctionSignature) -> (&Interval, &Interval) {
    orient(key.strand, &key.introns[0], key.introns.last().unwrap())
}

fn ratio(n: usize, d: usize) -> f32 {
    n as f32 / d.max(1) as f32
}

fn nearby(sorted: &[u32], x: u32, window: u32) -> usize {
    sorted.partition_point(|&y| y <= x.saturating_add(window))
        - sorted.partition_point(|&y| y < x.saturating_sub(window))
}

fn distance(xs: &[u32], x: u32) -> u32 {
    xs.iter()
        .map(|y| x.abs_diff(*y))
        .min()
        .unwrap_or(u32::MAX)
        .min(10_000)
}

/// Count reference truncations only after checking **all** consecutive introns.
fn subchain(locus: &Locus, key: &JunctionSignature) -> (bool, bool, bool, bool) {
    let chain = &key.introns;
    let mut any = false;
    let mut skip = false;
    let mut left = false;
    let mut right = false;
    if let Some(first) = locus.introns.get(&chain[0]) {
        for &(id, from) in &first.occurrences {
            let full = &locus.guide[id];
            skip |= from == 0 && omits_internal(chain, full);
            let until = from + chain.len();
            if full.len() > chain.len() && full.get(from..until) == Some(&chain[..]) {
                any = true;
                left |= from == 0;
                right |= until == full.len();
            }
        }
    }
    let (prefix, suffix) = orient(key.strand, left, right);
    (any, prefix, suffix, skip)
}

/// Genomic context around the *reported* 3' end. Missing sequence at a
/// contig edge cannot count as evidence for a signal or an A-rich tract.
fn end_sequence(fa: &mut IndexedFasta, tx: &Transcript) -> anyhow::Result<(bool, usize)> {
    let edge = i64::from(Ends::of(tx).1);
    let n = fa.length(&tx.chrom)?;
    let mut seq = [b'N'; 60];
    for (i, base) in seq.iter_mut().enumerate() {
        let offset = i as i64 - 40;
        let x = if tx.strand == Strand::Plus {
            edge + offset
        } else {
            edge - 1 - offset
        };
        if x >= 0 && (x as u64) < n && x <= i64::from(u32::MAX) {
            *base = fa.oriented_base(&tx.chrom, x as u32, tx.strand)?;
        }
    }
    let signal = seq[..40]
        .windows(6)
        .any(|s| matches!(s, b"AATAAA" | b"ATTAAA"));
    let downstream = seq[40..].iter().filter(|&&b| b == b'A').count();
    Ok((signal, downstream))
}

// One schema drives text export, forest compatibility checks and evaluation.
// Counts remain untransformed. Only ratios use floating point division.
macro_rules! columns {
    ($($name:ident),+ $(,)?) => {
        #[derive(Default)]
        pub(crate) struct Features {
            // Decision metadata. This count never enters the tree schema.
            pub(crate) terminal3: usize,
            $(pub(crate) $name: f32),+
        }
        impl Features {
            pub(crate) const NAMES: &'static [&'static str] = &[$(stringify!($name)),+];
            pub(crate) fn values(&self) -> Vec<f32> { vec![$(self.$name),+] }
        }
    };
}
columns!(
    models,
    support,
    strongest_share,
    exact,
    end25,
    start50,
    both50,
    exact_per_support,
    frac_end25,
    frac_start50,
    frac_both50,
    min_clean,
    frac_clean,
    pass_filter,
    noncanonical,
    suspect_deletion,
    next_donor,
    suffix_same_end,
    introns,
    min_gap,
    max_gap,
    min_internal_exon,
    length,
    first_exon,
    last_exon,
    n_novel,
    known_fraction,
    new_donors,
    new_acceptors,
    nearest_shift,
    known_pair_fraction,
    partial,
    prefix,
    suffix,
    guide_start_dist,
    guide_end_dist,
    min_junction,
    max_junction,
    min_pair,
    weakest_pair_usage,
    min_usage,
    chain_share,
    junction_balance,
    first_usage,
    last_usage,
    start_support,
    end_support,
    start_enrichment,
    end_enrichment,
    poly_a_signal,
    downstream_a,
    longer5,
    longer3,
    longer_both,
    skip_internal,
    guide_skip,
    internal_span,
    inside_exon,
    at_donor,
    past_donor,
    shifted_reads,
    shifted_peak,
    shifted_paths,
    bracketed,
    distinct_ends,
    distinct_starts,
    distinct_pairs,
    end_diversity,
    novel_depth,
    novel_usage,
    novel_share,
    pair_share,
    missing_gap,
    parent_ratio,
);

#[derive(Default)]
struct ChainStats {
    new_left: usize,
    new_right: usize,
    shifted: u32,
    minimum: usize,
    maximum: usize,
    min_usage: f32,
    min_pair: usize,
    pair_usage: f32,
    known_pairs: usize,
    novel_depth: usize,
    novel_usage: f32,
    missing_gap: u32,
}

impl ChainStats {
    fn collect(locus: &Locus, chain: &[Interval]) -> Self {
        let mut s = Self {
            minimum: usize::MAX,
            min_usage: 1.,
            shifted: 31,
            min_pair: usize::MAX,
            pair_usage: 1.,
            novel_depth: usize::MAX,
            novel_usage: 1.,
            ..Self::default()
        };
        let empty = SpliceSite::default();
        for iv in chain {
            let (a, b) = (iv.start.get(), iv.end.get());
            let left = locus.left.get(&a).unwrap_or(&empty);
            let right = locus.right.get(&b).unwrap_or(&empty);
            s.new_left += usize::from(left.partners.is_empty());
            s.new_right += usize::from(right.partners.is_empty());
            if !left.partners.contains(&b) {
                for (site, other) in [(left, b), (right, a)] {
                    for &x in &site.partners {
                        s.shifted = s.shifted.min(x.abs_diff(other));
                    }
                }
            }
            let count = locus.introns.get(iv).map_or(0, |j| j.reads);
            if !left.partners.contains(&b) {
                s.novel_depth = s.novel_depth.min(count);
                s.novel_usage = s.novel_usage.min(ratio(count, left.reads.max(right.reads)));
            }
            s.minimum = s.minimum.min(count);
            s.maximum = s.maximum.max(count);
            s.min_usage = s.min_usage.min(ratio(count, left.reads.max(right.reads)));
        }
        for w in chain.windows(2) {
            // An annotated splice between two adjacent observations
            // can be omitted even if the ends of the model differ.
            if let Some(intron) = locus.introns.get(&w[0]) {
                for &(id, i) in &intron.occurrences {
                    let parent = &locus.guide[id];
                    if parent.get(i + 2) == Some(&w[1]) {
                        let length = parent[i + 1].len();
                        if s.missing_gap == 0 || length < s.missing_gap {
                            s.missing_gap = length;
                        }
                    }
                }
            }
            let pair = locus.pairs.get(&(w[0], w[1]));
            let count = pair.map_or(0, |p| p.reads);
            s.known_pairs += usize::from(pair.is_some_and(|p| p.known));
            s.min_pair = s.min_pair.min(count);
            // A rare connection between two common introns is different from
            // a weakly expressed transcript with two rare introns.
            let stronger = w
                .iter()
                .filter_map(|iv| locus.introns.get(iv))
                .map(|j| j.reads)
                .max()
                .unwrap_or(0);
            s.pair_usage = s.pair_usage.min(ratio(count, stronger));
        }
        if chain.len() == 1 {
            s.min_pair = s.minimum;
            s.pair_usage = s.min_usage;
        }
        s
    }
}

impl ContextIndex {
    pub(super) fn features(
        &self,
        group: &Group,
        tx: &Transcript,
        audit: &Decision,
        fa: &mut IndexedFasta,
    ) -> anyhow::Result<Features> {
        let key = &group.key;
        let empty = Locus::default();
        let locus = self
            .loci
            .get(&key.chrom)
            .and_then(|m| m.get(&key.strand))
            .unwrap_or(&empty);
        let chain = &key.introns;
        let n = chain.len();
        let raw = locus.full.get(chain).map(Vec::as_slice).unwrap_or_default();
        let count = raw.len();
        let Ends(start, end) = Ends::of(tx);
        let start_reads = raw.iter().filter(|r| r.0.abs_diff(start) <= 50).count();
        let both = raw
            .iter()
            .filter(|r| r.0.abs_diff(start) <= 50 && r.1.abs_diff(end) <= 50)
            .count();
        let end_reads = audit.end_reads.expect("novel chain");
        debug_assert_eq!(audit.chain_reads, Some(count));
        let clean = audit.min_clean.unwrap_or(count);
        let flag = |reason| u8::from(audit.reasons.contains(&reason)) as f32;
        let (first, last) = outer(key);
        let empty = Intron::default();
        let first = locus.introns.get(first).unwrap_or(&empty);
        let last = locus.introns.get(last).unwrap_or(&empty);
        let start_total = nearby(&first.read_starts, start, 50);
        let end_total = nearby(&last.read_ends, end, 25);
        let (first_len, last_len) = orient(
            key.strand,
            chain[0].start.get() - tx.tx_start.get(),
            tx.tx_end.get() - chain[n - 1].end.get(),
        );
        let min_internal = chain
            .windows(2)
            .map(|w| w[1].start.get() - w[0].end.get())
            .min()
            .unwrap_or(0);
        let stats = ChainStats::collect(locus, chain);
        let (donors, acceptors) = orient(key.strand, stats.new_left, stats.new_right);
        let (partial, prefix, suffix, guide_skip) = subchain(locus, key);
        let competition = locus.longer.query(chain, key.strand, end);
        let (signal, downstream) = end_sequence(fa, tx)?;
        let shifted = locus.longer.shifts(chain);
        let diversity = raw.iter().collect::<HashSet<_>>().len();
        let strongest_parent = competition
            .longer5
            .max(competition.longer3)
            .max(competition.longer_both)
            .max(competition.skip_internal);
        let novel = stats.novel_depth != usize::MAX;
        Ok(Features {
            models: if group.recovered() {
                0.
            } else {
                group.indices.len() as f32
            },
            support: group.support as f32,
            strongest_share: if group.recovered() {
                0.
            } else {
                (group.best / group.support) as f32
            },
            exact: count as f32,
            end25: end_reads as f32,
            start50: start_reads as f32,
            both50: both as f32,
            exact_per_support: if group.recovered() {
                0.
            } else {
                (count as f64 / group.support.max(0.001)) as f32
            },
            frac_end25: ratio(end_reads, count),
            frac_start50: ratio(start_reads, count),
            frac_both50: ratio(both, count),
            min_clean: clean as f32,
            frac_clean: ratio(clean, count),
            pass_filter: u8::from(group.passed) as f32,
            noncanonical: flag("noncanonical_junction"),
            suspect_deletion: flag("recurrent_splice_like_deletion"),
            next_donor: flag("end_near_next_donor"),
            suffix_same_end: flag("annotated_suffix_same_end"),
            introns: n as f32,
            min_gap: chain.iter().map(|iv| iv.len()).min().unwrap() as f32,
            max_gap: chain.iter().map(|iv| iv.len()).max().unwrap() as f32,
            min_internal_exon: min_internal as f32,
            length: tx.exons.iter().map(|iv| iv.len()).sum::<u32>() as f32,
            first_exon: first_len as f32,
            last_exon: last_len as f32,
            n_novel: audit.novel_introns as f32,
            known_fraction: ratio(n - audit.novel_introns, n),
            new_donors: donors as f32,
            new_acceptors: acceptors as f32,
            nearest_shift: stats.shifted as f32,
            known_pair_fraction: ratio(stats.known_pairs, n - 1),
            partial: u8::from(partial) as f32,
            prefix: u8::from(prefix) as f32,
            suffix: u8::from(suffix) as f32,
            guide_start_dist: distance(&first.guide_starts, start) as f32,
            guide_end_dist: distance(&last.guide_ends, end) as f32,
            min_junction: stats.minimum as f32,
            max_junction: stats.maximum as f32,
            min_pair: stats.min_pair as f32,
            weakest_pair_usage: stats.pair_usage,
            min_usage: stats.min_usage,
            chain_share: ratio(count, stats.maximum),
            junction_balance: ratio(stats.minimum, stats.maximum),
            first_usage: ratio(first.read_starts.len(), first.reads),
            last_usage: ratio(last.read_ends.len(), last.reads),
            start_support: start_total as f32,
            end_support: end_total as f32,
            start_enrichment: ratio(start_total, first.reads),
            end_enrichment: ratio(end_total, last.reads),
            poly_a_signal: u8::from(signal) as f32,
            downstream_a: downstream as f32,
            longer5: competition.longer5 as f32,
            longer3: competition.longer3 as f32,
            longer_both: competition.longer_both as f32,
            skip_internal: competition.skip_internal as f32,
            guide_skip: u8::from(guide_skip) as f32,
            internal_span: chain
                .windows(2)
                .map(|w| w[1].start.get() - w[0].end.get())
                .sum::<u32>() as f32,
            inside_exon: competition.inside_exon as f32,
            at_donor: competition.at_donor as f32,
            terminal3: competition.terminal3,
            past_donor: competition.past_donor as f32,
            shifted_reads: shifted.reads as f32,
            shifted_peak: shifted.peak as f32,
            shifted_paths: shifted.paths as f32,
            bracketed: u8::from(shifted.bracketed) as f32,
            distinct_ends: raw.iter().map(|v| v.1).collect::<HashSet<_>>().len() as f32,
            distinct_starts: raw.iter().map(|v| v.0).collect::<HashSet<_>>().len() as f32,
            distinct_pairs: diversity as f32,
            end_diversity: ratio(diversity, count),
            novel_depth: if novel { stats.novel_depth as f32 } else { 0. },
            novel_usage: if novel { stats.novel_usage } else { 0. },
            novel_share: if novel {
                ratio(count, stats.novel_depth)
            } else {
                0.
            },
            pair_share: ratio(count, stats.min_pair),
            missing_gap: stats.missing_gap as f32,
            parent_ratio: ratio(strongest_parent, count),
        })
    }
}

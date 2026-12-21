use std::collections::{BTreeMap, HashMap, HashSet};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

use crate::cluster::ends::{self, ProtectedEnds, ReadShape};
use crate::cluster::introns::IntronSupport;
use crate::cluster::result::ClusterResult;
use crate::cluster::sites::SiteSupport;
use crate::interval::{cluster_by_span, StrandMode};
use crate::model::{Coord, Interval, Strand, Transcript};

#[derive(Clone, Debug)]
struct Track {
    tx: Transcript,
    source: TrackSource,
    subreads: HashSet<ReadInstance>,
    // Support for this representative's original endpoints, frozen before
    // batching. Accumulated membership is not new terminal evidence.
    terminal_support: TerminalClusterSupport,
    /// An isoform made from spliced reads whose ends are final ([`cluster_locus`]). It
    /// takes in reads without introns, which are compared with it as it ends, and is
    /// merged into nothing.
    settled: bool,
}

#[derive(Clone, Copy, Debug, Default)]
struct TerminalClusterSupport {
    /// Frozen before any membership transfer. Never inferred from assigned counts.
    #[cfg(feature = "protect-supported-subchains")]
    supported_suffix: bool,
    /// The centre of the 3' site at which this track ends ([`ends::end_sites`]): where
    /// most of the reads with its splice chain that end around it end. `None` for a
    /// reference, for a track without introns, and for a read that ends at no site.
    three_prime_site: Option<u32>,
    /// The centre of the SL 5' site at which this track starts: where most of the reads
    /// with SL evidence and its splice chain that start around it start. A read without
    /// SL evidence can start at such a site too. `None` for a reference, and for every
    /// track when SL evidence is not used.
    five_prime_site: Option<u32>,
    // Bounds of the centres of the sites whose reads this track holds and that keep it
    // from being merged elsewhere: its own, when it has SL evidence (5') or ends at a
    // site (3'), and those of the tracks it took in. Membership transfers cannot move
    // them.
    protected_five_prime: Option<(u32, u32)>,
    protected_three_prime: Option<(u32, u32)>,
    /// Where the reads that start around this track start: how many reads with its
    /// splice chain start within the 5' cluster offset of it, whatever their SL score,
    /// and the middle one of their 5' positions ([`StartCluster`]). `None` for a
    /// reference and for a track without introns.
    five_prime_start: Option<StartCluster>,
    /// Bounds of the supported starts for which this track was kept apart from a
    /// longer one ([`alternative_start_against`]): its own, and those of the tracks
    /// with its splice chain that it absorbed.
    alternative_start: Option<(u32, u32)>,
}

fn extend_terminal_bounds(target: &mut Option<(u32, u32)>, source: Option<(u32, u32)>) {
    if let Some((low, high)) = source {
        *target = Some(match *target {
            Some((a, b)) => (a.min(low), b.max(high)),
            None => (low, high),
        });
    }
}

fn terminal_bounds_match(bounds: (u32, u32), position: Option<u32>, offset: u32) -> bool {
    position.is_some_and(|pos| bounds.0.abs_diff(pos) <= offset && bounds.1.abs_diff(pos) <= offset)
}

/// The reads that start around one track, as [`build_five_prime_start_support`] finds
/// them.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct StartCluster {
    /// Reads starting within the 5' cluster offset of the track, itself included.
    reads: usize,
    /// The median of their 5' positions; of two middle ones, the earlier in transcript
    /// direction. It says where the pile lies. The track's own start does not: a read
    /// at the edge of a pile has the support of the whole pile.
    center: u32,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum TrackSource {
    Reference,
    Read,
}

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
struct ReadInstance {
    index: usize,
    name: String,
}

impl Track {
    fn reference(tx: Transcript) -> Self {
        Self {
            tx,
            source: TrackSource::Reference,
            subreads: HashSet::new(),
            terminal_support: TerminalClusterSupport::default(),
            settled: false,
        }
    }

    fn read(tx: Transcript, index: usize) -> Self {
        let subreads = HashSet::from([ReadInstance {
            index,
            name: tx.name.clone(),
        }]);
        Self {
            tx,
            source: TrackSource::Read,
            subreads,
            terminal_support: TerminalClusterSupport::default(),
            settled: false,
        }
    }

    fn is_reference(&self) -> bool {
        self.source == TrackSource::Reference
    }

    fn is_read(&self) -> bool {
        self.source == TrackSource::Read
    }

    /// Whether the track only takes in other tracks and is never merged away: a
    /// reference, or an isoform whose ends are final.
    fn is_fixed(&self) -> bool {
        self.is_reference() || self.settled
    }

    fn absorb(&mut self, source: &Self) {
        self.subreads.extend(source.subreads.iter().cloned());
        self.absorb_terminal_evidence(source);
    }

    fn absorb_terminal_evidence(&mut self, source: &Self) {
        extend_terminal_bounds(
            &mut self.terminal_support.protected_five_prime,
            source.terminal_support.protected_five_prime,
        );
        // After a compatible merge, equal exon counts mean SameJunction.
        // Truncated chains must not donate 3' evidence to a different chain, nor the
        // starts they were kept apart for.
        if self.tx.exons.len() == source.tx.exons.len() {
            extend_terminal_bounds(
                &mut self.terminal_support.protected_three_prime,
                source.terminal_support.protected_three_prime,
            );
            extend_terminal_bounds(
                &mut self.terminal_support.alternative_start,
                source.terminal_support.alternative_start,
            );
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
struct PartitionKey {
    chrom: String,
    strand: Strand,
}

pub const DEFAULT_SW_SCORE: i64 = -1;
pub const DEFAULT_JUNCTION_CORRECTION_MIN_SUPPORT: u32 = 5;
pub const DEFAULT_JUNCTION_CORRECTION_OFFSET: u32 = 10;
pub const DEFAULT_SL_PARTIAL_FIVE_PRIME_END_OFFSET: u32 = 15;
pub const DEFAULT_SL_SAME_JUNCTION_FIVE_PRIME_END_OFFSET: u32 = 25;
pub const DEFAULT_SL_FIVE_PRIME_CLUSTER_OFFSET: u32 = 15;
pub const DEFAULT_MIN_SL_FIVE_PRIME_CLUSTER_SUPPORT: usize = 2;
pub const DEFAULT_SAME_JUNCTION_THREE_PRIME_END_OFFSET: u32 = 50;
pub const DEFAULT_MIN_THREE_PRIME_CLUSTER_SUPPORT: usize = 5;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct JunctionClusterSummary {
    pub input_reads: usize,
    pub represented_reads: usize,
    pub mapping_rows: usize,
    pub rare_reads: usize,
    pub unmatched_reads: usize,
    pub unused_reads: usize,
}

impl JunctionClusterSummary {
    pub(crate) fn emit(self) {
        eprintln!(
            "clusterj: input_reads={} represented_reads={} mapping_rows={} rare_reads={} unmatched_reads={} unused_reads={}",
            self.input_reads,
            self.represented_reads,
            self.mapping_rows,
            self.rare_reads,
            self.unmatched_reads,
            self.unused_reads
        );
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct JunctionCorrectionOptions {
    pub min_support: u32,
    pub offset: u32,
}

impl Default for JunctionCorrectionOptions {
    fn default() -> Self {
        Self {
            min_support: DEFAULT_JUNCTION_CORRECTION_MIN_SUPPORT,
            offset: DEFAULT_JUNCTION_CORRECTION_OFFSET,
        }
    }
}

impl JunctionCorrectionOptions {
    /// Validate junction-correction support and offset domains.
    pub fn validate(self) -> Result<(), crate::config::ParameterError> {
        crate::config::WeightedMinimumSupport::new(
            "junction correction minimum support",
            self.min_support,
        )?;
        let _ = crate::config::BasePairOffset::new(self.offset);
        Ok(())
    }
}

/// Runtime bounds for one `clusterj` invocation (downsample, heartbeat).
///
/// Library callers default to no per-locus cap and no heartbeat. The
/// standalone CLI enables the same 5,000-read locus cap used by `flow`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ClusterjRuntimeOptions {
    /// Reservoir cap per overlapping locus; zero disables downsampling.
    pub max_reads_per_locus: usize,
    /// Base seed mixed with chrom, strand, and locus span.
    pub downsample_seed: u64,
    /// Heartbeat interval in seconds; zero disables.
    pub heartbeat_seconds: u64,
    /// How many in-flight partitions to print when a heartbeat sees no progress.
    pub heartbeat_top: usize,
}

impl Default for ClusterjRuntimeOptions {
    fn default() -> Self {
        Self {
            max_reads_per_locus: 0,
            downsample_seed: 1,
            heartbeat_seconds: 0,
            heartbeat_top: 5,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SlMergeOptions {
    pub partial_five_prime_end_offset: u32,
    pub same_junction_five_prime_end_offset: u32,
    pub five_prime_cluster_offset: u32,
    pub min_five_prime_cluster_support: usize,
}

impl Default for SlMergeOptions {
    fn default() -> Self {
        Self {
            partial_five_prime_end_offset: DEFAULT_SL_PARTIAL_FIVE_PRIME_END_OFFSET,
            same_junction_five_prime_end_offset: DEFAULT_SL_SAME_JUNCTION_FIVE_PRIME_END_OFFSET,
            five_prime_cluster_offset: DEFAULT_SL_FIVE_PRIME_CLUSTER_OFFSET,
            min_five_prime_cluster_support: DEFAULT_MIN_SL_FIVE_PRIME_CLUSTER_SUPPORT,
        }
    }
}

impl SlMergeOptions {
    /// Validate SL offset and support domains.
    pub fn validate(self) -> Result<(), crate::config::ParameterError> {
        let _ = crate::config::BasePairOffset::new(self.partial_five_prime_end_offset);
        let _ = crate::config::BasePairOffset::new(self.same_junction_five_prime_end_offset);
        let _ = crate::config::BasePairOffset::new(self.five_prime_cluster_offset);
        crate::config::MinimumSupport::new(
            "SL 5-prime minimum support",
            self.min_five_prime_cluster_support,
        )?;
        Ok(())
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ThreePrimeMergeOptions {
    pub same_junction_three_prime_end_offset: u32,
    pub three_prime_cluster_offset: u32,
    pub min_three_prime_cluster_support: usize,
}

impl ThreePrimeMergeOptions {
    fn with_junction_offset(junction_offset: u32) -> Self {
        Self {
            same_junction_three_prime_end_offset: DEFAULT_SAME_JUNCTION_THREE_PRIME_END_OFFSET,
            three_prime_cluster_offset: junction_offset,
            min_three_prime_cluster_support: DEFAULT_MIN_THREE_PRIME_CLUSTER_SUPPORT,
        }
    }

    /// Validate 3-prime offset and support domains.
    pub fn validate(self) -> Result<(), crate::config::ParameterError> {
        let _ = crate::config::BasePairOffset::new(self.same_junction_three_prime_end_offset);
        let _ = crate::config::BasePairOffset::new(self.three_prime_cluster_offset);
        crate::config::MinimumSupport::new(
            "3-prime minimum support",
            self.min_three_prime_cluster_support,
        )?;
        Ok(())
    }
}

impl Default for ThreePrimeMergeOptions {
    fn default() -> Self {
        Self::with_junction_offset(DEFAULT_JUNCTION_CORRECTION_OFFSET)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ResolvedPlatformOptions {
    pub junction_correction: JunctionCorrectionOptions,
    pub sl_options: SlMergeOptions,
    pub three_prime_options: ThreePrimeMergeOptions,
}

impl ResolvedPlatformOptions {
    /// Validate every resolved scientific option.
    pub fn validate(self) -> Result<(), crate::config::ParameterError> {
        self.junction_correction.validate()?;
        self.sl_options.validate()?;
        self.three_prime_options.validate()?;
        Ok(())
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum PlatformPreset {
    #[default]
    Generic,
    Rna002,
    Rna004,
}

impl PlatformPreset {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Generic => "generic",
            Self::Rna002 => "rna002",
            Self::Rna004 => "rna004",
        }
    }

    pub fn options(self) -> ResolvedPlatformOptions {
        match self {
            Self::Generic | Self::Rna004 => {
                let junction_correction = JunctionCorrectionOptions::default();
                ResolvedPlatformOptions {
                    junction_correction,
                    sl_options: SlMergeOptions::default(),
                    three_prime_options: ThreePrimeMergeOptions::with_junction_offset(
                        junction_correction.offset,
                    ),
                }
            }
            Self::Rna002 => {
                let junction_correction = JunctionCorrectionOptions {
                    min_support: DEFAULT_JUNCTION_CORRECTION_MIN_SUPPORT,
                    offset: 15,
                };
                ResolvedPlatformOptions {
                    junction_correction,
                    sl_options: SlMergeOptions {
                        partial_five_prime_end_offset: 20,
                        same_junction_five_prime_end_offset:
                            DEFAULT_SL_SAME_JUNCTION_FIVE_PRIME_END_OFFSET,
                        five_prime_cluster_offset: 20,
                        min_five_prime_cluster_support: DEFAULT_MIN_SL_FIVE_PRIME_CLUSTER_SUPPORT,
                    },
                    three_prime_options: ThreePrimeMergeOptions::with_junction_offset(
                        junction_correction.offset,
                    ),
                }
            }
        }
    }
}

impl std::fmt::Display for PlatformPreset {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.as_str())
    }
}

impl std::str::FromStr for PlatformPreset {
    type Err = String;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        if s.eq_ignore_ascii_case("generic") {
            return Ok(Self::Generic);
        }
        if s.eq_ignore_ascii_case("rna002") {
            return Ok(Self::Rna002);
        }
        if s.eq_ignore_ascii_case("rna004") {
            return Ok(Self::Rna004);
        }
        Err(format!(
            "invalid platform preset {s:?}; expected one of: generic, rna002, rna004"
        ))
    }
}

#[allow(clippy::too_many_arguments)]
pub fn resolve_platform_options(
    platform_preset: PlatformPreset,
    junction_correction_offset: Option<u32>,
    junction_correction_min_support: Option<u32>,
    sl_partial_five_prime_offset: Option<u32>,
    sl_same_junction_five_prime_offset: Option<u32>,
    sl_five_prime_cluster_offset: Option<u32>,
    sl_five_prime_min_support: Option<usize>,
    same_junction_three_prime_offset: Option<u32>,
    three_prime_cluster_offset: Option<u32>,
    three_prime_min_support: Option<usize>,
) -> ResolvedPlatformOptions {
    let mut options = platform_preset.options();
    if let Some(offset) = junction_correction_offset {
        options.junction_correction.offset = offset;
    }
    if let Some(min_support) = junction_correction_min_support {
        options.junction_correction.min_support = min_support;
    }
    if let Some(offset) = sl_partial_five_prime_offset {
        options.sl_options.partial_five_prime_end_offset = offset;
    }
    if let Some(offset) = sl_same_junction_five_prime_offset {
        options.sl_options.same_junction_five_prime_end_offset = offset;
    }
    if let Some(offset) = sl_five_prime_cluster_offset {
        options.sl_options.five_prime_cluster_offset = offset;
    }
    if let Some(min_support) = sl_five_prime_min_support {
        options.sl_options.min_five_prime_cluster_support = min_support;
    }
    if three_prime_cluster_offset.is_none() {
        options.three_prime_options.three_prime_cluster_offset = options.junction_correction.offset;
    }
    if let Some(offset) = same_junction_three_prime_offset {
        options
            .three_prime_options
            .same_junction_three_prime_end_offset = offset;
    }
    if let Some(offset) = three_prime_cluster_offset {
        options.three_prime_options.three_prime_cluster_offset = offset;
    }
    if let Some(min_support) = three_prime_min_support {
        options.three_prime_options.min_three_prime_cluster_support = min_support;
    }
    options
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum MergeKind {
    SameJunction,
    FivePrimeTruncation,
    SingleExonContained,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum Name2Mode {
    #[default]
    Full,
    Coverage,
    None,
}

impl Name2Mode {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Full => "full",
            Self::Coverage => "coverage",
            Self::None => "none",
        }
    }
}

impl std::fmt::Display for Name2Mode {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.as_str())
    }
}

impl std::str::FromStr for Name2Mode {
    type Err = String;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        if s.eq_ignore_ascii_case("full") {
            return Ok(Self::Full);
        }
        if s.eq_ignore_ascii_case("coverage") {
            return Ok(Self::Coverage);
        }
        if s.eq_ignore_ascii_case("none") {
            return Ok(Self::None);
        }
        Err(format!(
            "invalid name2 mode {s:?}; expected one of: full, coverage, none"
        ))
    }
}

fn track_weight(track: &Track, ref_weight: u32, read_weight: u32) -> u32 {
    match track.source {
        TrackSource::Reference => ref_weight,
        TrackSource::Read => read_weight,
    }
}

fn exon_len(tx: &Transcript) -> u32 {
    tx.exons.iter().map(|exon| exon.len()).sum()
}

fn junction_positions(tx: &Transcript) -> Vec<u32> {
    let mut boundaries: Vec<u32> = Vec::with_capacity(tx.exons.len() * 2);
    for exon in &tx.exons {
        boundaries.push(exon.start.get());
        boundaries.push(exon.end.get());
    }

    match tx.strand {
        Strand::Plus | Strand::Unknown => {}
        Strand::Minus => boundaries.reverse(),
    }

    if boundaries.len() <= 2 {
        return Vec::new();
    }
    boundaries[1..boundaries.len() - 1].to_vec()
}

/// The inner exon boundaries of a transcript in genomic order: the end of the first
/// exon, the start and end of every exon between, and the start of the last. Even
/// positions are where an intron starts, odd ones where it ends.
fn inner_boundaries(tx: &Transcript) -> Vec<u32> {
    let mut boundaries: Vec<u32> = Vec::with_capacity(tx.exons.len() * 2);
    for exon in &tx.exons {
        boundaries.push(exon.start.get());
        boundaries.push(exon.end.get());
    }
    if boundaries.len() <= 2 {
        return Vec::new();
    }
    boundaries[1..boundaries.len() - 1].to_vec()
}

/// Exons for the span `tx_start..tx_end` with the inner boundaries `boundaries`, which
/// must be in genomic order as [`inner_boundaries`] returns them.
///
/// `None` when they do not leave valid exons: a boundary at or outside an end of the
/// span, or two boundaries that meet or cross. The boundaries are not sorted first,
/// because that would pair the ends of two crossing introns into an exon no read has.
fn rebuild_exons_from_boundaries(
    tx_start: Coord,
    tx_end: Coord,
    boundaries: &[u32],
) -> Option<Vec<Interval>> {
    let start = tx_start.get();
    let end = tx_end.get();

    if start >= end
        || boundaries.is_empty()
        || !boundaries.len().is_multiple_of(2)
        || boundaries.windows(2).any(|pair| pair[0] >= pair[1])
        || boundaries
            .iter()
            .any(|boundary| *boundary <= start || *boundary >= end)
    {
        return None;
    }

    let mut exons: Vec<Interval> = Vec::with_capacity(boundaries.len() / 2 + 1);
    exons.push(Interval::new(Coord::new(start), Coord::new(boundaries[0])).ok()?);
    for pair in boundaries[1..boundaries.len() - 1].chunks_exact(2) {
        exons.push(Interval::new(Coord::new(pair[0]), Coord::new(pair[1])).ok()?);
    }
    exons.push(Interval::new(Coord::new(*boundaries.last()?), Coord::new(end)).ok()?);

    exons.iter().all(|exon| !exon.is_empty()).then_some(exons)
}

fn group_consecutive_indices(indices: &[usize]) -> Vec<Vec<usize>> {
    let mut groups: Vec<Vec<usize>> = Vec::new();
    for &idx in indices {
        match groups.last_mut() {
            Some(group) if idx == group.last().copied().unwrap_or(idx).saturating_add(1) => {
                group.push(idx);
            }
            _ => groups.push(vec![idx]),
        }
    }
    groups
}

/// Correct the splice sites of reads that too few reads share.
///
/// Returns the tracks with supported sites and the reads set aside as rare: those with
/// a site that has no supported site within `pos_cutoff`, or whose corrected boundaries
/// would not leave valid exons. See [`crate::cluster::sites`] for the choice of site.
fn flow_junction_correct(
    tracks: Vec<Track>,
    cov_cutoff: u32,
    pos_cutoff: u32,
) -> (Vec<Track>, Vec<Track>) {
    let boundaries_cache: Vec<Vec<u32>> = tracks
        .iter()
        .map(|track| inner_boundaries(&track.tx))
        .collect();

    let mut support = SiteSupport::default();
    for (track, boundaries) in tracks.iter().zip(boundaries_cache.iter()) {
        support.add(boundaries, track_weight(track, 5, 1));
    }
    let corrections = support.corrections(cov_cutoff, pos_cutoff);

    let mut corrected: Vec<Track> = Vec::new();
    let mut rare: Vec<Track> = Vec::new();

    for (idx, mut track) in tracks.into_iter().enumerate() {
        let boundaries = &boundaries_cache[idx];
        // References are anchors supplied by the reference input. Their metadata is biological
        // annotation only, so never correct or discard them based on transcript-type fields.
        if track.is_reference() {
            corrected.push(track);
            continue;
        }

        let Some(corrected_boundaries) = corrections.apply(boundaries) else {
            rare.push(track);
            continue;
        };

        if corrected_boundaries != *boundaries {
            let Some(corrected_exons) = rebuild_exons_from_boundaries(
                track.tx.tx_start,
                track.tx.tx_end,
                &corrected_boundaries,
            ) else {
                rare.push(track);
                continue;
            };
            if track.tx.metadata().transcript_type().is_some() {
                track
                    .tx
                    .metadata_mut()
                    .set_transcript_type("nanopore_read_corrected");
            }
            track.tx.exons = corrected_exons;
        }

        corrected.push(track);
    }

    (corrected, rare)
}

fn ordered_boundary_matches(a: &[u32], b: &[u32], offset: u32) -> Vec<(usize, usize)> {
    crate::matching::ordered_one_to_one_matches_by(a.len(), b.len(), |a_idx, b_idx| {
        let delta = a[a_idx].abs_diff(b[b_idx]);
        (delta <= offset).then_some(u64::from(delta))
    })
}

fn junctions_equal(a: &[u32], b: &[u32], offset: u32) -> bool {
    a.len() == b.len()
        && a.iter()
            .zip(b.iter())
            .all(|(left, right)| left.abs_diff(*right) <= offset)
}

fn compare_ei_by_boundary(a: &[u32], reference: &[u32], offset: u32) -> (Vec<usize>, Vec<usize>) {
    let matches = ordered_boundary_matches(a, reference, offset);
    let mut matched_a = vec![false; a.len()];
    let mut matched_reference = vec![false; reference.len()];
    for (a_idx, reference_idx) in matches {
        matched_a[a_idx] = true;
        matched_reference[reference_idx] = true;
    }

    let missed_order = matched_reference
        .iter()
        .enumerate()
        .filter_map(|(idx, matched)| (!matched).then_some(idx))
        .collect();
    let extra_order = matched_a
        .iter()
        .enumerate()
        .filter_map(|(idx, matched)| (!matched).then_some(idx))
        .collect();

    (missed_order, extra_order)
}

fn is_junction_5primer(missed_order: &[usize]) -> bool {
    if missed_order.is_empty() || missed_order[0] != 0 {
        return false;
    }

    let groups = group_consecutive_indices(missed_order);
    groups.len() == 1
}

fn junction_merge_kind(
    short_junctions: &[u32],
    long_junctions: &[u32],
    same_junction_offset: u32,
    introns: &IntronSupport,
) -> Option<MergeKind> {
    if short_junctions.is_empty() {
        return None;
    }

    if junctions_equal(short_junctions, long_junctions, same_junction_offset) {
        // Junctions within the offset are one junction seen imprecisely, unless enough
        // reads carry the short track's exact intron for it to stand on its own.
        return (!introns.keeps_apart(short_junctions, long_junctions))
            .then_some(MergeKind::SameJunction);
    }

    let (missed_order, extra_order) = compare_ei_by_boundary(short_junctions, long_junctions, 0);
    if missed_order.is_empty() {
        return None;
    }
    (is_junction_5primer(&missed_order) && extra_order.is_empty())
        .then_some(MergeKind::FivePrimeTruncation)
}

/// How far a read without introns may reach past the track it is a fragment of.
///
/// Read ends are not exact. The tolerances reuse the offsets clustering already has
/// for "the same end": [`SlMergeOptions::partial_five_prime_end_offset`] for a 5' end,
/// [`ThreePrimeMergeOptions::same_junction_three_prime_end_offset`] for a 3' end, and
/// the junction correction offset for a splice junction.
///
/// The 3' tolerance is the reach of a [site](ends::end_sites): the spliced reads of an
/// isoform end up to that far from where the isoform ends, and a read without introns
/// that ends among them is a read of the same end. Unique counting lets such a read run
/// as far ([`crate::count::UniqueAssignmentOptions::three_prime_reach`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct FragmentTolerance {
    /// Past the 5' end of a track without introns.
    five_prime: u32,
    /// Past the 3' end of the track.
    three_prime: u32,
    /// Before the last splice junction of a spliced track, into its last intron.
    junction: u32,
}

impl FragmentTolerance {
    fn new(
        sl_options: SlMergeOptions,
        three_prime_options: ThreePrimeMergeOptions,
        same_junction_offset: u32,
    ) -> Self {
        Self {
            five_prime: sl_options.partial_five_prime_end_offset,
            three_prime: three_prime_options.same_junction_three_prime_end_offset,
            junction: same_junction_offset,
        }
    }
}

/// Whether a read without introns is a fragment of `other`.
///
/// The rule is the one trackclusterTU uses for bacterial transcript units, stated in
/// transcript orientation so that both strands behave alike. Most reads are truncated,
/// so the read may stop anywhere inside the other track. At the 3' end the rule is
/// one-sided: the read may end short of the other track's 3' end by any amount, but
/// may run past it only by the 3' tolerance, because a read that runs further ends
/// somewhere else. The 5' end is treated the same way with its own tolerance.
///
/// In a spliced track the read must lie in the 3' terminal exon; its 5' end may reach
/// the junction tolerance into the last intron, where aligners often leave the first
/// bases of a truncated read.
///
/// The caller has matched chromosome and strand. On an unknown strand the ends cannot
/// be told apart, so only an identical span counts.
fn single_exon_is_fragment_of(
    single: &Transcript,
    other: &Transcript,
    other_junctions: &[u32],
    tolerance: FragmentTolerance,
) -> bool {
    let last_junction = other_junctions.last().copied();
    let (start, end) = (single.tx_start.get(), single.tx_end.get());
    let (other_start, other_end) = (other.tx_start.get(), other.tx_end.get());
    match single.strand {
        Strand::Plus => {
            let (five_prime_bound, slack) = last_junction
                .map_or((other_start, tolerance.five_prime), |junction| {
                    (junction, tolerance.junction)
                });
            start.saturating_add(slack) >= five_prime_bound
                && end <= other_end.saturating_add(tolerance.three_prime)
                && end > five_prime_bound
                && start < other_end
        }
        Strand::Minus => {
            let (five_prime_bound, slack) = last_junction
                .map_or((other_end, tolerance.five_prime), |junction| {
                    (junction, tolerance.junction)
                });
            end <= five_prime_bound.saturating_add(slack)
                && start.saturating_add(tolerance.three_prime) >= other_start
                && start < five_prime_bound
                && end > other_start
        }
        Strand::Unknown => last_junction.is_none() && start == other_start && end == other_end,
    }
}

#[cfg(test)]
fn five_prime_end_delta(a: &Transcript, b: &Transcript) -> Option<u32> {
    if a.chrom != b.chrom || a.strand != b.strand {
        return None;
    }

    match a.strand {
        Strand::Plus => Some(a.tx_start.get().abs_diff(b.tx_start.get())),
        Strand::Minus => Some(a.tx_end.get().abs_diff(b.tx_end.get())),
        Strand::Unknown => None,
    }
}

fn five_prime_position(tx: &Transcript) -> Option<u32> {
    match tx.strand {
        Strand::Plus => Some(tx.tx_start.get()),
        Strand::Minus => Some(tx.tx_end.get()),
        Strand::Unknown => None,
    }
}

#[cfg(test)]
fn three_prime_end_delta(a: &Transcript, b: &Transcript) -> Option<u32> {
    if a.chrom != b.chrom || a.strand != b.strand {
        return None;
    }

    match a.strand {
        Strand::Plus => Some(a.tx_end.get().abs_diff(b.tx_end.get())),
        Strand::Minus => Some(a.tx_start.get().abs_diff(b.tx_start.get())),
        Strand::Unknown => None,
    }
}

fn three_prime_position(tx: &Transcript) -> Option<u32> {
    match tx.strand {
        Strand::Plus => Some(tx.tx_end.get()),
        Strand::Minus => Some(tx.tx_start.get()),
        Strand::Unknown => None,
    }
}

fn is_sl_supported_read(track: &Track, sw_score: i64) -> bool {
    track.is_read()
        && crate::cluster::ClusterMode::Clusterj.has_sl_evidence(track.tx.score, sw_score)
}

fn track_read_support(track: &Track) -> usize {
    if track.is_reference() {
        0
    } else {
        track.subreads.len().max(1)
    }
}

/// For every track that `can_lie_at_a_site`, the centre of the site at which it ends.
///
/// The sites of a splice chain are found among the ends of its tracks that `mark_sites`
/// ([`ends::end_sites`]): where most of them end. `position` gives the end in question,
/// 5' when `five_prime` is set. `None` for a track that ends at no site.
fn end_sites_by_splice_chain(
    tracks: &[Track],
    junctions_cache: &[Vec<u32>],
    mark_sites: impl Fn(usize, &Track) -> bool,
    can_lie_at_a_site: impl Fn(usize, &Track) -> bool,
    position: impl Fn(&Transcript) -> Option<u32>,
    five_prime: bool,
    rule: ends::SiteRule,
) -> Vec<Option<u32>> {
    #[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
    struct ChainKey<'a> {
        chrom: &'a str,
        strand: Strand,
        junctions: &'a [u32],
    }
    let key_of = |idx: usize| ChainKey {
        chrom: tracks[idx].tx.chrom.as_str(),
        strand: tracks[idx].tx.strand,
        junctions: junctions_cache[idx].as_slice(),
    };

    let mut reads_at: HashMap<ChainKey<'_>, BTreeMap<u32, usize>> = HashMap::new();
    for (idx, track) in tracks.iter().enumerate() {
        if !mark_sites(idx, track) {
            continue;
        }
        if let Some(position) = position(&track.tx) {
            *reads_at
                .entry(key_of(idx))
                .or_default()
                .entry(position)
                .or_default() += track_read_support(track);
        }
    }
    let sites: HashMap<ChainKey<'_>, ends::EndSites> = reads_at
        .iter()
        .map(|(&key, reads_at)| (key, ends::end_sites(reads_at, key.strand, five_prime, rule)))
        .collect();

    tracks
        .iter()
        .enumerate()
        .map(|(idx, track)| {
            if !can_lie_at_a_site(idx, track) {
                return None;
            }
            sites.get(&key_of(idx))?.at(position(&track.tx)?)
        })
        .collect()
}

/// For every spliced read track, the reads with its splice chain that start within
/// `cluster_offset` of it, itself included, and the median of where they start. SL
/// evidence plays no part.
///
/// This is what tells a start from a break: reads of one transcript start pile up
/// within a few bases, while truncated reads stop anywhere.
fn build_five_prime_start_support(
    tracks: &[Track],
    junctions_cache: &[Vec<u32>],
    cluster_offset: u32,
) -> Vec<Option<StartCluster>> {
    #[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
    struct StartEntry {
        five_prime_pos: u32,
        idx: usize,
        read_support: usize,
    }

    #[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
    struct StartKey<'a> {
        chrom: &'a str,
        strand: Strand,
        junctions: &'a [u32],
    }

    let mut support = vec![None; tracks.len()];
    let mut groups: HashMap<StartKey<'_>, Vec<StartEntry>> = HashMap::new();
    for (idx, track) in tracks.iter().enumerate() {
        if !track.is_read() || junctions_cache[idx].is_empty() {
            continue;
        }
        let Some(five_prime_pos) = five_prime_position(&track.tx) else {
            continue;
        };
        groups
            .entry(StartKey {
                chrom: track.tx.chrom.as_str(),
                strand: track.tx.strand,
                junctions: junctions_cache[idx].as_slice(),
            })
            .or_default()
            .push(StartEntry {
                five_prime_pos,
                idx,
                read_support: track_read_support(track),
            });
    }

    for (key, entries) in &mut groups {
        entries.sort_unstable();
        // `reads_through[k]` reads start at or before the k-th position.
        let reads_through: Vec<usize> = entries
            .iter()
            .scan(0usize, |total, entry| {
                *total += entry.read_support;
                Some(*total)
            })
            .collect();
        let reads_before = |k: usize| if k == 0 { 0 } else { reads_through[k - 1] };
        let (mut left, mut right) = (0usize, 0usize);
        for &StartEntry {
            five_prime_pos: position,
            idx,
            ..
        } in entries.iter()
        {
            while entries[left].five_prime_pos.saturating_add(cluster_offset) < position {
                left += 1;
            }
            while right < entries.len()
                && entries[right].five_prime_pos <= position.saturating_add(cluster_offset)
            {
                right += 1;
            }
            let reads = reads_before(right) - reads_before(left);
            // The middle read in genomic order; of two middle ones the lower on the
            // plus strand and the higher on the minus strand, which is the earlier one
            // in transcript direction on both.
            let middle = match key.strand {
                Strand::Minus => reads / 2 + 1,
                Strand::Plus | Strand::Unknown => reads.div_ceil(2),
            };
            let center = left
                + reads_through[left..right]
                    .partition_point(|&through| through - reads_before(left) < middle);
            support[idx] = Some(StartCluster {
                reads,
                center: entries[center].five_prime_pos,
            });
        }
    }
    support
}

/// Whether the SL 5' site of `short` keeps it from being merged into `long`.
///
/// The site is where most of the reads with SL evidence and the splice chain of `short`
/// start. It is compared with where `long` starts: at the SL site of its own splice
/// chain when it starts at one, otherwise at its own 5' end, which for a reference is
/// the annotated one.
fn sl_protected_from_merge(
    short: &Track,
    long: &Track,
    kind: MergeKind,
    sl_options: SlMergeOptions,
) -> bool {
    let Some(bounds) = short.terminal_support.protected_five_prime else {
        return false;
    };

    let offset = match kind {
        MergeKind::SameJunction => sl_options.same_junction_five_prime_end_offset,
        MergeKind::FivePrimeTruncation | MergeKind::SingleExonContained => {
            sl_options.partial_five_prime_end_offset
        }
    };

    let long_start = long
        .terminal_support
        .five_prime_site
        .or_else(|| five_prime_position(&long.tx));
    !terminal_bounds_match(bounds, long_start, offset)
}

/// Whether the 3' site of `short` keeps it from being merged into `long`, which has its
/// splice junctions.
///
/// The site is where most of the reads with the splice chain of `short` that end around
/// it end. A reference takes in the reads of a site whose centre is within the offset
/// of its annotated 3' end. A read takes in the reads of the site at which it ends
/// itself, and none when it ends at no site: one read does not say where an isoform
/// ends.
fn three_prime_protected_from_merge(
    short: &Track,
    long: &Track,
    kind: MergeKind,
    three_prime_options: ThreePrimeMergeOptions,
) -> bool {
    if kind != MergeKind::SameJunction || short.is_reference() {
        return false;
    }
    let Some(bounds) = short.terminal_support.protected_three_prime else {
        return false;
    };

    let long_end = if long.is_reference() {
        three_prime_position(&long.tx)
    } else {
        long.terminal_support.three_prime_site
    };
    !terminal_bounds_match(
        bounds,
        long_end,
        three_prime_options.same_junction_three_prime_end_offset,
    )
}

fn freeze_terminal_cluster_support(
    tracks: &mut [Track],
    sw_score: i64,
    sl_options: SlMergeOptions,
    three_prime_options: ThreePrimeMergeOptions,
) {
    let junctions = tracks
        .iter()
        .map(|track| junction_positions(&track.tx))
        .collect::<Vec<_>>();
    // Reads with SL evidence say where the SL sites are. A read without it can start at
    // one of them, but only SL evidence keeps a read from being merged elsewhere.
    let five_prime_sites = end_sites_by_splice_chain(
        tracks,
        &junctions,
        |_, track| is_sl_supported_read(track, sw_score),
        |_, track| track.is_read(),
        five_prime_position,
        true,
        ends::SiteRule {
            cluster_offset: sl_options.five_prime_cluster_offset,
            min_support: sl_options.min_five_prime_cluster_support,
            site_offset: sl_options.same_junction_five_prime_end_offset,
        },
    );
    let spliced_read = |idx: usize, track: &Track| track.is_read() && !junctions[idx].is_empty();
    let three_prime_sites = end_sites_by_splice_chain(
        tracks,
        &junctions,
        spliced_read,
        spliced_read,
        three_prime_position,
        false,
        ends::SiteRule {
            cluster_offset: three_prime_options.three_prime_cluster_offset,
            min_support: three_prime_options.min_three_prime_cluster_support,
            site_offset: three_prime_options.same_junction_three_prime_end_offset,
        },
    );
    let five_prime_start =
        build_five_prime_start_support(tracks, &junctions, sl_options.five_prime_cluster_offset);
    for (((track, five_prime_site), three_prime_site), five_prime_start) in tracks
        .iter_mut()
        .zip(five_prime_sites)
        .zip(three_prime_sites)
        .zip(five_prime_start)
    {
        let sl_evidence = is_sl_supported_read(track, sw_score);
        track.terminal_support = TerminalClusterSupport {
            #[cfg(feature = "protect-supported-subchains")]
            supported_suffix: false,
            three_prime_site,
            five_prime_site,
            protected_five_prime: five_prime_site
                .filter(|_| sl_evidence)
                .map(|centre| (centre, centre)),
            protected_three_prime: three_prime_site.map(|centre| (centre, centre)),
            five_prime_start,
            alternative_start: None,
        };
    }
}

/// Where the exon of `long` begins in which a 5'-truncated copy with `short_junctions`
/// starts: the splice boundary of `long` just before the copy's first junction, in
/// transcript order.
///
/// `None` unless the junctions of `short` are those of `long` from an exon end on.
fn container_exon_start(short_junctions: &[u32], long_junctions: &[u32]) -> Option<u32> {
    let before = long_junctions.len().checked_sub(short_junctions.len())?;
    // Boundaries alternate exon end, exon start. A truncated copy begins inside an
    // exon, so `long` has a whole number of introns before the copy's first exon end.
    if before == 0 || before % 2 != 0 || long_junctions[before..] != *short_junctions {
        return None;
    }
    Some(long_junctions[before - 1])
}

/// The part of the 5' positions `bounds` that lies more than `tolerance` bases before
/// `exon_start` in transcript direction, where the transcript of that exon has an
/// intron or an earlier exon.
fn positions_before_exon(
    bounds: (u32, u32),
    exon_start: u32,
    strand: Strand,
    tolerance: u32,
) -> Option<(u32, u32)> {
    match strand {
        Strand::Plus => {
            let last_before = exon_start.checked_sub(tolerance)?.checked_sub(1)?;
            (bounds.0 <= last_before).then(|| (bounds.0, bounds.1.min(last_before)))
        }
        Strand::Minus => {
            let first_before = exon_start.checked_add(tolerance)?.checked_add(1)?;
            (bounds.1 >= first_before).then(|| (bounds.0.max(first_before), bounds.1))
        }
        Strand::Unknown => None,
    }
}

/// The supported starts of `short` that keep it apart from `long`, of which its splice
/// chain is the 3' part.
///
/// A read is a 5'-truncated copy of a longer track only when it starts inside the exon
/// of that track which holds its first splice junction. The first bases of a truncated
/// read are often left in the intron before that exon, so a start up to `tolerance`
/// bases before the exon still counts as inside. A read that starts further out starts
/// where the longer track has an intron, or runs through that intron into the exon
/// before it. One such read may be an unspliced or broken molecule, and it is merged
/// as before. When at least `min_support` reads with the same splice chain start
/// within the 5' cluster offset of one another there, they show a start of their own,
/// or a retained intron, and the track is not merged into the longer one.
///
/// Where the reads start is judged by the middle of their pile, not by the track's own
/// start: a read at the edge of a pile that lies inside the exon is not a start
/// outside it.
///
/// Returns the bounds of those starts: the middle of the track's own pile when it has
/// the support, and the starts the track took over from tracks with its splice chain.
fn alternative_start_against(
    short: &Track,
    short_junctions: &[u32],
    long_junctions: &[u32],
    min_support: usize,
    tolerance: u32,
) -> Option<(u32, u32)> {
    let exon_start = container_exon_start(short_junctions, long_junctions)?;
    let strand = short.tx.strand;
    let mut found = None;
    if let Some(cluster) = short
        .terminal_support
        .five_prime_start
        .filter(|cluster| cluster.reads >= min_support)
    {
        extend_terminal_bounds(
            &mut found,
            positions_before_exon(
                (cluster.center, cluster.center),
                exon_start,
                strand,
                tolerance,
            ),
        );
    }
    if let Some(bounds) = short.terminal_support.alternative_start {
        extend_terminal_bounds(
            &mut found,
            positions_before_exon(bounds, exon_start, strand, tolerance),
        );
    }
    found
}

fn single_exon_merge_kind(
    single: &Transcript,
    other: &Transcript,
    other_junctions: &[u32],
    tolerance: FragmentTolerance,
) -> Option<MergeKind> {
    single_exon_is_fragment_of(single, other, other_junctions, tolerance)
        .then_some(MergeKind::SingleExonContained)
}

/// Order of tracks without introns as containers of one another: `Greater` is the
/// better container.
///
/// The longer track wins. With tolerances at both ends, two tracks of the same length
/// can each be a fragment of the other; then the one reaching further 3' wins, which
/// is the same read on either strand, and the remaining keys only make the order total.
fn single_exon_container_order(left: &Track, right: &Track) -> std::cmp::Ordering {
    let span = |track: &Track| track.tx.tx_end.get() - track.tx.tx_start.get();
    span(left)
        .cmp(&span(right))
        .then(reaches_further_three_prime(left, right))
        .then_with(|| preferred_read_order(left, right))
}

/// `Greater` when `left` ends further 3' than `right`, whichever strand they are on.
fn reaches_further_three_prime(left: &Track, right: &Track) -> std::cmp::Ordering {
    match left.tx.strand {
        Strand::Plus => left.tx.tx_end.cmp(&right.tx.tx_end),
        Strand::Minus => right.tx.tx_start.cmp(&left.tx.tx_start),
        Strand::Unknown => std::cmp::Ordering::Equal,
    }
}

/// Order of two tracks with the same splice junctions as containers of one another:
/// `Greater` is the better container.
///
/// A track that ends at a 3' site wins over one that ends at none, whatever their
/// lengths: where enough reads end together, one longer read whose end no other read
/// shares does not show another isoform. Of two that end at a site, or two that end at
/// none, the track with more exon bases wins; of two with as many, the one reaching
/// further 3', which is the same read on either strand; the remaining keys only make
/// the order total.
fn same_junction_container_order(
    left: &Track,
    right: &Track,
    left_exon_len: u32,
    right_exon_len: u32,
) -> std::cmp::Ordering {
    let ends_at_a_site = |track: &Track| track.terminal_support.three_prime_site.is_some();
    ends_at_a_site(left)
        .cmp(&ends_at_a_site(right))
        .then(left_exon_len.cmp(&right_exon_len))
        .then(reaches_further_three_prime(left, right))
        .then_with(|| preferred_read_order(left, right))
}

fn target_is_preferred_container(
    source_idx: usize,
    target_idx: usize,
    kind: MergeKind,
    source_exon_len: u32,
    target_exon_len: u32,
    target_is_spliced: bool,
    tracks: &[Track],
) -> bool {
    if tracks[source_idx].is_reference() {
        return false;
    }
    if tracks[target_idx].is_reference() {
        return true;
    }

    match kind {
        MergeKind::SameJunction => same_junction_container_order(
            &tracks[target_idx],
            &tracks[source_idx],
            target_exon_len,
            source_exon_len,
        )
        .is_gt(),
        MergeKind::FivePrimeTruncation => true,
        MergeKind::SingleExonContained => {
            target_is_spliced
                || single_exon_container_order(&tracks[target_idx], &tracks[source_idx]).is_gt()
        }
    }
}

// A total order over output-relevant metadata; input position is not evidence, and
// neither is the strand. Two reads whose junctions lie within the offset of each other
// can have as many exon bases and the same 3' end, and then this order names the one
// that is kept, junctions and all. While it went by genomic start, a locus and its
// mirror image kept different reads.
fn preferred_read_order(left: &Track, right: &Track) -> std::cmp::Ordering {
    left.terminal_support
        .protected_five_prime
        .is_some()
        .cmp(&right.terminal_support.protected_five_prime.is_some())
        .then_with(|| left.tx.score.cmp(&right.tx.score))
        .then_with(|| span_order_along_transcript(left, right))
        .then_with(|| crate::identity::transcript_order(&left.tx, &right.tx))
        .then_with(|| left.tx.thick_start.cmp(&right.tx.thick_start))
        .then_with(|| left.tx.thick_end.cmp(&right.tx.thick_end))
        .then_with(|| left.tx.item_rgb.cmp(&right.tx.item_rgb))
        .then_with(|| left.tx.extra_fields.cmp(&right.tx.extra_fields))
}

/// `Greater` when `left` starts further 3' than `right`, then when it ends further 3':
/// the genomic order of two plus-strand spans, read along the transcript on either
/// strand. An unknown strand is ordered like the plus strand.
fn span_order_along_transcript(left: &Track, right: &Track) -> std::cmp::Ordering {
    let (left, right) = (&left.tx, &right.tx);
    match left.strand {
        Strand::Plus | Strand::Unknown => left
            .tx_start
            .cmp(&right.tx_start)
            .then(left.tx_end.cmp(&right.tx_end)),
        Strand::Minus => right
            .tx_end
            .cmp(&left.tx_end)
            .then(right.tx_start.cmp(&left.tx_start)),
    }
}

struct MergeContext<'a> {
    tracks: &'a [Track],
    junctions_cache: &'a [Vec<u32>],
    exon_lens: &'a [u32],
    sl_options: SlMergeOptions,
    three_prime_options: ThreePrimeMergeOptions,
    same_junction_offset: u32,
    introns: &'a IntronSupport,
}

impl MergeContext<'_> {
    fn fragment_tolerance(&self) -> FragmentTolerance {
        FragmentTolerance::new(
            self.sl_options,
            self.three_prime_options,
            self.same_junction_offset,
        )
    }

    /// The supported starts that keep `source_idx` from being merged into `target_idx`
    /// as its 5'-truncated copy ([`alternative_start_against`]).
    ///
    /// A start needs the reads a splice site needs to stand on its own, and counts as
    /// inside an exon up to the junction tolerance before it.
    fn alternative_start_against(
        &self,
        source_idx: usize,
        target_idx: usize,
    ) -> Option<(u32, u32)> {
        alternative_start_against(
            &self.tracks[source_idx],
            &self.junctions_cache[source_idx],
            &self.junctions_cache[target_idx],
            self.introns.independent_support() as usize,
            self.fragment_tolerance().junction,
        )
    }

    /// The starts for which `source_idx` is kept apart from any of `targets`.
    fn alternative_start_among(
        &self,
        source_idx: usize,
        targets: impl IntoIterator<Item = usize>,
    ) -> Option<(u32, u32)> {
        let mut found = None;
        for target_idx in targets {
            if target_idx != source_idx {
                extend_terminal_bounds(
                    &mut found,
                    self.alternative_start_against(source_idx, target_idx),
                );
            }
        }
        found
    }

    fn should_merge_into(&self, source_idx: usize, target_idx: usize) -> bool {
        if source_idx == target_idx {
            return false;
        }

        let source_junctions = &self.junctions_cache[source_idx];
        let kind = if source_junctions.is_empty() {
            let target_junctions = &self.junctions_cache[target_idx];
            let Some(kind) = single_exon_merge_kind(
                &self.tracks[source_idx].tx,
                &self.tracks[target_idx].tx,
                target_junctions,
                self.fragment_tolerance(),
            ) else {
                return false;
            };
            kind
        } else {
            let Some(kind) = junction_merge_kind(
                source_junctions,
                &self.junctions_cache[target_idx],
                self.same_junction_offset,
                self.introns,
            ) else {
                return false;
            };
            kind
        };

        #[cfg(feature = "protect-supported-subchains")]
        if kind == MergeKind::FivePrimeTruncation
            && self.tracks[source_idx].terminal_support.supported_suffix
            && self.tracks[target_idx].is_read()
        {
            return false;
        }

        if kind == MergeKind::FivePrimeTruncation
            && self
                .alternative_start_against(source_idx, target_idx)
                .is_some()
        {
            return false;
        }

        target_is_preferred_container(
            source_idx,
            target_idx,
            kind,
            self.exon_lens[source_idx],
            self.exon_lens[target_idx],
            !self.junctions_cache[target_idx].is_empty(),
            self.tracks,
        ) && !sl_protected_from_merge(
            &self.tracks[source_idx],
            &self.tracks[target_idx],
            kind,
            self.sl_options,
        ) && !three_prime_protected_from_merge(
            &self.tracks[source_idx],
            &self.tracks[target_idx],
            kind,
            self.three_prime_options,
        )
    }
}

fn get_two_mut<T>(slice: &mut [T], i: usize, j: usize) -> (&mut T, &mut T) {
    assert!(i != j, "indices must be distinct");
    if i < j {
        let (left, right) = slice.split_at_mut(j);
        (&mut left[i], &mut right[0])
    } else {
        let (left, right) = slice.split_at_mut(i);
        (&mut right[0], &mut left[j])
    }
}

fn build_junction_suffix_index<'a>(
    junctions_cache: &'a [Vec<u32>],
    target_eligible: &[bool],
) -> HashMap<&'a [u32], Vec<usize>> {
    let total_suffixes = junctions_cache
        .iter()
        .zip(target_eligible.iter().copied())
        .filter(|(_, eligible)| *eligible)
        .map(|(junctions, _)| junctions.len())
        .sum();
    let mut suffix_index: HashMap<&'a [u32], Vec<usize>> = HashMap::with_capacity(total_suffixes);

    for (idx, junctions) in junctions_cache.iter().enumerate() {
        if !target_eligible[idx] {
            continue;
        }
        for start in 0..junctions.len() {
            suffix_index
                .entry(&junctions[start..])
                .or_default()
                .push(idx);
        }
    }

    suffix_index
}

fn build_junction_length_index(
    junctions_cache: &[Vec<u32>],
    target_eligible: &[bool],
) -> HashMap<usize, Vec<(u32, u32, usize)>> {
    let mut length_index: HashMap<usize, Vec<(u32, u32, usize)>> = HashMap::new();
    for (idx, junctions) in junctions_cache.iter().enumerate() {
        if !target_eligible[idx] || junctions.is_empty() {
            continue;
        }
        let first = junctions[0];
        let last = *junctions.last().expect("non-empty junctions");
        length_index
            .entry(junctions.len())
            .or_default()
            .push((first, last, idx));
    }
    for bucket in length_index.values_mut() {
        bucket.sort_unstable_by_key(|(first, last, idx)| (*first, *last, *idx));
    }
    length_index
}

fn same_length_window_candidates(
    length_index: &HashMap<usize, Vec<(u32, u32, usize)>>,
    junctions: &[u32],
    offset: u32,
) -> Vec<usize> {
    if offset == 0 || junctions.is_empty() {
        return Vec::new();
    }
    let Some(bucket) = length_index.get(&junctions.len()) else {
        return Vec::new();
    };
    let first = junctions[0];
    let last = *junctions.last().expect("non-empty junctions");
    let lo = first.saturating_sub(offset);
    let hi = first.saturating_add(offset);
    let start = bucket.partition_point(|(value, _, _)| *value < lo);
    let mut out = Vec::new();
    for &(value, other_last, idx) in &bucket[start..] {
        if value > hi {
            break;
        }
        if last.abs_diff(other_last) <= offset {
            out.push(idx);
        }
    }
    out
}

/// Finds, for a read without introns, the tracks it could be a fragment of.
struct SingleExonTargetIndex {
    /// Tracks without introns as (start, end), ordered by start.
    single_by_start: Vec<(u32, u32, usize)>,
    /// Spliced plus-strand tracks as (last junction, 3' end), ordered by last junction.
    spliced_plus: Vec<(u32, u32, usize)>,
    /// Spliced minus-strand tracks as (3' end, last junction), ordered by 3' end.
    spliced_minus: Vec<(u32, u32, usize)>,
}

impl SingleExonTargetIndex {
    fn new(tracks: &[Track], junctions_cache: &[Vec<u32>], target_eligible: &[bool]) -> Self {
        let mut single_by_start = Vec::new();
        let mut spliced_plus = Vec::new();
        let mut spliced_minus = Vec::new();

        for (idx, track) in tracks.iter().enumerate() {
            if !target_eligible[idx] {
                continue;
            }
            let start = track.tx.tx_start.get();
            let end = track.tx.tx_end.get();
            match (junctions_cache[idx].last(), track.tx.strand) {
                (None, _) => single_by_start.push((start, end, idx)),
                (Some(&last_junction), Strand::Plus) => {
                    spliced_plus.push((last_junction, end, idx))
                }
                (Some(&last_junction), Strand::Minus) => {
                    spliced_minus.push((start, last_junction, idx));
                }
                (Some(_), Strand::Unknown) => {}
            }
        }

        single_by_start.sort_unstable();
        spliced_plus.sort_unstable();
        spliced_minus.sort_unstable();

        Self {
            single_by_start,
            spliced_plus,
            spliced_minus,
        }
    }

    /// Every track `source` could be a fragment of under `tolerance`. This is a
    /// superset by position only; the caller confirms each candidate.
    fn candidates(
        &self,
        source_idx: usize,
        source: &Transcript,
        tolerance: FragmentTolerance,
    ) -> Vec<usize> {
        let start = source.tx_start.get();
        let end = source.tx_end.get();
        // Slack at the left and right genomic ends of a track without introns.
        let (left, right) = match source.strand {
            Strand::Plus => (tolerance.five_prime, tolerance.three_prime),
            Strand::Minus => (tolerance.three_prime, tolerance.five_prime),
            Strand::Unknown => (0, 0),
        };
        let mut out = Vec::new();

        let prefix = self
            .single_by_start
            .partition_point(|(other_start, _, _)| *other_start <= start.saturating_add(left));
        for &(_, other_end, idx) in &self.single_by_start[..prefix] {
            if idx != source_idx && end <= other_end.saturating_add(right) {
                out.push(idx);
            }
        }

        match source.strand {
            Strand::Plus => {
                let prefix = self.spliced_plus.partition_point(|(last_junction, _, _)| {
                    *last_junction <= start.saturating_add(tolerance.junction)
                });
                for &(_, tx_end, idx) in &self.spliced_plus[..prefix] {
                    if end <= tx_end.saturating_add(tolerance.three_prime) {
                        out.push(idx);
                    }
                }
            }
            Strand::Minus => {
                let prefix = self.spliced_minus.partition_point(|(tx_start, _, _)| {
                    *tx_start <= start.saturating_add(tolerance.three_prime)
                });
                for &(_, last_junction, idx) in &self.spliced_minus[..prefix] {
                    if end <= last_junction.saturating_add(tolerance.junction) {
                        out.push(idx);
                    }
                }
            }
            Strand::Unknown => {}
        }

        out
    }
}

/// The order in which tracks are examined as the source of a merge: every track after
/// the tracks that could take it in.
///
/// A merge goes from a 5'-truncated splice chain to a longer one, between two tracks
/// with the same junctions to the better container
/// ([`same_junction_container_order`]), and from a track without introns to a spliced
/// one or to a better container ([`single_exon_container_order`]). So tracks with more
/// splice junctions come first; among those with as many, the ones that end at a 3'
/// site, then the ones with more exon bases; and tracks without introns last. With
/// the best containers first, a track meets only tracks whose fate is settled: it
/// merges into reference isoforms and into the tracks that were kept, never into one
/// that was itself merged away, and it has taken in nothing yet. A read without
/// introns therefore joins an isoform only when it is a fragment of that isoform
/// itself. Every decision rests on the sites at which the two tracks end themselves,
/// found before any merging.
///
/// The order must not follow genomic position. When it did, a read could take in reads
/// whose supported 3' end lies beyond the reach of a reference isoform before it was
/// examined itself, and was then kept from that isoform by the ends it carried. Which
/// read came first depended on the strand: the same reads gave the annotated isoform
/// all of them on one strand and none on the other, and a different catalog for every
/// batch size.
fn merge_source_order(
    tracks: &[Track],
    junctions_cache: &[Vec<u32>],
    exon_lens: &[u32],
) -> Vec<usize> {
    let (mut order, mut without_introns): (Vec<usize>, Vec<usize>) =
        (0..tracks.len()).partition(|&idx| !junctions_cache[idx].is_empty());
    order.sort_by(|&a, &b| {
        junctions_cache[b]
            .len()
            .cmp(&junctions_cache[a].len())
            .then_with(|| {
                same_junction_container_order(&tracks[b], &tracks[a], exon_lens[b], exon_lens[a])
            })
            .then(a.cmp(&b))
    });
    without_introns
        .sort_by(|&a, &b| single_exon_container_order(&tracks[b], &tracks[a]).then(a.cmp(&b)));
    order.extend(without_introns);
    order
}

/// `tracks` in the order in which they are examined as sources ([`merge_source_order`]).
fn in_merge_order(tracks: Vec<Track>) -> Vec<Track> {
    let junctions: Vec<Vec<u32>> = tracks
        .iter()
        .map(|track| junction_positions(&track.tx))
        .collect();
    let exon_lens: Vec<u32> = tracks.iter().map(|track| exon_len(&track.tx)).collect();
    let order = merge_source_order(&tracks, &junctions, &exon_lens);
    let mut slots: Vec<Option<Track>> = tracks.into_iter().map(Some).collect();
    order
        .into_iter()
        .map(|idx| slots[idx].take().expect("an order names every track once"))
        .collect()
}

fn build_exact_duplicate_representatives<'a>(
    tracks: &'a [Track],
    junctions_cache: &'a [Vec<u32>],
    is_fixed: &[bool],
) -> Vec<Option<usize>> {
    #[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
    struct ExactDuplicateKey<'a> {
        gene: &'a str,
        chrom: &'a str,
        strand: Strand,
        tx_start: u32,
        tx_end: u32,
        junctions: &'a [u32],
    }

    let mut groups: HashMap<ExactDuplicateKey<'_>, Vec<usize>> = HashMap::new();
    for (idx, track) in tracks.iter().enumerate() {
        if is_fixed[idx] {
            continue;
        }

        groups
            .entry(ExactDuplicateKey {
                gene: crate::identity::gene_id(&track.tx),
                chrom: track.tx.chrom.as_str(),
                strand: track.tx.strand,
                tx_start: track.tx.tx_start.get(),
                tx_end: track.tx.tx_end.get(),
                junctions: junctions_cache[idx].as_slice(),
            })
            .or_default()
            .push(idx);
    }

    let mut representatives = vec![None; tracks.len()];
    for group in groups.values() {
        if group.len() <= 1 {
            continue;
        }

        let representative = *group
            .iter()
            .max_by(|&&a, &&b| preferred_read_order(&tracks[a], &tracks[b]))
            .expect("non-empty group");
        for &idx in group {
            if idx != representative {
                representatives[idx] = Some(representative);
            }
        }
    }

    representatives
}

// Freeze support before calling this: ordinary duplicate members must never
// be counted as SL observations merely because their representative is SL.
fn coalesce_exact_duplicate_reads(
    tracks: &mut [Track],
    junctions: &[Vec<u32>],
    is_fixed: &[bool],
) -> Vec<bool> {
    let representatives = build_exact_duplicate_representatives(tracks, junctions, is_fixed);
    for (source, target) in representatives.iter().enumerate() {
        if let Some(target) = target {
            let (source, target) = get_two_mut(tracks, source, *target);
            target.absorb(source);
        }
    }
    representatives.iter().map(Option::is_some).collect()
}

#[cfg(test)]
fn junction_simple_merge(tracks: &mut [Track], sw_score: i64) -> Vec<usize> {
    junction_simple_merge_with_options(
        tracks,
        sw_score,
        SlMergeOptions::default(),
        ThreePrimeMergeOptions::default(),
        0,
    )
}

/// Merge `tracks` as one whole locus, with terminal and intron support taken from them
/// and the default minimum support.
#[cfg(test)]
fn junction_simple_merge_with_options(
    tracks: &mut [Track],
    sw_score: i64,
    sl_options: SlMergeOptions,
    three_prime_options: ThreePrimeMergeOptions,
    same_junction_offset: u32,
) -> Vec<usize> {
    freeze_terminal_cluster_support(tracks, sw_score, sl_options, three_prime_options);
    let introns = intron_support(tracks, DEFAULT_JUNCTION_CORRECTION_MIN_SUPPORT);
    junction_simple_merge_with_frozen_support(
        tracks,
        sl_options,
        three_prime_options,
        same_junction_offset,
        &introns,
    )
}

/// Read support of every exact intron among `tracks`, weighted as in junction
/// correction: one per read track, five per reference.
fn intron_support(tracks: &[Track], min_support: u32) -> IntronSupport {
    let mut introns = IntronSupport::new(min_support);
    for track in tracks {
        introns.add(
            &junction_positions(&track.tx),
            track_weight(track, 5, 1),
            track.is_reference(),
        );
    }
    introns
}

/// Rewrite each weak intron of a read to the better-supported nearby intron it is a
/// misplaced copy of (see [`crate::cluster::introns`]), and return the intron support
/// of the corrected tracks for merging.
///
/// Runs after [`flow_junction_correct`], which works on single splice sites. A read is
/// left as it is when the rewritten introns would not leave valid exons.
fn correct_weak_introns(
    tracks: &mut [Track],
    correction: JunctionCorrectionOptions,
    original_introns: impl Fn(&Track) -> Vec<Interval>,
) -> IntronSupport {
    // A locus lies on one strand (see `split_tracks_into_loci`).
    let strand = tracks
        .first()
        .map_or(Strand::Unknown, |track| track.tx.strand);
    let support = intron_support(tracks, correction.min_support);
    let corrections = support.correction_candidates(correction.offset, strand);
    if corrections.is_empty() {
        return support;
    }

    for track in tracks.iter_mut().filter(|track| track.is_read()) {
        let mut corrected: Vec<_> = track
            .tx
            .intron_intervals()
            .map(|i| (i.start.get(), i.end.get()))
            .collect();
        if !corrected.iter().any(|i| corrections.contains_key(i)) {
            continue;
        }
        let mut changed = false;
        for (intron, original) in corrected.iter_mut().zip(original_introns(track)) {
            if let Some(target) = corrections.get(intron).and_then(|targets| {
                targets.iter().find(|&&(start, end)| {
                    start.abs_diff(original.start.get()) <= correction.offset
                        && end.abs_diff(original.end.get()) <= correction.offset
                })
            }) {
                *intron = *target;
                changed = true;
            }
        }
        if !changed {
            continue;
        }
        // Each intron must still end before the next begins: sorting the boundaries
        // alone would pair the ends of two crossing introns into a wrong exon.
        if corrected.windows(2).any(|pair| pair[0].1 >= pair[1].0) {
            continue;
        }
        let boundaries: Vec<u32> = corrected
            .iter()
            .flat_map(|intron| [intron.0, intron.1])
            .collect();
        let Some(exons) =
            rebuild_exons_from_boundaries(track.tx.tx_start, track.tx.tx_end, &boundaries)
        else {
            continue;
        };
        if track.tx.metadata().transcript_type().is_some() {
            track
                .tx
                .metadata_mut()
                .set_transcript_type("nanopore_read_corrected");
        }
        track.tx.exons = exons;
    }
    intron_support(tracks, correction.min_support)
}

// Every batch, including the final merge, must use support from the complete
// corrected locus. Track copies retain it; merging memberships never updates it.
fn junction_simple_merge_with_frozen_support(
    tracks: &mut [Track],
    sl_options: SlMergeOptions,
    three_prime_options: ThreePrimeMergeOptions,
    same_junction_offset: u32,
    introns: &IntronSupport,
) -> Vec<usize> {
    let junctions_cache: Vec<Vec<u32>> = tracks
        .iter()
        .map(|track| junction_positions(&track.tx))
        .collect();
    let exon_lens: Vec<u32> = tracks.iter().map(|track| exon_len(&track.tx)).collect();
    let is_fixed: Vec<bool> = tracks.iter().map(Track::is_fixed).collect();
    let mut dropped = coalesce_exact_duplicate_reads(tracks, &junctions_cache, &is_fixed);
    let target_eligible: Vec<bool> = dropped.iter().map(|dropped| !dropped).collect();

    let suffix_index = build_junction_suffix_index(&junctions_cache, &target_eligible);
    let length_index = build_junction_length_index(&junctions_cache, &target_eligible);
    let single_exon_index = SingleExonTargetIndex::new(tracks, &junctions_cache, &target_eligible);
    // Decisions use frozen support and live coordinate bounds, not membership
    // sizes. Record incoming edges instead of copying large read sets through
    // every intermediate target. Dropped sources cannot receive later edges.
    // ponytail: O(E) edge storage per batch; compress ancestry only if dense
    // unbatched loci make this measured memory cost a bottleneck.
    let mut membership_sources = vec![Vec::new(); tracks.len()];
    let fragment_tolerance =
        FragmentTolerance::new(sl_options, three_prime_options, same_junction_offset);

    for i in merge_source_order(tracks, &junctions_cache, &exon_lens) {
        // A fixed track is merged into nothing: a reference, or an isoform whose ends
        // are final.
        if dropped[i] || is_fixed[i] {
            continue;
        }

        let junctions_i = &junctions_cache[i];
        if junctions_i.is_empty() {
            for j in single_exon_index.candidates(i, &tracks[i].tx, fragment_tolerance) {
                if dropped[j] && !is_fixed[j] {
                    continue;
                }

                let should_merge = {
                    let ctx = MergeContext {
                        tracks,
                        junctions_cache: &junctions_cache,
                        exon_lens: &exon_lens,
                        sl_options,
                        three_prime_options,
                        same_junction_offset,
                        introns,
                    };
                    ctx.should_merge_into(i, j)
                };

                if should_merge {
                    dropped[i] = true;
                    let (short, long) = get_two_mut(tracks, i, j);
                    long.absorb_terminal_evidence(short);
                    membership_sources[j].push(i);
                }
            }
            continue;
        }

        let exact_candidates = suffix_index.get(junctions_i.as_slice());
        let same_length_candidates =
            same_length_window_candidates(&length_index, junctions_i, same_junction_offset);
        if exact_candidates.is_none() && same_length_candidates.is_empty() {
            continue;
        }

        // Which starts keep this track apart from longer ones is settled before it
        // merges anywhere, so that a track with its splice chain that takes it in
        // learns of them whatever the order of the candidates.
        let alternative_start = {
            let ctx = MergeContext {
                tracks,
                junctions_cache: &junctions_cache,
                exon_lens: &exon_lens,
                sl_options,
                three_prime_options,
                same_junction_offset,
                introns,
            };
            ctx.alternative_start_among(
                i,
                exact_candidates
                    .into_iter()
                    .flatten()
                    .copied()
                    .filter(|&j| !dropped[j] || is_fixed[j]),
            )
        };
        extend_terminal_bounds(
            &mut tracks[i].terminal_support.alternative_start,
            alternative_start,
        );

        let mut seen_candidates: HashSet<usize> = HashSet::new();
        for &j in exact_candidates
            .into_iter()
            .flatten()
            .chain(same_length_candidates.iter())
        {
            if !seen_candidates.insert(j) {
                continue;
            }
            if i == j {
                continue;
            }
            if dropped[j] && !is_fixed[j] {
                continue;
            }
            debug_assert!(target_eligible[j]);

            let should_merge = {
                let ctx = MergeContext {
                    tracks,
                    junctions_cache: &junctions_cache,
                    exon_lens: &exon_lens,
                    sl_options,
                    three_prime_options,
                    same_junction_offset,
                    introns,
                };
                ctx.should_merge_into(i, j)
            };

            if should_merge {
                dropped[i] = true;
                let (short, long) = get_two_mut(tracks, i, j);
                long.absorb_terminal_evidence(short);
                membership_sources[j].push(i);
            }
        }
    }

    let mut keep_vec: Vec<usize> = Vec::with_capacity(tracks.len());
    for (idx, _track) in tracks.iter().enumerate() {
        if !dropped[idx] || is_fixed[idx] {
            keep_vec.push(idx);
        }
    }
    let mut visited = vec![usize::MAX; tracks.len()];
    for &target in &keep_vec {
        if membership_sources[target].is_empty() {
            continue;
        }
        // A retained root cannot be an ancestor of another retained root:
        // reads with outgoing edges are dropped, and references never merge.
        // Target indices are distinct visit stamps, avoiding an O(N) reset
        // for every retained root while preserving per-root traversal.
        visited[target] = target;
        let mut pending = membership_sources[target].clone();
        while let Some(source) = pending.pop() {
            if std::mem::replace(&mut visited[source], target) == target {
                continue;
            }
            debug_assert!(dropped[source] && !is_fixed[source]);
            pending.extend(membership_sources[source].iter().copied());
            let (source, target) = get_two_mut(tracks, source, target);
            target.subreads.extend(source.subreads.iter().cloned());
        }
    }
    keep_vec
}

#[cfg(test)]
fn junction_simple_merge_naive(tracks: &mut [Track], sw_score: i64) -> Vec<usize> {
    junction_simple_merge_naive_with_options(tracks, sw_score, SlMergeOptions::default(), 0)
}

#[cfg(test)]
fn junction_simple_merge_naive_with_options(
    tracks: &mut [Track],
    sw_score: i64,
    sl_options: SlMergeOptions,
    same_junction_offset: u32,
) -> Vec<usize> {
    let three_prime_options = ThreePrimeMergeOptions::default();
    freeze_terminal_cluster_support(tracks, sw_score, sl_options, three_prime_options);
    let introns = &intron_support(tracks, DEFAULT_JUNCTION_CORRECTION_MIN_SUPPORT);
    let junctions_cache: Vec<Vec<u32>> = tracks
        .iter()
        .map(|track| junction_positions(&track.tx))
        .collect();
    let exon_lens: Vec<u32> = tracks.iter().map(|track| exon_len(&track.tx)).collect();
    let is_reference: Vec<bool> = tracks.iter().map(Track::is_reference).collect();
    let mut dropped = coalesce_exact_duplicate_reads(tracks, &junctions_cache, &is_reference);
    for i in merge_source_order(tracks, &junctions_cache, &exon_lens) {
        if dropped[i] {
            continue;
        }

        let alternative_start = {
            let ctx = MergeContext {
                tracks,
                junctions_cache: &junctions_cache,
                exon_lens: &exon_lens,
                sl_options,
                three_prime_options,
                same_junction_offset,
                introns,
            };
            ctx.alternative_start_among(
                i,
                (0..tracks.len()).filter(|&j| !dropped[j] || is_reference[j]),
            )
        };
        extend_terminal_bounds(
            &mut tracks[i].terminal_support.alternative_start,
            alternative_start,
        );

        for j in 0..tracks.len() {
            if i == j {
                continue;
            }
            if dropped[j] && !is_reference[j] {
                continue;
            }

            let should_merge = {
                let ctx = MergeContext {
                    tracks,
                    junctions_cache: &junctions_cache,
                    exon_lens: &exon_lens,
                    sl_options,
                    three_prime_options,
                    same_junction_offset,
                    introns,
                };
                ctx.should_merge_into(i, j)
            };

            if should_merge {
                dropped[i] = true;
                let (short, long) = get_two_mut(tracks, i, j);
                long.absorb(short);
            }
        }
    }

    let mut keep_vec: Vec<usize> = Vec::with_capacity(tracks.len());
    for (idx, _track) in tracks.iter().enumerate() {
        if !dropped[idx] || is_reference[idx] {
            keep_vec.push(idx);
        }
    }
    keep_vec
}

fn select_tracks_by_keep_indices(tracks: Vec<Track>, keep_indices: Vec<usize>) -> Vec<Track> {
    if keep_indices.len() == tracks.len() {
        return tracks;
    }

    let mut keep_mask = vec![false; tracks.len()];
    for idx in keep_indices {
        if idx < keep_mask.len() {
            keep_mask[idx] = true;
        }
    }

    tracks
        .into_iter()
        .enumerate()
        .filter_map(|(idx, track)| keep_mask[idx].then_some(track))
        .collect()
}

fn merge_tracks_by_name(tracks: Vec<Track>) -> Vec<Track> {
    let mut out: Vec<Track> = Vec::new();
    let mut index_by_source_name_and_structure: HashMap<(TrackSource, String, String), usize> =
        HashMap::new();

    for track in tracks {
        // A read label identifies a molecule, not a unique alignment. Preserve
        // structurally distinct alignments and coalesce only exact structural
        // copies of the same source/name.
        let key = (
            track.source,
            track.tx.name.clone(),
            crate::identity::novel_isoform_id(&track.tx),
        );
        if let Some(&idx) = index_by_source_name_and_structure.get(&key) {
            out[idx].absorb(&track);
        } else {
            index_by_source_name_and_structure.insert(key, out.len());
            out.push(track);
        }
    }

    out
}

/// The fixed tracks ([`Track::is_fixed`]) and the reads that can still be merged.
fn split_fixed_tracks_and_reads(tracks: Vec<Track>) -> (Vec<Track>, Vec<Track>) {
    tracks.into_iter().partition(Track::is_fixed)
}

fn merge_one_batch(
    mut tracks: Vec<Track>,
    sl_options: SlMergeOptions,
    three_prime_options: ThreePrimeMergeOptions,
    same_junction_offset: u32,
    introns: &IntronSupport,
) -> Vec<Track> {
    let keep_indices = junction_simple_merge_with_frozen_support(
        &mut tracks,
        sl_options,
        three_prime_options,
        same_junction_offset,
        introns,
    );
    select_tracks_by_keep_indices(tracks, keep_indices)
}

fn merge_read_batches(
    ref_tracks: &[Track],
    read_tracks: Vec<Track>,
    batch_size: usize,
    sl_options: SlMergeOptions,
    three_prime_options: ThreePrimeMergeOptions,
    same_junction_offset: u32,
    introns: &IntronSupport,
) -> (Vec<Track>, bool) {
    let mut anchors: Vec<Track> = ref_tracks.to_vec();
    let mut changed = false;

    for chunk in read_tracks.chunks(batch_size.max(1)) {
        let mut batch: Vec<Track> = Vec::with_capacity(anchors.len() + chunk.len());
        batch.extend(anchors);
        batch.extend(chunk.iter().cloned());

        let before_len = batch.len();
        let merged = merge_one_batch(
            batch,
            sl_options,
            three_prime_options,
            same_junction_offset,
            introns,
        );
        if merged.len() < before_len {
            changed = true;
        }

        anchors = merge_tracks_by_name(merged);
    }

    (anchors, changed)
}

/// Merge `tracks` in batches of `batch_size` reads.
///
/// The tracks carry the terminal support frozen for the complete corrected locus
/// ([`freeze_terminal_cluster_support`]), and `introns` is the intron support of that
/// locus: no batch may judge an end or an intron by the reads it happens to hold.
fn batch_junction_simple_merge(
    tracks: Vec<Track>,
    batch_size: usize,
    max_rounds: usize,
    sl_options: SlMergeOptions,
    three_prime_options: ThreePrimeMergeOptions,
    same_junction_offset: u32,
    introns: &IntronSupport,
) -> Vec<Track> {
    let batch_size = batch_size.max(1);
    let max_rounds = max_rounds.max(1);

    let mut tracks = tracks;
    let junctions = tracks
        .iter()
        .map(|track| junction_positions(&track.tx))
        .collect::<Vec<_>>();
    let is_fixed = tracks.iter().map(Track::is_fixed).collect::<Vec<_>>();
    let duplicates = coalesce_exact_duplicate_reads(&mut tracks, &junctions, &is_fixed);
    let keep = duplicates
        .iter()
        .enumerate()
        .filter_map(|(i, dropped)| (!dropped).then_some(i))
        .collect();
    // Batches are cut in the order of merging, best containers first. A read then finds
    // every track it could merge into in its own batch or among those kept from earlier
    // ones, and the result is that of one merge over all reads, whatever the batch size.
    let mut tracks = in_merge_order(select_tracks_by_keep_indices(tracks, keep));
    let mut rounds = 0usize;
    let mut previous_len = tracks.len();

    // Read batching always keeps the fixed tracks available as potential containers:
    // references, and isoforms whose ends are final.
    while rounds < max_rounds {
        let (refs, reads) = split_fixed_tracks_and_reads(tracks);
        if reads.len() <= batch_size {
            let mut combined: Vec<Track> = Vec::with_capacity(refs.len() + reads.len());
            combined.extend(refs);
            combined.extend(reads);
            return merge_one_batch(
                combined,
                sl_options,
                three_prime_options,
                same_junction_offset,
                introns,
            );
        }

        let (merged, changed) = merge_read_batches(
            &refs,
            reads,
            batch_size,
            sl_options,
            three_prime_options,
            same_junction_offset,
            introns,
        );
        tracks = merged;

        if !changed || tracks.len() >= previous_len {
            break;
        }
        previous_len = tracks.len();
        rounds += 1;
    }

    let (refs, reads) = split_fixed_tracks_and_reads(tracks);
    let mut combined: Vec<Track> = Vec::with_capacity(refs.len() + reads.len());
    combined.extend(refs);
    combined.extend(reads);
    merge_one_batch(
        combined,
        sl_options,
        three_prime_options,
        same_junction_offset,
        introns,
    )
}

fn read_shape(tx: &Transcript) -> ReadShape {
    ReadShape {
        start: tx.tx_start.get(),
        end: tx.tx_end.get(),
        junctions: junction_positions(tx),
    }
}

/// The junction-corrected shape of every read among `tracks`, by read index.
fn read_shapes(tracks: &[Track]) -> HashMap<usize, ReadShape> {
    tracks
        .iter()
        .filter(|track| track.is_read())
        .flat_map(|track| {
            let shape = read_shape(&track.tx);
            track
                .subreads
                .iter()
                .map(move |read| (read.index, shape.clone()))
        })
        .collect()
}

/// Set the ends of every isoform made from reads by vote of its full-length member
/// reads, as trackclusterTU does (see [`crate::cluster::ends`]). Reference isoforms keep
/// their annotated ends, and an end that the track was kept for is not voted: it is put
/// on the centre of its site ([`ends_at_own_sites`]). `junction_offset` is the largest
/// distance between matching splice junctions.
///
/// Runs once, after the last merge, so merging still compares the reads themselves.
fn vote_isoform_ends(
    tracks: &mut [Track],
    shapes: &HashMap<usize, ReadShape>,
    junction_offset: u32,
    five_prime_cluster_offset: u32,
) {
    for track in tracks.iter_mut().filter(|track| track.is_read()) {
        vote_track_ends(
            track,
            shapes,
            junction_offset,
            five_prime_cluster_offset,
            None,
        );
    }
}

/// `five_prime_cluster_offset` is the distance within which reads start at one start
/// ([`SlMergeOptions::five_prime_cluster_offset`]). The reads listed in `held_elsewhere`
/// do not vote ([`cluster_locus`]).
fn vote_track_ends(
    track: &mut Track,
    shapes: &HashMap<usize, ReadShape>,
    junction_offset: u32,
    five_prime_cluster_offset: u32,
    held_elsewhere: Option<&HashSet<usize>>,
) {
    let isoform = read_shape(&track.tx);
    let protected = ProtectedEnds {
        five_prime: track.terminal_support.protected_five_prime.is_some(),
        three_prime: track.terminal_support.protected_three_prime.is_some(),
    };
    let members = track
        .subreads
        .iter()
        .filter(|read| held_elsewhere.is_none_or(|held| !held.contains(&read.index)))
        .filter_map(|read| shapes.get(&read.index));
    // An isoform kept apart for where its reads start begins there: the truncated
    // reads of the same splice chain that were pooled with them do not vote on it.
    // The reads of a start are those that start within the cluster offset of the
    // middle of its pile. The middle itself is one coordinate: taken as the range,
    // only reads that start exactly on the median voted, and with none of them the
    // isoform kept the start of its longest read.
    let alternative_start = track.terminal_support.alternative_start.map(|(low, high)| {
        (
            low.saturating_sub(five_prime_cluster_offset),
            high.saturating_add(five_prime_cluster_offset),
        )
    });
    let voted = ends::vote_ends(
        &isoform,
        track.tx.strand,
        members,
        protected,
        alternative_start,
        junction_offset,
    );
    let (start, end) = ends_at_own_sites(track, voted);
    if (start, end) != (isoform.start, isoform.end) {
        ends::set_transcript_ends(&mut track.tx, start, end);
    }
}

/// The span `(start, end)` of `track` with each end that it was kept for put on the
/// centre of its site: where most of the reads end, not where this one read does.
///
/// That is its 3' end when it ends at a 3' site, and its 5' end when it starts at an SL
/// site and holds reads with SL evidence. A site is found among the reads with the
/// splice chain of the track, so its centre lies in the terminal exon; a centre that
/// would leave an exon empty is not used.
fn ends_at_own_sites(track: &Track, (start, end): (u32, u32)) -> (u32, u32) {
    let support = &track.terminal_support;
    let five_prime = support
        .five_prime_site
        .filter(|_| support.protected_five_prime.is_some());
    let three_prime = support.three_prime_site;
    let moved = match track.tx.strand {
        Strand::Plus | Strand::Unknown => (five_prime.unwrap_or(start), three_prime.unwrap_or(end)),
        Strand::Minus => (three_prime.unwrap_or(start), five_prime.unwrap_or(end)),
    };
    let (Some(first), Some(last)) = (track.tx.exons.first(), track.tx.exons.last()) else {
        return (start, end);
    };
    let fits = if track.tx.exons.len() == 1 {
        moved.0 < moved.1
    } else {
        moved.0 < first.end.get() && moved.1 > last.start.get()
    };
    if fits {
        moved
    } else {
        (start, end)
    }
}

/// Whether neither end tells two isoforms with the same splice junctions apart.
///
/// Merging keeps two such tracks apart only for their ends: 3' ends further apart than
/// the same-junction 3' offset, or, with SL evidence, protected 5' ends further apart
/// than the same-junction 5' offset.
fn ends_are_the_same(
    left: &Track,
    right: &Track,
    sl_options: SlMergeOptions,
    three_prime_options: ThreePrimeMergeOptions,
) -> bool {
    let (Some(left_three), Some(right_three)) = (
        three_prime_position(&left.tx),
        three_prime_position(&right.tx),
    ) else {
        return false;
    };
    if left_three.abs_diff(right_three) > three_prime_options.same_junction_three_prime_end_offset {
        return false;
    }
    let sl_protected = left.terminal_support.protected_five_prime.is_some()
        || right.terminal_support.protected_five_prime.is_some();
    !sl_protected
        || match (
            five_prime_position(&left.tx),
            five_prime_position(&right.tx),
        ) {
            (Some(left_five), Some(right_five)) => {
                left_five.abs_diff(right_five) <= sl_options.same_junction_five_prime_end_offset
            }
            _ => false,
        }
}

/// Make one isoform of the isoforms that have the same splice junctions and that
/// neither end tells apart, after their ends were voted.
///
/// Merging can leave two tracks with one splice chain: a read that ends at no site
/// takes in no read that ends at one, so the longest read of a chain, ending off the
/// site, stays a track of its own. Its end was the reason to keep it apart, and when
/// the vote puts that end beside the site, the two are one isoform: unique counting
/// could not tell them apart either.
///
/// The track with a protected 3' end is kept, then the one with more reads; it takes
/// the reads of the other, and its unprotected ends are voted again by all of them.
/// Repeated until no two are left, since a new vote can move an end.
fn merge_isoforms_no_end_tells_apart(
    mut tracks: Vec<Track>,
    shapes: &HashMap<usize, ReadShape>,
    junction_offset: u32,
    sl_options: SlMergeOptions,
    three_prime_options: ThreePrimeMergeOptions,
) -> Vec<Track> {
    loop {
        let mut by_chain: HashMap<Vec<u32>, Vec<usize>> = HashMap::new();
        for (idx, track) in tracks.iter().enumerate() {
            let junctions = junction_positions(&track.tx);
            if track.is_read() && !junctions.is_empty() {
                by_chain.entry(junctions).or_default().push(idx);
            }
        }

        let mut absorbed_into: Vec<Option<usize>> = vec![None; tracks.len()];
        for group in by_chain.values_mut().filter(|group| group.len() > 1) {
            // Best first: a supported 3' end, then more reads, then the usual order.
            group.sort_by(|&a, &b| {
                let (a, b) = (&tracks[a], &tracks[b]);
                b.terminal_support
                    .protected_three_prime
                    .is_some()
                    .cmp(&a.terminal_support.protected_three_prime.is_some())
                    .then_with(|| b.subreads.len().cmp(&a.subreads.len()))
                    .then_with(|| exon_len(&b.tx).cmp(&exon_len(&a.tx)))
                    .then_with(|| preferred_read_order(b, a))
            });
            let mut kept: Vec<usize> = Vec::new();
            for &idx in group.iter() {
                let same = kept.iter().copied().find(|&survivor| {
                    ends_are_the_same(
                        &tracks[survivor],
                        &tracks[idx],
                        sl_options,
                        three_prime_options,
                    )
                });
                match same {
                    Some(survivor) => absorbed_into[idx] = Some(survivor),
                    None => kept.push(idx),
                }
            }
        }
        if absorbed_into.iter().all(Option::is_none) {
            return tracks;
        }

        let mut grown: HashSet<usize> = HashSet::new();
        for (idx, survivor) in absorbed_into.iter().enumerate() {
            if let Some(survivor) = *survivor {
                let (source, target) = get_two_mut(&mut tracks, idx, survivor);
                target.absorb(source);
                grown.insert(survivor);
            }
        }
        for &survivor in &grown {
            vote_track_ends(
                &mut tracks[survivor],
                shapes,
                junction_offset,
                sl_options.five_prime_cluster_offset,
                None,
            );
        }
        tracks = tracks
            .into_iter()
            .zip(absorbed_into)
            .filter_map(|(track, absorbed)| absorbed.is_none().then_some(track))
            .collect();
    }
}

/// Merge the tracks of `tracks`, which carry frozen terminal support, as one batch
/// when `batch_size` is zero and in batches of that many reads otherwise.
fn merge_frozen_tracks(
    mut tracks: Vec<Track>,
    batch_size: usize,
    batch_rounds: usize,
    sl_options: SlMergeOptions,
    three_prime_options: ThreePrimeMergeOptions,
    junction_offset: u32,
    introns: &IntronSupport,
) -> Vec<Track> {
    if batch_size == 0 {
        let keep_indices = junction_simple_merge_with_frozen_support(
            &mut tracks,
            sl_options,
            three_prime_options,
            junction_offset,
            introns,
        );
        select_tracks_by_keep_indices(tracks, keep_indices)
    } else {
        batch_junction_simple_merge(
            tracks,
            batch_size,
            batch_rounds,
            sl_options,
            three_prime_options,
            junction_offset,
            introns,
        )
    }
}

#[cfg(feature = "protect-supported-subchains")]
#[path = "supported_suffix.rs"]
mod supported_suffix;

/// Make isoforms of the tracks of one corrected locus.
///
/// Spliced reads are merged first, and the isoforms they make are given their ends
/// ([`vote_isoform_ends`], [`merge_isoforms_no_end_tells_apart`]). Reads without introns
/// are merged only then. A read without introns has no splice junction to compare: it
/// is a fragment of an isoform by where it lies, so it is compared with the isoform as
/// it ends, which is how unique counting places it, and not with the one read the
/// isoform was kept as. That read can end tens of bases from where its isoform ends: a
/// read without introns that ran past the isoform was clustered with it and then fitted
/// no isoform in counting, and one that ended within reach of the isoform, but past
/// that read, was kept as an isoform of its own.
///
/// Terminal support is frozen once, over every read of the locus, before either merge.
#[allow(clippy::too_many_arguments)]
fn cluster_locus(
    mut tracks: Vec<Track>,
    original_reads: &[Transcript],
    outside_offset: &mut HashSet<usize>,
    shapes: &HashMap<usize, ReadShape>,
    sw_score: i64,
    batch_size: usize,
    batch_rounds: usize,
    sl_options: SlMergeOptions,
    three_prime_options: ThreePrimeMergeOptions,
    junction_offset: u32,
    introns: &IntronSupport,
) -> Vec<Track> {
    freeze_terminal_cluster_support(&mut tracks, sw_score, sl_options, three_prime_options);
    #[cfg(feature = "protect-supported-subchains")]
    supported_suffix::freeze(
        &mut tracks,
        original_reads,
        sl_options.five_prime_cluster_offset,
        three_prime_options.three_prime_cluster_offset,
        three_prime_options
            .min_three_prime_cluster_support
            .max(introns.independent_support() as usize),
    );
    let merge = |tracks: Vec<Track>| {
        merge_frozen_tracks(
            tracks,
            batch_size,
            batch_rounds,
            sl_options,
            three_prime_options,
            junction_offset,
            introns,
        )
    };

    let (without_introns, spliced): (Vec<Track>, Vec<Track>) = tracks
        .into_iter()
        .partition(|track| track.is_read() && track.tx.exons.len() == 1);
    let mut isoforms = merge(spliced);
    // Fuzzy merges can pass a read through several representatives. Check its
    // original introns against the final chain before counting it or voting on ends.
    for isoform in &mut isoforms {
        isoform.subreads.retain(|read| {
            let fits =
                original_junctions_fit(&original_reads[read.index], &isoform.tx, junction_offset);
            if !fits {
                outside_offset.insert(read.index);
            }
            fits
        });
    }
    isoforms.retain(|track| track.is_reference() || !track.subreads.is_empty());
    vote_isoform_ends(
        &mut isoforms,
        shapes,
        junction_offset,
        sl_options.five_prime_cluster_offset,
    );
    let mut isoforms = merge_isoforms_no_end_tells_apart(
        isoforms,
        shapes,
        junction_offset,
        sl_options,
        three_prime_options,
    );
    if without_introns.is_empty() {
        return isoforms;
    }

    for isoform in isoforms.iter_mut().filter(|track| track.is_read()) {
        isoform.settled = true;
    }
    isoforms.extend(without_introns);
    let mut isoforms = merge(isoforms);
    // A read left over stands alone because it is a fragment of no finished isoform,
    // but it takes in the shorter reads that lie in it, and those can be fragments of
    // a finished isoform as well. They say where that isoform ends, not where this one
    // does. When they voted, one read that began 30 bases before an annotated isoform
    // without introns was moved onto the pile of that isoform's reads: a second
    // isoform inside the annotated one, which then took every read from it in
    // counting.
    let held_by_finished: HashSet<usize> = isoforms
        .iter()
        .filter(|track| track.is_reference() || track.settled)
        .flat_map(|track| track.subreads.iter().map(|read| read.index))
        .collect();
    for isoform in isoforms.iter_mut().filter(|track| track.is_read()) {
        if isoform.settled {
            isoform.settled = false;
        } else {
            // What is left of the reads without introns: isoforms of their own, with
            // ends voted by the reads that no finished isoform holds.
            vote_track_ends(
                isoform,
                shapes,
                junction_offset,
                sl_options.five_prime_cluster_offset,
                Some(&held_by_finished),
            );
        }
    }
    isoforms
}

/// A 5' truncation may lack the first introns, so compare from the 3' end.
fn original_junctions_fit(read: &Transcript, isoform: &Transcript, offset: u32) -> bool {
    fn fits(
        mut read: impl Iterator<Item = Interval>,
        mut target: impl Iterator<Item = Interval>,
        offset: u32,
    ) -> bool {
        read.all(|raw| {
            target.next().is_some_and(|other| {
                raw.start.get().abs_diff(other.start.get()) <= offset
                    && raw.end.get().abs_diff(other.end.get()) <= offset
            })
        })
    }
    if read.strand == Strand::Minus {
        fits(read.intron_intervals(), isoform.intron_intervals(), offset)
    } else {
        fits(
            read.intron_intervals().rev(),
            isoform.intron_intervals().rev(),
            offset,
        )
    }
}

fn build_read_to_isoform(isoforms: &[Track]) -> Vec<(String, String)> {
    let mut pairs: Vec<(String, String)> = Vec::new();
    for track in isoforms {
        for subread in &track.subreads {
            pairs.push((subread.name.clone(), track.tx.name.clone()));
        }
    }
    pairs.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
    pairs
}

fn update_name2(isoforms: &mut [Track], mode: Name2Mode) {
    if mode == Name2Mode::None {
        for track in isoforms.iter_mut() {
            track.tx.metadata_mut().set_name2("none");
        }
        return;
    }

    let values: Vec<String> = {
        let mut occurrence: HashMap<usize, u32> = HashMap::new();
        for track in isoforms.iter() {
            for subread in &track.subreads {
                *occurrence.entry(subread.index).or_insert(0) += 1;
            }
        }

        isoforms
            .iter()
            .map(|track| {
                let mut subreads: Vec<&ReadInstance> = track.subreads.iter().collect();
                subreads.sort_unstable_by(|left, right| {
                    left.name
                        .cmp(&right.name)
                        .then_with(|| left.index.cmp(&right.index))
                });
                let mut coverage = 0.0f64;
                for subread in &subreads {
                    let denom = occurrence.get(&subread.index).copied().unwrap_or(0);
                    if denom > 0 {
                        coverage += 1.0f64 / denom as f64;
                    }
                }

                match mode {
                    Name2Mode::Full => crate::identity::encode_name2(
                        subreads.iter().map(|subread| subread.name.as_str()),
                        coverage,
                    )
                    .expect("read IDs were validated before clustering"),
                    Name2Mode::Coverage => format!("|{coverage}"),
                    Name2Mode::None => unreachable!("handled above"),
                }
            })
            .collect()
    };

    for (track, value) in isoforms.iter_mut().zip(values) {
        track.tx.metadata_mut().set_name2(value);
    }
}

fn split_tracks_into_loci(tracks: Vec<Track>) -> Vec<Vec<Track>> {
    if tracks.is_empty() {
        return Vec::new();
    }
    if tracks.len() == 1 {
        return vec![tracks];
    }

    let mut tracks: Vec<Option<Track>> = tracks.into_iter().map(Some).collect();
    let mut order: Vec<usize> = (0..tracks.len()).collect();
    order.sort_by(|left, right| {
        let left_tx = &tracks[*left].as_ref().expect("track present").tx;
        let right_tx = &tracks[*right].as_ref().expect("track present").tx;
        left_tx
            .chrom
            .cmp(&right_tx.chrom)
            .then_with(|| left_tx.tx_start.cmp(&right_tx.tx_start))
            .then_with(|| left_tx.tx_end.cmp(&right_tx.tx_end))
            .then_with(|| left_tx.strand.cmp(&right_tx.strand))
    });

    let sorted_records: Vec<Transcript> = order
        .iter()
        .map(|idx| tracks[*idx].as_ref().expect("track present").tx.clone())
        .collect();
    let loci = cluster_by_span(&sorted_records, StrandMode::Match);

    let mut out: Vec<Vec<Track>> = Vec::with_capacity(loci.len());
    for locus in loci {
        let mut locus_tracks: Vec<Track> = Vec::with_capacity(locus.members.len());
        for member in locus.members {
            let original_idx = order[member];
            locus_tracks.push(
                tracks[original_idx]
                    .take()
                    .expect("track already consumed for locus"),
            );
        }
        out.push(locus_tracks);
    }

    out
}

struct PartitionResult {
    isoforms: Vec<Transcript>,
    pairs: Vec<(String, String)>,
    represented_read_indices: HashSet<usize>,
    rare_read_indices: Vec<usize>,
    unmatched_read_indices: Vec<usize>,
    downsampled_read_indices: Vec<usize>,
}

struct WorkItem {
    index: usize,
    key: PartitionKey,
    ref_indices: Vec<usize>,
    read_indices: Vec<usize>,
}

#[derive(Default)]
struct PartitionWorkerState {
    key: Option<String>,
    started_at: Option<Instant>,
}

fn seed_for_locus(base_seed: u64, tracks: &[Track]) -> u64 {
    let mut hash = crate::rng::fnv1a64(b"clusterj-locus");
    if let Some(first) = tracks.first() {
        crate::rng::update_fnv1a64(&mut hash, first.tx.chrom.as_bytes());
        crate::rng::update_fnv1a64(&mut hash, &[first.tx.strand.as_char() as u8]);
    }
    let start = tracks
        .iter()
        .map(|track| track.tx.tx_start.get())
        .min()
        .unwrap_or(0);
    let end = tracks
        .iter()
        .map(|track| track.tx.tx_end.get())
        .max()
        .unwrap_or(0);
    crate::rng::update_fnv1a64(&mut hash, &start.to_le_bytes());
    crate::rng::update_fnv1a64(&mut hash, &end.to_le_bytes());
    crate::rng::update_fnv1a64(&mut hash, &(tracks.len() as u64).to_le_bytes());
    base_seed ^ hash
}

fn downsample_locus_tracks(
    tracks: Vec<Track>,
    runtime: ClusterjRuntimeOptions,
    downsampled_read_indices: &mut Vec<usize>,
) -> Vec<Track> {
    if runtime.max_reads_per_locus == 0 {
        return tracks;
    }

    let (refs, mut reads) = split_fixed_tracks_and_reads(tracks);
    let original_reads = reads.len();
    if original_reads <= runtime.max_reads_per_locus {
        let mut combined = refs;
        combined.extend(reads);
        return combined;
    }

    // The sample names positions in this list, so the list must not follow the input.
    // Reads with the same span come out of the locus split in the order of the input
    // rows, and the same reads in another order used to give another sample.
    reads.sort_by(|left, right| crate::identity::transcript_order(&left.tx, &right.tx));
    let seed = seed_for_locus(runtime.downsample_seed, &reads);
    let keep =
        crate::rng::reservoir_sample_indices(original_reads, runtime.max_reads_per_locus, seed);
    let mut keep_mask = vec![false; original_reads];
    for idx in &keep {
        keep_mask[*idx] = true;
    }

    let mut sampled = Vec::with_capacity(keep.len());
    for (idx, track) in reads.into_iter().enumerate() {
        if keep_mask[idx] {
            sampled.push(track);
        } else {
            downsampled_read_indices.extend(track.subreads.iter().map(|subread| subread.index));
        }
    }

    eprintln!(
        "clusterj: subsample locus chrom={} strand={} original_reads={} sampled_reads={} seed={}",
        refs.first()
            .or(sampled.first())
            .map(|track| track.tx.chrom.as_str())
            .unwrap_or("none"),
        refs.first()
            .or(sampled.first())
            .map(|track| track.tx.strand.as_char())
            .unwrap_or('.'),
        original_reads,
        sampled.len(),
        seed
    );

    let mut combined = refs;
    combined.extend(sampled);
    combined
}

#[allow(clippy::too_many_arguments)]
fn process_partition(
    references: &[Transcript],
    reads: &[Transcript],
    ref_indices: &[usize],
    read_indices: &[usize],
    sw_score: i64,
    batch_size: usize,
    batch_rounds: usize,
    name2_mode: Name2Mode,
    sl_options: SlMergeOptions,
    three_prime_options: ThreePrimeMergeOptions,
    junction_correction: JunctionCorrectionOptions,
    runtime: ClusterjRuntimeOptions,
) -> PartitionResult {
    // Blocks that abut are one exon: nothing was spliced out where they meet. Every track
    // is compared with such blocks joined, so that the meeting point is neither a splice
    // junction of the track nor a splice site that other reads are corrected to. A
    // reference isoform is still written out with the blocks the annotation gives it.
    let mut annotated_exons: HashMap<&str, &[Interval]> = HashMap::new();
    let mut tracks: Vec<Track> = Vec::with_capacity(ref_indices.len() + read_indices.len());
    for &idx in ref_indices {
        let mut tx = references[idx].clone();
        if let Some(joined) = tx.exons_joined_where_they_abut() {
            annotated_exons.insert(references[idx].name.as_str(), &references[idx].exons);
            tx.exons = joined;
        }
        tracks.push(Track::reference(tx));
    }
    for &idx in read_indices {
        let mut tx = reads[idx].clone();
        tx.join_exons_that_abut();
        tracks.push(Track::read(tx, idx));
    }

    let mut kept: Vec<Track> = Vec::new();
    let mut rare_read_indices: Vec<usize> = Vec::new();
    let mut outside_offset = HashSet::new();
    let mut unmatched_read_indices: Vec<usize> = Vec::new();
    let mut downsampled_read_indices: Vec<usize> = Vec::new();

    // Split before junction correction so a read at a disjoint locus cannot borrow junction
    // support from an unrelated reference on the same chromosome and strand. This matches the
    // overlap-mode contract: loci with no reference anchor are returned as unused.
    for mut locus_tracks in split_tracks_into_loci(tracks) {
        if !locus_tracks.iter().any(Track::is_reference) {
            unmatched_read_indices.extend(
                locus_tracks
                    .iter()
                    .flat_map(|track| track.subreads.iter().map(|subread| subread.index)),
            );
            continue;
        }

        // TrackCluster region marks establish a locus, but are not transcript
        // evidence: remove them before junction correction, support and merging.
        locus_tracks.retain(|track| {
            !track.is_reference() || track.tx.metadata().transcript_type() != Some("region_mark")
        });

        let locus_tracks =
            downsample_locus_tracks(locus_tracks, runtime, &mut downsampled_read_indices);
        let (mut corrected, rare) = flow_junction_correct(
            locus_tracks,
            junction_correction.min_support,
            junction_correction.offset,
        );
        let introns = correct_weak_introns(&mut corrected, junction_correction, |track| {
            let read = track
                .subreads
                .iter()
                .next()
                .expect("each unmerged read has one index");
            reads[read.index].introns()
        });
        rare_read_indices.extend(
            rare.iter()
                .flat_map(|track| track.subreads.iter().map(|subread| subread.index)),
        );
        let shapes = read_shapes(&corrected);

        for corrected_locus in split_tracks_into_loci(corrected) {
            let mut locus_kept = cluster_locus(
                corrected_locus,
                reads,
                &mut outside_offset,
                &shapes,
                sw_score,
                batch_size,
                batch_rounds,
                sl_options,
                three_prime_options,
                junction_correction.offset,
                &introns,
            );
            kept.append(&mut locus_kept);
        }
    }

    let represented_read_indices: HashSet<usize> = kept
        .iter()
        .flat_map(|track| track.subreads.iter().map(|subread| subread.index))
        .collect();
    rare_read_indices.extend(
        outside_offset
            .difference(&represented_read_indices)
            .copied(),
    );
    for track in &mut kept {
        if track.is_read() {
            track.tx.name = crate::identity::novel_isoform_id(&track.tx);
        } else if let Some(exons) = annotated_exons.get(track.tx.name.as_str()) {
            track.tx.exons = exons.to_vec();
        }
    }
    // Two independently retained representatives with the same gene and exact
    // structure are one catalog isoform. Structural IDs make that equality
    // explicit, so coalesce their molecule memberships before serialization.
    let mut kept = merge_tracks_by_name(kept);
    kept.sort_by(|left, right| left.tx.name.cmp(&right.tx.name));
    update_name2(&mut kept, name2_mode);
    let pairs = build_read_to_isoform(&kept);
    let isoforms = kept.into_iter().map(|track| track.tx).collect();

    PartitionResult {
        isoforms,
        pairs,
        represented_read_indices,
        rare_read_indices,
        unmatched_read_indices,
        downsampled_read_indices,
    }
}

pub fn clusterj(
    reads: &[Transcript],
    references: Option<&[Transcript]>,
    threads: usize,
    sw_score: i64,
    batch_size: usize,
    batch_rounds: usize,
) -> ClusterResult {
    try_clusterj(
        reads,
        references,
        threads,
        sw_score,
        batch_size,
        batch_rounds,
    )
    .unwrap_or_else(|error| panic!("invalid junction-clustering options: {error}"))
}

/// Junction-cluster with default options, returning invalid configuration errors.
pub fn try_clusterj(
    reads: &[Transcript],
    references: Option<&[Transcript]>,
    threads: usize,
    sw_score: i64,
    batch_size: usize,
    batch_rounds: usize,
) -> Result<ClusterResult, crate::config::ParameterError> {
    try_clusterj_with_name2_mode(
        reads,
        references,
        threads,
        sw_score,
        batch_size,
        batch_rounds,
        Name2Mode::Full,
    )
}

pub fn clusterj_with_name2_mode(
    reads: &[Transcript],
    references: Option<&[Transcript]>,
    threads: usize,
    sw_score: i64,
    batch_size: usize,
    batch_rounds: usize,
    name2_mode: Name2Mode,
) -> ClusterResult {
    try_clusterj_with_name2_mode(
        reads,
        references,
        threads,
        sw_score,
        batch_size,
        batch_rounds,
        name2_mode,
    )
    .unwrap_or_else(|error| panic!("invalid junction-clustering options: {error}"))
}

/// Junction-cluster with an explicit name2 mode, returning invalid configuration errors.
#[allow(clippy::too_many_arguments)]
pub fn try_clusterj_with_name2_mode(
    reads: &[Transcript],
    references: Option<&[Transcript]>,
    threads: usize,
    sw_score: i64,
    batch_size: usize,
    batch_rounds: usize,
    name2_mode: Name2Mode,
) -> Result<ClusterResult, crate::config::ParameterError> {
    try_clusterj_with_options(
        reads,
        references,
        threads,
        sw_score,
        batch_size,
        batch_rounds,
        name2_mode,
        SlMergeOptions::default(),
        ThreePrimeMergeOptions::default(),
        JunctionCorrectionOptions::default(),
    )
}

#[allow(clippy::too_many_arguments)]
pub fn clusterj_with_options(
    reads: &[Transcript],
    references: Option<&[Transcript]>,
    threads: usize,
    sw_score: i64,
    batch_size: usize,
    batch_rounds: usize,
    name2_mode: Name2Mode,
    sl_options: SlMergeOptions,
    three_prime_options: ThreePrimeMergeOptions,
    junction_correction: JunctionCorrectionOptions,
) -> ClusterResult {
    try_clusterj_with_options(
        reads,
        references,
        threads,
        sw_score,
        batch_size,
        batch_rounds,
        name2_mode,
        sl_options,
        three_prime_options,
        junction_correction,
    )
    .unwrap_or_else(|error| panic!("invalid junction-clustering options: {error}"))
}

/// Junction-cluster with explicit options, returning invalid configuration errors.
#[allow(clippy::too_many_arguments)]
pub fn try_clusterj_with_options(
    reads: &[Transcript],
    references: Option<&[Transcript]>,
    threads: usize,
    sw_score: i64,
    batch_size: usize,
    batch_rounds: usize,
    name2_mode: Name2Mode,
    sl_options: SlMergeOptions,
    three_prime_options: ThreePrimeMergeOptions,
    junction_correction: JunctionCorrectionOptions,
) -> Result<ClusterResult, crate::config::ParameterError> {
    let (result, summary) = try_clusterj_with_options_and_summary(
        reads,
        references,
        threads,
        sw_score,
        batch_size,
        batch_rounds,
        name2_mode,
        sl_options,
        three_prime_options,
        junction_correction,
    )?;
    summary.emit();
    Ok(result)
}

#[allow(clippy::too_many_arguments)]
pub fn clusterj_with_options_and_summary(
    reads: &[Transcript],
    references: Option<&[Transcript]>,
    threads: usize,
    sw_score: i64,
    batch_size: usize,
    batch_rounds: usize,
    name2_mode: Name2Mode,
    sl_options: SlMergeOptions,
    three_prime_options: ThreePrimeMergeOptions,
    junction_correction: JunctionCorrectionOptions,
) -> (ClusterResult, JunctionClusterSummary) {
    try_clusterj_with_options_and_summary(
        reads,
        references,
        threads,
        sw_score,
        batch_size,
        batch_rounds,
        name2_mode,
        sl_options,
        three_prime_options,
        junction_correction,
    )
    .unwrap_or_else(|error| panic!("invalid junction-clustering options: {error}"))
}

/// Junction-cluster with summary output, returning invalid configuration errors.
#[allow(clippy::too_many_arguments)]
pub fn try_clusterj_with_options_and_summary(
    reads: &[Transcript],
    references: Option<&[Transcript]>,
    threads: usize,
    sw_score: i64,
    batch_size: usize,
    batch_rounds: usize,
    name2_mode: Name2Mode,
    sl_options: SlMergeOptions,
    three_prime_options: ThreePrimeMergeOptions,
    junction_correction: JunctionCorrectionOptions,
) -> Result<(ClusterResult, JunctionClusterSummary), crate::config::ParameterError> {
    try_clusterj_with_runtime_options_and_summary(
        reads,
        references,
        threads,
        sw_score,
        batch_size,
        batch_rounds,
        name2_mode,
        sl_options,
        three_prime_options,
        junction_correction,
        ClusterjRuntimeOptions::default(),
    )
}

/// Junction-cluster with summary output and explicit runtime bounds.
#[allow(clippy::too_many_arguments)]
pub fn try_clusterj_with_runtime_options_and_summary(
    reads: &[Transcript],
    references: Option<&[Transcript]>,
    threads: usize,
    sw_score: i64,
    batch_size: usize,
    batch_rounds: usize,
    name2_mode: Name2Mode,
    sl_options: SlMergeOptions,
    three_prime_options: ThreePrimeMergeOptions,
    junction_correction: JunctionCorrectionOptions,
    runtime: ClusterjRuntimeOptions,
) -> Result<(ClusterResult, JunctionClusterSummary), crate::config::ParameterError> {
    let threads = crate::config::WorkerThreads::new(threads)?.get();
    crate::config::BatchRounds::new(batch_rounds)?;
    sl_options.validate()?;
    three_prime_options.validate()?;
    junction_correction.validate()?;
    crate::identity::validate_read_ids(reads)
        .map_err(crate::config::ParameterError::invalid_identity)?;
    let references = match references {
        Some(references) => references,
        None => {
            let summary = JunctionClusterSummary {
                input_reads: reads.len(),
                represented_reads: 0,
                mapping_rows: 0,
                rare_reads: 0,
                unmatched_reads: reads.len(),
                unused_reads: reads.len(),
            };
            return Ok((
                ClusterResult {
                    isoforms: Vec::new(),
                    read_to_isoform: Vec::new(),
                    unused: reads.to_vec(),
                },
                summary,
            ));
        }
    };
    crate::identity::validate_reference_ids(references)
        .map_err(crate::config::ParameterError::invalid_identity)?;

    let mut refs_by_key: HashMap<PartitionKey, Vec<usize>> = HashMap::new();
    for (idx, tx) in references.iter().enumerate() {
        refs_by_key
            .entry(PartitionKey {
                chrom: tx.chrom.clone(),
                strand: tx.strand,
            })
            .or_default()
            .push(idx);
    }

    let mut reads_by_key: HashMap<PartitionKey, Vec<usize>> = HashMap::new();
    let mut unmatched_read_indices: Vec<usize> = Vec::new();
    for (idx, read) in reads.iter().enumerate() {
        let key = PartitionKey {
            chrom: read.chrom.clone(),
            strand: read.strand,
        };
        if !refs_by_key.contains_key(&key) {
            unmatched_read_indices.push(idx);
            continue;
        }
        reads_by_key.entry(key).or_default().push(idx);
    }

    let mut all_isoforms: Vec<Transcript> = Vec::new();
    let mut all_pairs: Vec<(String, String)> = Vec::new();
    let mut represented_read_indices: HashSet<usize> = HashSet::new();
    let mut rare_read_indices: Vec<usize> = Vec::new();

    let mut keys: Vec<PartitionKey> = refs_by_key.keys().cloned().collect();
    keys.sort_by(|a, b| a.chrom.cmp(&b.chrom).then_with(|| a.strand.cmp(&b.strand)));

    let mut work: Vec<WorkItem> = Vec::with_capacity(keys.len());
    for (index, key) in keys.iter().enumerate() {
        work.push(WorkItem {
            index,
            key: key.clone(),
            ref_indices: refs_by_key.remove(key).unwrap_or_default(),
            read_indices: reads_by_key.remove(key).unwrap_or_default(),
        });
    }

    let started = Instant::now();
    let total = keys.len();
    let done = Arc::new(AtomicUsize::new(0));
    let worker_count = if threads == 1 || work.len() <= 1 {
        1
    } else {
        threads.min(keys.len().max(1))
    };
    let worker_states: Arc<Vec<Mutex<PartitionWorkerState>>> = Arc::new(
        (0..worker_count)
            .map(|_| Mutex::new(PartitionWorkerState::default()))
            .collect(),
    );
    let (heartbeat_stop_tx, heartbeat_handle) = if runtime.heartbeat_seconds > 0 && total > 0 {
        use std::sync::mpsc::RecvTimeoutError;

        let (stop_tx, stop_rx) = std::sync::mpsc::channel::<()>();
        let done = Arc::clone(&done);
        let worker_states = Arc::clone(&worker_states);
        let heartbeat_seconds = runtime.heartbeat_seconds;
        let heartbeat_top = runtime.heartbeat_top.max(1);
        let handle = std::thread::spawn(move || {
            let mut last_done = done.load(Ordering::Relaxed);
            loop {
                match stop_rx.recv_timeout(Duration::from_secs(heartbeat_seconds)) {
                    Ok(()) | Err(RecvTimeoutError::Disconnected) => break,
                    Err(RecvTimeoutError::Timeout) => {}
                }

                let done_now = done.load(Ordering::Relaxed);
                eprintln!(
                    "heartbeat: {done_now}/{total} elapsed={:?}",
                    started.elapsed()
                );
                if done_now == last_done && done_now < total {
                    let mut inflight = Vec::new();
                    for state_lock in worker_states.iter() {
                        let Ok(state) = state_lock.lock() else {
                            continue;
                        };
                        let (Some(key), Some(started_at)) = (state.key.as_ref(), state.started_at)
                        else {
                            continue;
                        };
                        inflight.push((key.clone(), started_at.elapsed()));
                    }
                    if inflight.is_empty() {
                        eprintln!("heartbeat: no in-flight partitions (all workers idle?)");
                    } else {
                        inflight.sort_by(|left, right| right.1.cmp(&left.1));
                        let mut line = String::from("in_flight(top):");
                        for (key, duration) in inflight.into_iter().take(heartbeat_top) {
                            line.push(' ');
                            line.push_str(&format!("{key}={:.1}s", duration.as_secs_f64()));
                        }
                        eprintln!("{line}");
                    }
                }
                last_done = done_now;
                if done_now >= total {
                    break;
                }
            }
        });
        (Some(stop_tx), Some(handle))
    } else {
        (None, None)
    };

    let mut parts: Vec<Option<PartitionResult>> = (0..keys.len()).map(|_| None).collect();
    if threads == 1 || work.len() <= 1 {
        for item in work {
            let label = format!("{}:{}", item.key.chrom, item.key.strand.as_char());
            if let Ok(mut state) = worker_states[0].lock() {
                *state = PartitionWorkerState {
                    key: Some(label),
                    started_at: Some(Instant::now()),
                };
            }
            parts[item.index] = Some(process_partition(
                references,
                reads,
                &item.ref_indices,
                &item.read_indices,
                sw_score,
                batch_size,
                batch_rounds,
                name2_mode,
                sl_options,
                three_prime_options,
                junction_correction,
                runtime,
            ));
            if let Ok(mut state) = worker_states[0].lock() {
                *state = PartitionWorkerState::default();
            }
            done.fetch_add(1, Ordering::Relaxed);
        }
    } else {
        let queue = Arc::new(Mutex::new(work));
        let (tx, rx) = std::sync::mpsc::channel::<(usize, PartitionResult)>();

        std::thread::scope(|scope| {
            for worker_idx in 0..worker_count {
                let queue = Arc::clone(&queue);
                let tx = tx.clone();
                let done = Arc::clone(&done);
                let worker_states = Arc::clone(&worker_states);

                scope.spawn(move || loop {
                    let item = {
                        let mut guard = queue.lock().expect("work queue poisoned");
                        guard.pop()
                    };
                    let Some(item) = item else {
                        break;
                    };

                    let label = format!("{}:{}", item.key.chrom, item.key.strand.as_char());
                    if let Ok(mut state) = worker_states[worker_idx].lock() {
                        *state = PartitionWorkerState {
                            key: Some(label),
                            started_at: Some(Instant::now()),
                        };
                    }
                    let result = process_partition(
                        references,
                        reads,
                        &item.ref_indices,
                        &item.read_indices,
                        sw_score,
                        batch_size,
                        batch_rounds,
                        name2_mode,
                        sl_options,
                        three_prime_options,
                        junction_correction,
                        runtime,
                    );
                    if let Ok(mut state) = worker_states[worker_idx].lock() {
                        *state = PartitionWorkerState::default();
                    }
                    done.fetch_add(1, Ordering::Relaxed);
                    if tx.send((item.index, result)).is_err() {
                        break;
                    }
                });
            }
            drop(tx);

            for _ in 0..keys.len() {
                let (index, result) = rx.recv().expect("worker hung up");
                parts[index] = Some(result);
            }
        });
    }

    if let Some(tx) = heartbeat_stop_tx {
        let _ = tx.send(());
    }
    if let Some(handle) = heartbeat_handle {
        let _ = handle.join();
    }

    let mut downsampled_read_indices: Vec<usize> = Vec::new();
    for part in parts.into_iter().flatten() {
        all_isoforms.extend(part.isoforms);
        all_pairs.extend(part.pairs);
        represented_read_indices.extend(part.represented_read_indices);
        rare_read_indices.extend(part.rare_read_indices);
        unmatched_read_indices.extend(part.unmatched_read_indices);
        downsampled_read_indices.extend(part.downsampled_read_indices);
    }

    rare_read_indices.sort_unstable();
    unmatched_read_indices.sort_unstable();
    downsampled_read_indices.sort_unstable();
    let mut unused_read_indices = rare_read_indices.clone();
    unused_read_indices.extend(unmatched_read_indices.iter().copied());
    unused_read_indices.extend(downsampled_read_indices.iter().copied());
    unused_read_indices.sort_unstable();

    let unused_instance_set: HashSet<usize> = unused_read_indices.iter().copied().collect();
    assert_eq!(
        unused_instance_set.len(),
        unused_read_indices.len(),
        "junction clustering classified a read instance as unused more than once"
    );
    assert!(
        represented_read_indices.is_disjoint(&unused_instance_set),
        "junction clustering classified a read instance as both represented and unused"
    );
    assert!(
        represented_read_indices
            .iter()
            .chain(unused_instance_set.iter())
            .all(|idx| *idx < reads.len()),
        "junction clustering produced an out-of-range read instance"
    );
    assert_eq!(
        represented_read_indices.len() + unused_instance_set.len(),
        reads.len(),
        "junction clustering violated read-instance conservation"
    );

    all_pairs.sort_by(|left, right| left.0.cmp(&right.0).then_with(|| left.1.cmp(&right.1)));
    all_isoforms.sort_by(|left, right| left.name.cmp(&right.name));
    crate::identity::validate_isoform_ids(&all_isoforms)
        .map_err(crate::config::ParameterError::invalid_identity)?;
    let mut all_unused: Vec<Transcript> = unused_read_indices
        .iter()
        .map(|&idx| reads[idx].clone())
        .collect();
    all_unused.sort_by(crate::identity::transcript_order);
    let summary = JunctionClusterSummary {
        input_reads: reads.len(),
        represented_reads: represented_read_indices.len(),
        mapping_rows: all_pairs.len(),
        rare_reads: rare_read_indices.len(),
        unmatched_reads: unmatched_read_indices.len(),
        unused_reads: unused_read_indices.len(),
    };

    Ok((
        ClusterResult {
            isoforms: all_isoforms,
            read_to_isoform: all_pairs,
            unused: all_unused,
        },
        summary,
    ))
}

#[cfg(test)]
mod tests {
    use std::sync::atomic::{AtomicUsize, Ordering};

    use proptest::prelude::*;

    use crate::model::{Bed12Attrs, Coord, Interval, Strand, Transcript};

    use super::*;

    // Strong, compact raw chain behind a much weaker 5' extension. Test the
    // actual merge and memberships rather than just the count predicate.
    #[test]
    fn supported_suffix_keeps_two_chains_only_when_enabled() {
        for strand in [Strand::Plus, Strand::Minus] {
            for batch in [0, 4] {
                let orient = |x: &[(u32, u32)]| -> Vec<(u32, u32)> {
                    if strand == Strand::Plus {
                        x.to_vec()
                    } else {
                        x.iter().rev().map(|&(a, b)| (1000 - b, 1000 - a)).collect()
                    }
                };
                let short = orient(&[(296, 400), (500, 600), (700, 800)]);
                let long = orient(&[(100, 107), (300, 400), (500, 600), (700, 800)]);
                let mut originals: Vec<_> = (0..55)
                    .map(|i| {
                        let mut exons = if i < 50 { short.clone() } else { long.clone() };
                        // Several distinct spans force merging across batches.
                        if strand == Strand::Plus {
                            exons.last_mut().unwrap().1 -= i % 7;
                        } else {
                            exons[0].0 += i % 7;
                        }
                        make_tx(&format!("r{i}"), strand, &exons, "nanopore_read", 1)
                    })
                    .collect();
                if batch > 0 {
                    originals.reverse();
                }
                let raw: Vec<_> = originals
                    .iter()
                    .enumerate()
                    .map(|(i, t)| Track::read(t.clone(), i))
                    .collect();
                let shapes = read_shapes(&raw);
                let introns = intron_support(&raw, 5);
                let mut outside = HashSet::new();
                let keep = cluster_locus(
                    raw,
                    &originals,
                    &mut outside,
                    &shapes,
                    DEFAULT_SW_SCORE,
                    batch,
                    100,
                    SlMergeOptions::default(),
                    ThreePrimeMergeOptions::default(),
                    10,
                    &introns,
                );
                assert!(outside.is_empty());
                let mut by_size = HashMap::new();
                for track in &keep {
                    for r in &track.subreads {
                        if cfg!(feature = "protect-supported-subchains") {
                            assert_eq!(originals[r.index].introns(), track.tx.introns());
                        }
                    }
                    *by_size.entry(track.tx.exons.len()).or_insert(0usize) += track.subreads.len();
                }
                if cfg!(feature = "protect-supported-subchains") {
                    assert_eq!(by_size, HashMap::from([(3, 50), (4, 5)]));
                } else {
                    assert_eq!(by_size, HashMap::from([(4, 55)]));
                }
            }
        }
    }

    #[cfg(feature = "protect-supported-subchains")]
    #[test]
    fn supported_suffix_rejects_correction_only_votes_and_pools_containers() {
        let a = make_tx(
            "a",
            Strand::Plus,
            &[(296, 400), (500, 600)],
            "nanopore_read",
            1,
        );
        let b = make_tx(
            "b",
            Strand::Plus,
            &[(100, 107), (300, 400), (500, 600)],
            "nanopore_read",
            1,
        );
        let c = make_tx(
            "c",
            Strand::Plus,
            &[(110, 123), (300, 400), (500, 600)],
            "nanopore_read",
            1,
        );
        let different = make_tx(
            "d",
            Strand::Plus,
            &[(296, 402), (500, 600)],
            "nanopore_read",
            1,
        );
        let ok = |n: usize, corrected: usize, second: bool, reference: bool| {
            let mut originals = vec![a.clone(); n];
            let mut raw: Vec<_> = (0..n).map(|i| Track::read(a.clone(), i)).collect();
            for orig in originals.iter_mut().take(corrected) {
                *orig = different.clone();
            }
            raw.push(Track::read(b.clone(), originals.len()));
            originals.push(b.clone());
            if second {
                raw.push(Track::read(c.clone(), originals.len()));
                originals.push(c.clone());
            }
            if reference {
                raw.push(Track::reference(c.clone()));
            }
            supported_suffix::freeze(&mut raw, &originals, 15, 10, 5);
            raw[0].terminal_support.supported_suffix
        };
        assert!(ok(10, 0, false, false));
        assert!(!ok(10, 1, false, false));
        assert!(!ok(10, 0, true, false));
        assert!(ok(20, 0, true, false));
        assert!(!ok(100, 0, false, true));
    }

    #[test]
    fn name2_coverage_sum_is_independent_of_hash_iteration_order() {
        let expected = (1..=12)
            .map(|denominator| 1.0 / f64::from(denominator))
            .sum::<f64>();
        let expected_payload = format!("|{expected}");

        for _ in 0..64 {
            let mut tracks = (0..12)
                .map(|index| {
                    Track::reference(make_tx(
                        &format!("isoform_{index:02}"),
                        Strand::Plus,
                        &[(100, 200)],
                        "isoform_anno",
                        100,
                    ))
                })
                .collect::<Vec<_>>();
            for read_index in 0..12 {
                let instance = ReadInstance {
                    index: read_index,
                    name: format!("read_{read_index:02}"),
                };
                for track in tracks.iter_mut().take(read_index + 1) {
                    track.subreads.insert(instance.clone());
                }
            }

            update_name2(&mut tracks, Name2Mode::Coverage);
            assert_eq!(
                tracks[0].tx.metadata().name2_field(),
                Some(expected_payload.as_str())
            );
        }
    }

    fn make_tx(
        name: &str,
        strand: Strand,
        exons: &[(u32, u32)],
        ttype: &str,
        score: u32,
    ) -> Transcript {
        make_tx_on("chr1", name, strand, exons, ttype, score)
    }

    fn make_tx_on(
        chrom: &str,
        name: &str,
        strand: Strand,
        exons: &[(u32, u32)],
        ttype: &str,
        score: u32,
    ) -> Transcript {
        let tx_start = exons.iter().map(|(s, _)| *s).min().unwrap_or(0);
        let tx_end = exons.iter().map(|(_, e)| *e).max().unwrap_or(0);
        let exons = exons
            .iter()
            .map(|(s, e)| Interval::new(Coord::new(*s), Coord::new(*e)).unwrap())
            .collect::<Vec<_>>();

        Transcript::new(
            chrom.to_owned(),
            strand,
            Coord::new(tx_start),
            Coord::new(tx_end),
            name.to_owned(),
            exons,
            Bed12Attrs {
                score,
                thick_start: Coord::new(0),
                thick_end: Coord::new(0),
                item_rgb: "0".to_owned(),
                extra_fields: vec![
                    name.to_owned(),
                    "none".to_owned(),
                    "none".to_owned(),
                    "-1,".to_owned(),
                    ttype.to_owned(),
                    "none".to_owned(),
                    "none".to_owned(),
                    "none".to_owned(),
                ],
            },
        )
        .unwrap()
    }

    fn make_plain_tx_on(
        chrom: &str,
        name: &str,
        strand: Strand,
        exons: &[(u32, u32)],
        score: u32,
    ) -> Transcript {
        let tx_start = exons.iter().map(|(start, _)| *start).min().unwrap_or(0);
        let tx_end = exons.iter().map(|(_, end)| *end).max().unwrap_or(0);
        let exons = exons
            .iter()
            .map(|(start, end)| Interval::new(Coord::new(*start), Coord::new(*end)).unwrap())
            .collect::<Vec<_>>();

        Transcript::new(
            chrom.to_owned(),
            strand,
            Coord::new(tx_start),
            Coord::new(tx_end),
            name.to_owned(),
            exons,
            Bed12Attrs {
                score,
                thick_start: Coord::new(tx_start),
                thick_end: Coord::new(tx_end),
                item_rgb: "0".to_owned(),
                extra_fields: Vec::new(),
            },
        )
        .unwrap()
    }

    fn make_track(
        name: &str,
        strand: Strand,
        exons: &[(u32, u32)],
        ttype: &str,
        score: u32,
    ) -> Track {
        static NEXT_READ_INSTANCE: AtomicUsize = AtomicUsize::new(0);

        let tx = make_tx(name, strand, exons, ttype, score);
        if ttype == "isoform_anno" {
            Track::reference(tx)
        } else {
            Track::read(tx, NEXT_READ_INSTANCE.fetch_add(1, Ordering::Relaxed))
        }
    }

    fn has_subread(track: &Track, name: &str) -> bool {
        track.subreads.iter().any(|subread| subread.name == name)
    }

    fn cluster_with_summary(
        reads: &[Transcript],
        references: Option<&[Transcript]>,
    ) -> (ClusterResult, JunctionClusterSummary) {
        clusterj_with_options_and_summary(
            reads,
            references,
            1,
            DEFAULT_SW_SCORE,
            0,
            1,
            Name2Mode::Full,
            SlMergeOptions::default(),
            ThreePrimeMergeOptions::default(),
            JunctionCorrectionOptions::default(),
        )
    }

    fn mapped_isoform_id<'a>(result: &'a ClusterResult, read_id: &str) -> &'a str {
        result
            .read_to_isoform
            .iter()
            .find_map(|(mapped_read, isoform_id)| {
                (mapped_read == read_id).then_some(isoform_id.as_str())
            })
            .unwrap_or_else(|| panic!("missing mapping for read {read_id:?}"))
    }

    fn decoded_subreads(tx: &Transcript) -> HashSet<String> {
        crate::identity::decode_name2(
            tx.extra_fields
                .first()
                .map(String::as_str)
                .unwrap_or("none"),
        )
        .unwrap()
        .into_iter()
        .collect()
    }

    #[test]
    fn junction_simple_merge_matches_naive_on_suffix_and_equal_cases() {
        let mut tracks = vec![
            make_track(
                "short_equal",
                Strand::Plus,
                &[(120, 150), (200, 240)],
                "nanopore_read",
                0,
            ),
            make_track(
                "long_equal_1",
                Strand::Plus,
                &[(100, 150), (200, 260)],
                "nanopore_read",
                0,
            ),
            make_track(
                "long_equal_2",
                Strand::Plus,
                &[(90, 150), (200, 270)],
                "nanopore_read",
                0,
            ),
            make_track(
                "short_suffix",
                Strand::Plus,
                &[(200, 250), (300, 350)],
                "nanopore_read",
                0,
            ),
            make_track(
                "long_suffix",
                Strand::Plus,
                &[(100, 150), (200, 250), (300, 350)],
                "nanopore_read",
                0,
            ),
        ];

        let mut naive_tracks = tracks.clone();
        let keep_naive = junction_simple_merge_naive(&mut naive_tracks, 11);

        let keep_indexed = junction_simple_merge(&mut tracks, 11);

        assert_eq!(keep_indexed, keep_naive);
        assert_eq!(tracks.len(), naive_tracks.len());
        // Dropped intermediates defer membership materialization; retained
        // tracks must still match the eager-union oracle exactly.
        for idx in keep_indexed {
            assert_eq!(tracks[idx].subreads, naive_tracks[idx].subreads);
        }
    }

    #[test]
    fn deferred_memberships_preserve_diamond_paths_and_multiple_roots() {
        for strand in [Strand::Plus, Strand::Minus] {
            for single_exon in [false, true] {
                let mut tracks = [(100, 800), (80, 830), (60, 850), (0, 1000), (20, 980)]
                    .into_iter()
                    .enumerate()
                    .map(|(i, (start, end))| {
                        let exons = if single_exon {
                            vec![(start, end)]
                        } else {
                            vec![(start, 200), (500, end)]
                        };
                        let tx = mirrored_terminal_test_tx(
                            if i < 2 { "shared_name" } else { "other" },
                            strand,
                            &exons,
                            if i >= 3 {
                                "isoform_anno"
                            } else {
                                "nanopore_read"
                            },
                            0,
                        );
                        if i >= 3 {
                            Track::reference(tx)
                        } else {
                            Track::read(tx, i)
                        }
                    })
                    .collect::<Vec<_>>();
                let mut eager = tracks.clone();
                let expected_keep = junction_simple_merge_naive(&mut eager, -1);
                let keep = junction_simple_merge(&mut tracks, -1);
                assert_eq!(keep, vec![3, 4]);
                assert_eq!(keep, expected_keep);
                for i in keep {
                    assert_eq!(tracks[i].subreads, eager[i].subreads);
                    assert_eq!(tracks[i].subreads.len(), 3);
                    assert_eq!(
                        tracks[i]
                            .subreads
                            .iter()
                            .filter(|r| r.name == "shared_name")
                            .count(),
                        2
                    );
                }
            }
        }
    }

    #[test]
    fn exact_duplicate_target_pruning_matches_naive_kept_outputs() {
        let mut tracks = vec![
            make_track(
                "dup_a",
                Strand::Plus,
                &[(100, 110), (120, 130), (140, 150)],
                "nanopore_read",
                0,
            ),
            make_track(
                "longer_same_junction",
                Strand::Plus,
                &[(90, 110), (120, 130), (140, 160)],
                "nanopore_read",
                0,
            ),
            make_track(
                "dup_b",
                Strand::Plus,
                &[(100, 110), (120, 130), (140, 150)],
                "nanopore_read",
                0,
            ),
            make_track(
                "ref_same_junction",
                Strand::Plus,
                &[(95, 110), (120, 130), (140, 155)],
                "isoform_anno",
                100,
            ),
        ];

        let mut naive_tracks = tracks.clone();
        let keep_naive = junction_simple_merge_naive(&mut naive_tracks, 11);
        let keep_indexed = junction_simple_merge(&mut tracks, 11);

        assert_eq!(keep_indexed, keep_naive);
        for idx in keep_indexed {
            assert_eq!(tracks[idx].subreads, naive_tracks[idx].subreads);
        }
    }

    #[test]
    fn fuzzy_same_junction_merge_uses_offset() {
        let tracks = vec![
            make_track(
                "long_chain",
                Strand::Plus,
                &[(100, 150), (200, 250), (300, 350)],
                "nanopore_read",
                0,
            ),
            make_track(
                "near_chain",
                Strand::Plus,
                &[(102, 154), (204, 249), (304, 348)],
                "nanopore_read",
                0,
            ),
        ];

        let mut exact_tracks = tracks.clone();
        let keep_exact = junction_simple_merge_with_options(
            &mut exact_tracks,
            11,
            SlMergeOptions::default(),
            ThreePrimeMergeOptions::default(),
            0,
        );
        assert_eq!(keep_exact, vec![0, 1]);

        let mut fuzzy_tracks = tracks;
        let keep_fuzzy = junction_simple_merge_with_options(
            &mut fuzzy_tracks,
            11,
            SlMergeOptions::default(),
            ThreePrimeMergeOptions::default(),
            5,
        );
        assert_eq!(keep_fuzzy, vec![0]);
        assert!(has_subread(&fuzzy_tracks[0], "long_chain"));
        assert!(has_subread(&fuzzy_tracks[0], "near_chain"));
    }

    #[test]
    fn fuzzy_boundary_comparison_is_one_to_one() {
        let query = [99, 101, 111];
        let reference = [100, 110, 112];

        assert!(!junctions_equal(&query, &reference, 2));
        let (missed, extra) = compare_ei_by_boundary(&query, &reference, 2);
        assert_eq!(missed.len(), 1);
        assert_eq!(extra.len(), 1);
    }

    #[test]
    fn clusterj_fuzzy_same_junction_uses_junction_correction_offset() {
        let refs = vec![make_tx(
            "ref_anchor",
            Strand::Plus,
            &[(50, 500)],
            "isoform_anno",
            100,
        )];
        let reads = vec![
            make_tx(
                "long_chain",
                Strand::Plus,
                &[(100, 150), (200, 250), (300, 350)],
                "nanopore_read",
                1,
            ),
            make_tx(
                "near_chain",
                Strand::Plus,
                &[(102, 154), (204, 249), (304, 348)],
                "nanopore_read",
                1,
            ),
        ];

        let exact = clusterj_with_options(
            &reads,
            Some(&refs),
            1,
            11,
            0,
            1,
            Name2Mode::Full,
            SlMergeOptions::default(),
            ThreePrimeMergeOptions::default(),
            JunctionCorrectionOptions {
                min_support: 1,
                offset: 0,
            },
        );
        let exact_targets: HashSet<_> = exact
            .read_to_isoform
            .iter()
            .filter(|(read, _)| read == "long_chain" || read == "near_chain")
            .map(|(_, isoform)| isoform.as_str())
            .collect();
        assert_eq!(exact_targets.len(), 2);
        assert!(exact_targets
            .iter()
            .all(|id| id.starts_with(crate::identity::NOVEL_ISOFORM_PREFIX)));

        let fuzzy = clusterj_with_options(
            &reads,
            Some(&refs),
            1,
            11,
            0,
            1,
            Name2Mode::Full,
            SlMergeOptions::default(),
            ThreePrimeMergeOptions::default(),
            JunctionCorrectionOptions {
                min_support: 1,
                offset: 5,
            },
        );
        let fuzzy_targets: HashSet<_> = fuzzy
            .read_to_isoform
            .iter()
            .filter(|(read, _)| read == "long_chain" || read == "near_chain")
            .map(|(_, isoform)| isoform.as_str())
            .collect();
        assert_eq!(fuzzy_targets.len(), 1);
        assert_eq!(
            mapped_isoform_id(&fuzzy, "near_chain"),
            mapped_isoform_id(&fuzzy, "long_chain")
        );
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(64))]

        #[test]
        fn junction_simple_merge_matches_naive_on_random_inputs(
            strand in prop_oneof![Just(Strand::Plus), Just(Strand::Minus)],
            params in prop::collection::vec(
                (
                    1usize..=4,
                    0u32..=500,
                    5u32..=50,
                    0u32..=50,
                    any::<bool>(),
                    0u32..=150,
                ),
                1..=20,
            ),
        ) {
            let mut tracks = Vec::with_capacity(params.len());
            for (idx, (exon_count, tx_start, exon_len, gap_len, is_ref, score)) in params.into_iter().enumerate() {
                let mut exons = Vec::with_capacity(exon_count);
                let mut cursor = tx_start;
                for _ in 0..exon_count {
                    let start = cursor;
                    let end = cursor + exon_len;
                    exons.push((start, end));
                    cursor = end + gap_len;
                }

                let name = format!("t{idx}");
                let ttype = if is_ref { "isoform_anno" } else { "nanopore_read" };
                tracks.push(make_track(&name, strand, &exons, ttype, score));
            }

            let mut naive_tracks = tracks.clone();
            let keep_naive = junction_simple_merge_naive(&mut naive_tracks, 11);

            let keep_indexed = junction_simple_merge(&mut tracks, 11);

            prop_assert_eq!(&keep_indexed, &keep_naive);
            prop_assert_eq!(tracks.len(), naive_tracks.len());
            for idx in keep_indexed {
                let (indexed, naive) = (&tracks[idx], &naive_tracks[idx]);
                prop_assert_eq!(&indexed.subreads, &naive.subreads);
                prop_assert_eq!(indexed.terminal_support.protected_five_prime, naive.terminal_support.protected_five_prime);
                prop_assert_eq!(indexed.terminal_support.protected_three_prime, naive.terminal_support.protected_three_prime);
            }
        }
    }

    #[test]
    fn junction_correction_snaps_low_coverage_sites_and_rebuilds_exons() {
        let reference = make_tx(
            "ref",
            Strand::Plus,
            &[(100, 110), (200, 210)],
            "isoform_anno",
            100,
        );
        let read = make_tx(
            "read",
            Strand::Plus,
            &[(100, 111), (201, 210)],
            "nanopore_read",
            1,
        );

        let tracks = vec![Track::reference(reference), Track::read(read, 0)];
        let (corrected, rare) = flow_junction_correct(tracks, 2, 10);
        assert!(rare.is_empty());

        let corrected_read = corrected
            .iter()
            .find(|track| track.tx.name == "read")
            .expect("corrected read missing");

        let expected = vec![
            Interval::new(Coord::new(100), Coord::new(110)).unwrap(),
            Interval::new(Coord::new(200), Coord::new(210)).unwrap(),
        ];
        assert_eq!(corrected_read.tx.exons, expected);
        assert_eq!(
            corrected_read.tx.metadata().transcript_type(),
            Some("nanopore_read_corrected")
        );
    }

    #[test]
    fn junction_correction_sends_uncorrectable_reads_to_unused() {
        let reference = make_tx(
            "ref",
            Strand::Plus,
            &[(100, 110), (200, 210)],
            "isoform_anno",
            100,
        );
        let read = make_tx(
            "read_uncorrectable",
            Strand::Plus,
            &[(100, 150), (201, 210)],
            "nanopore_read",
            1,
        );

        let tracks = vec![Track::reference(reference), Track::read(read, 0)];
        let (corrected, rare) = flow_junction_correct(tracks, 2, 10);

        assert!(rare
            .iter()
            .any(|track| track.tx.name == "read_uncorrectable"));
        assert!(!corrected
            .iter()
            .any(|track| track.tx.name == "read_uncorrectable"));
    }

    #[test]
    fn junction_correction_rejects_a_snap_outside_the_read_span() {
        let reference = make_tx(
            "ref",
            Strand::Plus,
            &[(80, 90), (200, 220)],
            "isoform_anno",
            100,
        );
        let read = make_tx(
            "read",
            Strand::Plus,
            &[(100, 101), (201, 210)],
            "nanopore_read",
            100,
        );
        let original_exons = read.exons.clone();

        let tracks = vec![Track::reference(reference), Track::read(read, 0)];
        let (corrected, rare) = flow_junction_correct(tracks, 5, 15);

        assert_eq!(
            corrected
                .iter()
                .map(|track| track.tx.name.as_str())
                .collect::<Vec<_>>(),
            ["ref"]
        );
        assert_eq!(rare.len(), 1);
        assert_eq!(rare[0].tx.name, "read");
        assert_eq!(rare[0].tx.exons, original_exons);
    }

    #[test]
    fn corrected_junction_rebuild_rejects_duplicate_boundaries() {
        assert!(rebuild_exons_from_boundaries(
            Coord::new(100),
            Coord::new(210),
            &[110, 110, 200, 200],
        )
        .is_none());
    }

    #[test]
    fn clusterj_junction_correction_offset_controls_nearby_snap() {
        let refs = vec![make_tx(
            "ref",
            Strand::Plus,
            &[(100, 110), (200, 250)],
            "isoform_anno",
            100,
        )];
        let reads = vec![make_tx(
            "read_near",
            Strand::Plus,
            &[(100, 123), (213, 250)],
            "nanopore_read",
            1,
        )];

        let default_offset = clusterj_with_options(
            &reads,
            Some(&refs),
            1,
            11,
            0,
            1,
            Name2Mode::Full,
            SlMergeOptions::default(),
            ThreePrimeMergeOptions::default(),
            JunctionCorrectionOptions {
                min_support: 2,
                offset: 10,
            },
        );
        assert!(default_offset
            .unused
            .iter()
            .any(|tx| tx.name == "read_near"));

        let widened_offset = clusterj_with_options(
            &reads,
            Some(&refs),
            1,
            11,
            0,
            1,
            Name2Mode::Full,
            SlMergeOptions::default(),
            ThreePrimeMergeOptions::default(),
            JunctionCorrectionOptions {
                min_support: 2,
                offset: 15,
            },
        );
        assert!(widened_offset.unused.is_empty());
        assert!(widened_offset
            .read_to_isoform
            .iter()
            .any(|(read, _)| read == "read_near"));
    }

    #[test]
    fn clusterj_junction_correction_min_support_controls_novel_junction_retention() {
        let refs = vec![make_tx(
            "ref",
            Strand::Plus,
            &[(100, 110), (200, 250)],
            "isoform_anno",
            100,
        )];
        let reads = vec![
            make_tx(
                "read_novel_a",
                Strand::Plus,
                &[(100, 150), (250, 300)],
                "nanopore_read",
                1,
            ),
            make_tx(
                "read_novel_b",
                Strand::Plus,
                &[(100, 150), (250, 300)],
                "nanopore_read",
                1,
            ),
        ];

        let supported = clusterj_with_options(
            &reads,
            Some(&refs),
            1,
            11,
            0,
            1,
            Name2Mode::Full,
            SlMergeOptions::default(),
            ThreePrimeMergeOptions::default(),
            JunctionCorrectionOptions {
                min_support: 2,
                offset: 10,
            },
        );
        assert!(supported.unused.is_empty());

        let unsupported = clusterj_with_options(
            &reads,
            Some(&refs),
            1,
            11,
            0,
            1,
            Name2Mode::Full,
            SlMergeOptions::default(),
            ThreePrimeMergeOptions::default(),
            JunctionCorrectionOptions {
                min_support: 3,
                offset: 10,
            },
        );
        let unused_names: HashSet<&str> = unsupported
            .unused
            .iter()
            .map(|tx| tx.name.as_str())
            .collect();
        assert!(unused_names.contains("read_novel_a"));
        assert!(unused_names.contains("read_novel_b"));
    }

    #[test]
    fn retained_read_isoform_counts_itself() {
        let refs = vec![make_tx(
            "ref1",
            Strand::Plus,
            &[(100, 200)],
            "isoform_anno",
            100,
        )];
        let reads = vec![make_tx(
            "read1",
            Strand::Plus,
            &[(50, 150)],
            "nanopore_read",
            1,
        )];

        let result = clusterj_with_name2_mode(&reads, Some(&refs), 1, 11, 0, 1, Name2Mode::Full);
        assert!(result.unused.is_empty());

        let stable_id = mapped_isoform_id(&result, "read1").to_owned();
        assert!(stable_id.starts_with(crate::identity::NOVEL_ISOFORM_PREFIX));

        let read_isoform = result
            .isoforms
            .iter()
            .find(|tx| tx.name == stable_id)
            .expect("read isoform missing");
        let name2 = read_isoform
            .extra_fields
            .first()
            .map(String::as_str)
            .unwrap_or("");
        assert!(name2.starts_with("tc_name2_v1:"));
        assert!(decoded_subreads(read_isoform).contains("read1"));

        let counts = crate::count::count_by_subreads(&result.isoforms, &refs).unwrap();
        let read_count = counts
            .iter()
            .find(|record| record.isoform_id == stable_id)
            .expect("missing count record for read isoform");
        assert!((read_count.count - 1.0).abs() < 1e-9);
    }

    #[test]
    fn name2_mode_coverage_writes_only_coverage_but_keeps_mapping() {
        let refs = vec![make_tx(
            "ref1",
            Strand::Plus,
            &[(100, 200)],
            "isoform_anno",
            100,
        )];
        let reads = vec![make_tx(
            "read1",
            Strand::Plus,
            &[(50, 150)],
            "nanopore_read",
            1,
        )];

        let result =
            clusterj_with_name2_mode(&reads, Some(&refs), 1, 11, 0, 1, Name2Mode::Coverage);
        let stable_id = mapped_isoform_id(&result, "read1").to_owned();
        let read_isoform = result
            .isoforms
            .iter()
            .find(|tx| tx.name == stable_id)
            .expect("read isoform missing");
        let name2 = read_isoform
            .extra_fields
            .first()
            .map(String::as_str)
            .unwrap_or("");
        assert!(name2.starts_with('|'));
        assert!(!name2.contains("read1"));
        assert!(stable_id.starts_with(crate::identity::NOVEL_ISOFORM_PREFIX));
    }

    #[test]
    fn name2_mode_none_disables_subread_payload() {
        let refs = vec![make_tx(
            "ref1",
            Strand::Plus,
            &[(100, 200)],
            "isoform_anno",
            100,
        )];
        let reads = vec![make_tx(
            "read1",
            Strand::Plus,
            &[(50, 150)],
            "nanopore_read",
            1,
        )];

        let result = clusterj_with_name2_mode(&reads, Some(&refs), 1, 11, 0, 1, Name2Mode::None);
        let stable_id = mapped_isoform_id(&result, "read1").to_owned();
        let read_isoform = result
            .isoforms
            .iter()
            .find(|tx| tx.name == stable_id)
            .expect("read isoform missing");
        let name2 = read_isoform
            .extra_fields
            .first()
            .map(String::as_str)
            .unwrap_or("");
        assert_eq!(name2, "none");
        assert!(stable_id.starts_with(crate::identity::NOVEL_ISOFORM_PREFIX));
    }

    #[test]
    fn merges_5prime_truncations_into_multiple_compatible_tracks() {
        let refs = vec![
            make_tx(
                "ref_a",
                Strand::Plus,
                &[(100, 110), (120, 130), (140, 150)],
                "isoform_anno",
                100,
            ),
            make_tx(
                "ref_b",
                Strand::Plus,
                &[(80, 90), (100, 110), (120, 130), (140, 150)],
                "isoform_anno",
                100,
            ),
        ];
        let reads = vec![make_tx(
            "read_trunc",
            Strand::Plus,
            &[(120, 130), (140, 150)],
            "nanopore_read",
            1,
        )];

        let result = clusterj_with_name2_mode(&reads, Some(&refs), 1, 11, 0, 1, Name2Mode::Full);
        assert_eq!(result.unused.len(), 0);

        let iso_names: HashSet<_> = result.isoforms.iter().map(|tx| tx.name.as_str()).collect();
        assert!(iso_names.contains("ref_a"));
        assert!(iso_names.contains("ref_b"));
        assert!(!iso_names.contains("read_trunc"));

        let subread_sets: HashMap<&str, HashSet<String>> = result
            .isoforms
            .iter()
            .map(|tx| (tx.name.as_str(), decoded_subreads(tx)))
            .collect();

        assert!(subread_sets.get("ref_a").unwrap().contains("read_trunc"));
        assert!(subread_sets.get("ref_b").unwrap().contains("read_trunc"));
    }

    #[test]
    fn sl_supported_same_5prime_single_exon_reads_still_merge() {
        let mut tracks = vec![
            make_track("long_sl", Strand::Plus, &[(100, 200)], "nanopore_read", 12),
            make_track("short_sl", Strand::Plus, &[(105, 180)], "nanopore_read", 12),
            make_track("same_sl", Strand::Plus, &[(100, 200)], "nanopore_read", 12),
        ];

        let keep = junction_simple_merge(&mut tracks, 11);

        assert_eq!(keep, vec![2]);
        assert!(has_subread(&tracks[2], "long_sl"));
        assert!(has_subread(&tracks[2], "short_sl"));
        assert!(has_subread(&tracks[2], "same_sl"));
    }

    #[test]
    fn sl_supported_same_junction_reads_merge_with_small_5prime_offset() {
        let mut tracks = vec![
            make_track(
                "long_sl",
                Strand::Plus,
                &[(100, 110), (120, 130), (140, 160)],
                "nanopore_read",
                12,
            ),
            make_track(
                "short_sl",
                Strand::Plus,
                &[(105, 110), (120, 130), (140, 150)],
                "nanopore_read",
                12,
            ),
        ];

        let keep = junction_simple_merge(&mut tracks, 11);

        assert_eq!(keep, vec![0]);
        assert!(has_subread(&tracks[0], "long_sl"));
        assert!(has_subread(&tracks[0], "short_sl"));
    }

    #[test]
    fn sl_supported_same_junction_singleton_large_5prime_offset_merges() {
        let mut tracks = vec![
            make_track(
                "long_sl",
                Strand::Plus,
                &[(50, 110), (120, 130), (140, 160)],
                "nanopore_read",
                12,
            ),
            make_track(
                "short_sl",
                Strand::Plus,
                &[(85, 110), (120, 130), (140, 150)],
                "nanopore_read",
                12,
            ),
        ];

        let keep = junction_simple_merge(&mut tracks, 11);

        assert_eq!(keep, vec![0]);
        assert!(has_subread(&tracks[0], "short_sl"));
    }

    #[test]
    fn sl_supported_same_junction_cluster_with_large_5prime_offset_is_retained() {
        let refs = vec![make_tx(
            "ref",
            Strand::Plus,
            &[(100, 110), (120, 130), (140, 150)],
            "isoform_anno",
            100,
        )];
        let reads = vec![
            make_tx(
                "alt_sl_a",
                Strand::Plus,
                &[(50, 110), (120, 130), (140, 150)],
                "nanopore_read",
                12,
            ),
            make_tx(
                "alt_sl_b",
                Strand::Plus,
                &[(52, 110), (120, 130), (140, 150)],
                "nanopore_read",
                12,
            ),
        ];

        let result = clusterj_with_name2_mode(&reads, Some(&refs), 1, 11, 0, 1, Name2Mode::Full);
        let iso_names: HashSet<_> = result.isoforms.iter().map(|tx| tx.name.as_str()).collect();

        assert!(iso_names.contains("ref"));
        let retained = mapped_isoform_id(&result, "alt_sl_a");
        assert_eq!(retained, mapped_isoform_id(&result, "alt_sl_b"));
        assert!(retained.starts_with(crate::identity::NOVEL_ISOFORM_PREFIX));
        assert!(iso_names.contains(retained));
    }

    #[test]
    fn supported_same_junction_three_prime_cluster_is_retained() {
        let refs = vec![make_tx(
            "ref",
            Strand::Minus,
            &[(100, 200), (300, 350), (400, 500)],
            "isoform_anno",
            100,
        )];
        let reads = vec![
            make_tx(
                "early_stop_a",
                Strand::Minus,
                &[(160, 200), (300, 350), (400, 500)],
                "nanopore_read",
                0,
            ),
            make_tx(
                "early_stop_b",
                Strand::Minus,
                &[(162, 200), (300, 350), (400, 500)],
                "nanopore_read",
                0,
            ),
            make_tx(
                "early_stop_c",
                Strand::Minus,
                &[(164, 200), (300, 350), (400, 500)],
                "nanopore_read",
                0,
            ),
            make_tx(
                "early_stop_d",
                Strand::Minus,
                &[(166, 200), (300, 350), (400, 500)],
                "nanopore_read",
                0,
            ),
            make_tx(
                "early_stop_e",
                Strand::Minus,
                &[(168, 200), (300, 350), (400, 500)],
                "nanopore_read",
                0,
            ),
        ];

        let result = clusterj_with_name2_mode(&reads, Some(&refs), 1, 11, 0, 1, Name2Mode::Full);
        let iso_names: HashSet<_> = result.isoforms.iter().map(|tx| tx.name.as_str()).collect();

        assert!(iso_names.contains("ref"));
        let retained = mapped_isoform_id(&result, "early_stop_a");
        assert!(retained.starts_with(crate::identity::NOVEL_ISOFORM_PREFIX));
        for read in [
            "early_stop_b",
            "early_stop_c",
            "early_stop_d",
            "early_stop_e",
        ] {
            assert_eq!(mapped_isoform_id(&result, read), retained);
        }

        let early_stop_tx = result
            .isoforms
            .iter()
            .find(|tx| tx.name == retained)
            .expect("early-stop isoform missing");
        let early_stop_reads = decoded_subreads(early_stop_tx);
        assert!(early_stop_reads.contains("early_stop_b"));
        assert!(early_stop_reads.contains("early_stop_e"));
    }

    fn mirrored_terminal_test_tx(
        name: &str,
        strand: Strand,
        exons: &[(u32, u32)],
        ttype: &str,
        score: u32,
    ) -> Transcript {
        let mirrored;
        let exons = if strand == Strand::Minus {
            mirrored = exons
                .iter()
                .rev()
                .map(|&(start, end)| (2000 - end, 2000 - start))
                .collect::<Vec<_>>();
            &mirrored
        } else {
            exons
        };
        make_tx(name, strand, exons, ttype, score)
    }

    #[test]
    fn terminal_evidence_same_structure_sl_is_order_independent() {
        for strand in [Strand::Plus, Strand::Minus] {
            let reference = mirrored_terminal_test_tx(
                "ref",
                strand,
                &[(0, 200), (500, 1000)],
                "isoform_anno",
                100,
            );
            let reads = [12, 12, 0]
                .into_iter()
                .enumerate()
                .map(|(i, score)| {
                    mirrored_terminal_test_tx(
                        &format!("read_{i}"),
                        strand,
                        &[(100, 200), (500, 1000)],
                        "nanopore_read",
                        score,
                    )
                })
                .collect::<Vec<_>>();
            let expected_id = crate::identity::novel_isoform_id(&reads[0]);
            let mut expected = None;
            for order in [
                [0, 1, 2],
                [0, 2, 1],
                [1, 0, 2],
                [1, 2, 0],
                [2, 0, 1],
                [2, 1, 0],
            ] {
                let permuted = order.map(|i| reads[i].clone());
                for batch in [0, 1, 2, 3, 500] {
                    let actual = clusterj(
                        &permuted,
                        Some(std::slice::from_ref(&reference)),
                        1,
                        11,
                        batch,
                        100,
                    );
                    assert_eq!(
                        actual.isoforms.len(),
                        2,
                        "{strand:?} {order:?} batch={batch}"
                    );
                    assert_eq!(
                        actual.read_to_isoform,
                        reads
                            .iter()
                            .map(|r| (r.name.clone(), expected_id.clone()))
                            .collect::<Vec<_>>()
                    );
                    assert!(actual.unused.is_empty());
                    if let Some(ref isoforms) = expected {
                        assert_eq!(&actual.isoforms, isoforms);
                    } else {
                        expected = Some(actual.isoforms);
                    }
                }
            }
        }
    }

    #[test]
    fn terminal_evidence_single_sl_is_not_upgraded_by_ordinary_duplicates() {
        let reference = make_tx(
            "ref",
            Strand::Plus,
            &[(0, 200), (500, 1000)],
            "isoform_anno",
            100,
        );
        let reads = (0..8)
            .map(|i| {
                make_tx(
                    &format!("read_{i}"),
                    Strand::Plus,
                    &[(100, 200), (500, 1000)],
                    "nanopore_read",
                    if i == 0 { 12 } else { 0 },
                )
            })
            .collect::<Vec<_>>();
        for batch in [0, 1, 3, 500] {
            let actual = clusterj(
                &reads,
                Some(std::slice::from_ref(&reference)),
                1,
                11,
                batch,
                100,
            );
            assert_eq!(actual.isoforms.len(), 1);
            assert_eq!(actual.read_to_isoform.len(), reads.len());
            assert!(actual
                .read_to_isoform
                .iter()
                .all(|(_, target)| target == "ref"));
            assert!(actual.unused.is_empty());
        }
    }

    #[test]
    fn terminal_evidence_three_prime_cannot_escape_through_singleton() {
        for strand in [Strand::Plus, Strand::Minus] {
            let reference = mirrored_terminal_test_tx(
                "ref",
                strand,
                &[(0, 200), (500, 1000)],
                "isoform_anno",
                100,
            );
            let mut reads = (0..5)
                .map(|i| {
                    mirrored_terminal_test_tx(
                        &format!("alt_{i}"),
                        strand,
                        &[(100, 200), (500, 800)],
                        "nanopore_read",
                        0,
                    )
                })
                .collect::<Vec<_>>();
            let expected_id = crate::identity::novel_isoform_id(&reads[0]);
            for singleton in [false, true] {
                if singleton {
                    reads.push(mirrored_terminal_test_tx(
                        "singleton",
                        strand,
                        &[(100, 200), (500, 830)],
                        "nanopore_read",
                        0,
                    ));
                }
                for batch in [0, 1, 2, 3, 500] {
                    let actual = clusterj(
                        &reads,
                        Some(std::slice::from_ref(&reference)),
                        1,
                        -1,
                        batch,
                        100,
                    );
                    assert_eq!(
                        actual.isoforms.len(),
                        2,
                        "{strand:?} singleton={singleton} batch={batch}"
                    );
                    for i in 0..5 {
                        assert_eq!(mapped_isoform_id(&actual, &format!("alt_{i}")), expected_id);
                    }
                    assert!(actual.unused.is_empty());
                }
            }
        }
    }

    #[test]
    fn terminal_evidence_three_prime_cannot_drift_through_supported_containers() {
        for strand in [Strand::Plus, Strand::Minus] {
            let reference = mirrored_terminal_test_tx(
                "ref",
                strand,
                &[(0, 200), (500, 920)],
                "isoform_anno",
                100,
            );
            let reads = [800, 840, 880]
                .into_iter()
                .flat_map(|end| {
                    (0..5).map(move |i| {
                        mirrored_terminal_test_tx(
                            &format!("end_{end}_{i}"),
                            strand,
                            &[(100, 200), (500, end)],
                            "nanopore_read",
                            0,
                        )
                    })
                })
                .collect::<Vec<_>>();
            for batch in [0, 1, 2, 5, 500] {
                let actual = clusterj(
                    &reads,
                    Some(std::slice::from_ref(&reference)),
                    1,
                    -1,
                    batch,
                    100,
                );
                assert!(actual.unused.is_empty());
                for read in &reads {
                    for (_, target) in actual
                        .read_to_isoform
                        .iter()
                        .filter(|(name, _)| name == &read.name)
                    {
                        let tx = actual
                            .isoforms
                            .iter()
                            .find(|tx| &tx.name == target)
                            .unwrap();
                        assert!(
                            three_prime_end_delta(read, tx).unwrap() <= 50,
                            "{} escaped to {} {strand:?} batch={batch}",
                            read.name,
                            target
                        );
                    }
                }
                assert!(actual.isoforms.len() > 1);
            }
        }
    }

    #[test]
    fn terminal_evidence_sl_cannot_drift_or_disappear_in_ordinary_container() {
        for strand in [Strand::Plus, Strand::Minus] {
            let reference = mirrored_terminal_test_tx(
                "ref",
                strand,
                &[(0, 200), (500, 1000)],
                "isoform_anno",
                100,
            );
            // All endpoints have the same independently supported 3' end;
            // only the SL 5' protection can stop this gradual shift.
            let reads = [60, 40, 20]
                .into_iter()
                .flat_map(|start| {
                    (0..2).map(move |i| {
                        mirrored_terminal_test_tx(
                            &format!("start_{start}_{i}"),
                            strand,
                            &[(start, 200), (500, 1000)],
                            "nanopore_read",
                            12,
                        )
                    })
                })
                .collect::<Vec<_>>();
            for batch in [0, 1, 2, 500] {
                let actual = clusterj(
                    &reads,
                    Some(std::slice::from_ref(&reference)),
                    1,
                    11,
                    batch,
                    100,
                );
                for read in &reads {
                    let targets = actual
                        .read_to_isoform
                        .iter()
                        .filter(|(name, _)| name == &read.name)
                        .collect::<Vec<_>>();
                    assert!(!targets.is_empty());
                    for (_, target) in targets {
                        let tx = actual
                            .isoforms
                            .iter()
                            .find(|tx| &tx.name == target)
                            .unwrap();
                        assert!(five_prime_end_delta(read, tx).unwrap() <= 25);
                    }
                }
                assert!(actual.unused.is_empty());
            }

            let mut reads = (0..2)
                .map(|i| {
                    mirrored_terminal_test_tx(
                        &format!("sl_{i}"),
                        strand,
                        &[(100, 200), (500, 800)],
                        "nanopore_read",
                        12,
                    )
                })
                .collect::<Vec<_>>();
            reads.push(mirrored_terminal_test_tx(
                "ordinary",
                strand,
                &[(80, 200), (500, 830)],
                "nanopore_read",
                0,
            ));
            for batch in [0, 1, 2, 500] {
                let actual = clusterj(
                    &reads,
                    Some(std::slice::from_ref(&reference)),
                    1,
                    11,
                    batch,
                    100,
                );
                for read in &reads[..2] {
                    let target = mapped_isoform_id(&actual, &read.name);
                    let tx = actual.isoforms.iter().find(|tx| tx.name == target).unwrap();
                    assert!(five_prime_end_delta(read, tx).unwrap() <= 25);
                }
                assert!(actual.unused.is_empty());
            }
        }
    }

    #[test]
    fn terminal_evidence_coalescing_respects_identity_and_raw_metadata() {
        let tx = make_tx(
            "same_name",
            Strand::Plus,
            &[(100, 200), (500, 800)],
            "nanopore_read",
            12,
        );
        let mut other_metadata = tx.clone();
        other_metadata.item_rgb = "255,0,0".into();
        let mut other_gene = tx.clone();
        other_gene.metadata_mut().set_gene_id("other_gene");
        let mut expected = None;
        for reverse in [false, true] {
            let mut tracks = vec![
                Track::read(tx.clone(), 0),
                Track::read(other_metadata.clone(), 1),
                Track::read(other_gene.clone(), 2),
                Track::reference(tx.clone()),
            ];
            if reverse {
                tracks.reverse();
            }
            freeze_terminal_cluster_support(
                &mut tracks,
                11,
                SlMergeOptions::default(),
                ThreePrimeMergeOptions::default(),
            );
            let junctions = tracks
                .iter()
                .map(|track| junction_positions(&track.tx))
                .collect::<Vec<_>>();
            let refs = tracks.iter().map(Track::is_reference).collect::<Vec<_>>();
            let dropped = coalesce_exact_duplicate_reads(&mut tracks, &junctions, &refs);
            let mut kept = tracks
                .into_iter()
                .zip(dropped)
                .filter_map(|(track, dropped)| (!dropped).then_some(track))
                .collect::<Vec<_>>();
            assert_eq!(kept.len(), 3);
            assert_eq!(kept.iter().filter(|track| track.is_reference()).count(), 1);
            assert_eq!(
                kept.iter().map(|track| track.subreads.len()).sum::<usize>(),
                3
            );
            kept.sort_by(preferred_read_order);
            let serialized = kept.into_iter().map(|track| track.tx).collect::<Vec<_>>();
            if let Some(ref expected) = expected {
                assert_eq!(&serialized, expected);
            } else {
                expected = Some(serialized);
            }
        }
    }

    #[test]
    fn terminal_evidence_truncated_chain_does_not_donate_three_prime_support() {
        let mut tracks = (0..5)
            .map(|i| {
                make_track(
                    &format!("partial_{i}"),
                    Strand::Plus,
                    &[(300, 400), (500, 800)],
                    "nanopore_read",
                    0,
                )
            })
            .collect::<Vec<_>>();
        tracks.push(make_track(
            "long",
            Strand::Plus,
            &[(0, 200), (300, 400), (500, 1000)],
            "nanopore_read",
            0,
        ));
        freeze_terminal_cluster_support(
            &mut tracks,
            -1,
            SlMergeOptions::default(),
            ThreePrimeMergeOptions::default(),
        );
        assert!(tracks[0].terminal_support.protected_three_prime.is_some());
        let introns = intron_support(&tracks, DEFAULT_JUNCTION_CORRECTION_MIN_SUPPORT);
        let keep = junction_simple_merge_with_frozen_support(
            &mut tracks,
            SlMergeOptions::default(),
            ThreePrimeMergeOptions::default(),
            0,
            &introns,
        );
        assert_eq!(keep, vec![5]);
        assert_eq!(tracks[5].subreads.len(), 6);
        assert!(tracks[5].terminal_support.three_prime_site.is_none());
        assert!(tracks[5].terminal_support.protected_three_prime.is_none());
    }

    #[test]
    fn batching_preserves_locus_wide_terminal_support() {
        for strand in [Strand::Plus, Strand::Minus] {
            // The 3' cluster straddles the default batch boundary as 2 + 3
            // reads. SL support also straddles a boundary when batches have
            // one read. Both must be based on the complete corrected locus.
            for (label, full_count, alt_count, alt_end, sw_score, alt_score) in [
                ("three_prime", 498, 5, 800, -1, 0),
                ("sl", 499, 2, 1000, 11, 12),
            ] {
                let refs = vec![mirrored_terminal_test_tx(
                    "ref",
                    strand,
                    &[(0, 200), (500, 1000)],
                    "isoform_anno",
                    100,
                )];
                let mut reads = (0..full_count)
                    .map(|index| {
                        mirrored_terminal_test_tx(
                            &format!("full_{index}"),
                            strand,
                            &[(0, 200), (500, 1000)],
                            "nanopore_read",
                            0,
                        )
                    })
                    .collect::<Vec<_>>();
                reads.extend((0..alt_count).map(|index| {
                    mirrored_terminal_test_tx(
                        &format!("alt_{index}"),
                        strand,
                        &[(100, 200), (500, alt_end)],
                        "nanopore_read",
                        alt_score,
                    )
                }));
                let expected = clusterj_with_name2_mode(
                    &reads,
                    Some(&refs),
                    1,
                    sw_score,
                    0,
                    100,
                    Name2Mode::Full,
                );
                assert_eq!(expected.isoforms.len(), 2, "{label} {strand:?}");
                assert_eq!(expected.read_to_isoform.len(), reads.len());
                assert!(expected.unused.is_empty());
                let alt_id = mapped_isoform_id(&expected, "alt_0");
                assert_ne!(alt_id, "ref");
                for index in 0..alt_count {
                    assert_eq!(
                        mapped_isoform_id(&expected, &format!("alt_{index}")),
                        alt_id
                    );
                }

                for reverse in [false, true] {
                    if reverse {
                        reads.reverse();
                    }
                    for batch_size in [1, 499, 500, 501] {
                        let actual = clusterj_with_name2_mode(
                            &reads,
                            Some(&refs),
                            1,
                            sw_score,
                            batch_size,
                            100,
                            Name2Mode::Full,
                        );
                        assert_eq!(
                            actual.isoforms, expected.isoforms,
                            "{label} {strand:?} batch={batch_size} reverse={reverse}"
                        );
                        assert_eq!(
                            actual.read_to_isoform, expected.read_to_isoform,
                            "{label} {strand:?} batch={batch_size} reverse={reverse}"
                        );
                        assert!(actual.unused.is_empty());
                    }
                }
            }
        }
    }

    #[test]
    fn same_junction_read_merges_into_reference_when_read_is_longer() {
        let refs = vec![make_tx(
            "ref",
            Strand::Plus,
            &[(100, 110), (120, 130), (140, 150)],
            "isoform_anno",
            100,
        )];
        let reads = vec![make_tx(
            "read_longer",
            Strand::Plus,
            &[(97, 110), (120, 130), (140, 153)],
            "nanopore_read",
            12,
        )];

        let result = clusterj_with_name2_mode(&reads, Some(&refs), 1, 11, 0, 1, Name2Mode::Full);
        let iso_names: HashSet<_> = result.isoforms.iter().map(|tx| tx.name.as_str()).collect();

        assert!(iso_names.contains("ref"));
        assert!(!iso_names.contains("read_longer"));

        let ref_tx = result
            .isoforms
            .iter()
            .find(|tx| tx.name == "ref")
            .expect("ref isoform missing");
        assert!(ref_tx
            .extra_fields
            .first()
            .is_some_and(|name2| name2.contains("read_longer")));
    }

    #[test]
    fn sl_supported_same_junction_read_merges_within_wide_5prime_offset() {
        let refs = vec![make_tx(
            "ref",
            Strand::Plus,
            &[(100, 110), (120, 130), (140, 150)],
            "isoform_anno",
            100,
        )];
        let reads = vec![make_tx(
            "read_19bp_offset",
            Strand::Plus,
            &[(81, 110), (120, 130), (140, 150)],
            "nanopore_read",
            12,
        )];

        let result = clusterj_with_name2_mode(&reads, Some(&refs), 1, 11, 0, 1, Name2Mode::Full);
        let iso_names: HashSet<_> = result.isoforms.iter().map(|tx| tx.name.as_str()).collect();

        assert!(iso_names.contains("ref"));
        assert!(!iso_names.contains("read_19bp_offset"));
    }

    #[test]
    fn sl_supported_singleton_5prime_junction_variant_merges_as_possible_degradation() {
        let refs = vec![make_tx(
            "ref",
            Strand::Plus,
            &[(100, 110), (120, 130), (140, 150)],
            "isoform_anno",
            100,
        )];
        let reads = vec![make_tx(
            "read_sl_trunc",
            Strand::Plus,
            &[(120, 130), (140, 150)],
            "nanopore_read",
            12,
        )];

        let result = clusterj_with_name2_mode(&reads, Some(&refs), 1, 11, 0, 1, Name2Mode::Full);
        let iso_names: HashSet<_> = result.isoforms.iter().map(|tx| tx.name.as_str()).collect();

        assert!(iso_names.contains("ref"));
        assert!(!iso_names.contains("read_sl_trunc"));
    }

    #[test]
    fn sl_supported_5prime_junction_variant_cluster_is_retained() {
        let refs = vec![make_tx(
            "ref",
            Strand::Plus,
            &[(100, 110), (120, 130), (140, 150)],
            "isoform_anno",
            100,
        )];
        let reads = vec![
            make_tx(
                "read_sl_trunc_a",
                Strand::Plus,
                &[(120, 130), (140, 150)],
                "nanopore_read",
                12,
            ),
            make_tx(
                "read_sl_trunc_b",
                Strand::Plus,
                &[(120, 130), (140, 150)],
                "nanopore_read",
                12,
            ),
        ];

        let result = clusterj_with_name2_mode(&reads, Some(&refs), 1, 11, 0, 1, Name2Mode::Full);
        let iso_names: HashSet<_> = result.isoforms.iter().map(|tx| tx.name.as_str()).collect();

        assert!(iso_names.contains("ref"));
        let retained = mapped_isoform_id(&result, "read_sl_trunc_a");
        assert_eq!(retained, mapped_isoform_id(&result, "read_sl_trunc_b"));
        assert!(retained.starts_with(crate::identity::NOVEL_ISOFORM_PREFIX));
    }

    #[test]
    fn batching_preserves_distinct_alignments_with_the_same_read_id() {
        let refs = vec![make_tx(
            "ref",
            Strand::Plus,
            &[(80, 170)],
            "isoform_anno",
            100,
        )];
        let reads = vec![
            make_tx(
                "duplicate_id",
                Strand::Plus,
                &[(50, 150)],
                "nanopore_read",
                100,
            ),
            make_tx(
                "duplicate_id",
                Strand::Plus,
                &[(100, 200)],
                "nanopore_read",
                100,
            ),
        ];

        let unbatched =
            clusterj_with_name2_mode(&reads, Some(&refs), 1, 11, 0, 10, Name2Mode::Full);
        let batched = clusterj_with_name2_mode(&reads, Some(&refs), 1, 11, 1, 10, Name2Mode::Full);

        assert_eq!(batched.isoforms, unbatched.isoforms);
        assert_eq!(batched.read_to_isoform, unbatched.read_to_isoform);
        let mapped = batched
            .read_to_isoform
            .iter()
            .filter(|(read_id, _)| read_id == "duplicate_id")
            .map(|(_, isoform_id)| isoform_id)
            .collect::<HashSet<_>>();
        assert_eq!(mapped.len(), 2);
    }

    #[test]
    fn sw_score_minus_one_removes_junction_sl_cluster_protection() {
        let refs = vec![make_tx(
            "ref",
            Strand::Plus,
            &[(100, 110), (120, 130), (140, 150)],
            "isoform_anno",
            100,
        )];
        let reads = vec![
            make_tx(
                "read_sl_trunc_a",
                Strand::Plus,
                &[(120, 130), (140, 150)],
                "nanopore_read",
                12,
            ),
            make_tx(
                "read_sl_trunc_b",
                Strand::Plus,
                &[(120, 130), (140, 150)],
                "nanopore_read",
                12,
            ),
        ];

        let protected = clusterj_with_name2_mode(&reads, Some(&refs), 1, 11, 0, 1, Name2Mode::Full);
        let protected_target = mapped_isoform_id(&protected, "read_sl_trunc_a");
        assert_eq!(
            protected_target,
            mapped_isoform_id(&protected, "read_sl_trunc_b")
        );
        assert!(protected_target.starts_with(crate::identity::NOVEL_ISOFORM_PREFIX));

        for batch_size in [0, 1] {
            let no_signal = clusterj_with_name2_mode(
                &reads,
                Some(&refs),
                1,
                -1,
                batch_size,
                10,
                Name2Mode::Full,
            );
            let no_signal_names: HashSet<_> = no_signal
                .isoforms
                .iter()
                .map(|tx| tx.name.as_str())
                .collect();
            assert!(no_signal_names.contains("ref"));
            assert!(!no_signal_names.contains("read_sl_trunc_a"));
            assert!(!no_signal_names.contains("read_sl_trunc_b"));
            assert!(no_signal
                .read_to_isoform
                .iter()
                .all(|(_, isoform_id)| isoform_id == "ref"));
        }
    }

    #[test]
    fn no_sl_default_merges_high_score_terminal_single_exon_reads() {
        let refs = vec![make_tx(
            "ref",
            Strand::Plus,
            &[(100, 150), (220, 260), (320, 350)],
            "isoform_anno",
            100,
        )];
        let reads = vec![
            make_tx(
                "terminal_a",
                Strand::Plus,
                &[(320, 350)],
                "nanopore_read",
                60,
            ),
            make_tx(
                "terminal_b",
                Strand::Plus,
                &[(332, 350)],
                "nanopore_read",
                60,
            ),
        ];

        let result = clusterj_with_name2_mode(
            &reads,
            Some(&refs),
            1,
            DEFAULT_SW_SCORE,
            0,
            1,
            Name2Mode::Full,
        );
        let iso_names: HashSet<_> = result.isoforms.iter().map(|tx| tx.name.as_str()).collect();

        assert!(iso_names.contains("ref"));
        assert!(!iso_names.contains("terminal_a"));
        assert!(!iso_names.contains("terminal_b"));
        assert_eq!(
            result.read_to_isoform,
            vec![
                ("terminal_a".to_owned(), "ref".to_owned()),
                ("terminal_b".to_owned(), "ref".to_owned()),
            ]
        );

        let counts =
            crate::count::count_by_read_to_isoform(&result.isoforms, &result.read_to_isoform)
                .unwrap();
        let ref_count = counts
            .iter()
            .find(|record| record.isoform_id == "ref")
            .expect("ref count missing");
        assert_eq!(ref_count.count, 2.0);
    }

    #[test]
    fn sl_supported_terminal_single_exon_cluster_is_retained() {
        let refs = vec![make_tx(
            "ref",
            Strand::Plus,
            &[(100, 150), (220, 260), (320, 350)],
            "isoform_anno",
            100,
        )];
        let reads = vec![
            make_tx(
                "terminal_sl_a",
                Strand::Plus,
                &[(320, 350)],
                "nanopore_read",
                12,
            ),
            make_tx(
                "terminal_sl_b",
                Strand::Plus,
                &[(320, 350)],
                "nanopore_read",
                12,
            ),
        ];

        let result = clusterj_with_name2_mode(&reads, Some(&refs), 1, 11, 0, 1, Name2Mode::Full);
        let iso_names: HashSet<_> = result.isoforms.iter().map(|tx| tx.name.as_str()).collect();

        assert!(iso_names.contains("ref"));
        let retained = mapped_isoform_id(&result, "terminal_sl_a");
        assert_eq!(retained, mapped_isoform_id(&result, "terminal_sl_b"));
        assert!(retained.starts_with(crate::identity::NOVEL_ISOFORM_PREFIX));
        assert_eq!(
            result.read_to_isoform,
            vec![
                ("terminal_sl_a".to_owned(), retained.to_owned()),
                ("terminal_sl_b".to_owned(), retained.to_owned()),
            ]
        );
    }

    #[test]
    fn sw_score_minus_one_keeps_normal_junction_merge() {
        let refs = vec![make_tx(
            "ref",
            Strand::Plus,
            &[(100, 110), (120, 130), (140, 150)],
            "isoform_anno",
            100,
        )];
        let reads = vec![
            make_tx(
                "read_trunc",
                Strand::Plus,
                &[(120, 130), (140, 150)],
                "nanopore_read",
                1,
            ),
            make_tx(
                "read_full",
                Strand::Plus,
                &[(100, 110), (120, 130), (140, 150)],
                "nanopore_read",
                1,
            ),
        ];

        for batch_size in [0, 1] {
            let result = clusterj_with_name2_mode(
                &reads,
                Some(&refs),
                1,
                -1,
                batch_size,
                10,
                Name2Mode::Full,
            );
            let iso_names: HashSet<_> = result.isoforms.iter().map(|tx| tx.name.as_str()).collect();

            assert!(iso_names.contains("ref"));
            assert!(!iso_names.contains("read_trunc"));
            assert!(!iso_names.contains("read_full"));
            assert_eq!(
                result.read_to_isoform,
                vec![
                    ("read_full".to_owned(), "ref".to_owned()),
                    ("read_trunc".to_owned(), "ref".to_owned()),
                ]
            );
        }
    }

    #[test]
    fn explicit_provenance_protects_plain_reference_and_maps_annotated_read() {
        let refs = vec![make_plain_tx_on(
            "chr1",
            "ref_plain",
            Strand::Plus,
            &[(100, 110), (120, 130), (140, 150)],
            100,
        )];
        // Biological annotation must not override the fact that this record came from the reads
        // input.
        let reads = vec![make_tx(
            "read_with_reference_annotation",
            Strand::Plus,
            &[(100, 110), (120, 130), (140, 150)],
            "isoform_anno",
            1,
        )];

        let (result, summary) = cluster_with_summary(&reads, Some(&refs));

        assert_eq!(result.isoforms.len(), 1);
        assert_eq!(result.isoforms[0].name, "ref_plain");
        assert_eq!(
            result.read_to_isoform,
            vec![(
                "read_with_reference_annotation".to_owned(),
                "ref_plain".to_owned()
            )]
        );
        assert!(result.unused.is_empty());
        assert_eq!(summary.input_reads, 1);
        assert_eq!(summary.represented_reads, 1);
        assert_eq!(summary.mapping_rows, 1);
    }

    #[test]
    fn read_id_identical_to_reference_id_is_not_suppressed() {
        let refs = vec![make_plain_tx_on(
            "chr1",
            "shared_id",
            Strand::Plus,
            &[(100, 110), (120, 130)],
            100,
        )];
        let reads = vec![make_plain_tx_on(
            "chr1",
            "shared_id",
            Strand::Plus,
            &[(100, 110), (120, 130)],
            1,
        )];

        let (result, summary) = cluster_with_summary(&reads, Some(&refs));

        assert_eq!(
            result.read_to_isoform,
            vec![("shared_id".to_owned(), "shared_id".to_owned())]
        );
        assert!(result.unused.is_empty());
        assert_eq!(summary.represented_reads, 1);
        let counts =
            crate::count::count_by_read_to_isoform(&result.isoforms, &result.read_to_isoform)
                .unwrap();
        assert_eq!(counts.len(), 1);
        assert_eq!(counts[0].isoform_id, "shared_id");
        assert_eq!(counts[0].count, 1.0);
    }

    #[test]
    fn unmatched_chromosome_strand_unknown_strand_and_locus_are_unused() {
        let refs = vec![make_plain_tx_on(
            "chr1",
            "ref",
            Strand::Plus,
            &[(100, 110), (120, 130)],
            100,
        )];
        let reads = vec![
            make_plain_tx_on(
                "chr1",
                "read_match",
                Strand::Plus,
                &[(100, 110), (120, 130)],
                1,
            ),
            make_plain_tx_on(
                "chr2",
                "read_wrong_chrom",
                Strand::Plus,
                &[(100, 110), (120, 130)],
                1,
            ),
            make_plain_tx_on(
                "chr1",
                "read_wrong_strand",
                Strand::Minus,
                &[(100, 110), (120, 130)],
                1,
            ),
            make_plain_tx_on(
                "chr1",
                "read_unknown_strand",
                Strand::Unknown,
                &[(100, 110), (120, 130)],
                1,
            ),
            make_plain_tx_on(
                "chr1",
                "read_disjoint",
                Strand::Plus,
                &[(500, 510), (520, 530)],
                1,
            ),
        ];

        let (result, summary) = cluster_with_summary(&reads, Some(&refs));
        let unused_names: HashSet<&str> = result.unused.iter().map(|tx| tx.name.as_str()).collect();

        assert_eq!(
            result.read_to_isoform,
            vec![("read_match".to_owned(), "ref".to_owned())]
        );
        assert_eq!(
            unused_names,
            HashSet::from([
                "read_wrong_chrom",
                "read_wrong_strand",
                "read_unknown_strand",
                "read_disjoint",
            ])
        );
        assert_eq!(summary.input_reads, 5);
        assert_eq!(summary.represented_reads, 1);
        assert_eq!(summary.rare_reads, 0);
        assert_eq!(summary.unmatched_reads, 4);
        assert_eq!(summary.unused_reads, 4);
    }

    #[test]
    fn absent_and_empty_reference_catalogs_return_every_read_as_unused() {
        let reads = vec![
            make_plain_tx_on("chr1", "read_a", Strand::Plus, &[(100, 110), (120, 130)], 1),
            make_plain_tx_on("chr2", "read_b", Strand::Unknown, &[(200, 210)], 1),
        ];

        let empty_references: Vec<Transcript> = Vec::new();
        for references in [None, Some(empty_references.as_slice())] {
            let (result, summary) = cluster_with_summary(&reads, references);
            assert!(result.isoforms.is_empty());
            assert!(result.read_to_isoform.is_empty());
            assert_eq!(result.unused, reads);
            assert_eq!(summary.input_reads, 2);
            assert_eq!(summary.represented_reads, 0);
            assert_eq!(summary.unmatched_reads, 2);
            assert_eq!(summary.unused_reads, 2);
        }
    }

    #[test]
    fn duplicate_read_ids_are_conserved_as_distinct_instances() {
        let refs = vec![make_plain_tx_on(
            "chr1",
            "ref",
            Strand::Plus,
            &[(100, 110), (120, 130)],
            100,
        )];
        let reads = vec![
            make_plain_tx_on(
                "chr1",
                "duplicate_id",
                Strand::Plus,
                &[(100, 110), (120, 130)],
                1,
            ),
            make_plain_tx_on(
                "chr2",
                "duplicate_id",
                Strand::Plus,
                &[(100, 110), (120, 130)],
                1,
            ),
        ];

        let (result, summary) = cluster_with_summary(&reads, Some(&refs));

        assert_eq!(
            result.read_to_isoform,
            vec![("duplicate_id".to_owned(), "ref".to_owned())]
        );
        assert_eq!(result.unused.len(), 1);
        assert_eq!(result.unused[0].name, "duplicate_id");
        assert_eq!(summary.input_reads, 2);
        assert_eq!(summary.represented_reads, 1);
        assert_eq!(summary.unmatched_reads, 1);
        assert_eq!(summary.unused_reads, 1);
    }

    #[test]
    fn duplicate_mapped_read_ids_produce_one_mapping_row_per_instance() {
        let refs = vec![make_plain_tx_on(
            "chr1",
            "ref",
            Strand::Plus,
            &[(100, 110), (120, 130)],
            100,
        )];
        let duplicate = make_plain_tx_on(
            "chr1",
            "duplicate_id",
            Strand::Plus,
            &[(100, 110), (120, 130)],
            1,
        );
        let reads = vec![duplicate.clone(), duplicate];

        let (result, summary) = cluster_with_summary(&reads, Some(&refs));

        assert_eq!(
            result.read_to_isoform,
            vec![
                ("duplicate_id".to_owned(), "ref".to_owned()),
                ("duplicate_id".to_owned(), "ref".to_owned()),
            ]
        );
        assert!(result.unused.is_empty());
        assert_eq!(summary.input_reads, 2);
        assert_eq!(summary.represented_reads, 2);
        assert_eq!(summary.mapping_rows, 2);
    }

    #[test]
    fn summary_distinguishes_rare_reads_from_unmatched_reads() {
        let refs = vec![make_plain_tx_on(
            "chr1",
            "ref",
            Strand::Plus,
            &[(100, 110), (200, 210)],
            100,
        )];
        let reads = vec![make_plain_tx_on(
            "chr1",
            "rare_read",
            Strand::Plus,
            &[(100, 150), (201, 210)],
            1,
        )];

        let (result, summary) = cluster_with_summary(&reads, Some(&refs));

        assert!(result.read_to_isoform.is_empty());
        assert_eq!(result.unused, reads);
        assert_eq!(summary.input_reads, 1);
        assert_eq!(summary.represented_reads, 0);
        assert_eq!(summary.rare_reads, 1);
        assert_eq!(summary.unmatched_reads, 0);
        assert_eq!(summary.unused_reads, 1);
    }

    #[test]
    fn reference_is_never_discarded_when_support_cutoff_exceeds_reference_weight() {
        let refs = vec![make_plain_tx_on(
            "chr1",
            "ref",
            Strand::Plus,
            &[(100, 110), (200, 210)],
            100,
        )];
        let (result, summary) = clusterj_with_options_and_summary(
            &[],
            Some(&refs),
            1,
            DEFAULT_SW_SCORE,
            0,
            1,
            Name2Mode::Full,
            SlMergeOptions::default(),
            ThreePrimeMergeOptions::default(),
            JunctionCorrectionOptions {
                min_support: 100,
                offset: DEFAULT_JUNCTION_CORRECTION_OFFSET,
            },
        );

        assert_eq!(result.isoforms.len(), 1);
        assert_eq!(result.isoforms[0].name, "ref");
        assert!(result.read_to_isoform.is_empty());
        assert!(result.unused.is_empty());
        assert_eq!(summary, JunctionClusterSummary::default());
    }

    #[test]
    fn threaded_execution_is_deterministic() {
        let refs = vec![
            make_tx(
                "ref_plus",
                Strand::Plus,
                &[(0, 10), (20, 30)],
                "isoform_anno",
                100,
            ),
            make_tx(
                "ref_minus",
                Strand::Minus,
                &[(100, 110), (120, 130)],
                "isoform_anno",
                100,
            ),
        ];
        let reads = vec![
            make_tx("read_plus", Strand::Plus, &[(20, 30)], "nanopore_read", 1),
            make_tx(
                "read_minus",
                Strand::Minus,
                &[(120, 130)],
                "nanopore_read",
                1,
            ),
        ];

        let single = clusterj_with_name2_mode(&reads, Some(&refs), 1, 11, 0, 1, Name2Mode::Full);
        let threaded = clusterj_with_name2_mode(&reads, Some(&refs), 4, 11, 0, 1, Name2Mode::Full);
        assert_eq!(single.isoforms, threaded.isoforms);
        assert_eq!(single.read_to_isoform, threaded.read_to_isoform);
        assert_eq!(single.unused, threaded.unused);
    }

    #[test]
    fn stable_novel_ids_and_payloads_are_input_order_independent() {
        let refs = vec![make_tx(
            "ref",
            Strand::Plus,
            &[(100, 200)],
            "isoform_anno",
            100,
        )];
        let reads = vec![
            make_tx("read,z|%", Strand::Plus, &[(50, 150)], "nanopore_read", 1),
            make_tx("read,a", Strand::Plus, &[(50, 150)], "nanopore_read", 1),
        ];

        let forward = clusterj_with_name2_mode(&reads, Some(&refs), 1, 11, 0, 1, Name2Mode::Full);
        let mut reversed_reads = reads.clone();
        reversed_reads.reverse();
        let reversed =
            clusterj_with_name2_mode(&reversed_reads, Some(&refs), 4, 11, 0, 1, Name2Mode::Full);

        assert_eq!(forward.isoforms, reversed.isoforms);
        assert_eq!(forward.read_to_isoform, reversed.read_to_isoform);
        let novel_id = mapped_isoform_id(&forward, "read,z|%");
        assert_eq!(novel_id, mapped_isoform_id(&forward, "read,a"));
        assert!(novel_id.starts_with(crate::identity::NOVEL_ISOFORM_PREFIX));
        let novel = forward
            .isoforms
            .iter()
            .find(|tx| tx.name == novel_id)
            .unwrap();
        assert_eq!(
            decoded_subreads(novel),
            HashSet::from(["read,z|%".to_owned(), "read,a".to_owned()])
        );
        assert!(novel.extra_fields[0].contains("%2C"));
        assert!(novel.extra_fields[0].contains("%7C"));
        assert!(novel.extra_fields[0].contains("%25"));
    }

    #[test]
    fn clustering_rejects_duplicate_or_reserved_reference_ids() {
        let duplicate = vec![
            make_tx("same", Strand::Plus, &[(0, 10)], "isoform_anno", 100),
            make_tx("same", Strand::Plus, &[(20, 30)], "isoform_anno", 100),
        ];
        let error = try_clusterj(&[], Some(&duplicate), 1, DEFAULT_SW_SCORE, 0, 1).unwrap_err();
        assert!(error.to_string().contains("duplicate reference isoform id"));

        let reserved = vec![make_tx(
            &format!("{}claimed", crate::identity::NOVEL_ISOFORM_PREFIX),
            Strand::Plus,
            &[(0, 10)],
            "isoform_anno",
            100,
        )];
        let error = try_clusterj(&[], Some(&reserved), 1, DEFAULT_SW_SCORE, 0, 1).unwrap_err();
        assert!(error
            .to_string()
            .contains("reserved novel-isoform namespace"));
    }

    #[test]
    fn rejects_zero_threads_and_support_at_library_boundary() {
        assert!(try_clusterj(&[], None, 0, DEFAULT_SW_SCORE, 0, 1).is_err());

        assert!(try_clusterj_with_options(
            &[],
            None,
            1,
            DEFAULT_SW_SCORE,
            0,
            1,
            Name2Mode::Full,
            SlMergeOptions {
                min_five_prime_cluster_support: 0,
                ..SlMergeOptions::default()
            },
            ThreePrimeMergeOptions::default(),
            JunctionCorrectionOptions::default(),
        )
        .is_err());

        assert!(try_clusterj_with_options(
            &[],
            None,
            1,
            DEFAULT_SW_SCORE,
            0,
            1,
            Name2Mode::Full,
            SlMergeOptions::default(),
            ThreePrimeMergeOptions::default(),
            JunctionCorrectionOptions {
                min_support: 0,
                ..JunctionCorrectionOptions::default()
            },
        )
        .is_err());
    }

    #[test]
    fn single_exon_index_candidates_cover_naive_merges_and_stay_sparse() {
        let sl = FragmentTolerance::new(
            SlMergeOptions::default(),
            ThreePrimeMergeOptions::default(),
            DEFAULT_JUNCTION_CORRECTION_OFFSET,
        );
        let mut tracks = vec![make_track(
            "long",
            Strand::Plus,
            &[(0, 5000)],
            "nanopore_read",
            1,
        )];
        for index in 0..40 {
            let start = 100 + index * 120;
            tracks.push(make_track(
                &format!("short_{index}"),
                Strand::Plus,
                &[(start, start + 40)],
                "nanopore_read",
                1,
            ));
        }
        let junctions: Vec<Vec<u32>> = tracks
            .iter()
            .map(|track| junction_positions(&track.tx))
            .collect();
        let eligible = vec![true; tracks.len()];
        let index = SingleExonTargetIndex::new(&tracks, &junctions, &eligible);
        let mut candidate_count = 0usize;
        let mut naive_merge_count = 0usize;
        for i in 0..tracks.len() {
            let indexed: HashSet<_> = index.candidates(i, &tracks[i].tx, sl).into_iter().collect();
            candidate_count += indexed.len();
            for j in 0..tracks.len() {
                if i == j {
                    continue;
                }
                if single_exon_merge_kind(&tracks[i].tx, &tracks[j].tx, &junctions[j], sl).is_some()
                {
                    naive_merge_count += 1;
                    assert!(
                        indexed.contains(&j),
                        "index missed merge candidate {i}->{j}"
                    );
                }
            }
        }
        let naive_pairs = tracks.len() * (tracks.len() - 1);
        assert!(naive_merge_count > 0);
        assert!(
            candidate_count < naive_pairs / 4,
            "candidate_count={candidate_count} naive_pairs={naive_pairs}"
        );
    }

    #[test]
    fn fuzzy_same_junction_window_skips_far_first_junctions() {
        let junctions = [
            vec![100u32, 200, 300],
            vec![102, 204, 298],
            vec![400, 500, 600],
        ];
        let eligible = [true, true, true];
        let index = build_junction_length_index(&junctions, &eligible);
        let near = same_length_window_candidates(&index, &junctions[0], 5);
        assert!(near.contains(&1));
        assert!(!near.contains(&2));
        assert!(!junctions_equal(&junctions[0], &junctions[2], 5));
        assert!(junctions_equal(&junctions[0], &junctions[1], 5));
    }

    #[test]
    fn batched_merge_collapses_cross_batch_same_junction_reads() {
        let mut tracks = vec![make_track(
            "ref",
            Strand::Plus,
            &[(50, 400)],
            "isoform_anno",
            100,
        )];
        for index in 0..6 {
            tracks.push(make_track(
                &format!("read_{index}"),
                Strand::Plus,
                &[(100, 150), (200, 250), (300, 350)],
                "nanopore_read",
                1,
            ));
        }
        let introns = intron_support(&tracks, DEFAULT_JUNCTION_CORRECTION_MIN_SUPPORT);
        freeze_terminal_cluster_support(
            &mut tracks,
            DEFAULT_SW_SCORE,
            SlMergeOptions::default(),
            ThreePrimeMergeOptions::default(),
        );
        let merged = batch_junction_simple_merge(
            tracks,
            2,
            100,
            SlMergeOptions::default(),
            ThreePrimeMergeOptions::default(),
            10,
            &introns,
        );
        let isoform = merged
            .iter()
            .find(|track| track.is_read())
            .expect("merged read isoform");
        assert_eq!(merged.iter().filter(|track| track.is_read()).count(), 1);
        for index in 0..6 {
            assert!(has_subread(isoform, &format!("read_{index}")));
        }
    }

    #[test]
    fn locus_read_cap_sends_dropped_reads_to_unused() {
        let refs = vec![make_tx(
            "ref",
            Strand::Plus,
            &[(0, 500)],
            "isoform_anno",
            100,
        )];
        let reads = (0..10)
            .map(|index| {
                make_tx(
                    &format!("read_{index}"),
                    Strand::Plus,
                    &[(100, 200)],
                    "nanopore_read",
                    1,
                )
            })
            .collect::<Vec<_>>();
        let (result, summary) = try_clusterj_with_runtime_options_and_summary(
            &reads,
            Some(&refs),
            1,
            DEFAULT_SW_SCORE,
            500,
            100,
            Name2Mode::Coverage,
            SlMergeOptions::default(),
            ThreePrimeMergeOptions::default(),
            JunctionCorrectionOptions::default(),
            ClusterjRuntimeOptions {
                max_reads_per_locus: 3,
                downsample_seed: 7,
                heartbeat_seconds: 0,
                heartbeat_top: 5,
            },
        )
        .unwrap();
        assert_eq!(summary.represented_reads, 3);
        assert_eq!(summary.unmatched_reads, 0);
        assert_eq!(summary.unused_reads, 7);
        assert_eq!(result.unused.len(), 7);
        assert_eq!(result.read_to_isoform.len(), 3);
    }

    // ---- Reads without introns ------------------------------------------------------

    /// A track given in plus-strand layout; on the minus strand it is mirrored, so one
    /// description covers the same transcript on either strand.
    fn oriented(name: &str, strand: Strand, exons: &[(u32, u32)], ttype: &str) -> Track {
        let placed: Vec<(u32, u32)> = if strand == Strand::Minus {
            exons
                .iter()
                .rev()
                .map(|&(start, end)| (10_000 - end, 10_000 - start))
                .collect()
        } else {
            exons.to_vec()
        };
        make_track(name, strand, &placed, ttype, 0)
    }

    fn fragment(name: &str, strand: Strand, start: u32, end: u32) -> Track {
        oriented(name, strand, &[(start, end)], "nanopore_read")
    }

    /// The kept tracks by name, each with the names of the reads it holds.
    fn merged(
        tracks: &mut [Track],
    ) -> std::collections::BTreeMap<String, std::collections::BTreeSet<String>> {
        let keep = junction_simple_merge_with_options(
            tracks,
            DEFAULT_SW_SCORE,
            SlMergeOptions::default(),
            ThreePrimeMergeOptions::default(),
            DEFAULT_JUNCTION_CORRECTION_OFFSET,
        );
        keep.into_iter()
            .map(|idx| {
                (
                    tracks[idx].tx.name.clone(),
                    tracks[idx]
                        .subreads
                        .iter()
                        .map(|read| read.name.clone())
                        .collect(),
                )
            })
            .collect()
    }

    fn kept(tracks: &mut [Track]) -> Vec<String> {
        merged(tracks).into_keys().collect()
    }

    const BOTH_STRANDS: [Strand; 2] = [Strand::Plus, Strand::Minus];

    #[test]
    fn the_better_of_two_equal_same_junction_reads_is_the_same_read_on_either_strand() {
        for strand in BOTH_STRANDS {
            // The donors lie four bases apart, within the junction offset. Both reads
            // have 600 exon bases and the same 3' end. The one that is kept gives the
            // isoform its donor, so it must be the same read on both strands.
            let early = oriented(
                "early",
                strand,
                &[(1000, 1200), (2000, 2400)],
                "nanopore_read",
            );
            let late = oriented(
                "late",
                strand,
                &[(1004, 1204), (2000, 2400)],
                "nanopore_read",
            );
            assert_eq!(
                same_junction_container_order(&late, &early, 600, 600),
                std::cmp::Ordering::Greater,
                "{strand:?}"
            );
            assert_eq!(
                same_junction_container_order(&early, &late, 600, 600),
                std::cmp::Ordering::Less,
                "{strand:?}"
            );
        }
    }

    #[test]
    fn the_locus_cap_keeps_the_same_reads_in_any_input_order() {
        let runtime = ClusterjRuntimeOptions {
            max_reads_per_locus: 6,
            ..ClusterjRuntimeOptions::default()
        };
        // Twelve reads with one span and two structures, and a reference.
        let kept_of = |order: &[u32]| -> Vec<String> {
            let mut tracks = vec![make_track(
                "ref",
                Strand::Plus,
                &[(1000, 1100), (1200, 1300), (1400, 1600)],
                "isoform_anno",
                0,
            )];
            for &index in order {
                let exons: &[(u32, u32)] = if index % 2 == 0 {
                    &[(1010, 1100), (1200, 1300), (1400, 1590)]
                } else {
                    &[(1010, 1100), (1400, 1590)]
                };
                tracks.push(make_track(
                    &format!("r{index:02}"),
                    Strand::Plus,
                    exons,
                    "nanopore_read",
                    0,
                ));
            }
            let mut dropped = Vec::new();
            let mut kept: Vec<String> = downsample_locus_tracks(tracks, runtime, &mut dropped)
                .into_iter()
                .filter(Track::is_read)
                .map(|track| track.tx.name)
                .collect();
            assert_eq!(dropped.len(), 6);
            kept.sort();
            kept
        };

        let forward: Vec<u32> = (0..12).collect();
        let backward: Vec<u32> = (0..12).rev().collect();
        let mixed = [6, 0, 7, 1, 8, 2, 9, 3, 10, 4, 11, 5];
        let kept = kept_of(&forward);
        assert_eq!(kept.len(), 6);
        assert_eq!(kept_of(&backward), kept);
        assert_eq!(kept_of(&mixed), kept);
    }

    #[test]
    fn truncated_reads_without_introns_collapse_onto_the_longest_on_either_strand() {
        for strand in BOTH_STRANDS {
            // One 3' end, 5' ends every 10 bp. Neighbours are within the 5' tolerance of
            // each other, which used to merge them in input order: the plus strand kept
            // the shortest read and the minus strand the longest.
            let mut tracks: Vec<Track> = (0..=50)
                .map(|step| fragment(&format!("r{step:02}"), strand, 1000 + step * 10, 2000))
                .collect();
            let merged = merged(&mut tracks);
            assert_eq!(
                merged.keys().collect::<Vec<_>>(),
                ["r00"],
                "{strand:?}: the longest read represents them"
            );
            assert_eq!(merged["r00"].len(), 51, "{strand:?}");
        }
    }

    #[test]
    fn a_truncated_read_with_the_same_three_prime_end_is_a_fragment() {
        for strand in BOTH_STRANDS {
            // Containment was strict at both ends, so this pair stayed two isoforms
            // while a read ending one base earlier was merged.
            let mut tracks = [
                fragment("long", strand, 1000, 2000),
                fragment("same_end", strand, 1100, 2000),
                fragment("one_short", strand, 1200, 1999),
            ];
            assert_eq!(kept(&mut tracks), ["long"], "{strand:?}");
        }
    }

    #[test]
    fn a_read_may_run_past_the_three_prime_end_only_by_the_tolerance() {
        // Ends within `--same-junction-3prime-offset` (50 bp) are one end, as they are
        // for the spliced reads of an isoform.
        for strand in BOTH_STRANDS {
            for (name, end) in [("past_by_8", 2008), ("past_by_45", 2045)] {
                let mut within = [
                    fragment("long", strand, 1000, 2000),
                    fragment(name, strand, 1500, end),
                ];
                assert_eq!(kept(&mut within), ["long"], "{strand:?} {name}");
            }

            let mut beyond = [
                fragment("long", strand, 1000, 2000),
                fragment("past_by_55", strand, 1500, 2055),
            ];
            assert_eq!(kept(&mut beyond), ["long", "past_by_55"], "{strand:?}");
        }
    }

    #[test]
    fn a_read_may_start_before_the_five_prime_end_only_by_the_tolerance() {
        // 5' ends within `--sl-partial-5prime-offset` (15 bp) are one end.
        for strand in BOTH_STRANDS {
            let mut within = [
                fragment("long", strand, 1000, 2000),
                fragment("before_by_10", strand, 990, 1800),
            ];
            assert_eq!(kept(&mut within), ["long"], "{strand:?}");

            let mut beyond = [
                fragment("long", strand, 1000, 2000),
                fragment("before_by_20", strand, 980, 1800),
            ];
            assert_eq!(kept(&mut beyond), ["before_by_20", "long"], "{strand:?}");
        }
    }

    #[test]
    fn a_read_without_introns_is_a_fragment_of_the_last_exon_of_a_spliced_isoform() {
        let spliced: &[(u32, u32)] = &[(100, 200), (300, 400), (500, 600)];
        for strand in BOTH_STRANDS {
            let isoform = || oriented("ref", strand, spliced, "isoform_anno");
            // 5 bp into the last intron and 3 bp past the 3' end.
            let mut within = [isoform(), fragment("near", strand, 495, 603)];
            let merged = merged(&mut within);
            assert_eq!(merged.keys().collect::<Vec<_>>(), ["ref"], "{strand:?}");
            assert!(merged["ref"].contains("near"), "{strand:?}");

            // 20 bp into the intron: the read holds part of the intron.
            let mut in_intron = [isoform(), fragment("intronic", strand, 480, 600)];
            assert_eq!(kept(&mut in_intron), ["intronic", "ref"], "{strand:?}");
            // 40 bp past the 3' end: the same end, as for a spliced read.
            let mut same_end = [isoform(), fragment("reaching", strand, 510, 640)];
            assert_eq!(kept(&mut same_end), ["ref"], "{strand:?}");
            // 55 bp past the 3' end: a different end.
            let mut past_end = [isoform(), fragment("longer", strand, 510, 655)];
            assert_eq!(kept(&mut past_end), ["longer", "ref"], "{strand:?}");
            // In an internal exon: not a fragment of the last one.
            let mut internal = [isoform(), fragment("internal", strand, 310, 390)];
            assert_eq!(kept(&mut internal), ["internal", "ref"], "{strand:?}");
        }
    }

    #[test]
    fn two_reads_of_equal_length_merge_one_way() {
        for strand in BOTH_STRANDS {
            // Each is a fragment of the other within the tolerances. The one reaching
            // further 3' is kept, on either strand and in either input order.
            let mut tracks = [
                fragment("upstream", strand, 1000, 2000),
                fragment("downstream", strand, 1005, 2005),
            ];
            assert_eq!(kept(&mut tracks), ["downstream"], "{strand:?}");
            tracks.reverse();
            assert_eq!(kept(&mut tracks), ["downstream"], "{strand:?}");
        }
    }

    #[test]
    fn a_read_joins_an_isoform_only_as_its_own_fragment() {
        for strand in BOTH_STRANDS {
            // `step` is a fragment of `long`, and `far` is a fragment of `step`, but
            // `far` starts 24 bp before `long`: more than the 5' tolerance.
            let mut tracks = [
                fragment("far", strand, 988, 1500),
                fragment("step", strand, 1000, 2000),
                fragment("long", strand, 1012, 2020),
            ];
            let merged = merged(&mut tracks);
            assert_eq!(
                merged.keys().collect::<Vec<_>>(),
                ["far", "long"],
                "{strand:?}"
            );
            // Membership is never passed on through `step`.
            assert!(!merged["long"].contains("far"), "{strand:?}");
            assert!(merged["long"].contains("step"), "{strand:?}");
        }
    }

    #[test]
    fn reads_on_an_unknown_strand_merge_only_when_identical() {
        // Without a strand the ends cannot be told apart.
        let mut tracks = [
            make_track("long", Strand::Unknown, &[(1000, 2000)], "nanopore_read", 0),
            make_track(
                "inside",
                Strand::Unknown,
                &[(1100, 1900)],
                "nanopore_read",
                0,
            ),
            make_track("copy", Strand::Unknown, &[(1000, 2000)], "nanopore_read", 0),
        ];
        let merged = merged(&mut tracks);
        assert_eq!(merged.len(), 2);
        assert!(merged.contains_key("inside"));
    }

    /// Small deterministic generator, so the test needs no seed file.
    fn next_random(state: &mut u64) -> u32 {
        *state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (*state >> 33) as u32
    }

    #[test]
    fn merging_reads_without_introns_ignores_strand_and_input_order() {
        let mut state = 7u64;
        for round in 0..40 {
            // Reads scattered over a spliced reference's last exon and beyond it.
            let reads: Vec<(String, u32, u32)> = (0..30)
                .map(|idx| {
                    let start = 1400 + next_random(&mut state) % 700;
                    let length = 60 + next_random(&mut state) % 900;
                    (format!("r{idx:02}"), start, start + length)
                })
                .collect();
            let build = |strand: Strand, order: &[usize]| -> Vec<Track> {
                let mut tracks = vec![oriented(
                    "ref",
                    strand,
                    &[(500, 800), (1500, 2600)],
                    "isoform_anno",
                )];
                tracks.extend(order.iter().map(|&idx| {
                    let (name, start, end) = &reads[idx];
                    fragment(name, strand, *start, *end)
                }));
                tracks
            };
            let forward: Vec<usize> = (0..reads.len()).collect();
            let mut shuffled = forward.clone();
            for idx in (1..shuffled.len()).rev() {
                shuffled.swap(idx, next_random(&mut state) as usize % (idx + 1));
            }

            let expected = merged(&mut build(Strand::Plus, &forward));
            assert_eq!(
                merged(&mut build(Strand::Minus, &forward)),
                expected,
                "round {round}: minus strand"
            );
            // The candidate index must not miss a merge that comparing every pair finds.
            for strand in BOTH_STRANDS {
                let mut every_pair = build(strand, &forward);
                let keep = junction_simple_merge_naive_with_options(
                    &mut every_pair,
                    DEFAULT_SW_SCORE,
                    SlMergeOptions::default(),
                    DEFAULT_JUNCTION_CORRECTION_OFFSET,
                );
                let naive: std::collections::BTreeMap<_, std::collections::BTreeSet<_>> = keep
                    .into_iter()
                    .map(|idx| {
                        (
                            every_pair[idx].tx.name.clone(),
                            every_pair[idx]
                                .subreads
                                .iter()
                                .map(|read| read.name.clone())
                                .collect(),
                        )
                    })
                    .collect();
                assert_eq!(naive, expected, "round {round}: every pair, {strand:?}");
            }
            assert_eq!(
                merged(&mut build(Strand::Plus, &shuffled)),
                expected,
                "round {round}: shuffled input"
            );
            assert_eq!(
                merged(&mut build(Strand::Minus, &shuffled)),
                expected,
                "round {round}: shuffled minus strand"
            );
        }
    }

    // ---- Introns a few bases apart ---------------------------------------------------

    fn exons_of(track: &Track) -> Vec<(u32, u32)> {
        track
            .tx
            .exons
            .iter()
            .map(|exon| (exon.start.get(), exon.end.get()))
            .collect()
    }

    const CORRECTION: JunctionCorrectionOptions = JunctionCorrectionOptions {
        min_support: 5,
        offset: 10,
    };

    #[test]
    fn site_and_intron_correction_share_one_offset_from_the_original_read() {
        for strand in [Strand::Plus, Strand::Minus] {
            let tx = |name, exons: &[(u32, u32)], kind| {
                make_tx(name, strand, &on_strand(strand, exons), kind, 0)
            };
            let refs = [
                tx("a", &[(100, 209), (300, 600)], "isoform_anno"),
                tx("b", &[(100, 199), (460, 600)], "isoform_anno"),
            ];
            let reads = [
                tx("out", &[(100, 190), (300, 600)], "nanopore_read"),
                tx("within", &[(100, 200), (300, 600)], "nanopore_read"),
            ];
            let (result, _) = cluster_with_summary(&reads, Some(&refs));
            assert_eq!(
                result.read_to_isoform,
                [("within".to_owned(), "a".to_owned())]
            );
            assert_eq!(
                result
                    .unused
                    .iter()
                    .map(|r| r.name.as_str())
                    .collect::<Vec<_>>(),
                ["out"]
            );
        }
    }

    #[test]
    fn a_rare_copy_of_an_intron_is_rewritten_in_the_read() {
        for strand in [Strand::Plus, Strand::Minus] {
            let mut tracks: Vec<Track> = (0..60)
                .map(|index| {
                    make_track(
                        &format!("exact{index}"),
                        strand,
                        &[(100, 200), (300, 400), (500, 600)],
                        "nanopore_read",
                        0,
                    )
                })
                .collect();
            for index in 0..5 {
                tracks.push(make_track(
                    &format!("off{index}"),
                    strand,
                    &[(90, 200), (304, 400), (500, 610)],
                    "nanopore_read",
                    0,
                ));
            }
            let introns = correct_weak_introns(&mut tracks, CORRECTION, |track| track.tx.introns());

            // Five reads place one junction 4 bases off: a twelfth of the sixty.
            let off = tracks.last().unwrap();
            assert_eq!(exons_of(off), [(90, 200), (300, 400), (500, 610)]);
            assert_eq!(
                off.tx.metadata().transcript_type(),
                Some("nanopore_read_corrected")
            );
            assert_eq!(
                tracks[0].tx.metadata().transcript_type(),
                Some("nanopore_read")
            );
            // All sixty-five now carry the same introns, so they merge as one chain.
            let exact = junction_positions(&tracks[0].tx);
            assert!(!introns.keeps_apart(&junction_positions(&off.tx), &exact));
            assert_eq!(junction_positions(&off.tx), exact);
        }
    }

    #[test]
    fn a_read_is_left_alone_when_the_correction_would_empty_an_exon() {
        // The read's second exon is 3 bases long. Moving the intron before it to the
        // better-supported one, 4 bases on, would leave nothing of that exon.
        let mut tracks: Vec<Track> = (0..60)
            .map(|index| {
                make_track(
                    &format!("exact{index}"),
                    Strand::Plus,
                    &[(100, 200), (304, 400), (500, 600)],
                    "nanopore_read",
                    0,
                )
            })
            .collect();
        tracks.push(make_track(
            "microexon",
            Strand::Plus,
            &[(100, 200), (300, 303), (500, 600)],
            "nanopore_read",
            0,
        ));
        correct_weak_introns(&mut tracks, CORRECTION, |track| track.tx.introns());
        assert_eq!(
            exons_of(tracks.last().unwrap()),
            [(100, 200), (300, 303), (500, 600)]
        );
    }

    #[test]
    fn a_supported_intron_is_not_merged_into_the_reference_a_few_bases_away() {
        // Item 5 of the review: eight reads with an acceptor 6 bases from the annotated
        // one, three reads with the annotated one.
        let mut tracks = vec![make_track(
            "ref",
            Strand::Plus,
            &[(100, 200), (300, 400)],
            "isoform_anno",
            0,
        )];
        for index in 0..8 {
            tracks.push(make_track(
                &format!("alt{index}"),
                Strand::Plus,
                &[(100, 200), (306, 400)],
                "nanopore_read",
                0,
            ));
        }
        for index in 0..3 {
            tracks.push(make_track(
                &format!("canonical{index}"),
                Strand::Plus,
                &[(100, 200), (300, 400)],
                "nanopore_read",
                0,
            ));
        }
        let keep = junction_simple_merge_with_options(
            &mut tracks,
            DEFAULT_SW_SCORE,
            SlMergeOptions::default(),
            ThreePrimeMergeOptions::default(),
            10,
        );
        let kept: Vec<&Track> = keep.iter().map(|&idx| &tracks[idx]).collect();
        assert_eq!(kept.len(), 2);
        assert!(kept[0].is_reference());
        assert_eq!(kept[0].subreads.len(), 3);
        assert_eq!(exons_of(kept[1]), [(100, 200), (306, 400)]);
        assert_eq!(kept[1].subreads.len(), 8);

        // Four reads are below the minimum support, and are merged as before.
        let mut tracks = vec![make_track(
            "ref",
            Strand::Plus,
            &[(100, 200), (300, 400)],
            "isoform_anno",
            0,
        )];
        for index in 0..4 {
            tracks.push(make_track(
                &format!("alt{index}"),
                Strand::Plus,
                &[(100, 200), (306, 400)],
                "nanopore_read",
                0,
            ));
        }
        let keep = junction_simple_merge_with_options(
            &mut tracks,
            DEFAULT_SW_SCORE,
            SlMergeOptions::default(),
            ThreePrimeMergeOptions::default(),
            10,
        );
        assert_eq!(keep, vec![0]);
        assert_eq!(tracks[0].subreads.len(), 4);
    }

    // ---- Splice-site correction ------------------------------------------------------

    /// A locus as given on the plus strand, or its mirror image on the minus strand.
    fn on_strand(strand: Strand, exons: &[(u32, u32)]) -> Vec<(u32, u32)> {
        const AXIS: u32 = 3000;
        match strand {
            Strand::Minus => exons
                .iter()
                .rev()
                .map(|&(start, end)| (AXIS - end, AXIS - start))
                .collect(),
            _ => exons.to_vec(),
        }
    }

    /// Correct the sites of `reads` against `references` and return, per read name, its
    /// exons, or `None` when it was set aside as rare.
    fn site_corrected(
        strand: Strand,
        references: &[&[(u32, u32)]],
        reads: &[(&str, &[(u32, u32)])],
    ) -> HashMap<String, Option<Vec<(u32, u32)>>> {
        let mut tracks: Vec<Track> = references
            .iter()
            .enumerate()
            .map(|(index, exons)| {
                make_track(
                    &format!("ref{index}"),
                    strand,
                    &on_strand(strand, exons),
                    "isoform_anno",
                    0,
                )
            })
            .collect();
        for (name, exons) in reads {
            tracks.push(make_track(
                name,
                strand,
                &on_strand(strand, exons),
                "nanopore_read",
                0,
            ));
        }
        let (corrected, rare) = flow_junction_correct(tracks, 5, 10);
        // Compare in plus-strand terms, whichever strand the locus was placed on.
        let mut result: HashMap<String, Option<Vec<(u32, u32)>>> = corrected
            .iter()
            .filter(|track| track.is_read())
            .map(|track| {
                (
                    track.tx.name.clone(),
                    Some(on_strand(strand, &exons_of(track))),
                )
            })
            .collect();
        result.extend(rare.iter().map(|track| (track.tx.name.clone(), None)));
        result
    }

    #[test]
    fn a_site_between_two_annotated_ones_goes_to_the_nearer_on_both_strands() {
        // Annotated intron starts at 200 and 212, intron ends at 500 and 512.
        let references: [&[(u32, u32)]; 3] = [
            &[(100, 200), (500, 600)],
            &[(100, 212), (500, 600)],
            &[(100, 200), (512, 600)],
        ];
        for strand in [Strand::Plus, Strand::Minus] {
            let corrected = site_corrected(
                strand,
                &references,
                &[
                    ("start_203", &[(100, 203), (500, 600)]),
                    ("start_209", &[(100, 209), (500, 600)]),
                    ("end_503", &[(100, 200), (503, 600)]),
                    ("end_509", &[(100, 200), (509, 600)]),
                ],
            );
            let expected: [(&str, [(u32, u32); 2]); 4] = [
                ("start_203", [(100, 200), (500, 600)]),
                ("start_209", [(100, 212), (500, 600)]),
                ("end_503", [(100, 200), (500, 600)]),
                ("end_509", [(100, 200), (512, 600)]),
            ];
            for (name, exons) in expected {
                assert_eq!(
                    corrected[name].as_deref(),
                    Some(exons.as_slice()),
                    "{name} on {strand:?}"
                );
            }
        }
    }

    #[test]
    fn the_start_of_a_short_exon_is_not_moved_onto_its_end() {
        // A nine-base exon. The read sees it start six bases late: three bases from the
        // exon's end, which is no place for an exon to start.
        for strand in [Strand::Plus, Strand::Minus] {
            let corrected = site_corrected(
                strand,
                &[&[(100, 200), (400, 409), (600, 700)]],
                &[
                    ("late_start", &[(100, 200), (406, 409), (600, 700)]),
                    ("early_end", &[(100, 200), (400, 403), (600, 700)]),
                ],
            );
            for name in ["late_start", "early_end"] {
                assert_eq!(
                    corrected[name].as_deref(),
                    Some([(100, 200), (400, 409), (600, 700)].as_slice()),
                    "{name} on {strand:?}"
                );
            }
        }
    }

    #[test]
    fn a_read_whose_corrected_boundaries_cross_is_set_aside() {
        // The read has an eight-base exon 300..308. The nearest supported exon start is
        // 309 and the nearest supported exon end is 299, each in another transcript.
        // Sorted into place they would make an exon 299..309 that nothing shows.
        for strand in [Strand::Plus, Strand::Minus] {
            let corrected = site_corrected(
                strand,
                &[&[(100, 200), (309, 400)], &[(100, 299), (500, 600)]],
                &[("crossing", &[(100, 200), (300, 308), (500, 600)])],
            );
            assert_eq!(corrected["crossing"], None, "{strand:?}");
        }
    }

    #[test]
    fn a_boundary_supported_only_as_the_other_kind_is_not_supported() {
        // Five reads end an exon at 300 and one read starts an exon there. The one read
        // has no supported exon start within the offset.
        for strand in [Strand::Plus, Strand::Minus] {
            let ending: Vec<String> = (0..5).map(|index| format!("ending{index}")).collect();
            let mut reads: Vec<(&str, &[(u32, u32)])> = ending
                .iter()
                .map(|name| {
                    let exons: &[(u32, u32)] = &[(100, 300), (500, 600)];
                    (name.as_str(), exons)
                })
                .collect();
            reads.push(("starting", &[(100, 200), (300, 450), (500, 600)]));
            let corrected = site_corrected(strand, &[&[(100, 200), (500, 600)]], &reads);
            assert_eq!(corrected["starting"], None, "{strand:?}");
            assert_eq!(
                corrected["ending0"].as_deref(),
                Some([(100, 300), (500, 600)].as_slice()),
                "{strand:?}"
            );
        }
    }

    #[test]
    fn boundaries_out_of_order_are_not_sorted_into_exons() {
        let rebuild = |boundaries: &[u32]| {
            rebuild_exons_from_boundaries(Coord::new(100), Coord::new(600), boundaries)
        };
        assert_eq!(
            rebuild(&[200, 300, 308, 500]).map(|exons| exons.len()),
            Some(3)
        );
        assert!(rebuild(&[200, 309, 299, 500]).is_none());
        assert!(rebuild(&[500, 308, 300, 200]).is_none());
        assert!(rebuild(&[200, 300, 300, 500]).is_none());
    }

    // ---- Alternative starts ------------------------------------------------------------

    const START_REFERENCE: &[(u32, u32)] = &[(1000, 1200), (1400, 1600), (1800, 2600)];

    /// A read of the last two exons of [`START_REFERENCE`] whose first exon begins at
    /// `start`: inside the second exon from 1400 on, inside the first intron before it.
    fn starting_at(start: u32) -> Vec<(u32, u32)> {
        vec![(start, 1600), (1800, 2600)]
    }

    /// An isoform after clustering, in plus-strand terms.
    struct ClusteredIsoform {
        exons: Vec<(u32, u32)>,
        annotated: bool,
        reads: HashSet<String>,
    }

    /// Cluster reads given on the plus strand with [`START_REFERENCE`], on `strand`.
    fn cluster_starts(
        strand: Strand,
        reads: &[(String, Vec<(u32, u32)>)],
    ) -> Vec<ClusteredIsoform> {
        let references = [make_tx(
            "ref",
            strand,
            &on_strand(strand, START_REFERENCE),
            "isoform_anno",
            0,
        )];
        let reads: Vec<Transcript> = reads
            .iter()
            .map(|(name, exons)| {
                make_tx(name, strand, &on_strand(strand, exons), "nanopore_read", 0)
            })
            .collect();
        let (result, _) = cluster_with_summary(&reads, Some(&references));
        assert!(result.unused.is_empty(), "{strand:?}");
        result
            .isoforms
            .iter()
            .map(|isoform| ClusteredIsoform {
                exons: on_strand(
                    strand,
                    &isoform
                        .exons
                        .iter()
                        .map(|exon| (exon.start.get(), exon.end.get()))
                        .collect::<Vec<_>>(),
                ),
                annotated: isoform.name == "ref",
                reads: result
                    .read_to_isoform
                    .iter()
                    .filter(|(_, isoform_id)| *isoform_id == isoform.name)
                    .map(|(read, _)| read.clone())
                    .collect(),
            })
            .collect()
    }

    fn named(prefix: &str, starts: &[u32]) -> Vec<(String, Vec<(u32, u32)>)> {
        starts
            .iter()
            .enumerate()
            .map(|(index, &start)| (format!("{prefix}{index}"), starting_at(start)))
            .collect()
    }

    fn full_reads(count: usize) -> Vec<(String, Vec<(u32, u32)>)> {
        (0..count)
            .map(|index| (format!("full{index}"), START_REFERENCE.to_vec()))
            .collect()
    }

    #[test]
    fn reads_that_start_inside_an_intron_are_an_isoform_of_their_own() {
        for strand in [Strand::Plus, Strand::Minus] {
            // Six reads start about 100 bases inside the first intron, four are
            // truncated inside the second exon, and one starts 50 bases further out.
            let mut reads = full_reads(3);
            reads.extend(named("start", &[1300, 1302, 1298, 1305, 1300, 1296]));
            reads.extend(named("truncated", &[1450, 1450, 1450, 1450]));
            reads.extend(named("lone", &[1250]));
            let isoforms = cluster_starts(strand, &reads);
            assert_eq!(isoforms.len(), 2, "{strand:?}");

            let reference = isoforms.iter().find(|isoform| isoform.annotated).unwrap();
            let started = isoforms.iter().find(|isoform| !isoform.annotated).unwrap();
            // It begins where most of its reads begin: not at the read that starts
            // furthest out, and not where the four truncated reads start.
            assert_eq!(started.exons, [(1300, 1600), (1800, 2600)], "{strand:?}");
            for index in 0..6 {
                let read = format!("start{index}");
                assert!(started.reads.contains(&read), "{strand:?} {read}");
                assert!(!reference.reads.contains(&read), "{strand:?} {read}");
            }
            // A read truncated inside the exon is a copy of either.
            for index in 0..4 {
                let read = format!("truncated{index}");
                assert!(reference.reads.contains(&read), "{strand:?} {read}");
                assert!(started.reads.contains(&read), "{strand:?} {read}");
            }
            for index in 0..3 {
                assert!(reference.reads.contains(&format!("full{index}")));
            }
        }
    }

    #[test]
    fn a_few_reads_starting_inside_an_intron_are_merged_as_before() {
        for strand in [Strand::Plus, Strand::Minus] {
            let mut reads = full_reads(3);
            reads.extend(named("start", &[1300, 1302, 1298, 1305]));
            let isoforms = cluster_starts(strand, &reads);
            assert_eq!(isoforms.len(), 1, "{strand:?}");
            assert!(isoforms[0].annotated);
            assert_eq!(isoforms[0].reads.len(), 7, "{strand:?}");
        }
    }

    #[test]
    fn a_start_counts_as_inside_the_exon_up_to_the_junction_tolerance() {
        for strand in [Strand::Plus, Strand::Minus] {
            // Ten bases before the exon is where an aligner leaves a read's first bases.
            let mut reads = full_reads(3);
            reads.extend(named("near", &[1390; 6]));
            let isoforms = cluster_starts(strand, &reads);
            assert_eq!(isoforms.len(), 1, "{strand:?}");
            assert_eq!(isoforms[0].reads.len(), 9, "{strand:?}");

            // Eleven bases before it is outside.
            let mut reads = full_reads(3);
            reads.extend(named("out", &[1389; 6]));
            let isoforms = cluster_starts(strand, &reads);
            assert_eq!(isoforms.len(), 2, "{strand:?}");
            let started = isoforms.iter().find(|isoform| !isoform.annotated).unwrap();
            assert_eq!(started.exons, [(1389, 1600), (1800, 2600)], "{strand:?}");
            assert_eq!(started.reads.len(), 6, "{strand:?}");
        }
    }

    #[test]
    fn a_read_at_the_edge_of_a_pile_inside_the_exon_does_not_split_the_pile_off() {
        for strand in [Strand::Plus, Strand::Minus] {
            // Twenty reads start six bases before the exon, inside the tolerance. Two
            // more start eleven and thirteen bases before it. They have the support of
            // the pile, but the pile lies inside the exon.
            let mut reads = full_reads(3);
            reads.extend(named("pile", &[1394; 20]));
            reads.extend(named("edge", &[1389, 1387]));
            let isoforms = cluster_starts(strand, &reads);
            assert_eq!(isoforms.len(), 1, "{strand:?}");
            assert!(isoforms[0].annotated);
            assert_eq!(isoforms[0].reads.len(), 25, "{strand:?}");
        }
    }

    #[test]
    fn reads_that_run_through_an_intron_into_the_exon_before_it_are_kept_apart() {
        for strand in [Strand::Plus, Strand::Minus] {
            // The first exon of these reads covers the whole first intron.
            let mut reads = full_reads(3);
            reads.extend(named("through", &[1100, 1101, 1099, 1100, 1102, 1100]));
            let isoforms = cluster_starts(strand, &reads);
            assert_eq!(isoforms.len(), 2, "{strand:?}");
            let retained = isoforms.iter().find(|isoform| !isoform.annotated).unwrap();
            assert_eq!(retained.exons, [(1100, 1600), (1800, 2600)], "{strand:?}");
            assert_eq!(retained.reads.len(), 6, "{strand:?}");
            let reference = isoforms.iter().find(|isoform| isoform.annotated).unwrap();
            assert_eq!(reference.reads.len(), 3, "{strand:?}");
        }
    }

    #[test]
    fn a_pile_of_truncated_reads_inside_the_exon_stays_with_the_longer_isoform() {
        for strand in [Strand::Plus, Strand::Minus] {
            let mut reads = full_reads(3);
            reads.extend(named("truncated", &[1450, 1451, 1449, 1450, 1452, 1450]));
            let isoforms = cluster_starts(strand, &reads);
            assert_eq!(isoforms.len(), 1, "{strand:?}");
            assert_eq!(isoforms[0].reads.len(), 9, "{strand:?}");
        }
    }

    #[test]
    fn start_support_is_the_reads_of_the_pile_and_its_middle_on_both_strands() {
        for strand in [Strand::Plus, Strand::Minus] {
            // Starts in plus-strand terms. The first six are one pile; 1250 is alone.
            let starts = [1296u32, 1298, 1300, 1300, 1302, 1305, 1250];
            let tracks: Vec<Track> = starts
                .iter()
                .enumerate()
                .map(|(index, &start)| {
                    make_track(
                        &format!("read{index}"),
                        strand,
                        &on_strand(strand, &starting_at(start)),
                        "nanopore_read",
                        0,
                    )
                })
                .collect();
            let junctions: Vec<Vec<u32>> = tracks
                .iter()
                .map(|track| junction_positions(&track.tx))
                .collect();
            let support = build_five_prime_start_support(&tracks, &junctions, 15);
            // A position in plus-strand terms, as the tracks have it.
            let placed = |position: u32| match strand {
                Strand::Minus => 3000 - position,
                _ => position,
            };
            for cluster in &support[..6] {
                // Of the two middle starts, 1300 and 1300, either is 1300; with the
                // pile 1296..1305 the earlier middle one in transcript direction.
                assert_eq!(
                    *cluster,
                    Some(StartCluster {
                        reads: 6,
                        center: placed(1300)
                    }),
                    "{strand:?}"
                );
            }
            assert_eq!(
                support[6],
                Some(StartCluster {
                    reads: 1,
                    center: placed(1250)
                }),
                "{strand:?}"
            );

            // Four starts, two on either side: the middle is the earlier of the two in
            // transcript direction, which is the mirror image on the other strand.
            let even: Vec<Track> = [1300u32, 1302, 1306, 1308]
                .iter()
                .enumerate()
                .map(|(index, &start)| {
                    make_track(
                        &format!("even{index}"),
                        strand,
                        &on_strand(strand, &starting_at(start)),
                        "nanopore_read",
                        0,
                    )
                })
                .collect();
            let junctions: Vec<Vec<u32>> = even
                .iter()
                .map(|track| junction_positions(&track.tx))
                .collect();
            let support = build_five_prime_start_support(&even, &junctions, 15);
            assert!(
                support.iter().all(|cluster| *cluster
                    == Some(StartCluster {
                        reads: 4,
                        center: placed(1302)
                    })),
                "{strand:?} {support:?}"
            );
        }
    }

    #[test]
    fn the_exon_a_truncated_copy_starts_in_and_the_positions_before_it() {
        // Boundaries in transcript order: exon end, exon start, exon end, exon start.
        let long = [1200u32, 1400, 1600, 1800];
        assert_eq!(container_exon_start(&[1600, 1800], &long), Some(1400));
        // The same chain, a chain that is not its 3' part, and one that would begin
        // with an exon start are not truncated copies.
        assert_eq!(container_exon_start(&long, &long), None);
        assert_eq!(container_exon_start(&[1610, 1800], &long), None);
        assert_eq!(container_exon_start(&[1400, 1600, 1800], &long), None);

        // On the plus strand positions before the exon are lower.
        assert_eq!(
            positions_before_exon((1290, 1305), 1400, Strand::Plus, 10),
            Some((1290, 1305))
        );
        assert_eq!(
            positions_before_exon((1380, 1450), 1400, Strand::Plus, 10),
            Some((1380, 1389))
        );
        assert_eq!(
            positions_before_exon((1390, 1450), 1400, Strand::Plus, 10),
            None
        );
        // On the minus strand they are higher.
        assert_eq!(
            positions_before_exon((1550, 1620), 1600, Strand::Minus, 10),
            Some((1611, 1620))
        );
        assert_eq!(
            positions_before_exon((1550, 1610), 1600, Strand::Minus, 10),
            None
        );
        assert_eq!(
            positions_before_exon((1, 5), 1600, Strand::Unknown, 10),
            None
        );
    }

    // ---- Merge order -------------------------------------------------------------------

    /// One splice chain; the annotated isoform ends at 2060.
    const END_REFERENCE: &[(u32, u32)] = &[(1000, 1100), (1500, 1600), (1800, 2060)];

    /// A read with the splice chain of [`END_REFERENCE`] from `start` to `end`.
    fn ending_at(start: u32, end: u32) -> Vec<(u32, u32)> {
        vec![(start, 1100), (1500, 1600), (1800, end)]
    }

    /// An isoform in plus-strand terms, as `(exons, annotated, member reads)`.
    type CatalogIsoform = (Vec<(u32, u32)>, bool, Vec<String>);

    /// The isoforms and the reads left unused.
    type Catalog = (Vec<CatalogIsoform>, Vec<String>);

    /// A read as `(name, exons, score)`.
    type ScoredRead = (String, Vec<(u32, u32)>, u32);

    /// Cluster `reads`, given on the plus strand, with `reference` on `strand`, in
    /// batches of `batch_size`.
    fn catalog(
        strand: Strand,
        reference: &[(u32, u32)],
        reads: &[(String, Vec<(u32, u32)>)],
        batch_size: usize,
    ) -> Catalog {
        let reads: Vec<ScoredRead> = reads
            .iter()
            .map(|(name, exons)| (name.clone(), exons.clone(), 0))
            .collect();
        catalog_with_sl(strand, reference, &reads, -1, batch_size)
    }

    /// Like [`catalog`], for reads given as `(name, exons, score)`: a score above
    /// `sw_score` is SL evidence.
    fn catalog_with_sl(
        strand: Strand,
        reference: &[(u32, u32)],
        reads: &[ScoredRead],
        sw_score: i64,
        batch_size: usize,
    ) -> Catalog {
        let references = [make_tx(
            "ref",
            strand,
            &on_strand(strand, reference),
            "isoform_anno",
            0,
        )];
        let reads: Vec<Transcript> = reads
            .iter()
            .map(|(name, exons, score)| {
                make_tx(
                    name,
                    strand,
                    &on_strand(strand, exons),
                    "nanopore_read",
                    *score,
                )
            })
            .collect();
        let result = clusterj(&reads, Some(&references), 1, sw_score, batch_size, 100);
        let mut isoforms: Vec<CatalogIsoform> = result
            .isoforms
            .iter()
            .map(|isoform| {
                let exons: Vec<(u32, u32)> = isoform
                    .exons
                    .iter()
                    .map(|exon| (exon.start.get(), exon.end.get()))
                    .collect();
                let mut members: Vec<String> = result
                    .read_to_isoform
                    .iter()
                    .filter(|(_, isoform_id)| *isoform_id == isoform.name)
                    .map(|(read, _)| read.clone())
                    .collect();
                members.sort();
                (on_strand(strand, &exons), isoform.name == "ref", members)
            })
            .collect();
        isoforms.sort();
        let mut unused: Vec<String> = result.unused.iter().map(|tx| tx.name.clone()).collect();
        unused.sort();
        (isoforms, unused)
    }

    #[test]
    fn reads_that_end_at_the_annotated_end_join_the_annotated_isoform() {
        // Six reads end 10 bases before the annotated 3' end. Five more end 52 to 55
        // bases before it, 42 to 45 from where the six end: the edge of the same pile.
        let mut reads: Vec<(String, Vec<(u32, u32)>)> = [1010, 1004, 1020, 1012, 1008, 1015]
            .into_iter()
            .enumerate()
            .map(|(index, start)| (format!("main{index}"), ending_at(start, 2050)))
            .collect();
        reads.extend(
            [
                (1006, 2005),
                (1018, 2005),
                (1011, 2006),
                (1002, 2007),
                (1016, 2008),
            ]
            .into_iter()
            .enumerate()
            .map(|(index, (start, end))| (format!("short{index}"), ending_at(start, end))),
        );
        let mut all: Vec<String> = reads.iter().map(|(name, _)| name.clone()).collect();
        all.sort();
        let mut reversed = reads.clone();
        reversed.reverse();

        for strand in [Strand::Plus, Strand::Minus] {
            for batch_size in [0, 1, 2, 3, 500] {
                for reads in [&reads, &reversed] {
                    let (isoforms, unused) = catalog(strand, END_REFERENCE, reads, batch_size);
                    // When reads were merged in the order of their position, the five
                    // were merged into the six first on the plus strand, and the six
                    // were then kept from the annotated isoform: it was left without a
                    // read, beside a copy of it holding all eleven. When each read was
                    // judged by its own end, the five stood alone, 52 bases or more
                    // from the annotated end. The pile is now one end, 10 bases from
                    // the annotated one.
                    assert_eq!(
                        isoforms,
                        [(END_REFERENCE.to_vec(), true, all.clone())],
                        "{strand:?} batch={batch_size}"
                    );
                    assert!(unused.is_empty());
                }
            }
        }
    }

    #[test]
    fn tracks_are_examined_from_the_best_container_down() {
        for strand in [Strand::Plus, Strand::Minus] {
            let track = |name: &str, exons: &[(u32, u32)]| {
                make_track(name, strand, &on_strand(strand, exons), "nanopore_read", 0)
            };
            // Given in the reverse of the expected order. The truncated read runs far
            // past the others and has the most exon bases of all. One read ends at a
            // site, and has the fewest exon bases of those with its junctions.
            let mut at_a_site = track("at_a_site", &ending_at(1040, 2000));
            at_a_site.terminal_support.three_prime_site = three_prime_position(&at_a_site.tx);
            let tracks = [
                track("short_fragment", &[(1850, 1990)]),
                track("long_fragment", &[(1820, 2000)]),
                track("truncated", &[(1550, 1600), (1800, 2600)]),
                track("fewer_bases", &ending_at(1020, 2000)),
                track("as_many_bases_ends_earlier", &ending_at(1000, 2040)),
                track("as_many_bases_ends_later", &ending_at(1010, 2050)),
                track("most_bases", &ending_at(990, 2050)),
                at_a_site,
            ];
            let junctions: Vec<Vec<u32>> = tracks
                .iter()
                .map(|track| junction_positions(&track.tx))
                .collect();
            let exon_lens: Vec<u32> = tracks.iter().map(|track| exon_len(&track.tx)).collect();
            let order: Vec<&str> = merge_source_order(&tracks, &junctions, &exon_lens)
                .into_iter()
                .map(|idx| tracks[idx].tx.name.as_str())
                .collect();
            // More splice junctions first, then the track that ends at a site, then
            // more exon bases, then the track that reaches further 3'; tracks without
            // introns last, the longest first.
            assert_eq!(
                order,
                [
                    "at_a_site",
                    "most_bases",
                    "as_many_bases_ends_later",
                    "as_many_bases_ends_earlier",
                    "fewer_bases",
                    "truncated",
                    "long_fragment",
                    "short_fragment",
                ],
                "{strand:?}"
            );
            let in_order: Vec<String> = in_merge_order(tracks.to_vec())
                .into_iter()
                .map(|track| track.tx.name)
                .collect();
            assert_eq!(in_order, order, "{strand:?}");
        }
    }

    #[test]
    fn a_track_merges_only_into_tracks_that_are_kept() {
        // Seven reads each open a gap at a different place, 3 bases apart: no two have
        // the same intron, and each is within the offset of 10 of its neighbours only.
        // They have as many exon bases and the same ends, so the last name is examined
        // first.
        for strand in [Strand::Plus, Strand::Minus] {
            let gap = |step: u32| -> Vec<(u32, u32)> {
                vec![(100, 200), (300, 500 + 3 * step), (560 + 3 * step, 900)]
            };
            let mut tracks: Vec<Track> = (0..7)
                .map(|step| {
                    make_track(
                        &format!("gap{step}"),
                        strand,
                        &on_strand(strand, &gap(step)),
                        "nanopore_read",
                        0,
                    )
                })
                .collect();
            let kept = junction_simple_merge_with_options(
                &mut tracks,
                DEFAULT_SW_SCORE,
                SlMergeOptions::default(),
                ThreePrimeMergeOptions::default(),
                DEFAULT_JUNCTION_CORRECTION_OFFSET,
            );
            // `gap6` is kept and takes the three within its reach. `gap2` is 12 bases
            // from it. `gap3` is within reach of `gap2`, but it was merged away, and a
            // track is not reached through one that is no longer there: `gap2` is kept
            // and takes the two that are left. The seven used to be chained into one.
            let members = |idx: usize| -> Vec<String> {
                let mut names: Vec<String> = tracks[idx]
                    .subreads
                    .iter()
                    .map(|read| read.name.clone())
                    .collect();
                names.sort();
                names
            };
            assert_eq!(kept, [2, 6], "{strand:?}");
            assert_eq!(members(6), ["gap3", "gap4", "gap5", "gap6"], "{strand:?}");
            assert_eq!(members(2), ["gap0", "gap1", "gap2"], "{strand:?}");
        }
    }

    /// Reads of a made-up gene with four exons: full copies whose 3' ends pile up at the
    /// annotated end and 20, 55 and 110 bases before it or lie anywhere in the last
    /// exon, 5'-truncated copies, copies that skip the third exon, a pile of reads
    /// starting inside the first intron, and reads without introns in the last exon.
    fn made_up_reads(seed: u64) -> Vec<(String, Vec<(u32, u32)>)> {
        let mut state = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15).wrapping_add(1);
        let mut below = move |bound: u32| -> u32 {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            ((state >> 33) % u64::from(bound)) as u32
        };
        const PILES: [u32; 4] = [1500, 1480, 1445, 1390];
        let mut reads: Vec<(String, Vec<(u32, u32)>)> = Vec::new();
        let mut add = |kind: &str, exons: Vec<(u32, u32)>| {
            reads.push((format!("{kind}{:03}", reads.len()), exons));
        };
        for _ in 0..40 + below(30) {
            let end = PILES[below(4) as usize] - below(8);
            add(
                "full",
                vec![(190 + below(40), 300), (500, 600), (800, 900), (1100, end)],
            );
        }
        for _ in 0..6 {
            let end = 1300 + below(200);
            add(
                "scattered",
                vec![(190 + below(40), 300), (500, 600), (800, 900), (1100, end)],
            );
        }
        for _ in 0..10 {
            let end = PILES[below(4) as usize] - below(8);
            if below(2) == 0 {
                add(
                    "truncated",
                    vec![(510 + below(80), 600), (800, 900), (1100, end)],
                );
            } else {
                add("truncated", vec![(810 + below(80), 900), (1100, end)]);
            }
        }
        for _ in 0..8 {
            let end = PILES[below(2) as usize] - below(8);
            add(
                "skipping",
                vec![(190 + below(40), 300), (500, 600), (1100, end)],
            );
        }
        for _ in 0..6 {
            let end = PILES[below(2) as usize] - below(8);
            add(
                "inner_start",
                vec![(417 + below(7), 600), (800, 900), (1100, end)],
            );
        }
        for _ in 0..5 {
            let end = PILES[below(4) as usize] - below(8);
            add("fragment", vec![(1150 + below(100), end)]);
        }
        reads
    }

    #[test]
    fn clustering_does_not_depend_on_strand_batch_size_or_input_order() {
        const REFERENCE: &[(u32, u32)] = &[(200, 300), (500, 600), (800, 900), (1100, 1500)];
        for seed in 0..12 {
            let reads = made_up_reads(seed);
            let mut reversed = reads.clone();
            reversed.reverse();
            let expected = catalog(Strand::Plus, REFERENCE, &reads, 0);
            assert!(
                expected.0.len() > 3,
                "seed={seed}: {} isoforms",
                expected.0.len()
            );
            for strand in [Strand::Plus, Strand::Minus] {
                for batch_size in [0, 7, 500] {
                    for reads in [&reads, &reversed] {
                        assert_eq!(
                            catalog(strand, REFERENCE, reads, batch_size),
                            expected,
                            "seed={seed} {strand:?} batch={batch_size}"
                        );
                    }
                }
            }
        }
    }
    // ---- End sites -----------------------------------------------------------------

    /// An annotated isoform that splices differently, so the reads of [`ending_at`]
    /// make isoforms of their own.
    const OTHER_REFERENCE: &[(u32, u32)] = &[(800, 1050), (1700, 2100)];

    /// `count` reads named `<name>0`, `<name>1`, ... from `start` to `end`.
    fn pile(name: &str, count: usize, start: u32, end: u32) -> Vec<(String, Vec<(u32, u32)>)> {
        (0..count)
            .map(|index| (format!("{name}{index}"), ending_at(start, end)))
            .collect()
    }

    fn names(reads: &[(String, Vec<(u32, u32)>)]) -> Vec<String> {
        let mut names: Vec<String> = reads.iter().map(|(name, _)| name.clone()).collect();
        names.sort();
        names
    }

    /// The catalog of `reads` with `reference`, which must be the same on either
    /// strand, for every batch size and in both input orders.
    fn catalog_on_both_strands(
        reference: &[(u32, u32)],
        reads: &[(String, Vec<(u32, u32)>)],
    ) -> Vec<CatalogIsoform> {
        let mut reversed = reads.to_vec();
        reversed.reverse();
        let (expected, unused) = catalog(Strand::Plus, reference, reads, 0);
        assert!(unused.is_empty());
        for strand in [Strand::Plus, Strand::Minus] {
            for batch_size in [0, 1, 3, 500] {
                for reads in [reads, reversed.as_slice()] {
                    assert_eq!(
                        catalog(strand, reference, reads, batch_size),
                        (expected.clone(), Vec::new()),
                        "{strand:?} batch={batch_size}"
                    );
                }
            }
        }
        expected
    }

    #[test]
    fn a_pile_centred_beyond_the_reach_of_the_annotated_end_stays_apart_whole() {
        // Eight reads end 60 bases before the annotated 3' end, and three at the edge
        // of that pile end 35 to 40 bases before it. Judged one by one, the three were
        // merged into the annotated isoform. They end where the eight end.
        let mut reads = pile("core", 8, 1010, 2000);
        reads.extend([
            ("edge0".to_owned(), ending_at(1010, 2020)),
            ("edge1".to_owned(), ending_at(1016, 2022)),
            ("edge2".to_owned(), ending_at(1004, 2025)),
        ]);
        assert_eq!(
            catalog_on_both_strands(END_REFERENCE, &reads),
            [
                (END_REFERENCE.to_vec(), true, Vec::new()),
                (ending_at(1010, 2000), false, names(&reads)),
            ]
        );
    }

    #[test]
    fn one_read_that_reaches_further_does_not_split_a_pile() {
        // Twelve reads end at 2000. Five run 27 bases on and five stop 30 bases short:
        // all within 50 bases of where most reads end. Measured from the read that
        // reaches furthest, at 2027, the five at 1970 were 57 bases away, and the pile
        // made two isoforms, neither of which ended at 2000.
        let mut reads = pile("mode", 12, 1010, 2000);
        reads.extend(pile("past", 5, 1005, 2027));
        reads.extend(pile("short", 5, 1010, 1970));
        assert_eq!(
            catalog_on_both_strands(OTHER_REFERENCE, &reads),
            [
                (OTHER_REFERENCE.to_vec(), true, Vec::new()),
                (ending_at(1010, 2000), false, names(&reads)),
            ]
        );
    }

    #[test]
    fn two_piles_are_two_isoforms_that_end_where_most_of_their_reads_end() {
        let mut near = pile("near", 5, 1010, 2000);
        near.push(("near5".to_owned(), ending_at(1010, 1996)));
        near.push(("near6".to_owned(), ending_at(1010, 2004)));
        let mut far = pile("far", 4, 1010, 2300);
        far.push(("far4".to_owned(), ending_at(1010, 2303)));
        far.push(("far5".to_owned(), ending_at(1010, 2303)));
        // The read that reaches furthest, at both ends.
        far.push(("far6".to_owned(), ending_at(995, 2306)));
        let reads: Vec<_> = near.iter().chain(&far).cloned().collect();
        assert_eq!(
            catalog_on_both_strands(OTHER_REFERENCE, &reads),
            [
                (OTHER_REFERENCE.to_vec(), true, Vec::new()),
                (ending_at(1010, 2000), false, names(&near)),
                (ending_at(1010, 2300), false, names(&far)),
            ]
        );
    }

    #[test]
    fn the_thinning_edge_of_a_pile_makes_no_isoform() {
        // Forty reads end at 2000. Five end 52 to 59 bases before that, within 10
        // bases of one another.
        let core = pile("core", 40, 1010, 2000);
        let beyond: Vec<_> = [1948, 1948, 1946, 1944, 1941]
            .into_iter()
            .enumerate()
            .map(|(index, end)| (format!("beyond{index}"), ending_at(1010, end)))
            .collect();
        // With nothing between them and the forty they are a pile of their own.
        let apart: Vec<_> = core.iter().chain(&beyond).cloned().collect();
        assert_eq!(
            catalog_on_both_strands(OTHER_REFERENCE, &apart),
            [
                (OTHER_REFERENCE.to_vec(), true, Vec::new()),
                (ending_at(1010, 1948), false, names(&beyond)),
                (ending_at(1010, 2000), false, names(&core)),
            ]
        );

        // When the reads thin out from the forty down to them, they are the edge of
        // that pile, and its reads.
        let mut thinning = apart.clone();
        for (end, count) in [
            (1975, 6),
            (1970, 5),
            (1966, 4),
            (1962, 4),
            (1958, 3),
            (1955, 3),
            (1952, 2),
            (1950, 2),
        ] {
            thinning.extend(pile(&format!("edge{end}_"), count, 1010, end));
        }
        assert_eq!(
            catalog_on_both_strands(OTHER_REFERENCE, &thinning),
            [
                (OTHER_REFERENCE.to_vec(), true, Vec::new()),
                (ending_at(1010, 2000), false, names(&thinning)),
            ]
        );
    }

    #[test]
    fn the_reads_of_a_site_take_in_a_longer_read_that_ends_at_no_site() {
        // Two reads are a site here. The longest read ends 30 bases past them.
        let three_prime_options = ThreePrimeMergeOptions {
            min_three_prime_cluster_support: 2,
            ..ThreePrimeMergeOptions::default()
        };
        let merge = |lone: &[(u32, u32)]| {
            let mut tracks = vec![
                make_track(
                    "pile0",
                    Strand::Plus,
                    &ending_at(1000, 2000),
                    "nanopore_read",
                    0,
                ),
                make_track(
                    "pile1",
                    Strand::Plus,
                    &ending_at(1000, 2000),
                    "nanopore_read",
                    0,
                ),
                make_track("lone", Strand::Plus, lone, "nanopore_read", 0),
            ];
            let keep = junction_simple_merge_with_options(
                &mut tracks,
                -1,
                SlMergeOptions::default(),
                three_prime_options,
                10,
            );
            let mut kept: Vec<(String, usize)> = keep
                .into_iter()
                .map(|idx| (tracks[idx].tx.name.clone(), tracks[idx].subreads.len()))
                .collect();
            kept.sort();
            kept
        };
        // With one splice site 4 bases off, in an intron too weak to stand by itself,
        // it has the same junctions seen imprecisely, but another splice chain, with
        // no site. One read does not say where an isoform ends: it takes in no read
        // of the site, and the read of the site takes it in although it is shorter.
        assert_eq!(
            merge(&[(1000, 1100), (1504, 1600), (1800, 2030)]),
            [("pile1".to_owned(), 3)]
        );
        // With their splice chain it ends at their site, 30 bases from its centre, and
        // takes them in as the longest read of the site.
        assert_eq!(merge(&ending_at(1000, 2030)), [("lone".to_owned(), 3)]);
    }

    #[test]
    fn a_pile_takes_in_a_lone_longer_read() {
        // Eight reads end at 2000. One read with their splice junctions runs 228 bases
        // further and starts 110 bases earlier; no other read ends near it. It used to
        // be an isoform of its own, since it holds more exon bases than any read of
        // the pile. It does not show another isoform, and is a read of theirs.
        let mut reads = pile("core", 8, 1010, 2000);
        reads.push(("lone".to_owned(), ending_at(900, 2228)));
        assert_eq!(
            catalog_on_both_strands(OTHER_REFERENCE, &reads),
            [
                (OTHER_REFERENCE.to_vec(), true, Vec::new()),
                (ending_at(1010, 2000), false, names(&reads)),
            ]
        );
    }

    #[test]
    fn a_lone_longer_read_between_two_piles_is_a_read_of_both() {
        let near = pile("near", 7, 1010, 2000);
        let far = pile("far", 7, 1010, 2300);
        let lone = ("lone".to_owned(), ending_at(1000, 2150));
        let reads: Vec<_> = near
            .iter()
            .chain(&far)
            .chain(std::iter::once(&lone))
            .cloned()
            .collect();
        let with_lone = |pile: &[(String, Vec<(u32, u32)>)]| {
            let mut members = names(pile);
            members.push("lone".to_owned());
            members.sort();
            members
        };
        assert_eq!(
            catalog_on_both_strands(OTHER_REFERENCE, &reads),
            [
                (OTHER_REFERENCE.to_vec(), true, Vec::new()),
                (ending_at(1010, 2000), false, with_lone(&near)),
                (ending_at(1010, 2300), false, with_lone(&far)),
            ]
        );
    }

    #[test]
    fn without_a_pile_the_longest_read_is_still_the_container() {
        // Five reads with one splice chain end 50 bases or more apart: no pile. The
        // longest takes in the others, and the ends are voted by the five.
        let reads: Vec<(String, Vec<(u32, u32)>)> = [
            (1010, 2000),
            (1010, 2050),
            (1010, 2100),
            (1010, 2160),
            (1000, 2228),
        ]
        .into_iter()
        .enumerate()
        .map(|(index, (start, end))| (format!("read{index}"), ending_at(start, end)))
        .collect();
        assert_eq!(
            catalog_on_both_strands(OTHER_REFERENCE, &reads),
            [
                (OTHER_REFERENCE.to_vec(), true, Vec::new()),
                (ending_at(1010, 2100), false, names(&reads)),
            ]
        );
    }

    #[test]
    fn reads_of_two_sites_are_not_merged_through_a_read_that_ends_between_them() {
        // Eight reads end at 2000 and five at 2060: two sites 60 bases apart. A read
        // of the first site ends at 2040, 20 bases from the second, and holds the most
        // exon bases. The reads of the second site are compared with the site at which
        // it ends, not with its own end, and are not merged into it.
        let first = pile("first", 8, 1010, 2000);
        let second = pile("second", 5, 1010, 2060);
        let mut reads: Vec<_> = first.iter().chain(&second).cloned().collect();
        reads.push(("between".to_owned(), ending_at(980, 2040)));
        let mut at_first = names(&first);
        at_first.push("between".to_owned());
        at_first.sort();
        assert_eq!(
            catalog_on_both_strands(OTHER_REFERENCE, &reads),
            [
                (OTHER_REFERENCE.to_vec(), true, Vec::new()),
                (ending_at(1010, 2000), false, at_first),
                (ending_at(1010, 2060), false, names(&second)),
            ]
        );
    }

    #[test]
    fn sl_reads_of_two_sites_are_not_merged_through_a_read_that_starts_between_them() {
        // Six reads with SL evidence start at 1040 and three at 1000: two SL sites 40
        // bases apart. A seventh read starts at 1020, between them, and holds the most
        // exon bases. It starts at the stronger site, so the reads of that site are
        // merged into it and the three at 1000 are not, although it starts within the
        // SL offset of them.
        let far = pile("far", 6, 1040, 2000);
        let near = pile("near", 3, 1000, 2000);
        let mut reads: Vec<_> = far.iter().chain(&near).cloned().collect();
        reads.push(("between".to_owned(), ending_at(1020, 2030)));
        let mut at_far = names(&far);
        at_far.push("between".to_owned());
        at_far.sort();
        assert_eq!(
            sl_catalog_on_both_strands(&scored(reads, 12)),
            [
                (OTHER_REFERENCE.to_vec(), true, Vec::new()),
                (ending_at(1000, 2000), false, names(&near)),
                (ending_at(1040, 2000), false, at_far),
            ]
        );
    }

    /// An annotated isoform that splices differently and ends before the last exon of
    /// the reads of [`ending_at`], so that a read without introns in that exon is not a
    /// fragment of it.
    const SHORT_OTHER_REFERENCE: &[(u32, u32)] = &[(800, 1050), (1700, 1790)];

    #[test]
    fn a_read_without_introns_is_compared_with_the_isoform_as_it_ends() {
        let without_introns =
            |name: &str, start: u32, end: u32| (name.to_owned(), vec![(start, end)]);

        // Eight reads end at 2000, and the read with the most exon bases ends 40 bases
        // past them: it is the read that is kept, and the isoform ends at 2000. A read
        // without introns that ends 8 bases past 2000 is a fragment of the isoform. One
        // that ends 65 bases past it is not, although it ends 25 bases past the read
        // that was kept, within the 50 a read may run on: compared with that read it
        // was clustered with the isoform, and then fitted no isoform in unique
        // counting. It is kept, and the shorter read is a fragment of it as well.
        let mut spliced = pile("core", 8, 1010, 2000);
        spliced.push(("reach".to_owned(), ending_at(1000, 2040)));
        let mut reads = spliced.clone();
        reads.push(without_introns("inside", 1850, 2008));
        reads.push(without_introns("past", 1850, 2065));
        let mut members = names(&spliced);
        members.push("inside".to_owned());
        members.sort();
        assert_eq!(
            catalog_on_both_strands(SHORT_OTHER_REFERENCE, &reads),
            [
                (SHORT_OTHER_REFERENCE.to_vec(), true, Vec::new()),
                (ending_at(1010, 2000), false, members),
                (
                    vec![(1850, 2065)],
                    false,
                    vec!["inside".to_owned(), "past".to_owned()]
                ),
            ]
        );

        // The read that is kept can also end before the others, here by 25 bases. A read
        // without introns that ends 40 bases past the isoform's end, 65 past that read,
        // is a fragment of the isoform; compared with that read it was an isoform of
        // its own.
        let mut reads = pile("core", 8, 1010, 2000);
        reads.push(("early".to_owned(), ending_at(900, 1975)));
        reads.push(without_introns("near_end", 1850, 2040));
        assert_eq!(
            catalog_on_both_strands(SHORT_OTHER_REFERENCE, &reads),
            [
                (SHORT_OTHER_REFERENCE.to_vec(), true, Vec::new()),
                (ending_at(1010, 2000), false, names(&reads)),
            ]
        );

        // Without a pile the isoform ends where the vote of its reads puts it, here at
        // 2100, 128 bases before the end of the longest read.
        let spliced: Vec<(String, Vec<(u32, u32)>)> = [
            (1010, 2000),
            (1010, 2050),
            (1010, 2100),
            (1010, 2160),
            (1000, 2228),
        ]
        .into_iter()
        .enumerate()
        .map(|(index, (start, end))| (format!("read{index}"), ending_at(start, end)))
        .collect();
        let mut reads = spliced.clone();
        reads.push(without_introns("within", 1850, 2105));
        reads.push(without_introns("beyond", 1850, 2200));
        let mut members = names(&spliced);
        members.push("within".to_owned());
        members.sort();
        assert_eq!(
            catalog_on_both_strands(SHORT_OTHER_REFERENCE, &reads),
            [
                (SHORT_OTHER_REFERENCE.to_vec(), true, Vec::new()),
                (ending_at(1010, 2100), false, members),
                (
                    vec![(1850, 2200)],
                    false,
                    vec!["beyond".to_owned(), "within".to_owned()]
                ),
            ]
        );
    }

    #[test]
    fn a_settled_isoform_takes_in_reads_and_is_merged_into_nothing() {
        // Two reads with one splice chain, and a third that is an exact copy of the
        // shorter one. The shorter is merged into the longer, unless it is an isoform
        // whose ends are final: then it stays, and its copy is merged into the longer
        // read and not coalesced with it.
        let merge = |settled: bool| {
            let mut tracks = vec![
                make_track(
                    "short",
                    Strand::Plus,
                    &ending_at(1010, 2000),
                    "nanopore_read",
                    0,
                ),
                make_track(
                    "long",
                    Strand::Plus,
                    &ending_at(1000, 2000),
                    "nanopore_read",
                    0,
                ),
                make_track(
                    "copy",
                    Strand::Plus,
                    &ending_at(1010, 2000),
                    "nanopore_read",
                    0,
                ),
            ];
            freeze_terminal_cluster_support(
                &mut tracks,
                -1,
                SlMergeOptions::default(),
                ThreePrimeMergeOptions::default(),
            );
            tracks[0].settled = settled;
            let introns = intron_support(&tracks, DEFAULT_JUNCTION_CORRECTION_MIN_SUPPORT);
            let keep = junction_simple_merge_with_frozen_support(
                &mut tracks,
                SlMergeOptions::default(),
                ThreePrimeMergeOptions::default(),
                10,
                &introns,
            );
            let mut kept: Vec<(String, usize)> = keep
                .into_iter()
                .map(|idx| (tracks[idx].tx.name.clone(), tracks[idx].subreads.len()))
                .collect();
            kept.sort();
            kept
        };
        assert_eq!(merge(false).len(), 1);
        assert_eq!(merge(false)[0].1, 3);
        // The copy is a fragment of both; the settled isoform keeps its own read.
        assert_eq!(
            merge(true),
            [("long".to_owned(), 2), ("short".to_owned(), 2)]
        );
    }

    /// Like [`catalog_on_both_strands`], for reads with a score: 12 is SL evidence.
    fn sl_catalog_on_both_strands(reads: &[ScoredRead]) -> Vec<CatalogIsoform> {
        let mut reversed = reads.to_vec();
        reversed.reverse();
        let (expected, unused) = catalog_with_sl(Strand::Plus, OTHER_REFERENCE, reads, 11, 0);
        assert!(unused.is_empty());
        for strand in [Strand::Plus, Strand::Minus] {
            for batch_size in [0, 1, 3, 500] {
                for reads in [reads, reversed.as_slice()] {
                    assert_eq!(
                        catalog_with_sl(strand, OTHER_REFERENCE, reads, 11, batch_size),
                        (expected.clone(), Vec::new()),
                        "{strand:?} batch={batch_size}"
                    );
                }
            }
        }
        expected
    }

    fn scored(reads: Vec<(String, Vec<(u32, u32)>)>, score: u32) -> Vec<ScoredRead> {
        reads
            .into_iter()
            .map(|(name, exons)| (name, exons, score))
            .collect()
    }

    #[test]
    fn an_sl_isoform_starts_where_most_reads_with_sl_evidence_start() {
        // Eight reads with SL evidence start at 1000, three 11 bases before it and
        // three 15 bases after it. Measured from the read that starts first, at 989,
        // the three at 1015 were 26 bases away, one more than the SL offset, and the
        // pile made two isoforms.
        let mut reads = pile("mode", 8, 1000, 2000);
        reads.extend(pile("early", 3, 989, 2000));
        reads.extend(pile("late", 3, 1015, 2000));
        let all = names(&reads);
        assert_eq!(
            sl_catalog_on_both_strands(&scored(reads, 12)),
            [
                (OTHER_REFERENCE.to_vec(), true, Vec::new()),
                (ending_at(1000, 2000), false, all),
            ]
        );
    }

    #[test]
    fn a_read_without_sl_evidence_takes_in_sl_reads_only_when_it_starts_at_their_site() {
        let sl = pile("sl", 4, 1000, 2000);

        // The longest read has no SL evidence and starts 15 bases before the SL site:
        // at the site. It takes in the SL reads, and the isoform starts where they do.
        let mut reads = scored(sl.clone(), 12);
        reads.push(("plain".to_owned(), ending_at(985, 2000), 0));
        let mut all = names(&sl);
        all.push("plain".to_owned());
        all.sort();
        assert_eq!(
            sl_catalog_on_both_strands(&reads),
            [
                (OTHER_REFERENCE.to_vec(), true, Vec::new()),
                (ending_at(1000, 2000), false, all),
            ]
        );

        // Starting 40 bases before the site it does not start there: the SL reads are
        // an isoform of their own.
        let mut reads = scored(sl.clone(), 12);
        reads.push(("plain".to_owned(), ending_at(960, 2000), 0));
        assert_eq!(
            sl_catalog_on_both_strands(&reads),
            [
                (OTHER_REFERENCE.to_vec(), true, Vec::new()),
                (ending_at(960, 2000), false, vec!["plain".to_owned()]),
                (ending_at(1000, 2000), false, names(&sl)),
            ]
        );
    }

    #[test]
    fn only_sl_evidence_keeps_a_read_from_the_annotated_isoform() {
        // The annotated isoform starts 100 bases before the SL site and ends where the
        // reads end. The reads with SL evidence do not start where it starts and make
        // an isoform of their own. The read without it starts at their site, five
        // bases in, and is still an ordinary read: it is merged into the annotated
        // isoform, and into the SL read that holds more exon bases.
        const ANNOTATED: &[(u32, u32)] = &[(900, 1100), (1500, 1600), (1800, 2000)];
        let sl = pile("sl", 4, 1000, 2000);
        let mut reads = scored(sl.clone(), 12);
        reads.push(("plain".to_owned(), ending_at(1005, 2000), 0));
        let mut all = names(&sl);
        all.push("plain".to_owned());
        all.sort();
        let mut reversed = reads.clone();
        reversed.reverse();
        for strand in [Strand::Plus, Strand::Minus] {
            for batch_size in [0, 1, 3, 500] {
                for reads in [&reads, &reversed] {
                    assert_eq!(
                        catalog_with_sl(strand, ANNOTATED, reads, 11, batch_size),
                        (
                            vec![
                                (ANNOTATED.to_vec(), true, vec!["plain".to_owned()]),
                                (ending_at(1000, 2000), false, all.clone()),
                            ],
                            Vec::new()
                        ),
                        "{strand:?} batch={batch_size}"
                    );
                }
            }
        }
    }

    #[test]
    fn clustering_with_sl_evidence_does_not_depend_on_strand_batch_size_or_input_order() {
        const REFERENCE: &[(u32, u32)] = &[(200, 300), (500, 600), (800, 900), (1100, 1500)];
        for seed in 0..12 {
            // Two reads in three carry SL evidence, whatever kind of read they are.
            let reads: Vec<ScoredRead> = made_up_reads(seed)
                .into_iter()
                .enumerate()
                .map(|(index, (name, exons))| (name, exons, if index % 3 == 0 { 0 } else { 12 }))
                .collect();
            let mut reversed = reads.clone();
            reversed.reverse();
            let expected = catalog_with_sl(Strand::Plus, REFERENCE, &reads, 11, 0);
            assert!(
                expected.0.len() > 3,
                "seed={seed}: {} isoforms",
                expected.0.len()
            );
            for strand in [Strand::Plus, Strand::Minus] {
                for batch_size in [0, 7, 500] {
                    for reads in [&reads, &reversed] {
                        assert_eq!(
                            catalog_with_sl(strand, REFERENCE, reads, 11, batch_size),
                            expected,
                            "seed={seed} {strand:?} batch={batch_size}"
                        );
                    }
                }
            }
        }
    }
}

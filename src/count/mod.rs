use std::borrow::Cow;
use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::io::{BufRead, BufReader};
use std::path::Path;

use crate::cluster::ClusterMode;
use crate::model::{Coord, Interval, Strand, Transcript};

/// Quantify every input read against a fixed isoform catalog without discovery.
pub mod catalog;
pub(crate) mod evidence;
pub(crate) mod guided;
pub mod multi;
pub(crate) mod reassign;

pub const DEFAULT_UNIQUE_ASSIGNMENT_JUNCTION_OFFSET: u32 = 15;

/// Default [`UniqueAssignmentOptions::three_prime_offset`].
///
/// It is below the 50 bases (`--same-junction-3prime-offset`) by which junction
/// clustering requires two 3' ends to differ before it keeps them apart, so isoforms
/// kept apart for their 3' ends are still told apart when reads are counted. And it is
/// above the scatter of read 3' ends around one poly(A) site, so an isoform whose 3' end
/// was set by a few reads does not draw away the reads that end near it from the other
/// isoforms ending at that site.
pub const DEFAULT_UNIQUE_ASSIGNMENT_THREE_PRIME_OFFSET: u32 = 30;
const UNIQUE_CATALOG_BIN_SIZE: u32 = 16_384;

/// Options that control unique read-to-isoform assignment.
///
/// Callers that persist selected mappings should record these options alongside
/// the output so that the assignment can be reproduced.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct UniqueAssignmentOptions {
    /// Maximum absolute difference allowed at each end of a matched intron. When
    /// clustered reads are assigned, it is also the tolerance for read ends: the
    /// longest overhang into an isoform intron that still counts as ending at the
    /// boundary, and the distance within which two 5' ends count as the same end.
    pub junction_offset: u32,
    /// When clustered reads are assigned, the distance within which a read's 3' end is
    /// as near to one isoform's 3' end as to another's. See
    /// [`DEFAULT_UNIQUE_ASSIGNMENT_THREE_PRIME_OFFSET`].
    pub three_prime_offset: u32,
    /// When clustered reads are assigned, how far a read without introns may run past
    /// an isoform's 3' end and still be a read of it: the distance within which
    /// junction clustering takes 3' ends to be the same end
    /// (`--same-junction-3prime-offset`). The reads of one transcript end do not stop
    /// on one base, and an isoform ends where most of them do; clustering merges a read
    /// without introns that ends among them into the isoform. A spliced read is not
    /// held to this: its splice sites say which isoform it is a read of.
    pub three_prime_reach: u32,
    /// BED score above which a clustered read carries SL evidence that its 5' end is a
    /// real transcript start, as in junction clustering. Such a read stays with an
    /// isoform starting there. Negative: no read carries that evidence.
    pub sw_score: i64,
}

impl Default for UniqueAssignmentOptions {
    fn default() -> Self {
        Self {
            junction_offset: DEFAULT_UNIQUE_ASSIGNMENT_JUNCTION_OFFSET,
            three_prime_offset: DEFAULT_UNIQUE_ASSIGNMENT_THREE_PRIME_OFFSET,
            three_prime_reach:
                crate::cluster::clusterj::DEFAULT_SAME_JUNCTION_THREE_PRIME_END_OFFSET,
            sw_score: crate::cluster::clusterj::DEFAULT_SW_SCORE,
        }
    }
}

/// How much more an isoform counts for a read that reaches its 5' end than for a read
/// that would be a fragment of it, when reads are shared among isoforms.
///
/// A read of a longer isoform begins inside a given window of a few bases only when it
/// breaks there. Direct RNA reads break 0.19 to 0.27 times per 1,000 bases, so of the
/// reads that reach a window of 31 bases, 15 either side of a start, about 0.8% stop in
/// it. A complete copy of an isoform begins at its start: of the EEF2 reads that are
/// read to the start, 82% begin within 15 bases of it. A read that begins there is
/// therefore about 100 times as likely to be a complete copy as a broken one, on
/// average.
///
/// The weight is half that, because reads do not stop equally often everywhere. It
/// decides how many reads must begin at a later start: an isoform that starts inside a
/// longer one keeps the reads that begin at its start when they are more than one in
/// this many of the reads that reach it. A lower weight takes those reads from an
/// isoform that is expressed. A higher one gives reads to an isoform that is not,
/// wherever reads stop that often for another reason: along EEF2 more than 1 read in
/// 100 stops in 17 of 80 windows, and more than 1 in 50 in none. The measurement is
/// described in `tests/independent/simulated_reads_v1/README.md`.
pub const COMPLETE_READ_WEIGHT: f64 = 50.0;
const SHARE_MAX_ITERATIONS: usize = 1000;
const SHARE_CONVERGENCE: f64 = 1e-6;

#[derive(Debug, Default, Clone, PartialEq)]
pub struct CountRecord {
    pub gene: String,
    pub isoform_id: String,
    pub count: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum AssignmentMode {
    Fractional,
    #[default]
    Unique,
}

impl std::fmt::Display for AssignmentMode {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Fractional => f.write_str("fractional"),
            Self::Unique => f.write_str("unique"),
        }
    }
}

impl std::str::FromStr for AssignmentMode {
    type Err = String;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        if s.eq_ignore_ascii_case("fractional") {
            return Ok(Self::Fractional);
        }
        if s.eq_ignore_ascii_case("unique") {
            return Ok(Self::Unique);
        }
        Err(format!(
            "invalid assignment mode {s:?}; expected one of: fractional, unique"
        ))
    }
}

/// Why a clustered read fits none of the isoforms it could be counted for.
///
/// Variants are ordered from the mildest conflict to the most severe. A read clustered
/// with several isoforms reports its mildest conflict, because that names the isoform it
/// came closest to.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum UnplacedReason {
    /// The read's 5' exon begins inside an intron of the isoform, farther from the exon
    /// than the junction offset. Clustering makes an isoform of enough reads that start
    /// there together, so a read left with this reason starts alone: most likely an
    /// unspliced or broken molecule.
    StartsInIntron,
    /// A read exon covers part of an isoform intron somewhere else.
    ExonInIntron,
    /// A read exon spans a whole isoform intron and no isoform retains that intron.
    RetainsIntron,
    /// A single-exon read is not inside a 3' terminal exon of the isoform.
    NotInTerminalExon,
    /// A read splice junction is farther than the junction offset from the isoform's.
    JunctionMismatch,
    /// The read shares no exonic base, chromosome, strand or gene with the isoform.
    NoExonOverlap,
}

impl UnplacedReason {
    /// Stable identifier written to the unassigned-reads report.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::StartsInIntron => "starts_in_intron",
            Self::ExonInIntron => "exon_in_intron",
            Self::RetainsIntron => "retains_intron",
            Self::NotInTerminalExon => "not_in_terminal_exon",
            Self::JunctionMismatch => "junction_mismatch",
            Self::NoExonOverlap => "no_exon_overlap",
        }
    }
}

/// A clustered read that unique assignment could not place, so it has no count.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct UnplacedRead {
    /// Original read ID, or `sample::read` in manifest mode.
    pub read_id: String,
    /// Read gene annotation, or `none` when absent.
    pub gene: String,
    /// Mildest conflict with the isoforms the read was clustered with.
    pub reason: UnplacedReason,
}

/// An assigned read that fits several isoforms equally well.
///
/// Nothing in the read tells those isoforms apart, so the isoform it was given came
/// from sharing such reads by isoform abundance. The read is counted like any other,
/// but it is not evidence for that isoform in particular.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SharedRead {
    pub read_id: String,
    /// The read's annotated gene, or `none`.
    pub gene: String,
    /// The isoform the read was given.
    pub isoform_id: String,
    /// How many isoforms the read fits equally well, including that one.
    pub isoforms_fit: usize,
}

/// Result of unique assignment: one isoform for every read that fits one, and an
/// explicit record of each clustered read that fits none.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct UniqueSelection {
    /// Exactly one pair per assigned read, sorted by read ID.
    pub read_to_isoform: Vec<(String, String)>,
    /// Clustered reads without a compatible isoform, sorted by read ID.
    pub unplaced_reads: Vec<UnplacedRead>,
    /// Assigned reads that fit several isoforms equally well and were shared among
    /// them in proportion to isoform abundance, sorted by read ID. Every other
    /// assigned read fits its isoform better than any other.
    pub shared_reads: Vec<SharedRead>,
    /// The options the reads were judged by. One per call; several only when the results
    /// of genes that were judged by different options are combined.
    pub applied_options: BTreeSet<UniqueAssignmentOptions>,
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct AssignmentScore {
    chrom_mismatch: bool,
    strand_mismatch: bool,
    unmatched_read_junctions: usize,
    extra_isoform_junctions: usize,
    terminal_delta: u64,
    exon_symmetric_difference: u64,
    exon_count_delta: usize,
}

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
struct CatalogKey {
    gene: Option<String>,
    chrom: String,
    strand: Strand,
}

impl CatalogKey {
    fn new(gene: Option<&str>, chrom: &str, strand: Strand) -> Self {
        Self {
            gene: gene.map(str::to_owned),
            chrom: chrom.to_owned(),
            strand,
        }
    }
}

#[derive(Clone, Debug, Default)]
struct SpanCandidateIndex {
    bins: HashMap<u32, Vec<usize>>,
}

impl SpanCandidateIndex {
    fn build(isoforms: &[Transcript], indices: &[usize]) -> Self {
        let mut bins: HashMap<u32, Vec<usize>> = HashMap::new();
        for &idx in indices {
            let isoform = &isoforms[idx];
            let start = isoform.tx_start.get();
            let end = isoform.tx_end.get();
            if start >= end {
                continue;
            }

            let start_bin = start / UNIQUE_CATALOG_BIN_SIZE;
            let end_bin = end.saturating_sub(1) / UNIQUE_CATALOG_BIN_SIZE;
            for bin in start_bin..=end_bin {
                bins.entry(bin).or_default().push(idx);
            }
        }

        Self { bins }
    }

    fn collect_overlapping(
        &self,
        read: &Transcript,
        isoforms: &[Transcript],
        seen: &mut [u32],
        stamp: u32,
        out: &mut Vec<usize>,
    ) {
        let start = read.tx_start.get();
        let end = read.tx_end.get();
        if start >= end {
            return;
        }

        let start_bin = start / UNIQUE_CATALOG_BIN_SIZE;
        let end_bin = end.saturating_sub(1) / UNIQUE_CATALOG_BIN_SIZE;
        for bin in start_bin..=end_bin {
            let Some(indices) = self.bins.get(&bin) else {
                continue;
            };
            for &idx in indices {
                if seen[idx] == stamp {
                    continue;
                }
                let isoform = &isoforms[idx];
                if isoform.tx_start < read.tx_end && read.tx_start < isoform.tx_end {
                    seen[idx] = stamp;
                    out.push(idx);
                }
            }
        }
    }
}

pub(crate) fn parse_subreads(
    tx: &Transcript,
) -> Result<Vec<String>, crate::identity::IdentityError> {
    let Some(name2) = tx.metadata().name2() else {
        return Ok(Vec::new());
    };
    crate::identity::decode_name2(name2)
}

pub(crate) fn has_embedded_subreads(
    isoforms: &[Transcript],
) -> Result<bool, crate::identity::IdentityError> {
    for isoform in isoforms {
        if !parse_subreads(isoform)?.is_empty() {
            return Ok(true);
        }
    }
    Ok(false)
}

pub fn count_by_subreads(
    isoforms: &[Transcript],
    _references: &[Transcript],
) -> anyhow::Result<Vec<CountRecord>> {
    let mut pairs = Vec::new();
    for isoform in isoforms {
        for name in parse_subreads(isoform)? {
            pairs.push((name, isoform.name.clone()));
        }
    }
    count_by_read_to_isoform(isoforms, &pairs)
}

pub fn read_to_isoform_from_subreads(
    isoforms: &[Transcript],
    _references: &[Transcript],
) -> anyhow::Result<Vec<(String, String)>> {
    crate::identity::validate_isoform_ids(isoforms)?;
    let mut pairs = Vec::new();
    for isoform in isoforms {
        for read_name in parse_subreads(isoform)? {
            pairs.push((read_name, isoform.name.clone()));
        }
    }
    Ok(pairs)
}

pub fn read_read_to_isoform_tsv<P: AsRef<Path>>(
    path: P,
) -> Result<Vec<(String, String)>, std::io::Error> {
    let file = std::fs::File::open(path)?;
    let reader = BufReader::new(file);

    let mut pairs: Vec<(String, String)> = Vec::new();
    for (line_no, line) in reader.lines().enumerate() {
        let line = line?;
        if line.is_empty() {
            continue;
        }

        let Some((read_id, isoform_id)) = line.split_once('\t') else {
            return Err(std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                format!("invalid read_to_isoform line {}: {:?}", line_no + 1, line),
            ));
        };

        if read_id.is_empty() || isoform_id.is_empty() || isoform_id.contains('\t') {
            return Err(std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                format!(
                    "read_to_isoform line {} must contain exactly two non-empty TSV fields",
                    line_no + 1
                ),
            ));
        }

        pairs.push((read_id.to_owned(), isoform_id.to_owned()));
    }

    Ok(pairs)
}

fn transcript_exon_len(tx: &Transcript) -> u64 {
    tx.exons.iter().map(|exon| u64::from(exon.len())).sum()
}

/// Compare biological exons while keeping the BED blocks of the input catalog intact.
pub(crate) fn assignment_catalog(isoforms: &[Transcript]) -> Cow<'_, [Transcript]> {
    if !isoforms.iter().any(Transcript::has_abutting_exons) {
        return Cow::Borrowed(isoforms);
    }
    let mut catalog = isoforms.to_vec();
    for isoform in &mut catalog {
        isoform.join_exons_that_abut();
    }
    Cow::Owned(catalog)
}

// Most reads need no copy, including in a large sample with just a few split blocks.
fn joined_read_blocks(reads: &[Transcript]) -> HashMap<usize, Transcript> {
    reads
        .iter()
        .enumerate()
        .filter(|(_, read)| read.has_abutting_exons())
        .map(|(index, read)| {
            let mut read = read.clone();
            read.join_exons_that_abut();
            (index, read)
        })
        .collect()
}

fn read_structures_by_name<'a>(
    reads: &'a [Transcript],
    joined: &'a HashMap<usize, Transcript>,
) -> anyhow::Result<HashMap<&'a str, &'a Transcript>> {
    let mut reads_by_name: HashMap<&str, (usize, &Transcript)> = HashMap::new();
    for (index, read) in reads.iter().enumerate() {
        let read = joined.get(&index).unwrap_or(read);
        let read_id = read.name.as_str();
        if read_id.is_empty() {
            anyhow::bail!("read id must not be empty at reads index {index}");
        }
        match reads_by_name.get(read_id).copied() {
            Some((first_index, existing))
                if !crate::identity::same_read_alignment(existing, read) =>
            {
                anyhow::bail!(
                    "read id {read_id:?} has conflicting alignments at reads indices {first_index} and {index}; unique assignment requires one unambiguous structure per molecule (identical duplicate rows are allowed)"
                );
            }
            // One molecule can have duplicate records with the same alignment.
            // Use its strongest observed SL score regardless of input order.
            Some((first_index, existing)) if read.score > existing.score => {
                reads_by_name.insert(read_id, (first_index, read));
            }
            Some(_) => {}
            None => {
                reads_by_name.insert(read_id, (index, read));
            }
        }
    }
    Ok(reads_by_name
        .into_iter()
        .map(|(read_id, (_, read))| (read_id, read))
        .collect())
}

fn transcript_exon_overlap(left: &Transcript, right: &Transcript) -> u64 {
    let mut overlap = 0u64;
    for left_exon in &left.exons {
        for right_exon in &right.exons {
            overlap += u64::from(left_exon.overlap_len(*right_exon));
        }
    }
    overlap
}

fn gene_name(tx: &Transcript) -> Option<&str> {
    tx.metadata()
        .gene_id()
        .map(str::trim)
        .filter(|gene| !gene.is_empty() && *gene != "none")
}

fn gene_tokens(field: &str) -> impl Iterator<Item = &str> {
    field
        .split("||")
        .map(str::trim)
        .filter(|gene| !gene.is_empty() && *gene != "none")
}

fn transcript_gene_tokens(tx: &Transcript) -> impl Iterator<Item = &str> {
    gene_name(tx).into_iter().flat_map(gene_tokens)
}

/// Gene metadata is compatible when either side is genuinely unannotated, or
/// when the two annotated gene sets intersect. Prepared reads may carry a
/// `GENEA||GENEB` field after overlap assignment, while a per-gene catalog
/// record normally carries only one of those identifiers.
fn gene_metadata_compatible(left: &Transcript, right: &Transcript) -> bool {
    let left_field = gene_name(left);
    let right_field = gene_name(right);
    let left_has_gene = left_field.is_some_and(|field| gene_tokens(field).next().is_some());
    let right_has_gene = right_field.is_some_and(|field| gene_tokens(field).next().is_some());

    if !left_has_gene || !right_has_gene {
        return true;
    }

    let left_field = left_field.expect("checked above");
    let right_field = right_field.expect("checked above");
    gene_tokens(left_field)
        .any(|left_gene| gene_tokens(right_field).any(|right_gene| left_gene == right_gene))
}

fn junctions_match(left: Interval, right: Interval, offset: u32) -> bool {
    left.start.get().abs_diff(right.start.get()) <= offset
        && left.end.get().abs_diff(right.end.get()) <= offset
}

fn interval_contains(container: Interval, contained: Interval) -> bool {
    container.start <= contained.start && contained.end <= container.end
}

fn lower_bound_introns_by_start(introns: &[Interval], start: Coord) -> usize {
    let mut left = 0usize;
    let mut right = introns.len();
    while left < right {
        let mid = left + (right - left) / 2;
        if introns[mid].start < start {
            left = mid + 1;
        } else {
            right = mid;
        }
    }
    left
}

pub(crate) fn retained_regions_by_isoform(isoforms: &[Transcript]) -> Vec<Vec<Interval>> {
    retained_regions_for(isoforms, 0..isoforms.len())
}

fn retained_regions_for(
    isoforms: &[Transcript],
    included: impl IntoIterator<Item = usize>,
) -> Vec<Vec<Interval>> {
    let mut out = vec![Vec::new(); isoforms.len()];
    let mut domains: HashMap<CatalogKey, Vec<usize>> = HashMap::new();
    for isoform_idx in included {
        let isoform = &isoforms[isoform_idx];
        domains
            .entry(CatalogKey::new(
                gene_name(isoform),
                &isoform.chrom,
                isoform.strand,
            ))
            .or_default()
            .push(isoform_idx);
    }

    // Missing gene metadata is an explicit domain of its own. It may share
    // introns only with other unannotated isoforms on the same chromosome and
    // strand, never with annotated genes or another chromosome/strand.
    for domain_indices in domains.values() {
        let mut domain_introns = Vec::new();
        for &isoform_idx in domain_indices {
            domain_introns.extend(isoforms[isoform_idx].introns());
        }
        domain_introns.sort_unstable();
        domain_introns.dedup();

        if domain_introns.is_empty() {
            continue;
        }

        for &isoform_idx in domain_indices {
            let isoform = &isoforms[isoform_idx];
            let retained_regions = &mut out[isoform_idx];
            for exon in &isoform.exons {
                let mut idx = lower_bound_introns_by_start(&domain_introns, exon.start);
                while idx < domain_introns.len() && domain_introns[idx].start <= exon.end {
                    let intron = domain_introns[idx];
                    if !intron.is_empty() && interval_contains(*exon, intron) {
                        retained_regions.push(intron);
                    }
                    idx += 1;
                }
            }

            retained_regions.sort_unstable();
            retained_regions.dedup();
        }
    }

    out
}

fn interval_spans_position(interval: Interval, position: Coord) -> bool {
    interval.start < position && position < interval.end
}

/// Bases of one read exon that lie inside `intron`, ignoring a short overhang at a
/// read end.
///
/// Aligners often place the last few bases of a truncated read in the intron beside the
/// exon it ends in, instead of across the splice junction. An overhang of at most
/// `tolerance` bases at the outer end of a terminal read exon is therefore not evidence
/// that the read contains the intron.
fn read_exon_bases_in_intron(
    read: &Transcript,
    exon_idx: usize,
    intron: Interval,
    tolerance: u32,
) -> u32 {
    let exon = read.exons[exon_idx];
    let overlap = exon.overlap_len(intron);
    if overlap == 0 || overlap > tolerance {
        return overlap;
    }
    let starts_in_intron = exon_idx == 0 && intron.start < exon.start && intron.end < exon.end;
    let ends_in_intron =
        exon_idx + 1 == read.exons.len() && exon.start < intron.start && exon.end < intron.end;
    if starts_in_intron || ends_in_intron {
        0
    } else {
        overlap
    }
}

fn read_supports_retained_region(read: &Transcript, region: Interval) -> bool {
    read.exons.iter().any(|read_exon| {
        interval_spans_position(*read_exon, region.start)
            || interval_spans_position(*read_exon, region.end)
    })
}

/// The retained introns of one isoform that lie at least partly within the read's span.
fn retained_regions_reached_by_read(
    read: &Transcript,
    retained_regions: &[Interval],
) -> Vec<Interval> {
    let read_span = read_span(read);
    retained_regions
        .iter()
        .copied()
        .filter(|region| region.overlap_len(read_span) > 0)
        .collect()
}

fn retained_regions_supported_by_read(read: &Transcript, retained_regions: &[Interval]) -> bool {
    let mut covered_regions = retained_regions_reached_by_read(read, retained_regions)
        .into_iter()
        .peekable();

    // A partial read cannot establish retention when it never reaches a
    // retained region. When it reaches several regions, every reached region
    // must have a boundary spanned by a read exon; support for one retained
    // intron must not mask a splice through another.
    covered_regions.peek().is_some()
        && covered_regions.all(|region| read_supports_retained_region(read, region))
}

/// Return a maximum-cardinality, minimum-distance ordered intron alignment.
///
/// Every read intron and isoform intron can occur in at most one pair. Closely
/// spaced microfeatures therefore remain distinct: there is deliberately no
/// rule allowing one intron to satisfy multiple counterparts. Introns are in
/// ascending genomic order for both strands, which preserves their relative
/// order even though biological traversal is reversed on the minus strand.
/// Exact score ties retain the previously established prefix alignment, making
/// ambiguous repeated offsets deterministic.
pub(crate) fn ordered_one_to_one_intron_matches(
    read_introns: &[Interval],
    isoform_introns: &[Interval],
    offset: u32,
) -> Vec<(usize, usize)> {
    crate::matching::ordered_one_to_one_matches_by(
        read_introns.len(),
        isoform_introns.len(),
        |read_idx, isoform_idx| {
            let read_intron = read_introns[read_idx];
            let isoform_intron = isoform_introns[isoform_idx];
            junctions_match(read_intron, isoform_intron, offset).then(|| {
                u64::from(read_intron.start.get().abs_diff(isoform_intron.start.get()))
                    + u64::from(read_intron.end.get().abs_diff(isoform_intron.end.get()))
            })
        },
    )
}

fn matching_intron_indices(
    read_introns: &[Interval],
    isoform_introns: &[Interval],
    offset: u32,
) -> (HashSet<usize>, HashSet<usize>) {
    let matches = ordered_one_to_one_intron_matches(read_introns, isoform_introns, offset);
    let matched_read = matches.iter().map(|(read_idx, _)| *read_idx).collect();
    let matched_isoform = matches
        .iter()
        .map(|(_, isoform_idx)| *isoform_idx)
        .collect();
    (matched_read, matched_isoform)
}

/// How a read exon that covers part of an unspliced isoform intron conflicts with it.
fn exon_in_intron_reason(read: &Transcript, exon_idx: usize, intron: Interval) -> UnplacedReason {
    let five_prime_exon = match read.strand {
        Strand::Plus => exon_idx == 0,
        Strand::Minus => exon_idx + 1 == read.exons.len(),
        Strand::Unknown => false,
    };
    stretch_in_intron_reason(read.exons[exon_idx], read.strand, five_prime_exon, intron)
}

/// How one stretch of a read on `strand` that covers part of an unspliced isoform intron
/// conflicts with it. `five_prime_exon` says that the read begins with this stretch.
fn stretch_in_intron_reason(
    exon: Interval,
    strand: Strand,
    five_prime_exon: bool,
    intron: Interval,
) -> UnplacedReason {
    if interval_contains(exon, intron) {
        return UnplacedReason::RetainsIntron;
    }
    // The 5' exon starts inside the intron and runs on into the exon after it.
    let starts_in_intron = five_prime_exon
        && match strand {
            Strand::Plus => intron.start < exon.start && intron.end < exon.end,
            Strand::Minus => exon.start < intron.start && exon.end < intron.end,
            Strand::Unknown => false,
        };
    if starts_in_intron {
        UnplacedReason::StartsInIntron
    } else {
        UnplacedReason::ExonInIntron
    }
}

/// Compare the read's exons with the isoform introns it does not splice.
///
/// Returns the most severe conflict, or, when there is none, the number of read-end
/// bases that overhang those introns within the tolerance (zero for an exact fit).
fn exon_intron_fit(
    read: &Transcript,
    isoform_introns: &[Interval],
    matched_isoform_introns: &HashSet<usize>,
    tolerance: u32,
) -> Result<u64, UnplacedReason> {
    let mut conflict = None;
    let mut overhang = 0u64;
    for (intron_idx, intron) in isoform_introns.iter().enumerate() {
        if matched_isoform_introns.contains(&intron_idx) {
            continue;
        }
        for (exon_idx, exon) in read.exons.iter().enumerate() {
            let overlap = exon.overlap_len(*intron);
            if overlap == 0 {
                continue;
            }
            if read_exon_bases_in_intron(read, exon_idx, *intron, tolerance) > 0 {
                conflict = conflict.max(Some(exon_in_intron_reason(read, exon_idx, *intron)));
            } else {
                overhang += u64::from(overlap);
            }
        }
    }
    conflict.map_or(Ok(overhang), Err)
}

/// Fit of a read without introns.
///
/// It fits an isoform without introns that it overlaps, and a spliced isoform when it
/// lies in the 3' terminal exon. Read ends are not exact, so the read may reach up to
/// `tolerance` bases into the last intron, and run up to `three_prime_reach` bases
/// past the transcript's 3' end: an isoform ends where most of its reads end, and
/// its reads end that far around it
/// ([`UniqueAssignmentOptions::three_prime_reach`]).
///
/// `Ok` carries the bases that are a sign against the isoform, as for a spliced read
/// (see [`placement`]): the bases in the last intron of a spliced isoform, and the
/// bases by which the read runs further than the reach past the 3' end of an isoform
/// without introns. The second is not a conflict. Such an isoform has its ends from a
/// vote of its reads, and its longest read can end further out; refusing the read
/// would leave it without an isoform. But the read goes to another isoform when it
/// fits one without those bases: counted by its nearest 3' end alone, a read that ran
/// 300 bases past a short isoform was taken from the long isoform it was clustered
/// with.
///
/// A read without introns can still be written as several blocks that abut, and so can
/// the last exon of an isoform. The read is judged by its whole span, and the terminal
/// exon is the stretch from the last intron to the 3' end.
fn junctionless_fit(
    read: &Transcript,
    isoform: &Transcript,
    isoform_introns: &[Interval],
    tolerance: u32,
    three_prime_reach: u32,
) -> Result<u64, UnplacedReason> {
    let read_exon = read_span(read);
    let (Some(first_intron), Some(last_intron)) = (isoform_introns.first(), isoform_introns.last())
    else {
        let past_three_prime_end = match isoform.strand {
            Strand::Plus | Strand::Unknown => {
                read_exon.end.get().saturating_sub(isoform.tx_end.get())
            }
            Strand::Minus => isoform.tx_start.get().saturating_sub(read_exon.start.get()),
        };
        return Ok(u64::from(
            past_three_prime_end.saturating_sub(three_prime_reach),
        ));
    };
    let terminal = match isoform.strand {
        Strand::Plus | Strand::Unknown => Interval {
            start: last_intron.end,
            end: isoform.tx_end,
        },
        Strand::Minus => Interval {
            start: isoform.tx_start,
            end: first_intron.start,
        },
    };
    let before = terminal.start.get().saturating_sub(read_exon.start.get());
    let after = read_exon.end.get().saturating_sub(terminal.end.get());
    // The transcript ends on one side of its terminal exon; the last intron is on the other.
    let (past_three_prime_end, in_last_intron) = match isoform.strand {
        Strand::Plus | Strand::Unknown => (after, before),
        Strand::Minus => (before, after),
    };
    if past_three_prime_end <= three_prime_reach && in_last_intron <= tolerance {
        return Ok(u64::from(in_last_intron));
    }
    Err(isoform_introns
        .iter()
        .filter(|intron| read_exon.overlap_len(**intron) > 0)
        .map(|intron| stretch_in_intron_reason(read_exon, read.strand, true, *intron))
        .max()
        .unwrap_or(UnplacedReason::NotInTerminalExon))
}

/// Whether `read` can be counted for `isoform`.
///
/// Every read junction must be one of the isoform's (within `junction_offset`), and no
/// read exon may cover an intron the read does not splice. A read end reaching at most
/// `junction_offset` bases into an intron is treated as ending at the exon boundary.
/// `Ok` carries the bases of such overhangs, so zero means the read fits the isoform
/// exactly; `Err` says why the read does not fit. A read without introns may run
/// `three_prime_reach` bases past the isoform's 3' end ([`junctionless_fit`]).
fn placement(
    read: &Transcript,
    isoform: &Transcript,
    junction_offset: u32,
    three_prime_reach: u32,
) -> Result<u64, UnplacedReason> {
    if read.chrom != isoform.chrom
        || read.strand != isoform.strand
        || !gene_metadata_compatible(read, isoform)
        || transcript_exon_overlap(read, isoform) == 0
    {
        return Err(UnplacedReason::NoExonOverlap);
    }

    let read_introns = read.introns();
    let isoform_introns = isoform.introns();
    if read_introns.is_empty() {
        return junctionless_fit(
            read,
            isoform,
            &isoform_introns,
            junction_offset,
            three_prime_reach,
        );
    }
    if isoform_introns.is_empty() {
        return Err(UnplacedReason::JunctionMismatch);
    }

    let (matched_read_introns, matched_isoform_introns) =
        matching_intron_indices(&read_introns, &isoform_introns, junction_offset);
    if matched_read_introns.len() != read_introns.len() {
        return Err(UnplacedReason::JunctionMismatch);
    }
    exon_intron_fit(
        read,
        &isoform_introns,
        &matched_isoform_introns,
        junction_offset,
    )
}

#[cfg(test)]
fn placement_conflict(
    read: &Transcript,
    isoform: &Transcript,
    junction_offset: u32,
) -> Option<UnplacedReason> {
    let reach = UniqueAssignmentOptions::default().three_prime_reach;
    placement(read, isoform, junction_offset, reach).err()
}

fn catalog_assignment_candidate(
    read: &Transcript,
    isoform: &Transcript,
    options: UniqueAssignmentOptions,
) -> bool {
    placement(
        read,
        isoform,
        options.junction_offset,
        options.three_prime_reach,
    )
    .is_ok()
}

/// Keep the items whose mask entry is true; `mask` is in step with `items`.
fn retain_by_mask<T>(items: &mut Vec<T>, mask: &[bool]) {
    let mut keep = mask.iter();
    items.retain(|_| keep.next().copied().unwrap_or(false));
}

fn covered_unmatched_isoform_junctions(
    read: &Transcript,
    isoform_introns: &[Interval],
    matched_isoform_introns: &HashSet<usize>,
) -> usize {
    isoform_introns
        .iter()
        .enumerate()
        .filter(|(idx, isoform_intron)| {
            if matched_isoform_introns.contains(idx) {
                return false;
            }

            let inside_read_span =
                isoform_intron.start >= read.tx_start && isoform_intron.end <= read.tx_end;
            let overlaps_read_exon = read
                .exons
                .iter()
                .any(|read_exon| read_exon.overlap_len(**isoform_intron) > 0);
            inside_read_span || overlaps_read_exon
        })
        .count()
}

/// Isoform introns lying inside the read's span that the read does not splice.
///
/// An intron that only a read end reaches is left out. A read end a few bases inside an
/// intron is an overhang ([`placement`]), and it is weighed after the splice sites: it
/// says less about the isoform than a splice site the read does show.
fn unspliced_introns_inside_read(
    read: &Transcript,
    isoform_introns: &[Interval],
    matched_isoform_introns: &HashSet<usize>,
) -> usize {
    isoform_introns
        .iter()
        .enumerate()
        .filter(|(idx, intron)| {
            !matched_isoform_introns.contains(idx)
                && intron.start >= read.tx_start
                && intron.end <= read.tx_end
        })
        .count()
}

fn exon_len_within_span(tx: &Transcript, span: Interval) -> u64 {
    tx.exons
        .iter()
        .map(|exon| u64::from(exon.overlap_len(span)))
        .sum()
}

fn exon_count_within_span(tx: &Transcript, span: Interval) -> usize {
    tx.exons
        .iter()
        .filter(|exon| exon.overlap_len(span) > 0)
        .count()
}

fn read_span(read: &Transcript) -> Interval {
    Interval {
        start: read.tx_start,
        end: read.tx_end,
    }
}

fn assignment_score(
    read: &Transcript,
    isoform: &Transcript,
    junction_offset: u32,
) -> AssignmentScore {
    let read_introns = read.introns();
    let isoform_introns = isoform.introns();
    let (matched_read_introns, matched_isoform_introns) =
        matching_intron_indices(&read_introns, &isoform_introns, junction_offset);

    let read_len = transcript_exon_len(read);
    let isoform_len = exon_len_within_span(isoform, read_span(read));
    let overlap = transcript_exon_overlap(read, isoform);

    AssignmentScore {
        chrom_mismatch: read.chrom != isoform.chrom,
        strand_mismatch: read.strand != isoform.strand,
        unmatched_read_junctions: read_introns
            .len()
            .saturating_sub(matched_read_introns.len()),
        extra_isoform_junctions: covered_unmatched_isoform_junctions(
            read,
            &isoform_introns,
            &matched_isoform_introns,
        ),
        terminal_delta: u64::from(read.tx_start.get().abs_diff(isoform.tx_start.get()))
            + u64::from(read.tx_end.get().abs_diff(isoform.tx_end.get())),
        exon_symmetric_difference: read_len + isoform_len - 2 * overlap,
        exon_count_delta: read
            .exons
            .len()
            .abs_diff(exon_count_within_span(isoform, read_span(read))),
    }
}

/// One isoform a read fits as well as it fits any other.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct Fit {
    isoform: usize,
    /// The read reaches the isoform's 5' end, so it may be a complete copy of it.
    complete: bool,
}

impl Fit {
    fn weight(self) -> f64 {
        if self.complete {
            COMPLETE_READ_WEIGHT
        } else {
            1.0
        }
    }
}

/// What a read shows about one isoform it is compatible with.
struct FitEvidence {
    isoform: usize,
    /// Unmatched read introns, isoform introns inside the read that it does not splice,
    /// and the summed distance between matched splice sites.
    splice: (usize, usize, u64),
    /// Read-end bases that lie in introns of the isoform ([`placement`]); zero when the
    /// read fits the isoform exactly.
    intron_overhang: u64,
    three_prime_distance: u64,
    /// Bases from the read's 5' end to the isoform's: positive when the isoform runs
    /// further, so the read would be a fragment of it; negative when the read runs past
    /// the isoform. `None` on an unknown strand, where the ends cannot be told apart.
    five_prime_gap: Option<i64>,
}

impl FitEvidence {
    fn five_prime_overhang(&self) -> u64 {
        self.five_prime_gap
            .map_or(0, |gap| gap.min(0).unsigned_abs())
    }

    fn reaches_five_prime_end(&self, tolerance: u64) -> bool {
        self.five_prime_gap
            .is_some_and(|gap| gap.unsigned_abs() <= tolerance)
    }
}

fn fit_evidence(
    read: &Transcript,
    isoform_idx: usize,
    isoform: &Transcript,
    intron_overhang: u64,
    junction_offset: u32,
) -> FitEvidence {
    let read_introns = read.introns();
    let isoform_introns = isoform.introns();
    let matches =
        ordered_one_to_one_intron_matches(&read_introns, &isoform_introns, junction_offset);
    let matched_isoform_introns: HashSet<usize> = matches.iter().map(|&(_, i)| i).collect();
    let splice_site_distance: u64 = matches
        .iter()
        .map(|&(read_intron, isoform_intron)| {
            let (read_intron, isoform_intron) =
                (read_introns[read_intron], isoform_introns[isoform_intron]);
            u64::from(read_intron.start.get().abs_diff(isoform_intron.start.get()))
                + u64::from(read_intron.end.get().abs_diff(isoform_intron.end.get()))
        })
        .sum();
    let start_distance = u64::from(read.tx_start.get().abs_diff(isoform.tx_start.get()));
    let end_distance = u64::from(read.tx_end.get().abs_diff(isoform.tx_end.get()));
    let (three_prime_distance, five_prime_gap) = match read.strand {
        Strand::Plus => (
            end_distance,
            Some(i64::from(read.tx_start.get()) - i64::from(isoform.tx_start.get())),
        ),
        Strand::Minus => (
            start_distance,
            Some(i64::from(isoform.tx_end.get()) - i64::from(read.tx_end.get())),
        ),
        Strand::Unknown => (start_distance + end_distance, None),
    };
    FitEvidence {
        isoform: isoform_idx,
        splice: (
            read_introns.len() - matches.len(),
            unspliced_introns_inside_read(read, &isoform_introns, &matched_isoform_introns),
            splice_site_distance,
        ),
        intron_overhang,
        three_prime_distance,
        five_prime_gap,
    }
}

/// The compatible isoforms that a read fits equally well.
///
/// `candidates` pairs each compatible isoform with the read-end bases that lie in its
/// introns ([`placement`]). The candidates are narrowed by what the read shows, in this
/// order: its splice sites, how far its ends reach into introns, its 3' end, and
/// whether it runs past the isoform's 5' end.
///
/// Splice sites come before the overhang. A read end a few bases inside an intron is
/// usually where the aligner left the read's last bases, so an isoform without that
/// intron is preferred only among isoforms whose splice sites the read matches equally
/// well. Otherwise such a read would leave the isoform whose every splice site it
/// carries for one that merely has no intron at its end.
///
/// Read ends are not exact, so ends within the tolerance of the best one count as
/// equal: the 3' offset for 3' ends, the junction offset for 5' ends. A read that is
/// shorter than an isoform at the 5' end is not held against the isoform: most reads
/// are truncated there, and a truncated read says nothing about where its transcript
/// started.
fn equally_fitting(
    read: &Transcript,
    candidates: &[(usize, u64)],
    isoforms: &[Transcript],
    options: UniqueAssignmentOptions,
    cluster_mode: ClusterMode,
) -> Vec<Fit> {
    let tolerance = u64::from(options.junction_offset);
    let three_prime_tolerance = u64::from(options.three_prime_offset);
    let mut evidence: Vec<FitEvidence> = candidates
        .iter()
        .map(|&(isoform_idx, intron_overhang)| {
            fit_evidence(
                read,
                isoform_idx,
                &isoforms[isoform_idx],
                intron_overhang,
                options.junction_offset,
            )
        })
        .collect();

    if let Some(best) = evidence.iter().map(|fit| fit.splice).min() {
        evidence.retain(|fit| fit.splice == best);
    }
    // An isoform the read fits exactly beats one it only fits by overhanging an intron,
    // and a shorter overhang beats a longer one. Without this a read ending inside an
    // exon could go to a neighbouring isoform whose splice site lies a few bases earlier.
    if let Some(least) = evidence.iter().map(|fit| fit.intron_overhang).min() {
        evidence.retain(|fit| fit.intron_overhang == least);
    }
    if let Some(nearest) = evidence.iter().map(|fit| fit.three_prime_distance).min() {
        evidence.retain(|fit| fit.three_prime_distance <= nearest + three_prime_tolerance);
    }
    if let Some(least) = evidence.iter().map(FitEvidence::five_prime_overhang).min() {
        evidence.retain(|fit| fit.five_prime_overhang() <= least + tolerance);
    }
    // SL evidence says the read's 5' end is a transcript start, not a break. Keep the
    // read with an isoform that starts there, as junction clustering does.
    let has_sl_evidence = cluster_mode.has_sl_evidence(read.score, options.sw_score);
    if has_sl_evidence
        && evidence
            .iter()
            .any(|fit| fit.reaches_five_prime_end(tolerance))
    {
        evidence.retain(|fit| fit.reaches_five_prime_end(tolerance));
    }

    evidence
        .iter()
        .map(|fit| Fit {
            isoform: fit.isoform,
            complete: fit.reaches_five_prime_end(tolerance),
        })
        .collect()
}

/// A read to assign, with the isoforms it fits equally well.
struct ReadFits<'a> {
    id: &'a str,
    /// Absent only for a read listed in the mapping without a structure, which then
    /// has a single isoform.
    structure: Option<&'a Transcript>,
    fits: Vec<Fit>,
}

impl<'a> ReadFits<'a> {
    fn sample(&self) -> Option<&'a str> {
        crate::sample::split_tagged_read_name(self.id).map(|(sample, _)| sample)
    }
}

/// A fixed pseudo-random number for a read ID (FNV-1a with a final mix).
///
/// Interchangeable reads are dealt out in this order within each sample.
fn read_order_key(read_id: &str) -> u64 {
    let mut hash = 0xcbf2_9ce4_8422_2325_u64;
    for &byte in read_id.as_bytes() {
        hash ^= u64::from(byte);
        hash = hash.wrapping_mul(0x0000_0100_0000_01b3);
    }
    hash ^= hash >> 33;
    hash = hash.wrapping_mul(0xff51_afd7_ed55_8ccd);
    hash ^= hash >> 33;
    hash = hash.wrapping_mul(0xc4ce_b9fe_1a85_ec53);
    hash ^ (hash >> 33)
}

/// For every isoform, the isoform that stands for it when reads are shared.
///
/// Two isoforms that fit exactly the same reads, in the same way, cannot be told apart
/// by any read. Dividing reads between them would spread single reads over isoforms
/// with no evidence for more than one, so one of them stands for the group: the one
/// most of those reads were clustered with (`originally_mapped`), then the one with
/// the nearest ends, then the first along the transcript. Every other isoform
/// stands for itself.
fn indistinguishable_isoforms(
    reads: &[ReadFits<'_>],
    isoforms: &[Transcript],
    place: &[usize],
    originally_mapped: &impl Fn(&str, &str) -> bool,
) -> Vec<usize> {
    let mut classes: BTreeMap<&[Fit], Vec<usize>> = BTreeMap::new();
    for (index, read) in reads.iter().enumerate() {
        classes.entry(read.fits.as_slice()).or_default().push(index);
    }
    let classes: Vec<(&[Fit], Vec<usize>)> = classes.into_iter().collect();

    // Where each isoform occurs: the classes of reads it fits, and whether those
    // reads reach its 5' end.
    let mut occurrences: BTreeMap<usize, Vec<(usize, bool)>> = BTreeMap::new();
    for (class, (fits, _)) in classes.iter().enumerate() {
        for fit in *fits {
            occurrences
                .entry(fit.isoform)
                .or_default()
                .push((class, fit.complete));
        }
    }
    let mut groups: BTreeMap<&[(usize, bool)], Vec<usize>> = BTreeMap::new();
    for (&isoform, occurrence) in &occurrences {
        groups
            .entry(occurrence.as_slice())
            .or_default()
            .push(isoform);
    }

    let mut stands_for: Vec<usize> = (0..isoforms.len()).collect();
    for (occurrence, group) in groups {
        if group.len() < 2 {
            continue;
        }
        let group_reads = || {
            occurrence
                .iter()
                .flat_map(|&(class, _)| classes[class].1.iter().map(|&read| &reads[read]))
        };
        let clustered_with = |isoform: usize| {
            group_reads()
                .filter(|read| originally_mapped(read.id, isoforms[isoform].name.as_str()))
                .count()
        };
        let end_distance = |isoform: usize| -> u64 {
            let isoform = &isoforms[isoform];
            group_reads()
                .filter_map(|read| read.structure)
                .map(|read| {
                    u64::from(read.tx_start.get().abs_diff(isoform.tx_start.get()))
                        + u64::from(read.tx_end.get().abs_diff(isoform.tx_end.get()))
                })
                .sum()
        };
        let keeper = group
            .iter()
            .copied()
            .min_by(|&a, &b| {
                clustered_with(b)
                    .cmp(&clustered_with(a))
                    .then_with(|| end_distance(a).cmp(&end_distance(b)))
                    .then_with(|| place[a].cmp(&place[b]))
            })
            .expect("a group has members");
        for isoform in group {
            stands_for[isoform] = keeper;
        }
    }
    stands_for
}

/// Choose one isoform for every read from the isoforms it fits equally well.
///
/// A read that fits one isoform takes it. Reads that fit several carry nothing that
/// tells those isoforms apart, so they are shared among them in proportion to isoform
/// abundance, and abundance is in turn the number of reads each isoform receives. The
/// two are solved together by iteration (expectation-maximisation), starting from equal
/// abundances. An isoform whose 5' end a read reaches counts [`COMPLETE_READ_WEIGHT`]
/// times for that read.
///
/// Reads with the same set of isoforms are interchangeable; which of them go to which
/// isoform is fixed by [`read_order_key`]. Isoforms that no read tells apart are not
/// shared between: see [`indistinguishable_isoforms`].
///
/// A class of reads seldom divides into whole reads. Each isoform takes the whole
/// reads of its share, and the reads left over go to the largest remainders. Two
/// isoforms with equal shares have equal remainders in every class they meet in, so
/// what an isoform is owed is carried from class to class and settles such a tie: the
/// odd reads then go to the two in turn. Nothing in the dealing goes by where an
/// isoform lies or by a name made from its coordinates, so a gene and its mirror image
/// on the other strand are dealt alike.
///
/// Returns the chosen isoform index for each read.
fn share_reads(
    reads: &[ReadFits<'_>],
    isoforms: &[Transcript],
    place: &[usize],
    originally_mapped: impl Fn(&str, &str) -> bool,
) -> Vec<usize> {
    let stands_for = indistinguishable_isoforms(reads, isoforms, place, &originally_mapped);
    let fits_by_read: Vec<Vec<Fit>> = reads
        .iter()
        .map(|read| {
            let mut fits: Vec<Fit> = read
                .fits
                .iter()
                .map(|fit| Fit {
                    isoform: stands_for[fit.isoform],
                    complete: fit.complete,
                })
                .collect();
            fits.sort_unstable();
            fits.dedup();
            fits
        })
        .collect();
    let mut classes: BTreeMap<&[Fit], Vec<usize>> = BTreeMap::new();
    for (index, fits) in fits_by_read.iter().enumerate() {
        classes.entry(fits.as_slice()).or_default().push(index);
    }

    let mut abundance = vec![0.0f64; isoforms.len()];
    for fits in classes.keys() {
        for fit in *fits {
            abundance[fit.isoform] = 1.0;
        }
    }
    let share = |fit: Fit, fits: &[Fit], abundance: &[f64]| {
        let total: f64 = fits
            .iter()
            .map(|other| other.weight() * abundance[other.isoform])
            .sum();
        if total > 0.0 {
            fit.weight() * abundance[fit.isoform] / total
        } else {
            1.0 / fits.len() as f64
        }
    };
    if classes.keys().any(|fits| fits.len() > 1) {
        // One round: every class deals out its reads by the abundances so far.
        let round = |abundance: &[f64]| {
            let mut next = vec![0.0f64; isoforms.len()];
            for (fits, members) in &classes {
                for fit in *fits {
                    next[fit.isoform] += members.len() as f64 * share(*fit, fits, abundance);
                }
            }
            next
        };
        let mut settled = false;
        for _ in 0..SHARE_MAX_ITERATIONS {
            let next = round(&abundance);
            let change = largest_change(&next, &abundance);
            abundance = next;
            if change < SHARE_CONVERGENCE {
                settled = true;
                break;
            }
        }
        if !settled {
            // How well abundances explain the reads: their log-likelihood, up to a
            // constant, for abundances that sum to the number of reads.
            let fit_of = |abundance: &[f64]| -> f64 {
                classes
                    .iter()
                    .map(|(fits, members)| {
                        let total: f64 = fits
                            .iter()
                            .map(|fit| fit.weight() * abundance[fit.isoform])
                            .sum();
                        members.len() as f64 * total.ln()
                    })
                    .sum()
            };
            abundance = extrapolate_sharing(abundance, round, fit_of);
        }
    }

    let mut chosen = vec![usize::MAX; reads.len()];
    // The classes that fit several isoforms, each with its reads in the order in which
    // they are dealt out.
    let mut shared: Vec<(&[Fit], Vec<usize>)> = Vec::new();
    for (fits, members) in &classes {
        if let [only] = fits {
            for &read in members {
                chosen[read] = only.isoform;
            }
            continue;
        }
        let mut order: Vec<usize> = members.clone();
        order.sort_by_cached_key(|&read| (read_order_key(reads[read].id), reads[read].id));
        shared.push((*fits, order));
    }
    // The classes are dealt one after another, in the order of their first reads: an
    // order that depends on neither the names of the isoforms nor where they lie.
    shared.sort_by_cached_key(|(_, order)| {
        let first = reads[order[0]].id;
        (read_order_key(first), first)
    });
    // What every isoform has been dealt short of its share in the classes so far.
    let mut owed = vec![0.0f64; isoforms.len()];
    for (fits, order) in &shared {
        let quotas: Vec<f64> = fits
            .iter()
            .map(|fit| order.len() as f64 * share(*fit, fits, &abundance))
            .collect();
        // Whole reads first, then the largest remainders. Equal remainders are a tie,
        // and the same isoforms can tie in class after class: the read left over then
        // goes to the isoform owed most by the classes before, so that no isoform
        // takes it every time; then to the isoform more of these reads were clustered
        // with, then to the one that comes first along the transcript.
        let mut take: Vec<usize> = quotas.iter().map(|quota| quota.floor() as usize).collect();
        let dealt: usize = take.iter().sum();
        let clustered_here = |fit_idx: usize| {
            let name = isoforms[fits[fit_idx].isoform].name.as_str();
            order
                .iter()
                .filter(|&&read| originally_mapped(reads[read].id, name))
                .count()
        };
        let mut by_remainder: Vec<usize> = (0..fits.len()).collect();
        by_remainder.sort_by_cached_key(|&fit_idx| {
            let isoform = fits[fit_idx].isoform;
            (
                Reverse(share_steps(quotas[fit_idx] - take[fit_idx] as f64)),
                Reverse(share_steps(owed[isoform])),
                Reverse(clustered_here(fit_idx)),
                place[isoform],
            )
        });
        for &fit_idx in by_remainder
            .iter()
            .cycle()
            .take(order.len().saturating_sub(dealt))
        {
            take[fit_idx] += 1;
        }
        for (fit_idx, fit) in fits.iter().enumerate() {
            owed[fit.isoform] += quotas[fit_idx] - take[fit_idx] as f64;
        }
        // Spread each isoform's reads evenly through the order: slot j of an isoform
        // taking `take` reads sits at (2j + 1) / (2 * take).
        let mut slots: Vec<(usize, usize)> = (0..fits.len())
            .flat_map(|fit_idx| (0..take[fit_idx]).map(move |slot| (fit_idx, slot)))
            .collect();
        slots.sort_by(|&(a, slot_a), &(b, slot_b)| {
            ((2 * slot_a as u128 + 1) * take[b] as u128)
                .cmp(&((2 * slot_b as u128 + 1) * take[a] as u128))
                .then_with(|| place[fits[a].isoform].cmp(&place[fits[b].isoform]))
        });
        for (&read, &(fit_idx, _)) in order.iter().zip(&slots) {
            chosen[read] = fits[fit_idx].isoform;
        }
    }
    chosen
}

/// A share of the reads in steps of [`SHARE_CONVERGENCE`], the precision to which
/// [`share_reads`] solves the abundances. Shares in the same step are equal: two
/// isoforms with equal shares are otherwise told apart by the order in which the same
/// numbers were added up.
fn share_steps(reads: f64) -> i64 {
    (reads / SHARE_CONVERGENCE).round() as i64
}

/// The place of every isoform in an order that a gene shares with its mirror image on
/// the other strand: by exon boundaries read along the transcript, 5' to 3', so the
/// isoform that begins further 5' comes first; then by name.
///
/// [`share_reads`] settles its last ties in this order. An isoform made from reads has
/// its coordinates in its name, so the order of the names alone depends on the strand.
/// Isoforms of unknown strand are read like those of the plus strand.
fn places_along_the_transcript(isoforms: &[Transcript]) -> Vec<usize> {
    let boundaries: Vec<Vec<i64>> = isoforms
        .iter()
        .map(|isoform| {
            let exons = isoform
                .exons
                .iter()
                .map(|exon| (i64::from(exon.start.get()), i64::from(exon.end.get())));
            match isoform.strand {
                Strand::Minus => exons
                    .rev()
                    .flat_map(|(start, end)| [-end, -start])
                    .collect(),
                Strand::Plus | Strand::Unknown => {
                    exons.flat_map(|(start, end)| [start, end]).collect()
                }
            }
        })
        .collect();
    let mut order: Vec<usize> = (0..isoforms.len()).collect();
    order.sort_by(|&a, &b| {
        (&isoforms[a].chrom, isoforms[a].strand, &boundaries[a])
            .cmp(&(&isoforms[b].chrom, isoforms[b].strand, &boundaries[b]))
            .then_with(|| isoforms[a].name.cmp(&isoforms[b].name))
    });
    let mut place = vec![0; isoforms.len()];
    for (position, &isoform) in order.iter().enumerate() {
        place[isoform] = position;
    }
    place
}

fn largest_change(new: &[f64], old: &[f64]) -> f64 {
    new.iter()
        .zip(old)
        .map(|(new, old)| (new - old).abs())
        .fold(0.0f64, f64::max)
}

/// Carry the rounds of [`share_reads`] on to the abundances they approach, when
/// [`SHARE_MAX_ITERATIONS`] plain rounds have not arrived.
///
/// Each round closes a fixed share of the remaining distance: the reads that tell the
/// isoforms apart, as a share of all the reads the isoforms compete for. With one such
/// read among 2,000 that fit two isoforms, a thousand rounds end with 607 reads on an
/// isoform that should have none, and the count of an isoform depended on how deep the
/// gene was sequenced.
///
/// From two rounds the rate of approach is estimated, and the abundances are moved as
/// far as an approach at that rate would take them; one plain round follows
/// (squared extrapolation: Varadhan and Roland 2008, scheme S3). The move is kept only
/// when it leaves every abundance positive and explains the reads at least as well as
/// the two plain rounds do, and is halved towards them otherwise, so a step is never
/// worse than plain rounds. Where the reads decide the abundances, the result is the
/// one plain rounds approach.
fn extrapolate_sharing(
    mut abundance: Vec<f64>,
    round: impl Fn(&[f64]) -> Vec<f64>,
    fit_of: impl Fn(&[f64]) -> f64,
) -> Vec<f64> {
    /// A move this little longer than two plain rounds is not worth another try.
    const LEAST_GAIN: f64 = 0.01;
    for _ in 0..SHARE_MAX_ITERATIONS {
        let first = round(&abundance);
        if largest_change(&first, &abundance) < SHARE_CONVERGENCE {
            return first;
        }
        let second = round(&first);
        let step: Vec<f64> = first.iter().zip(&abundance).map(|(a, b)| a - b).collect();
        // How the step changed from the first round to the second.
        let bend: Vec<f64> = second
            .iter()
            .zip(&first)
            .zip(&step)
            .map(|((second, first), step)| (second - first) - step)
            .collect();
        let step_len: f64 = step.iter().map(|x| x * x).sum::<f64>().sqrt();
        let bend_len: f64 = bend.iter().map(|x| x * x).sum::<f64>().sqrt();
        let plain_fit = fit_of(&second);
        // Rounding in the fit must not turn a move down.
        let slack = 1e-9 * plain_fit.abs().max(1.0);

        let mut moved = None;
        // A length of one is the two plain rounds themselves.
        let mut length = if bend_len > 0.0 {
            step_len / bend_len
        } else {
            1.0
        };
        while length.is_finite() && length > 1.0 + LEAST_GAIN {
            let target: Vec<f64> = abundance
                .iter()
                .zip(&step)
                .zip(&bend)
                .map(|((x, step), bend)| x + 2.0 * length * step + length * length * bend)
                .collect();
            // An abundance of zero stays zero in every later round, so a move may
            // approach zero but not reach it.
            let positive = target
                .iter()
                .zip(&second)
                .all(|(moved, plain)| *moved > 0.0 || (*moved == 0.0 && *plain == 0.0));
            if positive {
                let landed = round(&target);
                if fit_of(&landed) >= plain_fit - slack {
                    moved = Some(landed);
                    break;
                }
            }
            length = (length + 1.0) / 2.0;
        }
        abundance = moved.unwrap_or(second);
    }
    abundance
}

fn build_catalog_span_indices(isoforms: &[Transcript]) -> HashMap<CatalogKey, SpanCandidateIndex> {
    let mut grouped: HashMap<CatalogKey, Vec<usize>> = HashMap::new();
    for (idx, isoform) in isoforms.iter().enumerate() {
        grouped
            .entry(CatalogKey::new(None, &isoform.chrom, isoform.strand))
            .or_default()
            .push(idx);
        let mut seen_genes = HashSet::new();
        for gene in transcript_gene_tokens(isoform) {
            if seen_genes.insert(gene) {
                grouped
                    .entry(CatalogKey::new(Some(gene), &isoform.chrom, isoform.strand))
                    .or_default()
                    .push(idx);
            }
        }
    }

    grouped
        .into_iter()
        .map(|(key, indices)| (key, SpanCandidateIndex::build(isoforms, &indices)))
        .collect()
}

fn next_catalog_stamp(seen: &mut [u32], stamp: &mut u32) -> u32 {
    *stamp = stamp.wrapping_add(1);
    if *stamp == 0 {
        seen.fill(0);
        *stamp = 1;
    }
    *stamp
}

fn collect_catalog_candidates_for_key(
    catalog_indices: &HashMap<CatalogKey, SpanCandidateIndex>,
    key: CatalogKey,
    read: &Transcript,
    isoforms: &[Transcript],
    seen: &mut [u32],
    stamp: u32,
    out: &mut Vec<usize>,
) {
    let Some(index) = catalog_indices.get(&key) else {
        return;
    };
    index.collect_overlapping(read, isoforms, seen, stamp, out);
}

pub fn select_unique_best_read_to_isoform(
    reads: &[Transcript],
    isoforms: &[Transcript],
    read_to_isoform: &[(String, String)],
) -> anyhow::Result<Vec<(String, String)>> {
    select_unique_best_read_to_isoform_with_options(
        reads,
        isoforms,
        read_to_isoform,
        UniqueAssignmentOptions::default(),
    )
}

pub fn select_unique_best_read_to_isoform_with_options(
    reads: &[Transcript],
    isoforms: &[Transcript],
    read_to_isoform: &[(String, String)],
    options: UniqueAssignmentOptions,
) -> anyhow::Result<Vec<(String, String)>> {
    Ok(select_unique_assignments(reads, isoforms, read_to_isoform, options)?.read_to_isoform)
}

/// Choose one isoform for every clustered read and account for the reads that fit none.
///
/// `read_to_isoform` is the counted-read boundary: only reads listed there are
/// considered. Each one is assigned to its closest compatible isoform, drawn from the
/// isoforms it was clustered with and from the rest of its gene's catalog. A read that is
/// compatible with no isoform is returned in `unplaced_reads` instead of being counted.
/// When all molecule IDs are sample-tagged, each sample has its own abundance fit,
/// representative isoforms and rounding. The candidate catalog is still shared.
pub fn select_unique_assignments(
    reads: &[Transcript],
    isoforms: &[Transcript],
    read_to_isoform: &[(String, String)],
    options: UniqueAssignmentOptions,
) -> anyhow::Result<UniqueSelection> {
    select_unique_assignments_for_mode(
        reads,
        isoforms,
        read_to_isoform,
        options,
        ClusterMode::Clusterj,
    )
}

pub(crate) fn select_unique_assignments_for_mode(
    reads: &[Transcript],
    isoforms: &[Transcript],
    read_to_isoform: &[(String, String)],
    options: UniqueAssignmentOptions,
    cluster_mode: ClusterMode,
) -> anyhow::Result<UniqueSelection> {
    select_with_evidence(
        reads,
        isoforms,
        read_to_isoform,
        options,
        cluster_mode,
        None,
    )
}

/// The common structural decision before expression allocation. The BAM
/// recheck must see every equally good match, irrespective of abundance.
struct RankedFits<'a> {
    assigned_reads: Vec<ReadFits<'a>>,
    unplaced_reads: Vec<UnplacedRead>,
    seen_pairs: HashSet<(&'a str, &'a str)>,
}

fn rank_fits<'a>(
    reads: &'a [Transcript],
    joined_reads: &'a HashMap<usize, Transcript>,
    isoforms: &'a [Transcript],
    read_to_isoform: &'a [(String, String)],
    options: UniqueAssignmentOptions,
    cluster_mode: ClusterMode,
) -> anyhow::Result<RankedFits<'a>> {
    let reads_by_name = read_structures_by_name(reads, joined_reads)?;
    let mut isoforms_by_name: HashMap<&str, usize> = HashMap::with_capacity(isoforms.len());
    for (isoform_idx, isoform) in isoforms.iter().enumerate() {
        if let Some(previous_idx) = isoforms_by_name.insert(isoform.name.as_str(), isoform_idx) {
            anyhow::bail!(
                "duplicate isoform id {:?} at catalog indices {previous_idx} and {isoform_idx}; unique assignment requires globally unique isoform ids",
                isoform.name
            );
        }
    }
    let retained_regions = retained_regions_by_isoform(isoforms);
    let catalog_indices = build_catalog_span_indices(isoforms);
    let mut genes_present: HashSet<&str> = HashSet::new();
    for isoform in isoforms {
        for gene in transcript_gene_tokens(isoform) {
            genes_present.insert(gene);
        }
    }

    let mut grouped: BTreeMap<&str, Vec<&str>> = BTreeMap::new();
    let mut seen_pairs: HashSet<(&str, &str)> = HashSet::new();
    for (read_id, isoform_id) in read_to_isoform {
        if !isoforms_by_name.contains_key(isoform_id.as_str()) {
            anyhow::bail!(
                "read_to_isoform references isoform id {isoform_id:?} that is missing from isoform BED"
            );
        }
        if seen_pairs.insert((read_id.as_str(), isoform_id.as_str())) {
            grouped
                .entry(read_id.as_str())
                .or_default()
                .push(isoform_id.as_str());
        }
    }

    // Keep the mapping as the counted-read boundary; catalog expansion should not
    // resurrect unused reads or reads excluded by per-gene downsampling.
    let mapped_read_ids: Vec<&str> = grouped.keys().copied().collect();
    let mut catalog_seen = vec![0u32; isoforms.len()];
    let mut catalog_stamp = 0u32;
    let mut catalog_candidate_indices = Vec::new();
    for read_id in mapped_read_ids {
        let Some(read) = reads_by_name.get(read_id).copied() else {
            continue;
        };
        catalog_candidate_indices.clear();
        let stamp = next_catalog_stamp(&mut catalog_seen, &mut catalog_stamp);
        let read_genes = transcript_gene_tokens(read).collect::<Vec<_>>();
        let read_has_annotated_gene = !read_genes.is_empty();
        let mut domain_found = false;
        if read_has_annotated_gene {
            let mut seen_genes = HashSet::new();
            for gene in read_genes {
                if seen_genes.insert(gene) && genes_present.contains(gene) {
                    domain_found = true;
                    collect_catalog_candidates_for_key(
                        &catalog_indices,
                        CatalogKey::new(Some(gene), &read.chrom, read.strand),
                        read,
                        isoforms,
                        &mut catalog_seen,
                        stamp,
                        &mut catalog_candidate_indices,
                    );
                }
            }
        } else if let Some(mapped_candidates) = grouped.get(read_id) {
            let mut seen_genes: HashSet<&str> = HashSet::new();
            for isoform_id in mapped_candidates {
                let Some(isoform) = isoforms_by_name
                    .get(*isoform_id)
                    .map(|&isoform_idx| &isoforms[isoform_idx])
                else {
                    continue;
                };
                for gene in transcript_gene_tokens(isoform) {
                    if seen_genes.insert(gene) {
                        domain_found = true;
                        collect_catalog_candidates_for_key(
                            &catalog_indices,
                            CatalogKey::new(Some(gene), &read.chrom, read.strand),
                            read,
                            isoforms,
                            &mut catalog_seen,
                            stamp,
                            &mut catalog_candidate_indices,
                        );
                    }
                }
            }
        }

        if !read_has_annotated_gene && !domain_found {
            collect_catalog_candidates_for_key(
                &catalog_indices,
                CatalogKey::new(None, &read.chrom, read.strand),
                read,
                isoforms,
                &mut catalog_seen,
                stamp,
                &mut catalog_candidate_indices,
            );
        }
        if catalog_candidate_indices.is_empty() {
            continue;
        }
        let candidates = grouped
            .get_mut(read_id)
            .expect("read id collected from grouped keys");
        for &isoform_idx in &catalog_candidate_indices {
            let isoform = &isoforms[isoform_idx];
            if catalog_assignment_candidate(read, isoform, options) {
                candidates.push(isoform.name.as_str());
            }
        }
    }

    // Assigned reads in read-ID order, each with the isoforms it fits equally well.
    let mut assigned_reads: Vec<ReadFits<'_>> = Vec::with_capacity(grouped.len());
    let mut unplaced_reads = Vec::new();
    for (read_id, mut candidates) in grouped {
        let mut mildest_conflict: Option<UnplacedReason> = None;
        // Read-end bases in the introns of each kept candidate, in step with `candidates`.
        let mut overhangs: Vec<u64> = Vec::with_capacity(candidates.len());
        if let Some(read) = reads_by_name.get(read_id).copied() {
            candidates.retain(|isoform_id| {
                let Some(&isoform_idx) = isoforms_by_name.get(*isoform_id) else {
                    return false;
                };
                match placement(
                    read,
                    &isoforms[isoform_idx],
                    options.junction_offset,
                    options.three_prime_reach,
                ) {
                    Ok(overhang) => {
                        overhangs.push(overhang);
                        true
                    }
                    Err(reason) => {
                        mildest_conflict =
                            Some(mildest_conflict.map_or(reason, |known| known.min(reason)));
                        false
                    }
                }
            });

            // A read that reaches an isoform's retained intron without showing it
            // belongs with an isoform that splices that intron, when one fits. The rule
            // chooses between the two forms of one intron, so it looks only at retained
            // introns the read reaches. A read that never comes near the intron fits
            // both forms equally well and is shared between them like any other read;
            // otherwise one isoform without a retained intron would pull to the spliced
            // forms every read of the gene, however far from the intron. A read lying
            // past the intron, where only the retaining isoform reaches (a long 3' UTR,
            // say), has no spliced form to go to and stays with the retaining isoform.
            let reached: Vec<Vec<Interval>> = candidates
                .iter()
                .map(|isoform_id| {
                    retained_regions_reached_by_read(
                        read,
                        &retained_regions[isoforms_by_name[*isoform_id]],
                    )
                })
                .collect();
            let shows_retention: Vec<bool> = reached
                .iter()
                .map(|regions| {
                    regions.is_empty() || retained_regions_supported_by_read(read, regions)
                })
                .collect();
            let spliced: HashSet<Interval> = candidates
                .iter()
                .zip(&shows_retention)
                .filter(|(_, shown)| **shown)
                .flat_map(|(isoform_id, _)| isoforms[isoforms_by_name[*isoform_id]].introns())
                .collect();
            let keep: Vec<bool> = reached
                .iter()
                .zip(&shows_retention)
                .map(|(regions, &shown)| {
                    shown || !regions.iter().any(|region| spliced.contains(region))
                })
                .collect();
            if keep.contains(&true) {
                retain_by_mask(&mut candidates, &keep);
                retain_by_mask(&mut overhangs, &keep);
            }
        } else {
            // Without the read's structure nothing is known about how it fits.
            overhangs.resize(candidates.len(), 0);
        }

        // The overhang is not compared here: it is weighed after the splice sites, among
        // the isoforms the read fits ([`equally_fitting`]).
        let mut candidate_fits: Vec<(usize, u64)> = candidates
            .iter()
            .zip(&overhangs)
            .map(|(isoform_id, &overhang)| (isoforms_by_name[*isoform_id], overhang))
            .collect();
        candidate_fits.sort_unstable();
        candidate_fits.dedup();
        if candidate_fits.is_empty() {
            unplaced_reads.push(UnplacedRead {
                read_id: read_id.to_owned(),
                gene: reads_by_name
                    .get(read_id)
                    .and_then(|read| gene_name(read))
                    .unwrap_or("none")
                    .to_owned(),
                reason: mildest_conflict.unwrap_or(UnplacedReason::NoExonOverlap),
            });
            continue;
        }
        let fits = if let [(only, _)] = candidate_fits[..] {
            vec![Fit {
                isoform: only,
                complete: false,
            }]
        } else {
            let read = reads_by_name.get(read_id).copied().ok_or_else(|| {
                anyhow::anyhow!(
                    "unique assignment needs read structure for multi-mapped read {read_id:?}; \
provide the matching --reads/manifest reads BED"
                )
            })?;
            equally_fitting(read, &candidate_fits, isoforms, options, cluster_mode)
        };
        assigned_reads.push(ReadFits {
            id: read_id,
            structure: reads_by_name.get(read_id).copied(),
            fits,
        });
    }

    Ok(RankedFits {
        assigned_reads,
        unplaced_reads,
        seen_pairs,
    })
}

/// Return catalog indices for each assigned read without fitting abundances.
/// Abutting exons are already joined in the modification catalog and BAMs.
pub(crate) fn best_fit_indices(
    reads: &[Transcript],
    isoforms: &[Transcript],
    pairs: &[(String, String)],
) -> anyhow::Result<HashMap<String, Vec<usize>>> {
    let joined = joined_read_blocks(reads);
    let ranked = rank_fits(
        reads,
        &joined,
        isoforms,
        pairs,
        UniqueAssignmentOptions::default(),
        ClusterMode::Clusterj,
    )?;
    Ok(ranked
        .assigned_reads
        .into_iter()
        .map(|read| {
            (
                read.id.to_owned(),
                read.fits.into_iter().map(|f| f.isoform).collect(),
            )
        })
        .chain(
            ranked
                .unplaced_reads
                .into_iter()
                .map(|r| (r.read_id, Vec::new())),
        )
        .collect())
}

pub(crate) fn select_with_evidence(
    reads: &[Transcript],
    isoforms: &[Transcript],
    read_to_isoform: &[(String, String)],
    options: UniqueAssignmentOptions,
    cluster_mode: ClusterMode,
    evidence: Option<&mut evidence::EvidenceWriter<'_>>,
) -> anyhow::Result<UniqueSelection> {
    let joined_reads = joined_read_blocks(reads);
    let catalog = assignment_catalog(isoforms);
    let isoforms = catalog.as_ref();
    let RankedFits {
        assigned_reads,
        unplaced_reads,
        seen_pairs,
    } = rank_fits(
        reads,
        &joined_reads,
        isoforms,
        read_to_isoform,
        options,
        cluster_mode,
    )?;

    // The read-ID order places each <sample>:: prefix in one contiguous run. Split
    // *before* identifying indistinguishable isoforms and solving the abundances.
    // Otherwise adding a second sample can give the first one an unexpressed isoform.
    let tagged = assigned_reads.iter().all(|read| read.sample().is_some());
    let place = places_along_the_transcript(isoforms);
    let mut chosen = Vec::with_capacity(assigned_reads.len());
    for group in assigned_reads.chunk_by(|a, b| !tagged || a.sample() == b.sample()) {
        chosen.extend(share_reads(
            group,
            isoforms,
            &place,
            |read_id, isoform_id| seen_pairs.contains(&(read_id, isoform_id)),
        ));
    }
    if let Some(writer) = evidence {
        for (read, &selected) in assigned_reads.iter().zip(&chosen) {
            writer.record(read, selected, isoforms)?;
        }
    }
    let unique_pairs: Vec<(String, String)> = assigned_reads
        .iter()
        .zip(chosen)
        .map(|(read, isoform_idx)| (read.id.to_owned(), isoforms[isoform_idx].name.clone()))
        .collect();
    let shared_reads = assigned_reads
        .iter()
        .zip(&unique_pairs)
        .filter(|(read, _)| read.fits.len() > 1)
        .map(|(read, (_, isoform_id))| SharedRead {
            read_id: read.id.to_owned(),
            gene: read
                .structure
                .and_then(gene_name)
                .unwrap_or("none")
                .to_owned(),
            isoform_id: isoform_id.clone(),
            isoforms_fit: read.fits.len(),
        })
        .collect();

    Ok(UniqueSelection {
        read_to_isoform: unique_pairs,
        unplaced_reads,
        shared_reads,
        applied_options: BTreeSet::from([options]),
    })
}

/// One line describing the unplaced reads by reason, or `None` when every read fits.
pub fn unplaced_reads_summary(unplaced_reads: &[UnplacedRead]) -> Option<String> {
    if unplaced_reads.is_empty() {
        return None;
    }
    let mut by_reason: BTreeMap<UnplacedReason, usize> = BTreeMap::new();
    for read in unplaced_reads {
        *by_reason.entry(read.reason).or_default() += 1;
    }
    let reasons = by_reason
        .iter()
        .map(|(reason, count)| format!("{}={count}", reason.as_str()))
        .collect::<Vec<_>>()
        .join(", ");
    Some(format!(
        "{} clustered read(s) fit no isoform and were not counted ({reasons})",
        unplaced_reads.len()
    ))
}

/// One line saying how many assigned reads were shared, or `None` when every read fits
/// a single isoform best.
pub fn shared_reads_summary(shared_reads: usize, assigned_reads: usize) -> Option<String> {
    (shared_reads > 0).then(|| {
        format!(
            "{shared_reads} of {assigned_reads} assigned read(s) fit several isoforms equally well and were shared among them in proportion to isoform abundance"
        )
    })
}

/// Write the shared-reads list: a headered TSV with one row per assigned read that
/// fits several isoforms equally well.
pub fn write_shared_reads_tsv_to_writer<W: std::io::Write>(
    writer: W,
    shared_reads: &[SharedRead],
) -> Result<(), csv::Error> {
    let mut tsv = csv::WriterBuilder::new()
        .delimiter(b'\t')
        .from_writer(writer);
    tsv.write_record(evidence::SHARED_HEADER)?;
    for read in shared_reads {
        tsv.write_record([
            read.read_id.as_str(),
            read.gene.as_str(),
            read.isoform_id.as_str(),
            &read.isoforms_fit.to_string(),
        ])?;
    }
    tsv.flush()?;
    Ok(())
}

/// Write the unassigned-reads report: a headered TSV with one row per unplaced read.
pub fn write_unplaced_reads_tsv_to_writer<W: std::io::Write>(
    writer: W,
    unplaced_reads: &[UnplacedRead],
) -> Result<(), csv::Error> {
    let mut tsv = csv::WriterBuilder::new()
        .delimiter(b'\t')
        .from_writer(writer);
    tsv.write_record(["read_id", "gene", "reason"])?;
    for read in unplaced_reads {
        tsv.write_record([&read.read_id, &read.gene, read.reason.as_str()])?;
    }
    tsv.flush()?;
    Ok(())
}

pub fn count_by_read_to_isoform(
    isoforms: &[Transcript],
    read_to_isoform: &[(String, String)],
) -> anyhow::Result<Vec<CountRecord>> {
    crate::identity::validate_isoform_ids(isoforms)?;
    let isoform_ids: HashSet<&str> = isoforms.iter().map(|tx| tx.name.as_str()).collect();
    let mut unique_pairs: std::collections::BTreeSet<(&str, &str)> =
        std::collections::BTreeSet::new();
    for (read_id, isoform_id) in read_to_isoform {
        if read_id.is_empty() {
            anyhow::bail!("read_to_isoform contains an empty read id");
        }
        if !isoform_ids.contains(isoform_id.as_str()) {
            anyhow::bail!(
                "read_to_isoform references isoform id {isoform_id:?} that is missing from isoform BED"
            );
        }
        unique_pairs.insert((read_id.as_str(), isoform_id.as_str()));
    }

    let mut read_occurrence: HashMap<&str, u32> = HashMap::new();
    for &(read_id, _) in &unique_pairs {
        *read_occurrence.entry(read_id).or_insert(0) += 1;
    }

    let mut counts: HashMap<&str, f64> = HashMap::new();
    for &(read_id, isoform_id) in &unique_pairs {
        let denom = read_occurrence.get(read_id).copied().unwrap_or(0);
        if denom == 0 {
            continue;
        }
        *counts.entry(isoform_id).or_insert(0.0) += 1.0f64 / denom as f64;
    }

    Ok(isoforms
        .iter()
        .map(|isoform| CountRecord {
            gene: gene_name(isoform).unwrap_or("none").to_owned(),
            isoform_id: isoform.name.clone(),
            count: counts.get(isoform.name.as_str()).copied().unwrap_or(0.0),
        })
        .collect())
}

pub fn write_counts_csv<P: AsRef<Path>>(
    path: P,
    records: &[CountRecord],
) -> Result<(), csv::Error> {
    let file = std::fs::File::create(path)?;
    let mut writer = std::io::BufWriter::new(file);
    write_counts_csv_to_writer(&mut writer, records)
}

/// Serialize count records as CSV to an existing writer.
pub fn write_counts_csv_to_writer<W: std::io::Write>(
    writer: &mut W,
    records: &[CountRecord],
) -> Result<(), csv::Error> {
    let mut writer = csv::WriterBuilder::new().from_writer(writer);
    writer.write_record(["gene", "isoform_id", "count"])?;
    for record in records {
        writer.write_record([
            record.gene.as_str(),
            record.isoform_id.as_str(),
            &record.count.to_string(),
        ])?;
    }
    writer.flush()?;
    Ok(())
}

/// Serialize the effective unique-assignment policy as a small, stable TSV.
pub fn unique_assignment_provenance_tsv(options: UniqueAssignmentOptions) -> String {
    matching_policy_provenance(&options.junction_offset.to_string())
}

/// Policy rows of every unique assignment, whatever the reads are assigned to.
fn matching_policy_provenance(junction_offset: &str) -> String {
    format!(
        "format_version\t1\nassignment_mode\tunique\nunique_assignment_junction_offset\t{junction_offset}\nintron_matcher\tordered_one_to_one_max_cardinality_min_delta\nmicrofeature_collapse\tfalse\n"
    )
}

/// Write the effective unique-assignment policy next to a derived output.
pub fn write_unique_assignment_provenance<P: AsRef<Path>>(
    path: P,
    options: UniqueAssignmentOptions,
) -> Result<(), std::io::Error> {
    std::fs::write(path, unique_assignment_provenance_tsv(options))
}

/// The values one option had, each once, in ascending order and separated by commas.
fn applied_values<T: Ord>(
    applied_options: &BTreeSet<UniqueAssignmentOptions>,
    value: impl Fn(&UniqueAssignmentOptions) -> T,
    print: impl Fn(&T) -> String,
) -> String {
    let values: BTreeSet<T> = applied_options.iter().map(value).collect();
    values.iter().map(print).collect::<Vec<_>>().join(",")
}

/// Policy rows that apply only when clustered reads are assigned to the isoforms of
/// their gene: compatibility is required, so the tolerance and fallback rules matter.
/// Fixed-catalog assignment ranks every candidate instead and does not use them.
fn clustered_read_policy_provenance(applied_options: &BTreeSet<UniqueAssignmentOptions>) -> String {
    let three_prime_reach = applied_values(
        applied_options,
        |options| options.three_prime_reach,
        u32::to_string,
    );
    let three_prime_offset = applied_values(
        applied_options,
        |options| options.three_prime_offset,
        u32::to_string,
    );
    let sl_evidence = applied_values(
        applied_options,
        |options| options.sw_score.max(-1),
        |&score| {
            if score >= 0 {
                score.to_string()
            } else {
                "none".to_owned()
            }
        },
    );
    format!(
        "read_end_intron_overhang\ttolerated_within_junction_offset\n\
read_without_introns_past_three_prime_end\ttolerated_within_same_junction_three_prime_offset\n\
same_junction_three_prime_offset\t{three_prime_reach}\n\
unshown_retention\tallowed_when_not_reached_or_no_fitting_isoform_splices_the_intron\n\
reads_fitting_no_isoform\treported_not_counted\n\
fit_ranking\tsplice_evidence,splice_site_distance,intron_overhang,three_prime_end,five_prime_overhang\n\
unique_assignment_three_prime_offset\t{three_prime_offset}\n\
three_prime_end_tolerance\tunique_assignment_three_prime_offset\n\
five_prime_end_tolerance\tunique_assignment_junction_offset\n\
reads_fitting_several_isoforms\tshared_in_proportion_to_isoform_abundance\n\
abundance_scope\tper_sample_for_tagged_reads\n\
complete_read_weight\t{COMPLETE_READ_WEIGHT}\n\
sl_evidence_sw_score\t{sl_evidence}\n"
    )
}

/// Write the effective policy for unique assignment of clustered reads.
///
/// `applied_options` are the options actually applied, as returned in
/// [`UniqueSelection::applied_options`]. A recount takes options from the per-gene
/// discovery records, so they can differ from the ones it was given.
pub fn write_clustered_assignment_provenance_to_writer<W: std::io::Write>(
    writer: &mut W,
    applied_options: &BTreeSet<UniqueAssignmentOptions>,
) -> Result<(), std::io::Error> {
    write_clustered_assignment_provenance_for_mode(writer, applied_options, ClusterMode::Clusterj)
}

pub(crate) fn write_clustered_assignment_provenance_for_mode<W: std::io::Write>(
    writer: &mut W,
    applied_options: &BTreeSet<UniqueAssignmentOptions>,
    cluster_mode: ClusterMode,
) -> Result<(), std::io::Error> {
    let junction_offset = applied_values(
        applied_options,
        |options| options.junction_offset,
        u32::to_string,
    );
    writer.write_all(matching_policy_provenance(&junction_offset).as_bytes())?;
    writer.write_all(clustered_read_policy_provenance(applied_options).as_bytes())?;
    let comparison = match cluster_mode {
        ClusterMode::Clusterj => "greater_than",
        ClusterMode::Cluster => "greater_than_or_equal",
    };
    writeln!(writer, "sl_evidence_comparison\t{comparison}")
}

/// Write effective unique-assignment policy to an existing writer.
pub fn write_unique_assignment_provenance_to_writer<W: std::io::Write>(
    writer: &mut W,
    options: UniqueAssignmentOptions,
) -> Result<(), std::io::Error> {
    writer.write_all(unique_assignment_provenance_tsv(options).as_bytes())
}

#[cfg(test)]
mod tests {
    use crate::model::{Bed12Attrs, Coord, Interval, Strand, Transcript};

    use super::*;

    /// The default options with another junction offset.
    fn with_junction_offset(junction_offset: u32) -> UniqueAssignmentOptions {
        UniqueAssignmentOptions {
            junction_offset,
            ..UniqueAssignmentOptions::default()
        }
    }

    fn make_tx(name: &str, exons: &[(u32, u32)], name2: &str) -> Transcript {
        let tx_start = exons.iter().map(|(s, _)| *s).min().unwrap_or(0);
        let tx_end = exons.iter().map(|(_, e)| *e).max().unwrap_or(0);
        let exons = exons
            .iter()
            .map(|(s, e)| Interval::new(Coord::new(*s), Coord::new(*e)).unwrap())
            .collect::<Vec<_>>();

        Transcript::new(
            "chr1".to_owned(),
            Strand::Plus,
            Coord::new(tx_start),
            Coord::new(tx_end),
            name.to_owned(),
            exons,
            Bed12Attrs {
                score: 0,
                thick_start: Coord::new(tx_start),
                thick_end: Coord::new(tx_end),
                item_rgb: "0".to_owned(),
                extra_fields: vec![name2.to_owned()],
            },
        )
        .unwrap()
    }

    fn make_tx_with_gene(name: &str, exons: &[(u32, u32)], name2: &str, gene: &str) -> Transcript {
        make_tx_strand_with_gene(name, Strand::Plus, exons, name2, gene)
    }

    fn make_tx_strand_with_gene(
        name: &str,
        strand: Strand,
        exons: &[(u32, u32)],
        name2: &str,
        gene: &str,
    ) -> Transcript {
        make_tx_in_domain(name, "chr1", strand, exons, name2, Some(gene))
    }

    fn make_tx_in_domain(
        name: &str,
        chrom: &str,
        strand: Strand,
        exons: &[(u32, u32)],
        name2: &str,
        gene: Option<&str>,
    ) -> Transcript {
        let tx_start = exons.iter().map(|(s, _)| *s).min().unwrap_or(0);
        let tx_end = exons.iter().map(|(_, e)| *e).max().unwrap_or(0);
        let exons = exons
            .iter()
            .map(|(s, e)| Interval::new(Coord::new(*s), Coord::new(*e)).unwrap())
            .collect::<Vec<_>>();

        let extra_fields = match gene {
            Some(gene) => vec![
                name2.to_owned(),
                "none".to_owned(),
                "none".to_owned(),
                "none".to_owned(),
                "none".to_owned(),
                gene.to_owned(),
            ],
            None => vec![name2.to_owned()],
        };

        Transcript::new(
            chrom.to_owned(),
            strand,
            Coord::new(tx_start),
            Coord::new(tx_end),
            name.to_owned(),
            exons,
            Bed12Attrs {
                score: 0,
                thick_start: Coord::new(tx_start),
                thick_end: Coord::new(tx_end),
                item_rgb: "0".to_owned(),
                extra_fields,
            },
        )
        .unwrap()
    }

    #[test]
    fn counts_split_duplicates_across_isoforms() {
        let references = vec![make_tx("ref1", &[(0, 10)], "ref1")];
        let isoforms = vec![
            make_tx("iso1", &[(0, 10)], "r1,r2,|0"),
            make_tx("iso2", &[(0, 10)], "r2,|0"),
            make_tx("iso3", &[(0, 10)], ",|0"), // empty
        ];

        let records = count_by_subreads(&isoforms, &references).unwrap();
        let iso1 = records.iter().find(|r| r.isoform_id == "iso1").unwrap();
        let iso2 = records.iter().find(|r| r.isoform_id == "iso2").unwrap();
        let iso3 = records.iter().find(|r| r.isoform_id == "iso3").unwrap();

        assert!((iso1.count - 1.5).abs() < 1e-9);
        assert!((iso2.count - 0.5).abs() < 1e-9);
        assert!((iso3.count - 0.0).abs() < 1e-9);
    }

    #[test]
    fn mapping_counts_match_subread_counts() {
        let references = vec![make_tx("ref1", &[(0, 10)], "ref1")];
        let isoforms = vec![
            make_tx("iso1", &[(0, 10)], "r1,r2,|0"),
            make_tx("iso2", &[(0, 10)], "r2,|0"),
        ];
        let pairs = vec![
            ("r1".to_owned(), "iso1".to_owned()),
            ("r2".to_owned(), "iso1".to_owned()),
            ("r2".to_owned(), "iso2".to_owned()),
        ];

        let by_subreads = count_by_subreads(&isoforms, &references).unwrap();
        let by_mapping = count_by_read_to_isoform(&isoforms, &pairs).unwrap();
        assert_eq!(by_subreads.len(), by_mapping.len());

        for (left, right) in by_subreads.iter().zip(by_mapping.iter()) {
            assert_eq!(left.isoform_id, right.isoform_id);
            assert!((left.count - right.count).abs() < 1e-9);
        }
    }

    #[test]
    fn duplicate_mapping_rows_are_idempotent_for_molecule_counts() {
        let isoforms = vec![
            make_tx_with_gene("iso1", &[(0, 10)], "none", "GENEA"),
            make_tx_with_gene("iso2", &[(0, 10)], "none", "GENEA"),
        ];
        let pairs = vec![
            ("molecule".to_owned(), "iso1".to_owned()),
            ("molecule".to_owned(), "iso1".to_owned()),
            ("molecule".to_owned(), "iso2".to_owned()),
        ];

        let counts = count_by_read_to_isoform(&isoforms, &pairs).unwrap();
        assert_eq!(counts[0].count, 0.5);
        assert_eq!(counts[1].count, 0.5);
        assert_eq!(counts.iter().map(|row| row.count).sum::<f64>(), 1.0);
    }

    #[test]
    fn mapping_tsv_round_trips_boundary_whitespace_in_ids() {
        let path = std::env::temp_dir().join(format!(
            "trackcluster-mapping-whitespace-{}-{}.tsv",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        let pairs = vec![
            ("r".to_owned(), "iso1".to_owned()),
            (" r ".to_owned(), "iso1".to_owned()),
        ];
        crate::cluster::output::write_read_to_isoform_tsv(&path, &pairs).unwrap();

        let round_tripped = read_read_to_isoform_tsv(&path).unwrap();
        assert_eq!(round_tripped, pairs);
        let isoforms = vec![make_tx_with_gene("iso1", &[(0, 10)], "none", "GENEA")];
        let counts = count_by_read_to_isoform(&isoforms, &round_tripped).unwrap();
        assert_eq!(counts[0].count, 2.0);
        std::fs::remove_file(path).unwrap();
    }

    #[test]
    fn fractional_count_rejects_duplicate_catalog_ids() {
        let isoforms = vec![
            make_tx("duplicate", &[(0, 10)], "none"),
            make_tx("duplicate", &[(20, 30)], "none"),
        ];
        let error = count_by_read_to_isoform(&isoforms, &[]).unwrap_err();
        assert!(error.to_string().contains("duplicate isoform id"));
    }

    #[test]
    fn count_csv_writes_gene_and_escapes_csv_fields() {
        let path = std::env::temp_dir().join(format!(
            "trackcluster-count-csv-{}-{}.csv",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        let rows = vec![CountRecord {
            gene: "GENE,\"quoted\"".to_owned(),
            isoform_id: "iso,one".to_owned(),
            count: 1.25,
        }];

        write_counts_csv(&path, &rows).unwrap();
        let mut reader = csv::Reader::from_path(&path).unwrap();
        assert_eq!(
            reader.headers().unwrap().iter().collect::<Vec<_>>(),
            ["gene", "isoform_id", "count"]
        );
        let record = reader.records().next().unwrap().unwrap();
        assert_eq!(&record[0], "GENE,\"quoted\"");
        assert_eq!(&record[1], "iso,one");
        assert_eq!(&record[2], "1.25");
        std::fs::remove_file(path).unwrap();
    }

    #[test]
    fn builds_mapping_without_suppressing_read_reference_name_collisions() {
        let references = vec![make_tx("ref1", &[(0, 10)], "ref1")];
        let isoforms = vec![
            make_tx("iso1", &[(0, 10)], "r1,r2,|0"),
            make_tx("iso2", &[(0, 10)], "r2,ref1,|0"),
        ];

        let pairs = read_to_isoform_from_subreads(&isoforms, &references).unwrap();
        assert_eq!(
            pairs,
            vec![
                ("r1".to_owned(), "iso1".to_owned()),
                ("r2".to_owned(), "iso1".to_owned()),
                ("r2".to_owned(), "iso2".to_owned()),
                ("ref1".to_owned(), "iso2".to_owned()),
            ]
        );
    }

    #[test]
    fn unique_assignment_selects_closest_isoform() {
        let reads = vec![make_tx("r1", &[(100, 110), (200, 210)], "none")];
        let isoforms = vec![
            make_tx("long_ref", &[(50, 60), (100, 110), (200, 210)], "none"),
            make_tx("closest_novel", &[(100, 110), (200, 210)], "none"),
        ];
        let pairs = vec![
            ("r1".to_owned(), "long_ref".to_owned()),
            ("r1".to_owned(), "closest_novel".to_owned()),
        ];

        let unique = select_unique_best_read_to_isoform(&reads, &isoforms, &pairs).unwrap();
        assert_eq!(unique, vec![("r1".to_owned(), "closest_novel".to_owned())]);

        let counts = count_by_read_to_isoform(&isoforms, &unique).unwrap();
        let long_ref = counts
            .iter()
            .find(|record| record.isoform_id == "long_ref")
            .unwrap();
        let closest = counts
            .iter()
            .find(|record| record.isoform_id == "closest_novel")
            .unwrap();
        assert_eq!(long_ref.count, 0.0);
        assert_eq!(closest.count, 1.0);
    }

    #[test]
    fn unique_assignment_rejects_conflicting_alignments_for_one_molecule_id() {
        let reads = vec![
            make_tx("r1", &[(100, 110)], "none"),
            make_tx("r1", &[(100, 110), (200, 210)], "none"),
        ];
        let isoforms = vec![
            make_tx("short_isoform", &[(100, 110)], "none"),
            make_tx("long_isoform", &[(100, 110), (200, 210)], "none"),
        ];
        let pairs = vec![
            ("r1".to_owned(), "short_isoform".to_owned()),
            ("r1".to_owned(), "long_isoform".to_owned()),
        ];

        let error = select_unique_best_read_to_isoform(&reads, &isoforms, &pairs).unwrap_err();
        assert!(error.to_string().contains("conflicting alignments"));
        assert!(error.to_string().contains("one unambiguous structure"));
    }

    #[test]
    fn unique_assignment_expands_to_closer_catalog_isoform() {
        let reads = vec![make_tx("r1", &[(100, 110), (200, 210)], "none")];
        let isoforms = vec![
            make_tx("long_ref", &[(50, 60), (100, 110), (200, 210)], "none"),
            make_tx("closest_novel", &[(100, 110), (200, 210)], "none"),
        ];
        let pairs = vec![("r1".to_owned(), "long_ref".to_owned())];

        let unique = select_unique_best_read_to_isoform(&reads, &isoforms, &pairs).unwrap();
        assert_eq!(unique, vec![("r1".to_owned(), "closest_novel".to_owned())]);
    }

    #[test]
    fn unique_assignment_prefers_original_mapping_on_exact_catalog_tie() {
        let reads = vec![make_tx_with_gene(
            "read_b",
            &[(100, 110), (200, 210)],
            "none",
            "GENEA",
        )];
        let isoforms = vec![
            make_tx_with_gene(
                "a_lexical_first",
                &[(100, 110), (200, 210)],
                "none",
                "GENEA",
            ),
            make_tx_with_gene("read_b", &[(100, 110), (200, 210)], "none", "GENEA"),
        ];
        let pairs = vec![("read_b".to_owned(), "read_b".to_owned())];

        let unique = select_unique_best_read_to_isoform(&reads, &isoforms, &pairs).unwrap();
        assert_eq!(unique, vec![("read_b".to_owned(), "read_b".to_owned())]);
    }

    #[test]
    fn unique_assignment_uses_mapped_isoform_gene_when_read_has_no_gene() {
        let reads = vec![make_tx("r1", &[(100, 110), (200, 210)], "none")];
        let isoforms = vec![
            make_tx_with_gene(
                "mapped_long",
                &[(50, 60), (100, 110), (200, 210)],
                "none",
                "GENEA",
            ),
            make_tx_with_gene("z_closest", &[(100, 110), (200, 210)], "none", "GENEA"),
            make_tx_with_gene("a_decoy", &[(100, 110), (200, 210)], "none", "GENEB"),
        ];
        let pairs = vec![("r1".to_owned(), "mapped_long".to_owned())];

        let unique = select_unique_best_read_to_isoform(&reads, &isoforms, &pairs).unwrap();
        assert_eq!(unique, vec![("r1".to_owned(), "z_closest".to_owned())]);
    }

    #[test]
    fn unique_assignment_intersects_multi_gene_metadata_without_cross_gene_leakage() {
        let reads = vec![make_tx_with_gene(
            "multi_gene_read",
            &[(100, 110), (200, 210)],
            "none",
            "GENEA||GENEB",
        )];
        let isoforms = vec![
            make_tx_with_gene(
                "mapped_gene_a",
                &[(50, 60), (100, 110), (200, 210)],
                "none",
                "GENEA",
            ),
            make_tx_with_gene("closest_gene_b", &[(100, 110), (200, 210)], "none", "GENEB"),
            make_tx_with_gene(
                "cross_gene_decoy",
                &[(100, 110), (200, 210)],
                "none",
                "GENEC",
            ),
        ];
        let pairs = vec![("multi_gene_read".to_owned(), "mapped_gene_a".to_owned())];

        assert!(catalog_assignment_candidate(
            &reads[0],
            &isoforms[0],
            with_junction_offset(15)
        ));
        assert!(catalog_assignment_candidate(
            &reads[0],
            &isoforms[1],
            with_junction_offset(15)
        ));
        assert!(!catalog_assignment_candidate(
            &reads[0],
            &isoforms[2],
            with_junction_offset(15)
        ));

        let unique = select_unique_best_read_to_isoform(&reads, &isoforms, &pairs).unwrap();
        assert_eq!(
            unique,
            vec![("multi_gene_read".to_owned(), "closest_gene_b".to_owned())]
        );
    }

    #[test]
    fn unique_assignment_does_not_fallback_to_locus_when_read_gene_exists() {
        let reads = vec![make_tx_with_gene("r1", &[(100, 110)], "none", "GENEA")];
        let isoforms = vec![
            make_tx_with_gene("mapped_far", &[(1000, 1010)], "none", "GENEA"),
            make_tx_with_gene("wrong_gene_overlap", &[(100, 110)], "none", "GENEB"),
        ];
        let pairs = vec![("r1".to_owned(), "mapped_far".to_owned())];

        let unique = select_unique_best_read_to_isoform(&reads, &isoforms, &pairs).unwrap();
        assert!(unique.is_empty());
    }

    #[test]
    fn unique_assignment_prefers_minus_strand_three_prime_early_stop_isoform() {
        let reads = vec![make_tx_strand_with_gene(
            "r_early_stop",
            Strand::Minus,
            &[(160, 200), (300, 350), (400, 500)],
            "none",
            "GENEA",
        )];
        let isoforms = vec![
            make_tx_strand_with_gene(
                "long_ref",
                Strand::Minus,
                &[(100, 200), (300, 350), (400, 500)],
                "none",
                "GENEA",
            ),
            make_tx_strand_with_gene(
                "early_stop",
                Strand::Minus,
                &[(160, 200), (300, 350), (400, 500)],
                "none",
                "GENEA",
            ),
        ];
        let pairs = vec![("r_early_stop".to_owned(), "long_ref".to_owned())];

        let unique = select_unique_best_read_to_isoform(&reads, &isoforms, &pairs).unwrap();
        assert_eq!(
            unique,
            vec![("r_early_stop".to_owned(), "early_stop".to_owned())]
        );
    }

    #[test]
    fn unique_assignment_drops_junctionless_internal_retained_exon_read() {
        let reads = vec![make_tx_with_gene(
            "r_internal",
            &[(140, 160)],
            "none",
            "GENEA",
        )];
        let isoforms = vec![
            make_tx_with_gene(
                "retained",
                &[(100, 110), (120, 200), (300, 310)],
                "none",
                "GENEA",
            ),
            make_tx_with_gene(
                "spliced",
                &[(100, 110), (120, 130), (180, 200), (300, 310)],
                "none",
                "GENEA",
            ),
        ];
        let pairs = vec![("r_internal".to_owned(), "retained".to_owned())];

        let unique = select_unique_best_read_to_isoform(&reads, &isoforms, &pairs).unwrap();
        assert!(unique.is_empty());
    }

    #[test]
    fn unique_assignment_keeps_junctionless_terminal_exon_read() {
        let reads = vec![make_tx_with_gene(
            "r_terminal",
            &[(302, 308)],
            "none",
            "GENEA",
        )];
        let isoforms = vec![make_tx_with_gene(
            "retained",
            &[(100, 110), (120, 200), (300, 310)],
            "none",
            "GENEA",
        )];
        let pairs = vec![("r_terminal".to_owned(), "retained".to_owned())];

        let unique = select_unique_best_read_to_isoform(&reads, &isoforms, &pairs).unwrap();
        assert_eq!(
            unique,
            vec![("r_terminal".to_owned(), "retained".to_owned())]
        );
    }

    #[test]
    fn unique_assignment_keeps_minus_strand_junctionless_three_prime_read() {
        let reads = vec![make_tx_strand_with_gene(
            "r_minus_terminal",
            Strand::Minus,
            &[(102, 108)],
            "none",
            "GENEA",
        )];
        let isoforms = vec![make_tx_strand_with_gene(
            "minus_isoform",
            Strand::Minus,
            &[(100, 110), (200, 210)],
            "none",
            "GENEA",
        )];
        let pairs = vec![("r_minus_terminal".to_owned(), "minus_isoform".to_owned())];

        let unique = select_unique_best_read_to_isoform(&reads, &isoforms, &pairs).unwrap();
        assert_eq!(
            unique,
            vec![("r_minus_terminal".to_owned(), "minus_isoform".to_owned())]
        );
    }

    #[test]
    fn a_read_that_never_reaches_a_retained_intron_is_shared_by_both_forms() {
        // `r_suffix` lies wholly past the intron (130, 180) that `Novel_retained`
        // retains. It shows neither form of that intron, so it is shared, not given to
        // the isoform that splices it.
        let reads = vec![make_tx_with_gene(
            "r_suffix",
            &[(300, 310), (400, 410)],
            "none",
            "GENEA",
        )];
        let isoforms = vec![
            make_tx_with_gene(
                "Novel_retained",
                &[(100, 200), (300, 310), (400, 410)],
                "none",
                "GENEA",
            ),
            make_tx_with_gene(
                "Ref_spliced",
                &[(100, 130), (180, 200), (300, 310), (400, 410)],
                "none",
                "GENEA",
            ),
        ];
        let selection = select(&reads, &isoforms, &[("r_suffix", "Novel_retained")], 0);

        assert_eq!(selection.read_to_isoform.len(), 1);
        assert_eq!(selection.shared_reads.len(), 1);
        assert_eq!(selection.shared_reads[0].read_id, "r_suffix");
        assert_eq!(selection.shared_reads[0].isoforms_fit, 2);
    }

    #[test]
    fn an_isoform_without_a_retained_intron_takes_no_reads_far_from_the_intron() {
        // Each of the first two isoforms retains an intron: `retains_first` the first
        // intron of `splices_first`, and `splices_first` the second intron of
        // `retains_first`. `starts_later` retains none and splices the second intron.
        // `tail` reads lie in the last exon, far from both introns, and fit all three.
        // Adding `starts_later` must not take them from `splices_first`, which a
        // gene-wide rule would do because `starts_later` splices what it retains.
        let isoforms = [
            make_tx_with_gene(
                "retains_first",
                &[(100, 400), (500, 600), (700, 800)],
                "none",
                GENE,
            ),
            make_tx_with_gene(
                "splices_first",
                &[(100, 200), (300, 600), (700, 800)],
                "none",
                GENE,
            ),
            make_tx_with_gene(
                "starts_later",
                &[(300, 400), (500, 600), (700, 800)],
                "none",
                GENE,
            ),
        ];
        let reads = [
            read("tail_a", Strand::Plus, &[(720, 800)]),
            read("tail_b", Strand::Plus, &[(740, 800)]),
        ];
        let clustered = [("tail_a", "retains_first"), ("tail_b", "retains_first")];

        let without = select(&reads, &isoforms[..2], &clustered, 0);
        let with = select(&reads, &isoforms, &clustered, 0);
        for read in &without.shared_reads {
            assert_eq!(read.isoforms_fit, 2, "{}", read.read_id);
        }
        for read in &with.shared_reads {
            assert_eq!(read.isoforms_fit, 3, "{}", read.read_id);
        }
        assert_eq!(without.shared_reads.len(), 2);
        assert_eq!(with.shared_reads.len(), 2);
    }

    #[test]
    fn unique_assignment_prefers_retained_isoform_when_read_spans_retained_boundary() {
        let reads = vec![make_tx_with_gene(
            "r_retained",
            &[(120, 200), (300, 310)],
            "none",
            "GENEA",
        )];
        let isoforms = vec![
            make_tx_with_gene("Novel_retained", &[(100, 200), (300, 310)], "none", "GENEA"),
            make_tx_with_gene(
                "Ref_spliced",
                &[(100, 130), (180, 200), (300, 310)],
                "none",
                "GENEA",
            ),
        ];
        let pairs = vec![
            ("r_retained".to_owned(), "Novel_retained".to_owned()),
            ("r_retained".to_owned(), "Ref_spliced".to_owned()),
        ];

        let unique = select_unique_best_read_to_isoform(&reads, &isoforms, &pairs).unwrap();
        assert_eq!(
            unique,
            vec![("r_retained".to_owned(), "Novel_retained".to_owned())]
        );
    }

    #[test]
    fn retained_introns_are_partitioned_by_gene_chromosome_and_strand() {
        let retained = make_tx_in_domain(
            "retained_a",
            "chr1",
            Strand::Plus,
            &[(100, 200), (300, 310)],
            "none",
            Some("GENEA"),
        );
        let cross_domain_suppliers = vec![
            make_tx_in_domain(
                "chr2_supplier",
                "chr2",
                Strand::Plus,
                &[(100, 130), (180, 200)],
                "none",
                Some("GENEA"),
            ),
            make_tx_in_domain(
                "minus_supplier",
                "chr1",
                Strand::Minus,
                &[(100, 130), (180, 200)],
                "none",
                Some("GENEA"),
            ),
            make_tx_in_domain(
                "gene_b_supplier",
                "chr1",
                Strand::Plus,
                &[(100, 130), (180, 200)],
                "none",
                Some("GENEB"),
            ),
        ];

        let mut cross_domain_catalog = vec![retained.clone()];
        cross_domain_catalog.extend(cross_domain_suppliers);
        let regions = retained_regions_by_isoform(&cross_domain_catalog);
        assert!(regions[0].is_empty());

        cross_domain_catalog.push(make_tx_in_domain(
            "same_domain_supplier",
            "chr1",
            Strand::Plus,
            &[(100, 130), (180, 200)],
            "none",
            Some("GENEA"),
        ));
        let regions = retained_regions_by_isoform(&cross_domain_catalog);
        assert_eq!(
            regions[0],
            vec![Interval::new(Coord::new(130), Coord::new(180)).unwrap()]
        );
    }

    #[test]
    fn unannotated_retained_introns_do_not_cross_chromosomes_or_strands() {
        let retained = make_tx_in_domain(
            "unannotated_retained",
            "chr1",
            Strand::Plus,
            &[(100, 200)],
            "none",
            None,
        );
        let mut catalog = vec![
            retained,
            make_tx_in_domain(
                "unannotated_chr2",
                "chr2",
                Strand::Plus,
                &[(100, 130), (180, 200)],
                "none",
                None,
            ),
            make_tx_in_domain(
                "unannotated_minus",
                "chr1",
                Strand::Minus,
                &[(100, 130), (180, 200)],
                "none",
                None,
            ),
        ];
        assert!(retained_regions_by_isoform(&catalog)[0].is_empty());

        catalog.push(make_tx_in_domain(
            "unannotated_same_domain",
            "chr1",
            Strand::Plus,
            &[(100, 130), (180, 200)],
            "none",
            None,
        ));
        assert_eq!(
            retained_regions_by_isoform(&catalog)[0],
            vec![Interval::new(Coord::new(130), Coord::new(180)).unwrap()]
        );
    }

    #[test]
    fn unrelated_chromosome_isoform_cannot_change_unique_assignment() {
        let read = make_tx_in_domain(
            "r_suffix",
            "chr1",
            Strand::Plus,
            &[(300, 310), (400, 410)],
            "none",
            Some("GENEA"),
        );
        let isoform_a = make_tx_in_domain(
            "isoform_a",
            "chr1",
            Strand::Plus,
            &[(100, 200), (300, 310), (400, 410)],
            "none",
            Some("GENEA"),
        );
        let pairs = vec![("r_suffix".to_owned(), "isoform_a".to_owned())];
        let expected = vec![("r_suffix".to_owned(), "isoform_a".to_owned())];

        let base = select_unique_best_read_to_isoform(
            std::slice::from_ref(&read),
            std::slice::from_ref(&isoform_a),
            &pairs,
        )
        .unwrap();
        assert_eq!(base, expected);

        let unrelated = make_tx_in_domain(
            "isoform_b",
            "chr2",
            Strand::Plus,
            &[(100, 130), (180, 200)],
            "none",
            Some("GENEB"),
        );
        let expanded =
            select_unique_best_read_to_isoform(&[read], &[isoform_a, unrelated], &pairs).unwrap();
        assert_eq!(expanded, expected);
    }

    #[test]
    fn unique_assignment_rejects_duplicate_isoform_ids() {
        let isoforms = vec![
            make_tx_with_gene("duplicate", &[(100, 110)], "none", "GENEA"),
            make_tx_with_gene("duplicate", &[(200, 210)], "none", "GENEB"),
        ];

        let error = select_unique_best_read_to_isoform(&[], &isoforms, &[]).unwrap_err();
        assert!(error
            .to_string()
            .contains("duplicate isoform id \"duplicate\""));
        assert!(error.to_string().contains("indices 0 and 1"));
    }

    #[test]
    fn retained_assignment_requires_support_for_every_reached_region() {
        let retained_regions = vec![
            Interval::new(Coord::new(130), Coord::new(180)).unwrap(),
            Interval::new(Coord::new(230), Coord::new(280)).unwrap(),
        ];
        let supports_first_but_splices_second = make_tx(
            "splices_second",
            &[(100, 220), (240, 260), (290, 310)],
            "none",
        );
        assert!(!retained_regions_supported_by_read(
            &supports_first_but_splices_second,
            &retained_regions
        ));

        let reaches_only_supported_first = make_tx("first_only", &[(100, 220)], "none");
        assert!(retained_regions_supported_by_read(
            &reaches_only_supported_first,
            &retained_regions
        ));

        let reaches_neither = make_tx("suffix", &[(300, 310)], "none");
        assert!(!retained_regions_supported_by_read(
            &reaches_neither,
            &retained_regions
        ));
    }

    #[test]
    fn one_isoform_intron_cannot_satisfy_two_read_introns() {
        let read = make_tx(
            "two_read_introns",
            &[(90, 100), (110, 115), (125, 135)],
            "none",
        );
        let isoform = make_tx("one_isoform_intron", &[(90, 107), (117, 135)], "none");

        assert_eq!(
            ordered_one_to_one_intron_matches(&read.introns(), &isoform.introns(), 15).len(),
            1
        );
        assert!(!catalog_assignment_candidate(
            &read,
            &isoform,
            with_junction_offset(15)
        ));
    }

    #[test]
    fn one_read_intron_cannot_satisfy_two_isoform_introns() {
        let read = make_tx("one_read_intron", &[(90, 107), (117, 135)], "none");
        let isoform = make_tx(
            "two_isoform_introns",
            &[(90, 100), (110, 115), (125, 135)],
            "none",
        );

        assert_eq!(
            ordered_one_to_one_intron_matches(&read.introns(), &isoform.introns(), 15).len(),
            1
        );
        assert!(!catalog_assignment_candidate(
            &read,
            &isoform,
            with_junction_offset(15)
        ));
    }

    #[test]
    fn ordered_intron_matching_is_strand_independent() {
        for strand in [Strand::Plus, Strand::Minus] {
            let read = make_tx_in_domain(
                "read",
                "chr1",
                strand,
                &[(90, 100), (110, 120), (130, 140)],
                "none",
                Some("GENEA"),
            );
            let isoform = make_tx_in_domain(
                "isoform",
                "chr1",
                strand,
                &[(90, 102), (112, 122), (132, 140)],
                "none",
                Some("GENEA"),
            );

            assert_eq!(
                ordered_one_to_one_intron_matches(&read.introns(), &isoform.introns(), 2),
                vec![(0, 0), (1, 1)]
            );
            assert!(catalog_assignment_candidate(
                &read,
                &isoform,
                with_junction_offset(2)
            ));
        }
    }

    #[test]
    fn ordered_intron_matching_resolves_near_ties_by_total_delta() {
        let read_introns = vec![
            Interval::new(Coord::new(100), Coord::new(110)).unwrap(),
            Interval::new(Coord::new(112), Coord::new(122)).unwrap(),
        ];
        let exact_tie = vec![Interval::new(Coord::new(106), Coord::new(116)).unwrap()];
        assert_eq!(
            ordered_one_to_one_intron_matches(&read_introns, &exact_tie, 15),
            vec![(0, 0)]
        );

        let closer_to_second = vec![Interval::new(Coord::new(108), Coord::new(118)).unwrap()];
        assert_eq!(
            ordered_one_to_one_intron_matches(&read_introns, &closer_to_second, 15),
            vec![(1, 0)]
        );
    }

    #[test]
    fn ordered_intron_matching_does_not_collapse_repeated_microfeatures() {
        let read_introns = vec![
            Interval::new(Coord::new(100), Coord::new(105)).unwrap(),
            Interval::new(Coord::new(107), Coord::new(112)).unwrap(),
        ];
        let isoform_introns = vec![
            Interval::new(Coord::new(102), Coord::new(107)).unwrap(),
            Interval::new(Coord::new(109), Coord::new(114)).unwrap(),
        ];

        assert_eq!(
            ordered_one_to_one_intron_matches(&read_introns, &isoform_introns, 10),
            vec![(0, 0), (1, 1)]
        );
    }

    #[test]
    fn unique_assignment_junction_tolerance_is_configurable() {
        let reads = vec![make_tx_with_gene(
            "r1",
            &[(90, 100), (110, 130)],
            "none",
            "GENEA",
        )];
        let isoforms = vec![make_tx_with_gene(
            "iso1",
            &[(90, 108), (118, 130)],
            "none",
            "GENEA",
        )];
        let pairs = vec![("r1".to_owned(), "iso1".to_owned())];

        let strict = select_unique_best_read_to_isoform_with_options(
            &reads,
            &isoforms,
            &pairs,
            UniqueAssignmentOptions {
                junction_offset: 7,
                ..UniqueAssignmentOptions::default()
            },
        )
        .unwrap();
        assert!(strict.is_empty());

        let tolerant = select_unique_best_read_to_isoform_with_options(
            &reads,
            &isoforms,
            &pairs,
            UniqueAssignmentOptions {
                junction_offset: 8,
                ..UniqueAssignmentOptions::default()
            },
        )
        .unwrap();
        assert_eq!(tolerant, pairs);
        assert_eq!(
            UniqueAssignmentOptions::default().junction_offset,
            DEFAULT_UNIQUE_ASSIGNMENT_JUNCTION_OFFSET
        );
        assert!(unique_assignment_provenance_tsv(UniqueAssignmentOptions {
            junction_offset: 8,
            ..UniqueAssignmentOptions::default()
        })
        .contains("unique_assignment_junction_offset\t8\n"));
    }

    #[test]
    fn unique_assignment_does_not_create_catalog_only_reads() {
        let reads = vec![make_tx("r1", &[(100, 110), (200, 210)], "none")];
        let isoforms = vec![make_tx("closest_novel", &[(100, 110), (200, 210)], "none")];
        let pairs = Vec::new();

        let unique = select_unique_best_read_to_isoform(&reads, &isoforms, &pairs).unwrap();
        assert!(unique.is_empty());
    }

    const GENE: &str = "GENEA";

    /// The three-exon isoform most tests below cluster their reads with.
    fn spliced(name: &str, strand: Strand) -> Transcript {
        make_tx_strand_with_gene(
            name,
            strand,
            &[(100, 200), (300, 400), (500, 600)],
            "none",
            GENE,
        )
    }

    fn read(name: &str, strand: Strand, exons: &[(u32, u32)]) -> Transcript {
        make_tx_strand_with_gene(name, strand, exons, "none", GENE)
    }

    fn select(
        reads: &[Transcript],
        isoforms: &[Transcript],
        clustered: &[(&str, &str)],
        junction_offset: u32,
    ) -> UniqueSelection {
        let pairs = clustered
            .iter()
            .map(|(read, isoform)| ((*read).to_owned(), (*isoform).to_owned()))
            .collect::<Vec<_>>();
        select_unique_assignments(
            reads,
            isoforms,
            &pairs,
            UniqueAssignmentOptions {
                junction_offset,
                ..UniqueAssignmentOptions::default()
            },
        )
        .unwrap()
    }

    fn assigned(selection: &UniqueSelection) -> Vec<(&str, &str)> {
        selection
            .read_to_isoform
            .iter()
            .map(|(read, isoform)| (read.as_str(), isoform.as_str()))
            .collect()
    }

    fn unplaced(selection: &UniqueSelection) -> Vec<(&str, &str, UnplacedReason)> {
        selection
            .unplaced_reads
            .iter()
            .map(|read| (read.read_id.as_str(), read.gene.as_str(), read.reason))
            .collect()
    }

    #[test]
    fn a_read_end_a_few_bases_inside_an_intron_is_still_counted() {
        for strand in [Strand::Plus, Strand::Minus] {
            let isoforms = [spliced("iso", strand)];
            // The 5' exon reaches 3 bases into the neighbouring intron.
            let exons: &[(u32, u32)] = match strand {
                Strand::Minus => &[(100, 200), (300, 403)],
                _ => &[(297, 400), (500, 600)],
            };
            let reads = [read("bleed", strand, exons)];

            let selection = select(&reads, &isoforms, &[("bleed", "iso")], 15);
            assert_eq!(assigned(&selection), [("bleed", "iso")], "{strand:?}");
            assert!(selection.unplaced_reads.is_empty());

            // Exact matching keeps the old strict rule, but the read is now reported.
            let strict = select(&reads, &isoforms, &[("bleed", "iso")], 0);
            assert!(strict.read_to_isoform.is_empty());
            assert_eq!(
                unplaced(&strict),
                [("bleed", GENE, UnplacedReason::StartsInIntron)],
                "{strand:?}"
            );
        }
    }

    #[test]
    fn the_overhang_tolerance_is_the_junction_offset() {
        let isoforms = [spliced("iso", Strand::Plus)];
        let reads = [
            read("at_limit", Strand::Plus, &[(285, 400), (500, 600)]),
            read("beyond", Strand::Plus, &[(284, 400), (500, 600)]),
        ];
        let selection = select(
            &reads,
            &isoforms,
            &[("at_limit", "iso"), ("beyond", "iso")],
            15,
        );
        assert_eq!(assigned(&selection), [("at_limit", "iso")]);
        assert_eq!(
            unplaced(&selection),
            [("beyond", GENE, UnplacedReason::StartsInIntron)]
        );
    }

    #[test]
    fn a_read_starting_deep_in_an_intron_is_reported_instead_of_vanishing() {
        let plus = [spliced("iso", Strand::Plus)];
        let deep = [read("deep", Strand::Plus, &[(240, 400), (500, 600)])];
        let selection = select(&deep, &plus, &[("deep", "iso")], 15);
        assert!(selection.read_to_isoform.is_empty());
        assert_eq!(
            unplaced(&selection),
            [("deep", GENE, UnplacedReason::StartsInIntron)]
        );

        // On the minus strand the 5' exon is the last one in genomic order.
        let minus = [spliced("iso", Strand::Minus)];
        let deep = [read("deep", Strand::Minus, &[(100, 200), (300, 460)])];
        assert_eq!(
            unplaced(&select(&deep, &minus, &[("deep", "iso")], 15)),
            [("deep", GENE, UnplacedReason::StartsInIntron)]
        );
        // The same geometry at a 3' end is not an alternative start.
        let three_prime = [read("early_end", Strand::Minus, &[(240, 400), (500, 600)])];
        assert_eq!(
            unplaced(&select(&three_prime, &minus, &[("early_end", "iso")], 15)),
            [("early_end", GENE, UnplacedReason::ExonInIntron)]
        );
    }

    #[test]
    fn an_exact_fit_beats_an_isoform_the_read_only_overhangs() {
        // `variant` splices 10 bases later than `main`, and its ends are nearer to the
        // read. The read starts inside the `main` exon, 6 bases before the `variant` one.
        // Its only splice site is in both isoforms, so the overhang decides.
        let isoforms = [
            spliced("main", Strand::Plus),
            make_tx_with_gene(
                "variant",
                &[(150, 200), (310, 400), (500, 600)],
                "none",
                GENE,
            ),
        ];
        let reads = [read(
            "inside_main_exon",
            Strand::Plus,
            &[(304, 400), (500, 600)],
        )];
        for clustered in [
            &[
                ("inside_main_exon", "main"),
                ("inside_main_exon", "variant"),
            ][..],
            &[("inside_main_exon", "variant")][..],
        ] {
            let selection = select(&reads, &isoforms, clustered, 15);
            assert_eq!(assigned(&selection), [("inside_main_exon", "main")]);
        }

        // With no exact fit, the smaller overhang wins: 2 bases into `main`'s intron
        // against 12 into `variant`'s.
        let reads = [read("bleed", Strand::Plus, &[(298, 400), (500, 600)])];
        let selection = select(&reads, &isoforms, &[("bleed", "variant")], 15);
        assert_eq!(assigned(&selection), [("bleed", "main")]);
    }

    /// `main` and an isoform that has no intron where the reads below end. Its other
    /// intron differs from `main`'s by 12 bases at one splice site.
    fn main_and_fragment(strand: Strand) -> [Transcript; 2] {
        let fragment: &[(u32, u32)] = match strand {
            Strand::Minus => &[(100, 188), (300, 410)],
            _ => &[(290, 400), (512, 600)],
        };
        [spliced("main", strand), read("fragment", strand, fragment)]
    }

    #[test]
    fn splice_sites_count_for_more_than_a_short_overhang() {
        for strand in [Strand::Plus, Strand::Minus] {
            let isoforms = main_and_fragment(strand);
            // The read carries `main`'s intron exactly, and its 5' end lies one base
            // inside `main`'s other intron. It fits `fragment` without any overhang, but
            // 12 bases from `fragment`'s splice site.
            let exons: &[(u32, u32)] = match strand {
                Strand::Minus => &[(100, 200), (300, 401)],
                _ => &[(299, 400), (500, 600)],
            };
            let reads = [read("one_base", strand, exons)];
            for clustered in [
                &[("one_base", "main"), ("one_base", "fragment")][..],
                &[("one_base", "fragment")][..],
                &[("one_base", "main")][..],
            ] {
                let selection = select(&reads, &isoforms, clustered, 15);
                assert_eq!(
                    assigned(&selection),
                    [("one_base", "main")],
                    "{strand:?} {clustered:?}"
                );
                assert!(selection.shared_reads.is_empty(), "{strand:?}");
            }
        }
    }

    #[test]
    fn a_read_stays_with_the_isoform_whose_splice_site_it_carries() {
        for strand in [Strand::Plus, Strand::Minus] {
            let isoforms = main_and_fragment(strand);
            // The same read end, with `fragment`'s own splice site.
            let exons: &[(u32, u32)] = match strand {
                Strand::Minus => &[(100, 188), (300, 401)],
                _ => &[(299, 400), (512, 600)],
            };
            let reads = [read("own_site", strand, exons)];
            let selection = select(&reads, &isoforms, &[("own_site", "main")], 15);
            assert_eq!(
                assigned(&selection),
                [("own_site", "fragment")],
                "{strand:?}"
            );
            assert!(selection.shared_reads.is_empty(), "{strand:?}");
        }
    }

    #[test]
    fn the_overhang_decides_when_the_splice_sites_are_equally_near() {
        for strand in [Strand::Plus, Strand::Minus] {
            let isoforms = main_and_fragment(strand);
            // The read's splice site is 6 bases from `main`'s and 6 from `fragment`'s, so
            // its splice sites favour neither. It fits `fragment` exactly and overhangs
            // an intron of `main` by one base.
            let exons: &[(u32, u32)] = match strand {
                Strand::Minus => &[(100, 194), (300, 401)],
                _ => &[(299, 400), (506, 600)],
            };
            let reads = [read("halfway", strand, exons)];
            let selection = select(&reads, &isoforms, &[("halfway", "main")], 15);
            assert_eq!(
                assigned(&selection),
                [("halfway", "fragment")],
                "{strand:?}"
            );
            assert!(selection.shared_reads.is_empty(), "{strand:?}");
        }
    }

    #[test]
    fn a_read_that_fits_an_isoform_exactly_keeps_its_candidates() {
        // The tolerance decides only reads that fit nothing exactly. This read fits the
        // intron-retaining isoform exactly and, as before, crossing the intron boundary
        // counts as showing the retention, so the spliced isoform does not take it.
        let isoforms = [
            spliced("spliced", Strand::Plus),
            make_tx_with_gene("retained", &[(100, 400), (500, 600)], "none", GENE),
        ];
        let reads = [read("bleed", Strand::Plus, &[(298, 400), (500, 600)])];
        let selection = select(
            &reads,
            &isoforms,
            &[("bleed", "spliced"), ("bleed", "retained")],
            15,
        );
        assert_eq!(assigned(&selection), [("bleed", "retained")]);
    }

    #[test]
    fn unshown_retention_is_allowed_when_no_other_isoform_fits() {
        let isoforms = [
            make_tx_with_gene("unspliced", &[(100, 1000)], "none", GENE),
            make_tx_with_gene("spliced", &[(100, 400), (600, 1000)], "none", GENE),
        ];
        // `intronic` lies inside the intron that `unspliced` retains. It crosses neither
        // intron boundary, so it does not show the retention, and it cannot come from
        // `spliced`. `terminal` fits the last exon of both isoforms and never reaches
        // the intron, so it shows neither form and is shared.
        let reads = [
            read("intronic", Strand::Plus, &[(450, 550)]),
            read("terminal", Strand::Plus, &[(700, 1000)]),
        ];
        let selection = select(
            &reads,
            &isoforms,
            &[("intronic", "unspliced"), ("terminal", "unspliced")],
            15,
        );
        assert_eq!(assigned(&selection)[0], ("intronic", "unspliced"));
        assert_eq!(selection.read_to_isoform.len(), 2);
        assert_eq!(selection.shared_reads.len(), 1);
        assert_eq!(selection.shared_reads[0].read_id, "terminal");
        assert_eq!(selection.shared_reads[0].isoforms_fit, 2);
        assert!(selection.unplaced_reads.is_empty());
    }

    #[test]
    fn unplaced_reads_name_their_mildest_conflict() {
        let isoforms = [
            spliced("iso", Strand::Plus),
            make_tx_with_gene(
                "other_chain",
                &[(100, 200), (350, 400), (500, 600)],
                "none",
                GENE,
            ),
        ];
        let reads = [
            read("retains", Strand::Plus, &[(100, 400), (500, 600)]),
            read(
                "shifted",
                Strand::Plus,
                &[(100, 200), (320, 400), (500, 600)],
            ),
            read("deep", Strand::Plus, &[(240, 400), (500, 600)]),
            read("fits", Strand::Plus, &[(350, 400), (500, 600)]),
        ];
        let selection = select(
            &reads,
            &isoforms,
            &[
                ("retains", "iso"),
                ("shifted", "iso"),
                // `deep` starts in the intron of `iso` and, 110 bases in, far inside the
                // longer intron of `other_chain`; either way it starts in an intron.
                ("deep", "other_chain"),
                ("deep", "iso"),
                ("fits", "iso"),
            ],
            15,
        );
        assert_eq!(assigned(&selection), [("fits", "iso")]);
        assert_eq!(
            unplaced(&selection),
            [
                ("deep", GENE, UnplacedReason::StartsInIntron),
                ("retains", GENE, UnplacedReason::RetainsIntron),
                ("shifted", GENE, UnplacedReason::JunctionMismatch),
            ]
        );
    }

    #[test]
    fn placement_conflicts_are_classified_by_geometry() {
        let iso = spliced("iso", Strand::Plus);
        let conflict =
            |exons: &[(u32, u32)]| placement_conflict(&read("r", Strand::Plus, exons), &iso, 15);

        assert_eq!(conflict(&[(100, 200), (300, 400), (500, 600)]), None);
        assert_eq!(conflict(&[(350, 400), (500, 600)]), None);
        assert_eq!(conflict(&[(520, 590)]), None, "single exon in the 3' exon");
        assert_eq!(
            conflict(&[(120, 190)]),
            Some(UnplacedReason::NotInTerminalExon)
        );
        assert_eq!(conflict(&[(150, 250)]), Some(UnplacedReason::ExonInIntron));
        assert_eq!(
            conflict(&[(250, 350)]),
            Some(UnplacedReason::StartsInIntron)
        );
        assert_eq!(conflict(&[(150, 350)]), Some(UnplacedReason::RetainsIntron));
        // An internal exon boundary is a splice junction, judged by the junction offset.
        assert_eq!(conflict(&[(100, 200), (300, 400), (497, 600)]), None);
        assert_eq!(
            conflict(&[(100, 200), (300, 400), (480, 600)]),
            Some(UnplacedReason::JunctionMismatch)
        );
        // The 3' end running 3 bases into the next intron is tolerated like the 5' end.
        assert_eq!(conflict(&[(100, 200), (300, 403)]), None);
        assert_eq!(
            conflict(&[(100, 200), (300, 430)]),
            Some(UnplacedReason::ExonInIntron)
        );
        // A different locus.
        let elsewhere = make_tx_in_domain(
            "r",
            "chr2",
            Strand::Plus,
            &[(350, 400), (500, 600)],
            "none",
            Some(GENE),
        );
        assert_eq!(
            placement_conflict(&elsewhere, &iso, 15),
            Some(UnplacedReason::NoExonOverlap)
        );
    }

    /// `exons` mirrored about 10,000, for the same transcript on the minus strand.
    fn on_strand(strand: Strand, exons: &[(u32, u32)]) -> Vec<(u32, u32)> {
        let mut exons = exons.to_vec();
        if strand == Strand::Minus {
            exons = exons
                .iter()
                .map(|&(s, e)| (10_000 - e, 10_000 - s))
                .collect();
            exons.sort_unstable();
        }
        exons
    }

    #[test]
    fn a_read_without_introns_goes_to_the_isoform_whose_end_it_does_not_run_past() {
        for strand in [Strand::Plus, Strand::Minus] {
            let tx =
                |name: &str, exons: &[(u32, u32)]| read(name, strand, &on_strand(strand, exons));
            // Two isoforms without introns. The read runs 300 bases past the 3' end of
            // the short one, six times the reach, so it is a read of the long one. It
            // used to be counted with the short one, whose 3' end is nearer.
            let isoforms = [tx("short", &[(1000, 2000)]), tx("long", &[(1000, 3000)])];
            let reads = [tx("past", &[(1200, 2300)]), tx("within", &[(1200, 2040)])];
            let selection = select(
                &reads,
                &isoforms,
                &[("past", "long"), ("within", "long")],
                15,
            );
            assert_eq!(
                assigned(&selection),
                [("past", "long"), ("within", "short")],
                "{strand:?}"
            );

            // With no other isoform to go to, the read stays with the one it has.
            let selection = select(&reads[..1], &isoforms[..1], &[("past", "short")], 15);
            assert_eq!(assigned(&selection), [("past", "short")], "{strand:?}");
            assert!(selection.unplaced_reads.is_empty(), "{strand:?}");
        }
    }

    #[test]
    fn a_read_written_as_abutting_blocks_is_judged_by_its_whole_span() {
        for strand in [Strand::Plus, Strand::Minus] {
            let tx = |exons: &[(u32, u32)]| read("t", strand, &on_strand(strand, exons));
            let iso = tx(&[(100, 200), (1000, 2000)]);
            let conflict = |exons: &[(u32, u32)]| placement_conflict(&tx(exons), &iso, 15);

            // 900 bases past the 3' end, in one block or in two. Only the first block
            // used to be looked at, and the read in two blocks was counted.
            assert_eq!(
                conflict(&[(1200, 2900)]),
                Some(UnplacedReason::NotInTerminalExon),
                "{strand:?}"
            );
            assert_eq!(
                conflict(&[(1200, 1500), (1500, 2900)]),
                Some(UnplacedReason::NotInTerminalExon),
                "{strand:?}"
            );
            // Through the last intron.
            assert_eq!(
                conflict(&[(150, 600), (600, 1500)]),
                Some(UnplacedReason::RetainsIntron),
                "{strand:?}"
            );
            assert_eq!(conflict(&[(1200, 1500), (1500, 1900)]), None, "{strand:?}");

            // The last exon of an isoform written as two blocks is one exon.
            let split = tx(&[(100, 200), (1000, 1500), (1500, 2000)]);
            for exons in [[(1100, 1400)], [(1600, 1900)], [(1400, 1600)]] {
                assert_eq!(
                    placement_conflict(&tx(&exons), &split, 15),
                    None,
                    "{strand:?} {exons:?}"
                );
            }
        }
    }

    #[test]
    fn only_a_short_overhang_at_a_read_end_is_ignored() {
        let intron = Interval::new(Coord::new(200), Coord::new(300)).unwrap();
        let bases = |exons: &[(u32, u32)], exon_idx: usize| {
            read_exon_bases_in_intron(&read("r", Strand::Plus, exons), exon_idx, intron, 15)
        };
        assert_eq!(bases(&[(285, 400)], 0), 0, "read start, at the tolerance");
        assert_eq!(bases(&[(284, 400)], 0), 16, "read start, beyond it");
        assert_eq!(bases(&[(100, 215)], 0), 0, "read end");
        assert_eq!(
            bases(&[(100, 150), (290, 400)], 1),
            10,
            "not the first exon"
        );
        assert_eq!(bases(&[(100, 210), (400, 500)], 0), 10, "not the last exon");
        assert_eq!(bases(&[(240, 250)], 0), 10, "exon inside the intron");
        let tiny = Interval::new(Coord::new(200), Coord::new(210)).unwrap();
        assert_eq!(
            read_exon_bases_in_intron(&read("r", Strand::Plus, &[(100, 400)]), 0, tiny, 15),
            10,
            "a whole intron inside the exon is retention, not an overhang"
        );
    }

    #[test]
    fn the_unassigned_report_lists_each_read_with_its_reason() {
        let unplaced_reads = vec![
            UnplacedRead {
                read_id: "S1::read_a".to_owned(),
                gene: "GENEA".to_owned(),
                reason: UnplacedReason::StartsInIntron,
            },
            UnplacedRead {
                read_id: "S1::read_b".to_owned(),
                gene: "none".to_owned(),
                reason: UnplacedReason::RetainsIntron,
            },
            UnplacedRead {
                read_id: "S2::read_c".to_owned(),
                gene: "GENEA".to_owned(),
                reason: UnplacedReason::StartsInIntron,
            },
        ];
        let mut report = Vec::new();
        write_unplaced_reads_tsv_to_writer(&mut report, &unplaced_reads).unwrap();
        assert_eq!(
            String::from_utf8(report).unwrap(),
            "read_id\tgene\treason\nS1::read_a\tGENEA\tstarts_in_intron\nS1::read_b\tnone\tretains_intron\nS2::read_c\tGENEA\tstarts_in_intron\n"
        );
        assert_eq!(
            unplaced_reads_summary(&unplaced_reads).unwrap(),
            "3 clustered read(s) fit no isoform and were not counted (starts_in_intron=2, retains_intron=1)"
        );
        assert_eq!(unplaced_reads_summary(&[]), None);

        let mut empty = Vec::new();
        write_unplaced_reads_tsv_to_writer(&mut empty, &[]).unwrap();
        assert_eq!(String::from_utf8(empty).unwrap(), "read_id\tgene\treason\n");
    }

    #[test]
    fn every_reason_has_a_distinct_identifier() {
        let reasons = [
            UnplacedReason::StartsInIntron,
            UnplacedReason::ExonInIntron,
            UnplacedReason::RetainsIntron,
            UnplacedReason::NotInTerminalExon,
            UnplacedReason::JunctionMismatch,
            UnplacedReason::NoExonOverlap,
        ];
        let mut sorted = reasons;
        sorted.sort();
        assert_eq!(sorted, reasons, "declared from mildest to most severe");
        let ids = reasons.map(UnplacedReason::as_str);
        assert_eq!(ids.iter().collect::<HashSet<_>>().len(), reasons.len());
    }

    // ---- Reads that fit several isoforms -------------------------------------------

    const FULL: &[(u32, u32)] = &[(100, 200), (300, 400), (500, 600), (700, 800)];
    const LONG_START: &[(u32, u32)] = &[(100, 200), (300, 400), (500, 600)];
    /// Starts inside the second exon of `LONG_START` and shares the rest of it.
    const LATER_START: &[(u32, u32)] = &[(320, 400), (500, 600)];

    fn isoform(name: &str, exons: &[(u32, u32)]) -> Transcript {
        read(name, Strand::Plus, exons)
    }

    /// `count` reads with the same exons, each clustered with `isoform`.
    fn copies(
        prefix: &str,
        count: usize,
        exons: &[(u32, u32)],
        isoform: &'static str,
    ) -> Vec<(Transcript, &'static str)> {
        (0..count)
            .map(|index| {
                (
                    read(&format!("{prefix}{index:02}"), Strand::Plus, exons),
                    isoform,
                )
            })
            .collect()
    }

    fn select_with(
        reads: &[(Transcript, &str)],
        isoforms: &[Transcript],
        options: UniqueAssignmentOptions,
    ) -> UniqueSelection {
        let structures: Vec<Transcript> = reads.iter().map(|(read, _)| read.clone()).collect();
        let pairs: Vec<(String, String)> = reads
            .iter()
            .map(|(read, isoform)| (read.name.clone(), (*isoform).to_owned()))
            .collect();
        select_unique_assignments(&structures, isoforms, &pairs, options).unwrap()
    }

    fn reads_per_isoform(selection: &UniqueSelection) -> Vec<(&str, usize)> {
        let mut counts: BTreeMap<&str, usize> = BTreeMap::new();
        for (_, isoform) in &selection.read_to_isoform {
            *counts.entry(isoform.as_str()).or_default() += 1;
        }
        counts.into_iter().collect()
    }

    #[test]
    fn sharing_reaches_its_answer_when_few_reads_tell_the_isoforms_apart() {
        // `later` is the 3' part of `whole`, and no read shows it: one read identifies
        // `whole`, and 2,000 fragments fit both. A thousand rounds of sharing end with
        // 607 fragments on `later`; the rounds approach none.
        let whole: &[(u32, u32)] = &[(1000, 1100), (2000, 2100), (3000, 3500)];
        let later: &[(u32, u32)] = &[(2000, 2100), (3000, 3500)];
        let isoforms = [isoform("whole", whole), isoform("later", later)];
        let mut reads = copies("fragment", 2000, &[(2050, 2100), (3000, 3400)], "whole");
        reads.extend(copies(
            "identifying",
            1,
            &[(1050, 1100), (2000, 2100), (3000, 3400)],
            "whole",
        ));
        let selection = select_with(&reads, &isoforms, UniqueAssignmentOptions::default());
        assert_eq!(reads_per_isoform(&selection), [("whole", 2001)]);

        // Both isoforms shown, by ten and by five reads: the 4,500 reads that fit both
        // are divided two to one. A thousand rounds end at 2,983 and 1,532.
        let isoforms = [
            isoform("keep", &[(100, 200), (300, 400), (500, 600)]),
            isoform("skip", &[(100, 200), (500, 600)]),
        ];
        let mut reads = copies("both", 4500, &[(520, 600)], "keep");
        reads.extend(copies("kept", 10, &[(350, 400), (500, 600)], "keep"));
        reads.extend(copies("skipped", 5, &[(150, 200), (500, 600)], "skip"));
        let selection = select_with(&reads, &isoforms, UniqueAssignmentOptions::default());
        assert_eq!(
            reads_per_isoform(&selection),
            [("keep", 3010), ("skip", 1505)]
        );
    }

    #[test]
    fn fragments_go_to_the_isoform_that_other_reads_identify() {
        // `frag` is a two-exon isoform with its own acceptor, seen in one read. The
        // twenty last-exon fragments fit it and `full` alike. They used to go to
        // `frag`, whose ends are nearer.
        let isoforms = [
            isoform("full", FULL),
            isoform("frag", &[(500, 600), (704, 800)]),
        ];
        let mut reads = copies("fragment", 20, &[(710, 800)], "full");
        reads.extend(copies("complete", 10, FULL, "full"));
        reads.extend(copies("variant", 1, &[(500, 600), (704, 800)], "frag"));

        let selection = select_with(&reads, &isoforms, UniqueAssignmentOptions::default());
        // Ten reads identify `full` and one identifies `frag`, so the fragments are
        // shared about ten to one.
        assert_eq!(reads_per_isoform(&selection), [("frag", 3), ("full", 28)]);
        assert_eq!(selection.shared_reads.len(), 20);
        assert!(selection.unplaced_reads.is_empty());
    }

    #[test]
    fn reads_fitting_two_expressed_isoforms_are_shared_in_proportion() {
        // `skip` lacks the middle exon. Only reads reaching it tell the two apart.
        let isoforms = [
            isoform("keep", LONG_START),
            isoform("skip", &[(100, 200), (500, 600)]),
        ];
        let mut reads = copies("shows_keep", 6, &[(350, 400), (500, 600)], "keep");
        reads.extend(copies("shows_skip", 2, &[(150, 200), (500, 600)], "skip"));
        reads.extend(copies("fragment", 8, &[(520, 600)], "keep"));

        let selection = select_with(&reads, &isoforms, UniqueAssignmentOptions::default());
        // Six to two among the reads that can tell, so six to two among the rest.
        assert_eq!(reads_per_isoform(&selection), [("keep", 12), ("skip", 4)]);
        assert_eq!(selection.shared_reads.len(), 8);
        for (read, isoform) in assigned(&selection) {
            if read.starts_with("shows_keep") {
                assert_eq!(isoform, "keep");
            }
            if read.starts_with("shows_skip") {
                assert_eq!(isoform, "skip");
            }
        }
    }

    #[test]
    fn reads_piling_up_at_a_later_start_are_complete_copies_of_that_isoform() {
        let isoforms = [isoform("long", LONG_START), isoform("later", LATER_START)];
        let mut reads = copies("at_start", 12, LATER_START, "long");
        reads.extend(copies(
            "shows_long",
            4,
            &[(150, 200), (300, 400), (500, 600)],
            "long",
        ));
        reads.extend(copies("fragment", 6, &[(530, 600)], "long"));

        let selection = select_with(&reads, &isoforms, UniqueAssignmentOptions::default());
        assert_eq!(reads_per_isoform(&selection), [("later", 16), ("long", 6)]);
        for (read, isoform) in assigned(&selection) {
            if read.starts_with("at_start") {
                assert_eq!(isoform, "later", "{read}");
            }
        }
    }

    #[test]
    fn one_read_ending_near_a_later_start_does_not_make_that_isoform_expressed() {
        // The same two isoforms, but reads break all along the long one and a single
        // read happens to stop 2 bp from the later start. Among 200 reads of `long`
        // that is expected: about one read in 125 that reach a stretch of 31 bases
        // stops in it, and in some stretches twice as many.
        let isoforms = [isoform("long", LONG_START), isoform("later", LATER_START)];
        let mut reads = copies("by_chance", 1, &[(322, 400), (500, 600)], "later");
        reads.extend(copies(
            "shows_long",
            200,
            &[(150, 200), (300, 400), (500, 600)],
            "long",
        ));
        reads.extend(copies("fragment", 9, &[(530, 600)], "later"));

        let selection = select_with(&reads, &isoforms, UniqueAssignmentOptions::default());
        assert_eq!(reads_per_isoform(&selection), [("long", 210)]);
    }

    #[test]
    fn among_few_reads_one_read_at_a_later_start_is_counted_for_it() {
        // An isoform that starts later keeps the reads that begin at its start when
        // they are more than one in `COMPLETE_READ_WEIGHT` of the reads that reach
        // it. One read among 21 is; one among the 201 that reach it in the test
        // above is not. So in a gene with few reads a single read decides, and an
        // isoform that is not expressed can be counted with one read.
        let isoforms = [isoform("long", LONG_START), isoform("later", LATER_START)];
        let mut reads = copies("at_start", 1, &[(322, 400), (500, 600)], "later");
        reads.extend(copies(
            "shows_long",
            20,
            &[(150, 200), (300, 400), (500, 600)],
            "long",
        ));

        let selection = select_with(&reads, &isoforms, UniqueAssignmentOptions::default());
        assert_eq!(reads_per_isoform(&selection), [("later", 1), ("long", 20)]);
        // With thirty more reads of `long` the one read is a fragment of it.
        reads.extend(copies(
            "more_long",
            30,
            &[(150, 200), (300, 400), (500, 600)],
            "long",
        ));
        let selection = select_with(&reads, &isoforms, UniqueAssignmentOptions::default());
        assert_eq!(reads_per_isoform(&selection), [("long", 51)]);
    }

    #[test]
    fn abutting_blocks_do_not_change_terminal_overhang_or_duplicate_alignment() {
        let options = UniqueAssignmentOptions::default();
        let catalog = [isoform(
            "iso",
            &[(100, 200), (300, 350), (350, 400), (500, 600)],
        )];
        let unsplit = [(295, 400), (500, 600)];
        let split = [(295, 300), (300, 400), (500, 600)];
        let reads = [
            (read("same", Strand::Plus, &unsplit), "iso"),
            (read("same", Strand::Plus, &split), "iso"),
            (read("another", Strand::Plus, &split), "iso"),
        ];
        let selection = select_with(&reads, &catalog, options);
        assert_eq!(reads_per_isoform(&selection), [("iso", 2)]);
        assert!(selection.unplaced_reads.is_empty());
    }

    #[test]
    fn duplicate_scores_and_the_inclusive_boundary_select_one_molecule() {
        let catalog = [isoform("long", LONG_START), isoform("later", LATER_START)];
        let mut reads: Vec<_> = copies("long", 200, LONG_START, "long")
            .into_iter()
            .map(|p| p.0)
            .collect();
        let mut sl = read("sl", Strand::Plus, LATER_START);
        reads.push(sl.clone());
        sl.score = 11;
        reads.push(sl);
        let pairs: Vec<_> = reads
            .iter()
            .map(|r| (r.name.clone(), "long".to_owned()))
            .collect();
        for _ in 0..2 {
            for (mode, cutoff, expected_later) in [
                (ClusterMode::Clusterj, 10, 1),
                (ClusterMode::Clusterj, 11, 0),
                (ClusterMode::Cluster, 11, 1),
                (ClusterMode::Cluster, -1, 0),
            ] {
                let selection = select_unique_assignments_for_mode(
                    &reads,
                    &catalog,
                    &pairs,
                    UniqueAssignmentOptions {
                        sw_score: cutoff,
                        ..Default::default()
                    },
                    mode,
                )
                .unwrap();
                assert_eq!(selection.read_to_isoform.len(), 201);
                assert_eq!(
                    selection
                        .read_to_isoform
                        .iter()
                        .filter(|(_, id)| id == "later")
                        .count(),
                    expected_later
                );
            }
            reads.reverse();
        }
        assert!(ClusterMode::Cluster.has_sl_evidence(0, 0));
        assert!(!ClusterMode::Clusterj.has_sl_evidence(0, 0));
    }

    #[test]
    fn sl_evidence_keeps_a_read_with_the_isoform_starting_at_its_five_prime_end() {
        let isoforms = [isoform("long", LONG_START), isoform("later", LATER_START)];
        let mut reads = copies(
            "shows_long",
            200,
            &[(150, 200), (300, 400), (500, 600)],
            "long",
        );
        let mut trans_spliced = read("sl_read", Strand::Plus, LATER_START);
        trans_spliced.score = 20;
        reads.push((trans_spliced, "later"));

        let with_sl = UniqueAssignmentOptions {
            sw_score: 11,
            ..UniqueAssignmentOptions::default()
        };
        let selection = select_with(&reads, &isoforms, with_sl);
        assert_eq!(reads_per_isoform(&selection), [("later", 1), ("long", 200)]);
        assert_eq!(selection.shared_reads.len(), 0);

        // Without the evidence one read at the later start among 200 reads is a
        // fragment of `long`.
        let selection = select_with(&reads, &isoforms, UniqueAssignmentOptions::default());
        assert_eq!(reads_per_isoform(&selection), [("long", 201)]);
        // A score at or under the cutoff is no evidence either, as in clustering.
        let strict = UniqueAssignmentOptions {
            sw_score: 20,
            ..UniqueAssignmentOptions::default()
        };
        assert_eq!(
            reads_per_isoform(&select_with(&reads, &isoforms, strict)),
            [("long", 201)]
        );
    }

    #[test]
    fn a_read_running_past_an_isoform_start_does_not_belong_to_it() {
        let isoforms = [isoform("long", LONG_START), isoform("later", LATER_START)];
        // Twelve complete copies make `later` the more abundant isoform.
        let mut reads = copies("at_start", 12, LATER_START, "later");
        // 20 bp past the later start: more than the 15 bp tolerance.
        reads.extend(copies("past", 1, &[(300, 400), (500, 600)], "later"));
        // 10 bp past it: the same start within tolerance.
        reads.extend(copies("near", 1, &[(310, 400), (500, 600)], "long"));

        let selection = select_with(&reads, &isoforms, UniqueAssignmentOptions::default());
        let isoform_of = |read: &str| {
            assigned(&selection)
                .into_iter()
                .find(|(name, _)| *name == read)
                .map(|(_, isoform)| isoform)
                .unwrap()
        };
        assert_eq!(isoform_of("past00"), "long");
        assert_eq!(isoform_of("near00"), "later");
    }

    #[test]
    fn the_three_prime_end_separates_isoforms_with_the_same_splicing() {
        let isoforms = [
            isoform("proximal", &[(100, 200), (300, 400)]),
            isoform("distal", &[(100, 200), (300, 700)]),
        ];
        // The distal isoform has more reads, yet a read goes with its own end.
        let mut reads = copies("ends_proximal", 3, &[(150, 200), (300, 398)], "distal");
        reads.extend(copies("just_past", 1, &[(150, 200), (300, 410)], "distal"));
        reads.extend(copies(
            "ends_distal",
            9,
            &[(150, 200), (300, 705)],
            "proximal",
        ));

        let selection = select_with(&reads, &isoforms, UniqueAssignmentOptions::default());
        assert_eq!(
            reads_per_isoform(&selection),
            [("distal", 9), ("proximal", 4)]
        );
        assert_eq!(selection.shared_reads.len(), 0);
    }

    #[test]
    fn a_three_prime_end_set_by_a_few_reads_does_not_draw_reads_away() {
        // `alt` uses another acceptor and shares the last exon with `main`, but its 3'
        // end, voted by its two reads, lies 25 bases short of the site where `main`'s
        // reads end. Reads in the last exon cannot tell the two apart.
        let isoforms = [
            isoform("main", &[(100, 200), (300, 400), (500, 800)]),
            isoform("alt", &[(100, 200), (350, 400), (500, 775)]),
        ];
        let mut reads = copies(
            "shows_main",
            10,
            &[(150, 200), (300, 400), (500, 800)],
            "main",
        );
        reads.extend(copies(
            "shows_alt",
            2,
            &[(150, 200), (350, 400), (500, 778)],
            "alt",
        ));
        reads.extend(copies("last_exon", 12, &[(510, 779)], "main"));

        // Ten reads show `main` and two show `alt`, so the twelve are shared ten to two.
        let selection = select_with(&reads, &isoforms, UniqueAssignmentOptions::default());
        assert_eq!(reads_per_isoform(&selection), [("alt", 4), ("main", 20)]);
        assert_eq!(selection.shared_reads.len(), 12);

        // Compared within 15 bases, the 3' ends tell the isoforms apart, and every
        // last-exon read went to `alt`.
        let narrow = UniqueAssignmentOptions {
            three_prime_offset: 15,
            ..UniqueAssignmentOptions::default()
        };
        let selection = select_with(&reads, &isoforms, narrow);
        assert_eq!(reads_per_isoform(&selection), [("alt", 14), ("main", 10)]);
    }

    #[test]
    fn three_prime_ends_kept_apart_by_clustering_still_separate_reads() {
        // Junction clustering keeps two 3' ends of one splice chain apart only when they
        // are more than 50 bases apart. Reads ending up to 10 bases from either end go to
        // that end's isoform.
        let isoforms = [
            isoform("proximal", &[(100, 200), (300, 749)]),
            isoform("distal", &[(100, 200), (300, 800)]),
        ];
        let mut reads = Vec::new();
        for (index, end) in [739, 745, 749, 752, 759].into_iter().enumerate() {
            reads.extend(copies(
                &format!("proximal{index}_"),
                1,
                &[(150, 200), (300, end)],
                "distal",
            ));
        }
        for (index, end) in [790, 796, 800, 805, 810].into_iter().enumerate() {
            reads.extend(copies(
                &format!("distal{index}_"),
                1,
                &[(150, 200), (300, end)],
                "proximal",
            ));
        }

        let selection = select_with(&reads, &isoforms, UniqueAssignmentOptions::default());
        assert_eq!(
            reads_per_isoform(&selection),
            [("distal", 5), ("proximal", 5)]
        );
        assert_eq!(selection.shared_reads.len(), 0);
        for (read, isoform) in assigned(&selection) {
            assert!(read.starts_with(isoform), "{read} -> {isoform}");
        }
    }

    #[test]
    fn matching_splice_sites_count_for_more_than_matching_ends() {
        let isoforms = [
            isoform("same_ends", &[(100, 200), (300, 400)]),
            isoform("same_splice", &[(100, 205), (305, 440)]),
        ];
        let reads = copies("hybrid", 1, &[(100, 205), (305, 400)], "same_ends");
        let selection = select_with(&reads, &isoforms, UniqueAssignmentOptions::default());
        assert_eq!(assigned(&selection), [("hybrid00", "same_splice")]);
    }

    #[test]
    fn isoforms_that_no_read_tells_apart_are_not_split() {
        // `upstream` has one more 5' exon, which no read reaches.
        let isoforms = [
            isoform("upstream", &[(80, 90), (100, 110), (120, 130), (140, 150)]),
            isoform("plain", &[(100, 110), (120, 130), (140, 150)]),
        ];
        let fragment: &[(u32, u32)] = &[(120, 130), (140, 150)];

        // Clustered with both, the reads stay together on the isoform with the
        // nearer ends instead of being dealt out one each.
        let mut reads = copies("a", 5, fragment, "plain");
        reads.extend(copies("a", 5, fragment, "upstream"));
        let structures: Vec<Transcript> = reads[..5].iter().map(|(r, _)| r.clone()).collect();
        let pairs: Vec<(String, String)> = reads
            .iter()
            .map(|(read, isoform)| (read.name.clone(), (*isoform).to_owned()))
            .collect();
        let selection = select_unique_assignments(
            &structures,
            &isoforms,
            &pairs,
            UniqueAssignmentOptions::default(),
        )
        .unwrap();
        assert_eq!(reads_per_isoform(&selection), [("plain", 5)]);
        // They are still listed as shared: none of them shows which of the two it is.
        assert_eq!(selection.shared_reads.len(), 5);
        assert!(selection
            .shared_reads
            .iter()
            .all(|read| read.isoform_id == "plain" && read.isoforms_fit == 2));

        // Clustered with one of them only, they stay with that one.
        let selection = select_with(
            &copies("b", 5, fragment, "upstream"),
            &isoforms,
            UniqueAssignmentOptions::default(),
        );
        assert_eq!(reads_per_isoform(&selection), [("upstream", 5)]);
    }

    #[test]
    fn a_read_without_introns_may_reach_into_the_last_intron_and_past_the_three_prime_end() {
        assert_eq!(UniqueAssignmentOptions::default().three_prime_reach, 50);
        for strand in [Strand::Plus, Strand::Minus] {
            let isoforms = [spliced("iso", strand)];
            // 3, 40 and 60 bases past the transcript's 3' end, and 3 bases into the
            // last intron.
            let (just_past, within_reach, beyond_reach, into_intron): (&[_], &[_], &[_], &[_]) =
                match strand {
                    Strand::Minus => (&[(97, 190)], &[(60, 190)], &[(40, 190)], &[(110, 203)]),
                    _ => (&[(510, 603)], &[(510, 640)], &[(510, 660)], &[(497, 590)]),
                };
            let fits = |exons: &[(u32, u32)], junction_offset: u32, three_prime_reach: u32| {
                let reads = [read("r", strand, exons)];
                let selection = select_unique_assignments(
                    &reads,
                    &isoforms,
                    &[("r".to_owned(), "iso".to_owned())],
                    UniqueAssignmentOptions {
                        junction_offset,
                        three_prime_reach,
                        ..UniqueAssignmentOptions::default()
                    },
                )
                .unwrap();
                (
                    assigned(&selection).len(),
                    unplaced(&selection).first().map(|read| read.2),
                )
            };
            // The reads of an isoform end up to 50 bases from where it ends, and a read
            // without introns that ends among them is one of them.
            assert_eq!(fits(just_past, 15, 50), (1, None), "{strand:?}");
            assert_eq!(fits(within_reach, 15, 50), (1, None), "{strand:?}");
            assert_eq!(
                fits(beyond_reach, 15, 50),
                (0, Some(UnplacedReason::NotInTerminalExon)),
                "{strand:?}"
            );
            assert_eq!(fits(into_intron, 15, 50), (1, None), "{strand:?}");
            // The two tolerances are separate. A reach of 0 asks for a 3' end inside
            // the exon, a junction offset of 0 for a 5' end inside it.
            assert_eq!(
                fits(just_past, 15, 0),
                (0, Some(UnplacedReason::NotInTerminalExon)),
                "{strand:?}"
            );
            assert_eq!(fits(just_past, 0, 50), (1, None), "{strand:?}");
            assert_eq!(
                fits(into_intron, 0, 50),
                (0, Some(UnplacedReason::StartsInIntron)),
                "{strand:?}"
            );
        }
    }

    #[test]
    fn a_read_past_a_retained_intron_stays_with_the_retaining_isoform() {
        // `long_utr` runs through the last intron of `short` and 900 bp further.
        // `piece` is a single-exon isoform inside that extension.
        let isoforms = [
            isoform("short", LONG_START),
            isoform("long_utr", &[(100, 200), (300, 1500)]),
            isoform("piece", &[(900, 1505)]),
        ];
        let mut reads = copies("shows_long_utr", 3, &[(150, 200), (300, 700)], "long_utr");
        // In the extension, where `short` does not reach.
        reads.extend(copies("distal", 4, &[(1000, 1490)], "piece"));
        // In the last exon of `short`, which `long_utr` also covers.
        reads.extend(copies("shared_exon", 2, &[(520, 590)], "long_utr"));

        let selection = select_with(&reads, &isoforms, UniqueAssignmentOptions::default());
        // `distal` reads cannot show the retained intron, but no isoform that splices
        // it fits them, so they are not pushed onto `piece`. `shared_exon` reads fit
        // `short`, which does splice it.
        assert_eq!(
            reads_per_isoform(&selection),
            [("long_utr", 7), ("short", 2)]
        );
    }

    #[test]
    fn shared_reads_are_listed_with_the_isoform_they_were_given() {
        let isoforms = [
            isoform("keep", LONG_START),
            isoform("skip", &[(100, 200), (500, 600)]),
        ];
        let mut reads = copies("shows_keep", 6, &[(350, 400), (500, 600)], "keep");
        reads.extend(copies("shows_skip", 2, &[(150, 200), (500, 600)], "skip"));
        reads.extend(copies("fragment", 8, &[(520, 600)], "keep"));
        let selection = select_with(&reads, &isoforms, UniqueAssignmentOptions::default());

        // The eight fragments, and none of the reads that identify an isoform.
        let given: BTreeMap<&str, &str> = assigned(&selection).into_iter().collect();
        let listed: Vec<&str> = selection
            .shared_reads
            .iter()
            .map(|read| read.read_id.as_str())
            .collect();
        let fragments: Vec<String> = (0..8).map(|index| format!("fragment{index:02}")).collect();
        assert_eq!(listed, fragments);
        for shared in &selection.shared_reads {
            assert_eq!(shared.gene, GENE);
            assert_eq!(shared.isoforms_fit, 2);
            assert_eq!(given[shared.read_id.as_str()], shared.isoform_id);
        }

        let mut report = Vec::new();
        write_shared_reads_tsv_to_writer(&mut report, &selection.shared_reads[..1]).unwrap();
        assert_eq!(
            String::from_utf8(report).unwrap(),
            format!(
                "read_id\tgene\tisoform_id\tisoforms_fit\nfragment00\t{GENE}\t{}\t2\n",
                selection.shared_reads[0].isoform_id
            )
        );
        let mut empty = Vec::new();
        write_shared_reads_tsv_to_writer(&mut empty, &[]).unwrap();
        assert_eq!(
            String::from_utf8(empty).unwrap(),
            "read_id\tgene\tisoform_id\tisoforms_fit\n"
        );
    }

    #[test]
    fn assignment_does_not_depend_on_input_order() {
        let isoforms = [
            isoform("keep", LONG_START),
            isoform("skip", &[(100, 200), (500, 600)]),
            isoform("later", LATER_START),
        ];
        let mut reads = copies("shows_keep", 6, &[(350, 400), (500, 600)], "keep");
        reads.extend(copies("shows_skip", 3, &[(150, 200), (500, 600)], "skip"));
        reads.extend(copies("fragment", 11, &[(520, 600)], "later"));
        reads.extend(copies("at_start", 5, LATER_START, "keep"));
        let forward = select_with(&reads, &isoforms, UniqueAssignmentOptions::default());

        reads.reverse();
        let mut reversed_isoforms = isoforms.to_vec();
        reversed_isoforms.reverse();
        let backward = select_with(
            &reads,
            &reversed_isoforms,
            UniqueAssignmentOptions::default(),
        );
        assert_eq!(forward, backward);
        assert_eq!(forward.read_to_isoform.len(), 25);
    }

    #[test]
    fn the_order_of_interchangeable_reads_is_fixed_and_not_alphabetical() {
        // Results depend on these values: changing the function changes which of
        // several interchangeable reads goes to which isoform.
        assert_eq!(read_order_key(""), 0xefd0_1f60_ba99_2926);
        assert_eq!(read_order_key("read"), 0xe59f_1b5b_b603_05b1);
        assert_eq!(read_order_key("S1::read_trunc"), 0xfd8e_7c3f_7098_51e0);

        // Two samples share reads between two isoforms one to one. Dealing the reads
        // out in name order would give every S1 read the first isoform.
        let isoforms = [
            isoform("keep", LONG_START),
            isoform("skip", &[(100, 200), (500, 600)]),
        ];
        let mut reads = copies("shows_keep", 4, &[(350, 400), (500, 600)], "keep");
        reads.extend(copies("shows_skip", 4, &[(150, 200), (500, 600)], "skip"));
        reads.extend(copies("S1::fragment", 20, &[(520, 600)], "keep"));
        reads.extend(copies("S2::fragment", 20, &[(520, 600)], "keep"));
        let selection = select_with(&reads, &isoforms, UniqueAssignmentOptions::default());
        let keep_in = |sample: &str| {
            assigned(&selection)
                .iter()
                .filter(|(read, isoform)| read.starts_with(sample) && *isoform == "keep")
                .count()
        };
        assert_eq!(keep_in("S1::") + keep_in("S2::"), 20);
        assert!((5..=15).contains(&keep_in("S1::")), "{}", keep_in("S1::"));
    }

    /// A gene whose shared reads do not divide evenly, on either strand: its isoforms,
    /// its reads, and the isoforms each read was clustered with.
    ///
    /// `incl` and `skip` differ in the second exon alone, and six reads show each of
    /// them. Two annotated isoforms start later, and no read begins where they do. The
    /// other 15 reads are fragments that show neither form of the second exon: 7 fit
    /// `incl` and `skip` alone, 5 fit the first later start as well, and 3 fit all four
    /// isoforms. `names` are the names of `incl` and `skip`, and the fragments were
    /// clustered with those of the two that `fragments_clustered_with` picks.
    fn gene_with_odd_shared_reads(
        strand: Strand,
        names: [&str; 2],
        fragments_clustered_with: &[usize],
    ) -> (Vec<Transcript>, Vec<Transcript>, Vec<(String, String)>) {
        const TAIL: [(u32, u32); 4] = [(500, 600), (700, 800), (900, 1000), (1100, 1200)];
        let with_tail =
            |head: &[(u32, u32)], tail: &[(u32, u32)]| on_strand(strand, &[head, tail].concat());
        let isoforms = vec![
            read(
                names[0],
                strand,
                &with_tail(&[(100, 200), (300, 400)], &TAIL),
            ),
            read(names[1], strand, &with_tail(&[(100, 200)], &TAIL)),
            read("later_a", strand, &with_tail(&[(530, 600)], &TAIL[1..])),
            read("later_b", strand, &with_tail(&[(730, 800)], &TAIL[2..])),
        ];
        let mut reads = Vec::new();
        let mut clustered = Vec::new();
        let mut add = |prefix: &str, count: usize, exons: Vec<(u32, u32)>, with: &[usize]| {
            for index in 0..count {
                let name = format!("{prefix}{index:02}");
                reads.push(read(&name, strand, &exons));
                for &isoform in with {
                    clustered.push((name.clone(), names[isoform].to_owned()));
                }
            }
        };
        add("shows_incl", 6, with_tail(&[(350, 400)], &TAIL), &[0]);
        add("shows_skip", 6, with_tail(&[(150, 200)], &TAIL), &[1]);
        // Begins 25 bases before the first later start: past its 5' end.
        add(
            "fits_two",
            7,
            with_tail(&[(505, 600)], &TAIL[1..]),
            fragments_clustered_with,
        );
        // Begins 30 bases inside the first later start, and before the second.
        add(
            "fits_three",
            5,
            with_tail(&[(560, 600)], &TAIL[1..]),
            fragments_clustered_with,
        );
        // Begins 30 bases inside the second later start.
        add(
            "fits_four",
            3,
            with_tail(&[(760, 800)], &TAIL[2..]),
            fragments_clustered_with,
        );
        (isoforms, reads, clustered)
    }

    #[test]
    fn reads_left_over_go_in_turn_to_isoforms_with_equal_shares() {
        // `incl` and `skip` share alike, and meet in three classes of reads: of 7, of 5
        // and of 3. Each class leaves one read over. All three went to the same
        // isoform: the one the fragments were clustered with, or the one with the
        // smaller name when they were clustered with both. That made 15 reads and 12.
        for fragments_clustered_with in [&[0][..], &[1], &[0, 1]] {
            let (isoforms, reads, clustered) = gene_with_odd_shared_reads(
                Strand::Plus,
                ["incl", "skip"],
                fragments_clustered_with,
            );
            let selection = select_unique_assignments(
                &reads,
                &isoforms,
                &clustered,
                UniqueAssignmentOptions::default(),
            )
            .unwrap();
            let counts = reads_per_isoform(&selection);
            // The isoforms that start later are shown by no read and receive none.
            let names: Vec<&str> = counts.iter().map(|(name, _)| *name).collect();
            assert_eq!(names, ["incl", "skip"], "{fragments_clustered_with:?}");
            let mut sizes: Vec<usize> = counts.iter().map(|(_, count)| *count).collect();
            sizes.sort_unstable();
            assert_eq!(sizes, [13, 14], "{fragments_clustered_with:?}: {counts:?}");
            assert_eq!(selection.shared_reads.len(), 15);
            assert!(selection.unplaced_reads.is_empty());
        }
    }

    #[test]
    fn shared_reads_are_dealt_alike_on_either_strand_and_under_any_names() {
        // An isoform made from reads has its coordinates in its name, so the order of
        // two such names depends on the strand the gene lies on. While ties went by
        // name, the odd reads of two isoforms with equal shares went to the other one
        // on the other strand, and so did every second read of an even class.
        let dealt = |strand: Strand, names: [&str; 2]| -> BTreeMap<String, usize> {
            let (isoforms, reads, clustered) = gene_with_odd_shared_reads(strand, names, &[0, 1]);
            let selection = select_unique_assignments(
                &reads,
                &isoforms,
                &clustered,
                UniqueAssignmentOptions::default(),
            )
            .unwrap();
            selection
                .read_to_isoform
                .iter()
                .map(|(read, isoform)| {
                    let which = names
                        .iter()
                        .position(|name| name == isoform)
                        .unwrap_or_else(|| panic!("{read} was given {isoform}"));
                    (read.clone(), which)
                })
                .collect()
        };
        let expected = dealt(Strand::Plus, ["incl", "skip"]);
        assert_eq!(expected.len(), 27);
        for strand in [Strand::Plus, Strand::Minus] {
            for names in [["incl", "skip"], ["second", "first"]] {
                assert_eq!(dealt(strand, names), expected, "{strand:?} {names:?}");
            }
        }
    }

    #[test]
    fn indistinguishable_models_use_the_same_representative_on_both_strands() {
        // No read in sample S reaches the alternative middle exons. Its only
        // read has equal membership and end distances, even if IDs are swapped.
        for strand in [Strand::Plus, Strand::Minus] {
            for names in [["a", "b"], ["b", "a"]] {
                let isoforms = [
                    read(
                        names[0],
                        strand,
                        &on_strand(strand, &[(100, 200), (300, 400), (500, 600)]),
                    ),
                    read(
                        names[1],
                        strand,
                        &on_strand(strand, &[(100, 200), (500, 600)]),
                    ),
                ];
                let reads = [read("S::tail", strand, &on_strand(strand, &[(520, 600)]))];
                let pairs = names.map(|id| ("S::tail".to_owned(), id.to_owned()));
                let selected = select_unique_assignments(
                    &reads,
                    &isoforms,
                    &pairs,
                    UniqueAssignmentOptions::default(),
                )
                .unwrap();
                assert_eq!(selected.shared_reads.len(), 1);
                assert_eq!(selected.read_to_isoform, [pairs[0].clone()]);
            }
        }
    }

    #[test]
    fn isoforms_are_ordered_along_the_transcript_on_either_strand() {
        // By where they begin, then exon boundary by exon boundary towards the 3' end;
        // isoforms with the same exons by name.
        let structures: [(&str, &[(u32, u32)]); 5] = [
            ("e", &[(100, 200), (300, 400)]),
            ("d", &[(100, 200), (300, 450)]),
            ("c", &[(100, 220), (300, 400)]),
            ("b", &[(120, 200), (300, 400)]),
            ("a", &[(120, 200), (300, 400)]),
        ];
        for strand in [Strand::Plus, Strand::Minus, Strand::Unknown] {
            let isoforms: Vec<Transcript> = structures
                .iter()
                .map(|(name, exons)| read(name, strand, &on_strand(strand, exons)))
                .collect();
            assert_eq!(
                places_along_the_transcript(&isoforms),
                [0, 1, 2, 4, 3],
                "{strand:?}"
            );
        }
    }

    #[test]
    fn shared_reads_are_summarised_and_the_policy_is_recorded() {
        assert_eq!(shared_reads_summary(0, 12), None);
        assert_eq!(
            shared_reads_summary(5, 12).unwrap(),
            "5 of 12 assigned read(s) fit several isoforms equally well and were shared among them in proportion to isoform abundance"
        );

        let mut provenance = Vec::new();
        write_clustered_assignment_provenance_to_writer(
            &mut provenance,
            &BTreeSet::from([UniqueAssignmentOptions {
                junction_offset: 9,
                three_prime_offset: 25,
                three_prime_reach: 40,
                sw_score: 11,
            }]),
        )
        .unwrap();
        let provenance = String::from_utf8(provenance).unwrap();
        for row in [
            "unique_assignment_junction_offset\t9\n",
            "fit_ranking\tsplice_evidence,splice_site_distance,intron_overhang,three_prime_end,five_prime_overhang\n",
            "unique_assignment_three_prime_offset\t25\n",
            "three_prime_end_tolerance\tunique_assignment_three_prime_offset\n",
            "five_prime_end_tolerance\tunique_assignment_junction_offset\n",
            "reads_fitting_several_isoforms\tshared_in_proportion_to_isoform_abundance\n",
            "complete_read_weight\t50\n",
            "sl_evidence_sw_score\t11\n",
            "read_end_intron_overhang\ttolerated_within_junction_offset\n",
            "read_without_introns_past_three_prime_end\ttolerated_within_same_junction_three_prime_offset\n",
            "same_junction_three_prime_offset\t40\n",
            "unshown_retention\tallowed_when_not_reached_or_no_fitting_isoform_splices_the_intron\n",
        ] {
            assert!(provenance.contains(row), "missing {row:?} in {provenance}");
        }

        // Genes can each be judged by options of their own. A row lists every value once.
        let options = |junction_offset, three_prime_offset, three_prime_reach, sw_score| {
            UniqueAssignmentOptions {
                junction_offset,
                three_prime_offset,
                three_prime_reach,
                sw_score,
            }
        };
        let mut provenance = Vec::new();
        write_clustered_assignment_provenance_to_writer(
            &mut provenance,
            &BTreeSet::from([
                options(3, 30, 80, -1),
                options(15, 0, 50, 11),
                options(15, 30, 50, -5),
            ]),
        )
        .unwrap();
        let provenance = String::from_utf8(provenance).unwrap();
        for row in [
            "unique_assignment_junction_offset\t3,15\n",
            "unique_assignment_three_prime_offset\t0,30\n",
            "same_junction_three_prime_offset\t50,80\n",
            "sl_evidence_sw_score\tnone,11\n",
        ] {
            assert!(provenance.contains(row), "missing {row:?} in {provenance}");
        }
    }
}

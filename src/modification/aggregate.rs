//! Unique read-assignment aggregation of normalized modification observations.

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::io::Write;

use anyhow::Context;
use csv::WriterBuilder;

use crate::io::manifest::SampleRow;
use crate::io::mod_calls::ObservationReadResult;
use crate::model::{Coord, Strand, Transcript};
use crate::modification::evidence::{Audit, CatalogEvents, Exclusion};
use crate::modification::{
    AssayMetadata, CoverageBasis, EligibilityProfile, EligibilityReason, ImplicitSkipPolicy,
    ModSiteKey, ObservationState, ProvenanceStatus, SiteState,
};

/// Loaded normalized data for one `(sample, assay)` manifest row.
#[derive(Clone, Debug)]
pub struct ModSampleInput {
    /// Sample identifier.
    pub sample: String,
    /// Assay identifier.
    pub assay_id: String,
    /// Validated assay metadata.
    pub metadata: AssayMetadata,
    /// Parsed and exactly deduplicated observations.
    pub observations: ObservationReadResult,
    /// Optional exact primary-alignment coverage for this sample.
    pub coverage: Option<crate::io::coverage::BamCoverageResult>,
}

// Validate all originally assigned molecules before excluding any from measurement.
// An ambiguity decision must never mask a corrupt read/site join.
fn validated_coverage<'a>(
    input: &'a ModSampleInput,
    assignments: &HashMap<String, String>,
) -> anyhow::Result<HashMap<&'a str, &'a crate::io::coverage::ReadCoverage>> {
    let Some(coverage) = &input.coverage else {
        return Ok(HashMap::new());
    };
    let mut by_read = HashMap::with_capacity(coverage.reads.len());
    for read in &coverage.reads {
        let (sample, _) =
            crate::sample::split_tagged_read_name(&read.read_id).with_context(|| {
                format!(
                    "coverage read id {:?} must use <sample>::<read_id>",
                    read.read_id
                )
            })?;
        if sample != input.sample {
            anyhow::bail!(
                "coverage read id {:?} has sample prefix {sample:?}, expected {:?}",
                read.read_id,
                input.sample
            );
        }
        if by_read.insert(read.read_id.as_str(), read).is_some() {
            anyhow::bail!("duplicate coverage read id {:?}", read.read_id);
        }
        if read.strand == Strand::Unknown || read.match_blocks.is_empty() {
            anyhow::bail!(
                "coverage read {:?} must have a known strand and at least one match block",
                read.read_id
            );
        }
        if read
            .match_blocks
            .windows(2)
            .any(|pair| pair[0].end > pair[1].start)
        {
            anyhow::bail!(
                "coverage read {:?} has overlapping match blocks",
                read.read_id
            );
        }
    }

    for observation in &input.observations.observations {
        if !assignments.contains_key(&observation.key.read_id) {
            continue;
        }
        let read = by_read
            .get(observation.key.read_id.as_str())
            .with_context(|| {
                format!(
                    "coverage BAM is missing assigned read {:?}",
                    observation.key.read_id
                )
            })?;
        let site = &observation.key.site;
        if read.chrom != site.chrom
            || read.strand != site.strand
            || !read
                .match_blocks
                .iter()
                .any(|block| block.start.get() <= site.pos0 && site.pos0 < block.end.get())
        {
            anyhow::bail!("assigned observation for read {:?} is outside its primary BAM match blocks at {}:{}",
                observation.key.read_id, site.chrom, site.pos0);
        }
    }

    let mut missing_assignments = 0usize;
    let mut first_missing = None;
    for read_id in assignments.keys() {
        let (sample, _) = crate::sample::split_tagged_read_name(read_id)
            .expect("assignment read IDs validated above");
        if sample == input.sample && !by_read.contains_key(read_id.as_str()) {
            missing_assignments += 1;
            first_missing.get_or_insert_with(|| read_id.clone());
        }
    }
    if missing_assignments > 0 {
        anyhow::bail!(
            "coverage BAM for sample {:?} is missing {missing_assignments} uniquely assigned reads; first missing read is {:?}",
            input.sample,
            first_missing.expect("count is positive")
        );
    }
    Ok(by_read)
}

/// Scientific and QC gates for V1 modification aggregation.
#[derive(Clone, Debug)]
pub struct AggregateOptions {
    /// Per-assay hard-call probability thresholds.
    pub analysis_thresholds: BTreeMap<String, f64>,
    /// Eligibility policy applied to every output row.
    pub eligibility_profile: EligibilityProfile,
    /// Minimum independently covering molecules required by the strict profile.
    pub min_covering: u64,
    /// Minimum callable molecules required for an eligible site row.
    pub min_callable: u64,
    /// Minimum fraction of covering molecules represented as candidates in strict mode.
    pub min_candidate_rate: f64,
    /// Minimum fraction of covering molecules contributing a callable state in strict mode.
    pub min_callable_rate: f64,
    /// Minimum join rate for assigned reads and for the retained subset per sample/assay.
    pub min_read_join_rate: f64,
    /// Keep low-join rows as ineligible output instead of failing the command.
    pub allow_low_join: bool,
    /// Strand-oriented genomic bases keyed by every observed modification site.
    pub reference_bases: Option<BTreeMap<ModSiteKey, u8>>,
}

impl Default for AggregateOptions {
    fn default() -> Self {
        Self {
            analysis_thresholds: BTreeMap::new(),
            eligibility_profile: EligibilityProfile::Exploratory,
            min_covering: 20,
            min_callable: 1,
            min_candidate_rate: 0.8,
            min_callable_rate: 0.8,
            min_read_join_rate: 0.9,
            allow_low_join: false,
            reference_bases: None,
        }
    }
}

/// Reason-specific molecule counts, mutually exclusive within an audit.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct ExcludedCounts {
    /// Multiple isoforms have the best fit.
    pub shared: u64,
    /// Multiple annotated genes have equal support.
    pub gene_tie: u64,
    /// The molecule's structure is missing or inconsistent with its assignment.
    pub unverified: u64,
    /// Insufficient local evidence for splicing or retention.
    pub weak_structure: u64,
}

impl ExcludedCounts {
    fn add(&mut self, reason: Exclusion) {
        let count = match reason {
            Exclusion::Shared => &mut self.shared,
            Exclusion::GeneTie => &mut self.gene_tie,
            Exclusion::Unverified => &mut self.unverified,
            Exclusion::WeakStructure => &mut self.weak_structure,
        };
        *count += 1;
    }

    fn total(self) -> u64 {
        self.shared + self.gene_tie + self.unverified + self.weak_structure
    }
}

/// One sample/assay join audit row.
#[derive(Clone, Debug, PartialEq)]
pub struct JoinQcRow {
    /// Assay identifier.
    pub assay_id: String,
    /// Applied analysis threshold.
    pub analysis_threshold: f64,
    /// Sample identifier.
    pub sample: String,
    /// Input data rows, including exact duplicates.
    pub input_rows: usize,
    /// Unique normalized rows after exact deduplication.
    pub valid_rows: usize,
    /// Rows already represented in genomic coordinates.
    pub projected_rows: usize,
    /// Rows whose read ID joined a unique isoform assignment.
    pub joined_rows: usize,
    /// Distinct joined molecules.
    pub joined_reads: usize,
    /// Unique-mapping molecules for this sample (join-rate denominator).
    pub assigned_reads: usize,
    /// Fraction of assigned molecules that joined a modification observation.
    pub read_join_rate: f64,
    /// Evidence used to select the molecule population for quantification.
    pub assignment_basis: &'static str,
    /// Assigned molecules removed from quantification, with or without calls.
    pub excluded_reads: ExcludedCounts,
    /// Molecules remaining after assignment checks.
    pub retained_reads: u64,
    /// Retained molecules with at least one observation.
    pub retained_joined_reads: u64,
    /// Join rate in the measurement population, absent when it is empty.
    pub retained_read_join_rate: Option<f64>,
    /// Fraction of validated observation rows whose read is in the assignment table.
    pub observation_join_rate: f64,
    /// Observation rows with no read assignment.
    pub unknown_read: usize,
    /// Rows rejected for an unknown sample (always zero after strict parsing).
    pub unknown_sample: usize,
    /// Rows whose mapping named a missing isoform (fail-fast, so zero on output).
    pub unknown_isoform: usize,
    /// Exact duplicate input rows folded by the normalized parser.
    pub duplicate_exact: usize,
    /// Conflicting duplicates (fail-fast, so zero on output).
    pub duplicate_conflict: usize,
    /// Source positions that could not be projected (zero for normalized genomic input).
    pub unprojectable: usize,
    /// Invalid probabilities (fail-fast, so zero on output).
    pub invalid_probability: usize,
    /// Whether the caller retained a complete candidate observation universe.
    pub candidate_observations_complete: bool,
}

/// Genomic-site observation-to-assignment join audit row.
#[derive(Clone, Debug, PartialEq)]
pub struct SiteJoinQcRow {
    /// Assay identifier.
    pub assay_id: String,
    /// Sample identifier.
    pub sample: String,
    /// Stable genomic site identifier.
    pub site_id: String,
    /// Genomic site/modification identity.
    pub site: ModSiteKey,
    /// Distinct normalized read-site observations before assignment join.
    pub input_rows: u64,
    /// Distinct normalized read-site observations with a unique isoform assignment.
    pub joined_rows: u64,
    /// Fraction of site observations whose read is in the assignment table.
    pub observation_join_rate: f64,
    /// Audit flag comparing the raw site-local rate with the configured threshold.
    /// This flag is not an eligibility gate because unassigned, downsampled reads
    /// remain in the caller observation file.
    pub passes_min_join_rate: bool,
}

/// Audit of excluded measurements. Exclusion counts use the chosen abundance
/// assignment. Tied counts cover every best model, so they overlap across models.
#[derive(Clone, Debug, PartialEq)]
pub struct AssignmentQc {
    /// Source of the molecule-level decisions.
    pub basis: &'static str,
    /// Excluded assigned molecules in the sample and isoform, across all sites.
    pub n_excluded_assigned: u64,
    /// Excluded molecules with exact coverage at this site.
    pub n_excluded_covering: Option<u64>,
    /// Excluded caller candidates.
    pub n_excluded_candidate: u64,
    /// Excluded candidates with an interpretable hard call.
    pub n_excluded_callable: u64,
    /// Excluded calls above the threshold.
    pub n_excluded_modified: u64,
    /// Callable exclusions caused by an equal fit to multiple isoforms.
    pub n_shared_callable: u64,
    /// Callable exclusions caused by a tie between genes.
    pub n_gene_tie_callable: u64,
    /// Callable exclusions with incomplete or conflicting assignment evidence.
    pub n_unverified_callable: u64,
    /// Callable exclusions without adequate local splice or retention support.
    pub n_weak_structure_callable: u64,
    /// Descriptive fraction that would result from using all abundance assignments.
    pub all_assigned_mod_fraction: Option<f64>,
    /// Shared molecules covering the site for which this model is any best fit.
    pub n_tied_covering: Option<u64>,
    /// Candidate observations among all such ties, including those allocated elsewhere.
    pub n_tied_candidate: Option<u64>,
    /// Callable observations among all such ties.
    pub n_tied_callable: Option<u64>,
    /// Modified calls among all such ties.
    pub n_tied_modified: Option<u64>,
    /// Lower extreme under adverse missing calls and optional tied assignments.
    pub sensitivity_low: Option<f64>,
    /// Upper extreme under adverse missing calls and optional tied assignments.
    pub sensitivity_high: Option<f64>,
}

/// Complete sample/isoform/site audit row.
#[derive(Clone, Debug, PartialEq)]
pub struct IsoformModSiteRow {
    /// Assay identifier.
    pub assay_id: String,
    /// Applied hard-call threshold.
    pub analysis_threshold: f64,
    /// Sample identifier.
    pub sample: String,
    /// Experimental group, if supplied.
    pub group: Option<String>,
    /// Gene identifier from the isoform catalog.
    pub gene: String,
    /// Isoform identifier.
    pub isoform_id: String,
    /// Stable genomic site identifier.
    pub site_id: String,
    /// Genomic site/modification identity.
    pub site: ModSiteKey,
    /// Candidate context or rule.
    pub context: Option<String>,
    /// Structural relationship between site and isoform.
    pub site_state: SiteState,
    /// Coverage evidence used for `n_covering`.
    pub coverage_basis: CoverageBasis,
    /// Eligibility policy applied to this row.
    pub eligibility_profile: EligibilityProfile,
    /// Molecules retained for measurement after assignment checks.
    pub n_assigned: u64,
    /// Assigned molecules covering the genomic base, when available.
    pub n_covering: Option<u64>,
    /// Covering molecules absent from the caller candidate universe, when coverage is available.
    pub n_not_candidate: Option<u64>,
    /// Candidate observations evaluated by the caller.
    pub n_candidate: u64,
    /// Candidate observations divided by independently covering molecules.
    pub candidate_rate: Option<f64>,
    /// Candidate observations with an interpretable hard-call state.
    pub n_callable: u64,
    /// Callable observations divided by independently covering molecules.
    pub callable_rate: Option<f64>,
    /// Callable observations at or above the analysis threshold.
    pub n_modified: u64,
    /// Callable observations below the analysis threshold.
    pub n_unmodified: u64,
    /// Candidate observations excluded from the callable denominator.
    pub n_unknown: u64,
    /// Modified fraction when the candidate universe permits estimation.
    pub mod_fraction: Option<f64>,
    /// Mean explicit caller probability.
    pub mean_probability: Option<f64>,
    /// Wilson 95% interval lower bound.
    pub ci_low: Option<f64>,
    /// Wilson 95% interval upper bound.
    pub ci_high: Option<f64>,
    /// Excluded molecule counts and a sensitivity estimate.
    pub assignment_qc: AssignmentQc,
    /// Stable eligibility reason; `ok` is the only eligible value.
    pub eligibility_reason: EligibilityReason,
}

/// Compact integer-count row for external statistical models.
#[derive(Clone, Debug, PartialEq)]
pub struct IsoformModDesignRow {
    /// Assay identifier.
    pub assay_id: String,
    /// Applied analysis threshold.
    pub analysis_threshold: f64,
    /// Sample identifier.
    pub sample: String,
    /// Experimental group, if supplied.
    pub group: Option<String>,
    /// Gene identifier.
    pub gene: String,
    /// Genomic site identifier.
    pub site_id: String,
    /// SAM-style modification code.
    pub mod_code: String,
    /// Isoform identifier.
    pub isoform_id: String,
    /// Modified molecule count.
    pub n_modified: u64,
    /// Unmodified molecule count.
    pub n_unmodified: u64,
    /// Modified fraction, or NA when ineligible for estimation.
    pub mod_fraction: Option<f64>,
    /// Stable eligibility reason.
    pub eligibility_reason: EligibilityReason,
}

/// One excluded molecule, keyed for a join to the two-column assignment file.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct ExcludedRead {
    /// Assay identifier.
    pub assay_id: String,
    /// Sample identifier.
    pub sample: String,
    /// Full sample-tagged molecule ID.
    pub read_id: String,
    /// Why this molecule cannot support an isoform-specific measurement.
    pub reason: &'static str,
}

/// All deterministic aggregation outputs.
#[derive(Clone, Debug, Default)]
pub struct AggregateResult {
    /// Join audit rows.
    pub join_qc: Vec<JoinQcRow>,
    /// Site-local join audit rows, including sites with zero joined observations.
    pub site_join_qc: Vec<SiteJoinQcRow>,
    /// Excluded molecules, including those with no caller observation.
    pub excluded_reads: Vec<ExcludedRead>,
    /// Complete sample/isoform/site rows.
    pub sites: Vec<IsoformModSiteRow>,
    /// Compact analysis-design rows.
    pub design: Vec<IsoformModDesignRow>,
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct SiteUniverseKey {
    assay_id: String,
    gene: String,
    site: ModSiteKey,
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
struct ObservationGroupKey {
    assay_id: String,
    sample: String,
    gene: String,
    isoform_id: String,
    site: ModSiteKey,
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct SiteJoinKey {
    assay_id: String,
    sample: String,
    site: ModSiteKey,
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct CoverageSiteIndexKey {
    assay_id: String,
    gene: String,
    chrom: String,
    strand: Strand,
}

#[derive(Clone, Debug, Default)]
struct ObservationCounts {
    explicit: u64,
    explicit_modified: u64,
    explicit_probability_sum: f64,
    implicit: u64,
    unknown: u64,
}

#[derive(Default)]
struct GroupCounts {
    included: ObservationCounts,
    excluded: ObservationCounts,
    // Callable exclusions by reason, before structural site-state validation.
    callable_by_reason: ExcludedCounts,
}

#[derive(Default)]
struct CoverageCounts {
    included: u64,
    excluded: u64,
}

fn implicit_is_callable(metadata: &AssayMetadata, threshold: f64) -> bool {
    metadata.implicit_skip_policy == ImplicitSkipPolicy::LowProbability
        && metadata
            .source_emission_threshold
            .is_some_and(|emission| threshold >= emission)
}

#[derive(Clone, Copy, Debug, Default)]
struct SiteJoinCounts {
    input_rows: u64,
    joined_rows: u64,
}

fn join_rate(numerator: u64, denominator: u64) -> f64 {
    if denominator == 0 {
        0.0
    } else {
        numerator as f64 / denominator as f64
    }
}

fn validate_options(options: &AggregateOptions) -> anyhow::Result<()> {
    if options.min_covering == 0 {
        anyhow::bail!("min_covering must be at least 1");
    }
    if options.min_callable == 0 {
        anyhow::bail!("min_callable must be at least 1");
    }
    for (name, rate) in [
        ("min_candidate_rate", options.min_candidate_rate),
        ("min_callable_rate", options.min_callable_rate),
    ] {
        if !rate.is_finite() || !(0.0..=1.0).contains(&rate) {
            anyhow::bail!("{name} must be finite and in [0, 1]");
        }
    }
    if !options.min_read_join_rate.is_finite() || !(0.0..=1.0).contains(&options.min_read_join_rate)
    {
        anyhow::bail!("min_read_join_rate must be finite and in [0, 1]");
    }
    for (assay_id, threshold) in &options.analysis_thresholds {
        if assay_id.trim().is_empty() || assay_id.chars().any(char::is_control) {
            anyhow::bail!("invalid analysis-threshold assay id {assay_id:?}");
        }
        if !threshold.is_finite() || !(0.0..=1.0).contains(threshold) {
            anyhow::bail!("analysis threshold for assay {assay_id:?} must be finite and in [0, 1]");
        }
    }
    Ok(())
}

fn isoform_gene(isoform: &Transcript) -> anyhow::Result<String> {
    let gene = isoform
        .metadata()
        .gene_id()
        .with_context(|| format!("isoform {:?} has no gene_id metadata", isoform.name))?;
    if gene.contains("||") {
        anyhow::bail!(
            "isoform {:?} has ambiguous multi-gene metadata {gene:?}",
            isoform.name
        );
    }
    Ok(gene.to_owned())
}

fn assay_compatible(left: &AssayMetadata, right: &AssayMetadata) -> bool {
    let motif_unfiltered = |metadata: &AssayMetadata| {
        metadata.dorado_provenance.as_ref().is_some_and(|evidence| {
            evidence.emission_policy
                == crate::modification::DoradoEmissionPolicy::NotApplicableMotif
        })
    };
    left.assay_id == right.assay_id
        && left.caller == right.caller
        && left.caller_version == right.caller_version
        && left.model_id == right.model_id
        && left.chemistry == right.chemistry
        && left.candidate_rule == right.candidate_rule
        && left.source_emission_threshold == right.source_emission_threshold
        && motif_unfiltered(left) == motif_unfiltered(right)
        && left.source_site_filter == right.source_site_filter
        && left.implicit_skip_policy == right.implicit_skip_policy
        && left.coordinate_source == right.coordinate_source
        && left.read_id_mapping == right.read_id_mapping
}

fn context_flank(context: Option<&str>, candidate_rule: &str) -> u32 {
    let context = context.unwrap_or(candidate_rule);
    if context.eq_ignore_ascii_case("DRACH") {
        return 2;
    }
    let bytes = context.as_bytes();
    if bytes.len() % 2 == 1
        && bytes.len() > 1
        && bytes.iter().all(|base| {
            matches!(
                base.to_ascii_uppercase(),
                b'A' | b'C'
                    | b'G'
                    | b'T'
                    | b'U'
                    | b'R'
                    | b'Y'
                    | b'S'
                    | b'W'
                    | b'K'
                    | b'M'
                    | b'B'
                    | b'D'
                    | b'H'
                    | b'V'
                    | b'N'
            )
        })
    {
        u32::try_from(bytes.len() / 2).unwrap_or(u32::MAX)
    } else {
        0
    }
}

fn classify_site(isoform: &Transcript, site: &ModSiteKey, flank: u32) -> SiteState {
    if isoform.strand == Strand::Unknown {
        return SiteState::Unprojectable;
    }
    if isoform.chrom != site.chrom || isoform.strand != site.strand {
        return SiteState::StructurallyAbsent;
    }
    let pos = Coord::new(site.pos0);
    let Some(exon) = isoform
        .exons
        .iter()
        .find(|exon| exon.start <= pos && pos < exon.end)
    else {
        return SiteState::StructurallyAbsent;
    };
    let left = site.pos0 - exon.start.get();
    let right = exon.end.get() - site.pos0 - 1;
    if left < flank || right < flank {
        SiteState::ContextDependent
    } else {
        SiteState::Present
    }
}

fn reference_base_matches_mod_code(reference_base: u8, mod_code: &str) -> bool {
    let canonical_base = mod_code
        .as_bytes()
        .first()
        .copied()
        .expect("validated modification code")
        .to_ascii_uppercase();
    canonical_base == b'N'
        || reference_base.to_ascii_uppercase()
            == if canonical_base == b'U' {
                b'T'
            } else {
                canonical_base
            }
}

fn wilson_interval(modified: u64, callable: u64) -> Option<(f64, f64)> {
    if callable == 0 {
        return None;
    }
    const Z: f64 = 1.959_963_984_540_054;
    let n = callable as f64;
    let fraction = modified as f64 / n;
    let z2 = Z * Z;
    let denominator = 1.0 + z2 / n;
    let center = (fraction + z2 / (2.0 * n)) / denominator;
    let margin = Z * ((fraction * (1.0 - fraction) / n + z2 / (4.0 * n * n)).sqrt()) / denominator;
    Some((
        (center - margin).max(0.0).min(fraction),
        (center + margin).min(1.0).max(fraction),
    ))
}

/// Aggregate normalized observations using one unique isoform assignment per molecule.
pub fn aggregate_modifications(
    samples: &[SampleRow],
    isoforms: &[Transcript],
    read_to_isoform: &[(String, String)],
    mod_inputs: &[ModSampleInput],
    options: &AggregateOptions,
) -> anyhow::Result<AggregateResult> {
    aggregate_with_empty_assignment_policy(
        samples,
        isoforms,
        read_to_isoform,
        mod_inputs,
        options,
        false,
        None,
    )
}

pub(crate) fn aggregate_with_empty_assignment_policy(
    samples: &[SampleRow],
    isoforms: &[Transcript],
    read_to_isoform: &[(String, String)],
    mod_inputs: &[ModSampleInput],
    options: &AggregateOptions,
    report_empty_assignments: bool,
    evidence_path: Option<&std::path::Path>,
) -> anyhow::Result<AggregateResult> {
    validate_options(options)?;
    if samples.is_empty() {
        anyhow::bail!("sample manifest is empty");
    }
    if isoforms.is_empty() && !(report_empty_assignments && read_to_isoform.is_empty()) {
        anyhow::bail!("isoform catalog is empty");
    }
    if mod_inputs.is_empty() {
        anyhow::bail!("modification manifest is empty");
    }

    let samples_by_id = samples
        .iter()
        .map(|sample| (sample.sample.as_str(), sample))
        .collect::<HashMap<_, _>>();
    if samples_by_id.len() != samples.len() {
        anyhow::bail!("sample manifest contains duplicate sample identifiers");
    }

    // Abutting BED blocks have no splice junction. Normalize once for both
    // motif context and the structural evidence checks, without editing the input.
    let catalog = crate::count::assignment_catalog(isoforms);
    let isoforms = catalog.as_ref();
    let mut isoforms_by_id: HashMap<&str, (&Transcript, String)> = HashMap::new();
    let mut isoforms_by_gene: BTreeMap<String, Vec<&Transcript>> = BTreeMap::new();
    for isoform in isoforms {
        let gene = isoform_gene(isoform)?;
        if isoforms_by_id
            .insert(isoform.name.as_str(), (isoform, gene.clone()))
            .is_some()
        {
            anyhow::bail!("duplicate isoform id {:?}", isoform.name);
        }
        isoforms_by_gene.entry(gene).or_default().push(isoform);
    }
    for values in isoforms_by_gene.values_mut() {
        values.sort_by(|left, right| left.name.cmp(&right.name));
    }

    let mut assignments: HashMap<String, String> = HashMap::new();
    let mut n_assigned: HashMap<(String, String), u64> = HashMap::new();
    for (read_id, isoform_id) in read_to_isoform {
        let (sample, _) = crate::sample::split_tagged_read_name(read_id).with_context(|| {
            format!("read-to-isoform id {read_id:?} must use <sample>::<read_id>")
        })?;
        if !samples_by_id.contains_key(sample) {
            anyhow::bail!("read-to-isoform id {read_id:?} has unknown sample prefix {sample:?}");
        }
        if !isoforms_by_id.contains_key(isoform_id.as_str()) {
            anyhow::bail!(
                "read-to-isoform id {read_id:?} references unknown isoform {isoform_id:?}"
            );
        }
        match assignments.get(read_id) {
            Some(existing) if existing != isoform_id => {
                anyhow::bail!(
                    "read {read_id:?} maps to multiple isoforms ({existing:?}, {isoform_id:?}); modification aggregation requires unique assignments"
                );
            }
            Some(_) => continue,
            None => {
                assignments.insert(read_id.clone(), isoform_id.clone());
                *n_assigned
                    .entry((sample.to_owned(), isoform_id.clone()))
                    .or_default() += 1;
            }
        }
    }

    let evidence = evidence_path
        .map(|path| {
            crate::count::evidence::read_evidence(path, &assignments, &isoforms_by_id)
                .with_context(|| format!("read assignment evidence {path:?}"))
        })
        .transpose()?;
    let events = CatalogEvents::new(isoforms);
    let mut audits = HashMap::new();
    let expected_assays = mod_inputs
        .iter()
        .map(|input| input.assay_id.clone())
        .collect::<BTreeSet<_>>();
    let threshold_assays = options
        .analysis_thresholds
        .keys()
        .cloned()
        .collect::<BTreeSet<_>>();
    if expected_assays != threshold_assays {
        anyhow::bail!(
            "analysis thresholds must match modification assays exactly; inputs={expected_assays:?}, thresholds={threshold_assays:?}"
        );
    }

    let mut seen_sample_assays = HashSet::new();
    let mut representative_metadata: HashMap<&str, &AssayMetadata> = HashMap::new();
    let mut metadata_by_sample_assay: HashMap<(String, String), &AssayMetadata> = HashMap::new();
    let mut assay_samples: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
    for input in mod_inputs {
        input.metadata.validate().map_err(anyhow::Error::msg)?;
        if input.sample.trim().is_empty() || input.assay_id.trim().is_empty() {
            anyhow::bail!("modification sample and assay identifiers must not be empty");
        }
        if !samples_by_id.contains_key(input.sample.as_str()) {
            anyhow::bail!("modification input has unknown sample {:?}", input.sample);
        }
        if input.metadata.assay_id != input.assay_id {
            anyhow::bail!(
                "modification input assay {:?} does not match metadata assay {:?}",
                input.assay_id,
                input.metadata.assay_id
            );
        }
        let analysis_threshold = options.analysis_thresholds[&input.assay_id];
        if input
            .metadata
            .source_emission_threshold
            .is_some_and(|emission| analysis_threshold < emission)
        {
            anyhow::bail!(
                "analysis threshold {analysis_threshold} for assay {:?} is below source emission threshold {}; omitted candidates make hard-call counts incomplete",
                input.assay_id,
                input.metadata.source_emission_threshold.expect("checked above")
            );
        }
        if !seen_sample_assays.insert((input.sample.clone(), input.assay_id.clone())) {
            anyhow::bail!(
                "duplicate modification input for sample {:?}, assay {:?}",
                input.sample,
                input.assay_id
            );
        }
        if let Some(existing) = representative_metadata.get(input.assay_id.as_str()) {
            if !assay_compatible(existing, &input.metadata) {
                anyhow::bail!(
                    "incompatible metadata share assay_id {:?}; caller/model/chemistry/probability semantics must match",
                    input.assay_id
                );
            }
        } else {
            representative_metadata.insert(input.assay_id.as_str(), &input.metadata);
        }
        metadata_by_sample_assay.insert(
            (input.sample.clone(), input.assay_id.clone()),
            &input.metadata,
        );
        assay_samples
            .entry(input.assay_id.clone())
            .or_default()
            .insert(input.sample.clone());
    }

    let mut join_qc = Vec::new();
    let mut low_join = HashSet::new();
    let mut universe: BTreeMap<SiteUniverseKey, Option<String>> = BTreeMap::new();
    let mut observation_groups: BTreeMap<ObservationGroupKey, GroupCounts> = BTreeMap::new();
    let mut site_join_counts: BTreeMap<SiteJoinKey, SiteJoinCounts> = BTreeMap::new();

    for input in mod_inputs {
        let threshold = options.analysis_thresholds[&input.assay_id];
        let by_read = validated_coverage(input, &assignments)?;
        let mut audit = Audit::build(
            input,
            &assignments,
            isoforms,
            &events,
            evidence.as_ref(),
            &by_read,
        )?;
        let implicit_callable = implicit_is_callable(&input.metadata, threshold);
        let assigned_reads = n_assigned
            .iter()
            .filter(|((sample, _), _)| sample == &input.sample)
            .map(|(_, count)| *count)
            .sum::<u64>();
        let mut joined_reads = HashSet::new();
        let mut joined_rows = 0u64;
        let mut unknown_read = 0usize;

        for observation in &input.observations.observations {
            if observation.key.sample != input.sample || observation.key.assay_id != input.assay_id
            {
                anyhow::bail!(
                    "observation sample/assay ({:?}, {:?}) does not match mod manifest ({:?}, {:?})",
                    observation.key.sample,
                    observation.key.assay_id,
                    input.sample,
                    input.assay_id
                );
            }
            let site_join = site_join_counts
                .entry(SiteJoinKey {
                    assay_id: input.assay_id.clone(),
                    sample: input.sample.clone(),
                    site: observation.key.site.clone(),
                })
                .or_default();
            site_join.input_rows += 1;
            let Some(isoform_id) = assignments.get(&observation.key.read_id) else {
                unknown_read += 1;
                continue;
            };
            site_join.joined_rows += 1;
            let (_, gene) = isoforms_by_id
                .get(isoform_id.as_str())
                .expect("assignment isoforms validated above");
            joined_rows += 1;
            joined_reads.insert(observation.key.read_id.as_str());

            let universe_key = SiteUniverseKey {
                assay_id: input.assay_id.clone(),
                gene: gene.clone(),
                site: observation.key.site.clone(),
            };
            match universe.get(&universe_key) {
                Some(existing) if existing != &observation.context => {
                    anyhow::bail!(
                        "conflicting context at assay/gene/site {:?}: {:?} vs {:?}",
                        universe_key,
                        existing,
                        observation.context
                    );
                }
                Some(_) => {}
                None => {
                    universe.insert(universe_key, observation.context.clone());
                }
            }

            let group = observation_groups
                .entry(ObservationGroupKey {
                    assay_id: input.assay_id.clone(),
                    sample: input.sample.clone(),
                    gene: gene.clone(),
                    isoform_id: isoform_id.clone(),
                    site: observation.key.site.clone(),
                })
                .or_default();
            let group = if let Some(&reason) = audit.excluded.get(observation.key.read_id.as_str())
            {
                let modified = match observation.observation_state {
                    ObservationState::ExplicitProbability => {
                        observation.probability.map(|p| p >= threshold)
                    }
                    ObservationState::ImplicitBelowEmissionThreshold if implicit_callable => {
                        Some(false)
                    }
                    _ => None,
                };
                if modified.is_some() {
                    group.callable_by_reason.add(reason);
                }
                if let (Exclusion::Shared, Some(tied)) = (reason, &mut audit.tied) {
                    tied.observe(&observation.key.read_id, &observation.key.site, modified);
                }
                &mut group.excluded
            } else {
                &mut group.included
            };
            match observation.observation_state {
                ObservationState::ExplicitProbability => {
                    let probability = observation
                        .probability
                        .expect("validated explicit probability");
                    group.explicit += 1;
                    group.explicit_probability_sum += probability;
                    if probability >= threshold {
                        group.explicit_modified += 1;
                    }
                }
                ObservationState::ImplicitBelowEmissionThreshold => group.implicit += 1,
                ObservationState::Unknown => group.unknown += 1,
            }
        }

        // Check the original join and the retained population separately. Well
        // covered ambiguous reads must not hide a bad join among retained reads.
        let mut excluded_reads = ExcludedCounts::default();
        for &reason in audit.excluded.values() {
            excluded_reads.add(reason);
        }
        let retained_reads = assigned_reads - excluded_reads.total();
        let retained_joined_reads = joined_reads
            .iter()
            .filter(|&&read| !audit.excluded.contains_key(read))
            .count() as u64;
        let retained_read_join_rate =
            (retained_reads > 0).then(|| join_rate(retained_joined_reads, retained_reads));
        let read_join_rate = join_rate(joined_reads.len() as u64, assigned_reads);
        let observation_join_rate =
            join_rate(joined_rows, input.observations.observations.len() as u64);
        let lowest_join =
            retained_read_join_rate.map_or(read_join_rate, |rate| rate.min(read_join_rate));
        if lowest_join < options.min_read_join_rate
            && !(report_empty_assignments && assigned_reads == 0)
        {
            low_join.insert((input.sample.clone(), input.assay_id.clone()));
            if !options.allow_low_join {
                anyhow::bail!(
                    "sample {:?}, assay {:?} {}read join rate {:.6} is below minimum {:.6}; use --allow-low-global-join to emit ineligible rows",
                    input.sample,
                    input.assay_id,
                    if lowest_join < read_join_rate { "retained " } else { "" },
                    lowest_join,
                    options.min_read_join_rate
                );
            }
        }
        join_qc.push(JoinQcRow {
            assay_id: input.assay_id.clone(),
            analysis_threshold: threshold,
            sample: input.sample.clone(),
            input_rows: input.observations.input_rows,
            valid_rows: input.observations.observations.len(),
            projected_rows: input.observations.observations.len(),
            joined_rows: joined_rows as usize,
            joined_reads: joined_reads.len(),
            assigned_reads: assigned_reads as usize,
            read_join_rate,
            assignment_basis: audit.basis,
            excluded_reads,
            retained_reads,
            retained_joined_reads,
            retained_read_join_rate,
            observation_join_rate,
            unknown_read,
            unknown_sample: 0,
            unknown_isoform: 0,
            duplicate_exact: input.observations.duplicate_exact,
            duplicate_conflict: 0,
            unprojectable: 0,
            invalid_probability: 0,
            candidate_observations_complete: input.metadata.candidate_observations_complete,
        });
        if let Some(tied) = &mut audit.tied {
            tied.finish();
        }
        audits.insert((input.sample.clone(), input.assay_id.clone()), audit);
    }
    join_qc.sort_by(|left, right| {
        left.assay_id
            .cmp(&right.assay_id)
            .then_with(|| left.sample.cmp(&right.sample))
    });
    let site_join_qc = site_join_counts
        .iter()
        .map(|(key, counts)| {
            let observation_join_rate = join_rate(counts.joined_rows, counts.input_rows);
            SiteJoinQcRow {
                assay_id: key.assay_id.clone(),
                sample: key.sample.clone(),
                site_id: key.site.site_id(),
                site: key.site.clone(),
                input_rows: counts.input_rows,
                joined_rows: counts.joined_rows,
                observation_join_rate,
                passes_min_join_rate: observation_join_rate >= options.min_read_join_rate,
            }
        })
        .collect::<Vec<_>>();

    let mut exact_coverage_inputs = HashSet::new();
    let mut coverage_counts: HashMap<ObservationGroupKey, CoverageCounts> = HashMap::new();
    let mut coverage_site_index: BTreeMap<CoverageSiteIndexKey, Vec<ModSiteKey>> = BTreeMap::new();
    for key in universe.keys() {
        coverage_site_index
            .entry(CoverageSiteIndexKey {
                assay_id: key.assay_id.clone(),
                gene: key.gene.clone(),
                chrom: key.site.chrom.clone(),
                strand: key.site.strand,
            })
            .or_default()
            .push(key.site.clone());
    }
    for sites in coverage_site_index.values_mut() {
        sites.sort();
    }

    for input in mod_inputs {
        let Some(coverage) = input.coverage.as_ref() else {
            continue;
        };
        exact_coverage_inputs.insert((input.sample.clone(), input.assay_id.clone()));
        let audit = &audits[&(input.sample.clone(), input.assay_id.clone())];
        for read in &coverage.reads {
            let Some(isoform_id) = assignments.get(&read.read_id) else {
                continue;
            };
            let excluded = audit.excluded.contains_key(read.read_id.as_str());
            let (isoform, gene) = isoforms_by_id
                .get(isoform_id.as_str())
                .expect("assignment isoforms validated above");
            if read.chrom != isoform.chrom || read.strand != isoform.strand {
                anyhow::bail!(
                    "coverage alignment for read {:?} is {}:{} but assigned isoform {:?} is {}:{}",
                    read.read_id,
                    read.chrom,
                    read.strand.as_char(),
                    isoform_id,
                    isoform.chrom,
                    isoform.strand.as_char()
                );
            }
            let index_key = CoverageSiteIndexKey {
                assay_id: input.assay_id.clone(),
                gene: gene.clone(),
                chrom: read.chrom.clone(),
                strand: read.strand,
            };
            let Some(sites) = coverage_site_index.get(&index_key) else {
                continue;
            };
            for block in &read.match_blocks {
                let start = sites.partition_point(|site| site.pos0 < block.start.get());
                let end = sites.partition_point(|site| site.pos0 < block.end.get());
                for site in &sites[start..end] {
                    let counts = coverage_counts
                        .entry(ObservationGroupKey {
                            assay_id: input.assay_id.clone(),
                            sample: input.sample.clone(),
                            gene: gene.clone(),
                            isoform_id: isoform_id.clone(),
                            site: site.clone(),
                        })
                        .or_default();
                    if excluded {
                        counts.excluded += 1;
                    } else {
                        counts.included += 1;
                    }
                }
            }
        }
    }

    let mut excluded_reads = Vec::new();
    for ((sample, assay_id), audit) in &mut audits {
        excluded_reads.extend(audit.excluded.drain().map(|(id, reason)| ExcludedRead {
            assay_id: assay_id.clone(),
            sample: sample.clone(),
            read_id: id.to_owned(),
            reason: reason.as_str(),
        }));
    }
    excluded_reads.sort_unstable();

    let mut sites = Vec::new();
    for (universe_key, context) in universe {
        let metadata = representative_metadata[universe_key.assay_id.as_str()];
        let threshold = options.analysis_thresholds[&universe_key.assay_id];
        let flank = context_flank(context.as_deref(), &metadata.candidate_rule);
        let gene_isoforms = &isoforms_by_gene[&universe_key.gene];
        for sample in &assay_samples[&universe_key.assay_id] {
            let sample_row = samples_by_id[sample.as_str()];
            let sample_metadata =
                metadata_by_sample_assay[&(sample.clone(), universe_key.assay_id.clone())];
            let audit = &audits[&(sample.clone(), universe_key.assay_id.clone())];
            for isoform in gene_isoforms {
                let group_key = ObservationGroupKey {
                    assay_id: universe_key.assay_id.clone(),
                    sample: sample.clone(),
                    gene: universe_key.gene.clone(),
                    isoform_id: isoform.name.clone(),
                    site: universe_key.site.clone(),
                };
                let group = observation_groups.get(&group_key);
                let counts = group.map(|g| &g.included);
                let structural_state = classify_site(isoform, &universe_key.site, flank);
                let reference_mismatch = options
                    .reference_bases
                    .as_ref()
                    .map(|bases| {
                        bases
                            .get(&universe_key.site)
                            .copied()
                            .with_context(|| {
                                format!(
                                    "reference base was not loaded for observed site {:?}",
                                    universe_key.site
                                )
                            })
                            .map(|base| {
                                !reference_base_matches_mod_code(base, &universe_key.site.mod_code)
                            })
                    })
                    .transpose()?
                    .unwrap_or(false);
                let site_state = if matches!(
                    structural_state,
                    SiteState::Present | SiteState::ContextDependent
                ) && reference_mismatch
                {
                    SiteState::ReferenceBaseMismatch
                } else {
                    structural_state
                };
                let explicit = counts.map_or(0, |value| value.explicit);
                let explicit_modified = counts.map_or(0, |value| value.explicit_modified);
                let explicit_probability_sum =
                    counts.map_or(0.0, |value| value.explicit_probability_sum);
                let implicit = counts.map_or(0, |value| value.implicit);
                let source_unknown = counts.map_or(0, |value| value.unknown);
                let n_candidate = explicit + implicit + source_unknown;
                let has_exact_coverage = exact_coverage_inputs
                    .contains(&(sample.clone(), universe_key.assay_id.clone()));
                let coverage = coverage_counts.get(&group_key);
                let n_covering = has_exact_coverage.then(|| coverage.map_or(0, |n| n.included));
                let n_excluded_covering =
                    has_exact_coverage.then(|| coverage.map_or(0, |n| n.excluded));
                if n_covering.is_some_and(|covering| n_candidate > covering) {
                    anyhow::bail!(
                        "candidate observations exceed exact coverage for sample {:?}, isoform {:?}, site {:?}: candidates={n_candidate}, covering={}",
                        sample,
                        isoform.name,
                        universe_key.site,
                        n_covering.expect("checked above")
                    );
                }

                let site_can_be_called =
                    matches!(site_state, SiteState::Present | SiteState::ContextDependent);
                let implicit_callable =
                    site_can_be_called && implicit_is_callable(sample_metadata, threshold);
                let (n_modified, explicit_unmodified) = if site_can_be_called {
                    (explicit_modified, explicit - explicit_modified)
                } else {
                    (0, 0)
                };
                let n_unmodified =
                    explicit_unmodified + if implicit_callable { implicit } else { 0 };
                let n_callable = n_modified + n_unmodified;
                let n_unknown = n_candidate - n_callable;
                debug_assert_eq!(n_candidate, n_callable + n_unknown);
                let n_not_candidate = n_covering.map(|covering| covering - n_candidate);
                let candidate_rate = n_covering
                    .filter(|&covering| covering > 0)
                    .map(|covering| n_candidate as f64 / covering as f64);
                let callable_rate = n_covering
                    .filter(|&covering| covering > 0)
                    .map(|covering| n_callable as f64 / covering as f64);

                let mean_probability = if site_can_be_called && explicit > 0 {
                    Some(explicit_probability_sum / explicit as f64)
                } else {
                    None
                };
                let join_is_low =
                    low_join.contains(&(sample.clone(), universe_key.assay_id.clone()));
                let denominator_is_known =
                    source_unknown == 0 && (implicit == 0 || implicit_callable);
                let excluded = group.map(|g| &g.excluded);
                let n_excluded_assigned = audit
                    .excluded_by_isoform
                    .get(isoform.name.as_str())
                    .copied()
                    .unwrap_or_default();
                let n_excluded_candidate =
                    excluded.map_or(0, |c| c.explicit + c.implicit + c.unknown);
                if n_excluded_covering.is_some_and(|n| n_excluded_candidate > n) {
                    anyhow::bail!("excluded candidates exceed exact coverage for {group_key:?}");
                }
                let callable_by_reason = if site_can_be_called {
                    group.map_or_else(ExcludedCounts::default, |g| g.callable_by_reason)
                } else {
                    ExcludedCounts::default()
                };
                let n_excluded_callable = callable_by_reason.total();
                let n_excluded_modified = if site_can_be_called {
                    excluded.map_or(0, |c| c.explicit_modified)
                } else {
                    0
                };
                let all_callable = n_callable + n_excluded_callable;
                let all_assigned_mod_fraction = (all_callable > 0
                    && denominator_is_known
                    && n_excluded_callable == n_excluded_candidate
                    && sample_metadata.candidate_observations_complete)
                    .then(|| (n_modified + n_excluded_modified) as f64 / all_callable as f64);
                let fraction_is_defined = n_callable > 0
                    && sample_metadata.candidate_observations_complete
                    && denominator_is_known
                    && site_can_be_called;
                let tied = audit
                    .tied
                    .as_ref()
                    .map(|index| index.at(&isoform.name, &universe_key.site, site_can_be_called));
                let n_tied_covering = tied.and_then(|(n, _)| has_exact_coverage.then_some(n));
                let n_tied_candidate = tied.map(|(_, calls)| calls.candidate);
                if n_tied_candidate
                    .zip(n_tied_covering)
                    .is_some_and(|(n, c)| n > c)
                {
                    anyhow::bail!("tied candidates exceed exact coverage for {group_key:?}");
                }
                let sensitivity = match (fraction_is_defined, n_covering, tied) {
                    (true, Some(covering), Some((tied_covering, calls))) => {
                        Some(super::sensitivity::extremes(
                            n_modified,
                            n_callable,
                            covering,
                            calls.modified,
                            calls.callable,
                            tied_covering,
                        ))
                    }
                    _ => None,
                };
                let assignment_qc = AssignmentQc {
                    basis: audit.basis,
                    n_excluded_assigned,
                    n_excluded_covering,
                    n_excluded_candidate,
                    n_excluded_callable,
                    n_excluded_modified,
                    n_shared_callable: callable_by_reason.shared,
                    n_gene_tie_callable: callable_by_reason.gene_tie,
                    n_unverified_callable: callable_by_reason.unverified,
                    n_weak_structure_callable: callable_by_reason.weak_structure,
                    all_assigned_mod_fraction,
                    n_tied_covering,
                    n_tied_candidate,
                    n_tied_callable: tied.map(|(_, calls)| calls.callable),
                    n_tied_modified: tied.map(|(_, calls)| calls.modified),
                    sensitivity_low: sensitivity.map(|v| v.0),
                    sensitivity_high: sensitivity.map(|v| v.1),
                };
                let strict = options.eligibility_profile == EligibilityProfile::Strict;
                let reason = match site_state {
                    SiteState::StructurallyAbsent => EligibilityReason::SiteAbsent,
                    SiteState::ContextDependent => EligibilityReason::ContextDependent,
                    SiteState::ReferenceBaseMismatch => EligibilityReason::ReferenceBaseMismatch,
                    SiteState::Unprojectable => EligibilityReason::Unprojectable,
                    SiteState::Present if !sample_metadata.candidate_observations_complete => {
                        EligibilityReason::IncompleteCandidateUniverse
                    }
                    SiteState::Present if join_is_low => EligibilityReason::JoinRateLow,
                    SiteState::Present if !denominator_is_known => {
                        EligibilityReason::UnknownDenominator
                    }
                    SiteState::Present if strict && !has_exact_coverage => {
                        EligibilityReason::CoverageUnavailable
                    }
                    SiteState::Present if strict && options.reference_bases.is_none() => {
                        EligibilityReason::ReferenceUnvalidated
                    }
                    SiteState::Present
                        if strict
                            && sample_metadata.caller.eq_ignore_ascii_case("dorado")
                            && sample_metadata.provenance_status
                                != ProvenanceStatus::VerifiedFromPg =>
                    {
                        EligibilityReason::ProvenanceUnverified
                    }
                    SiteState::Present
                        if n_covering.unwrap_or(n_candidate) == 0
                            && (n_excluded_covering.unwrap_or(n_excluded_candidate) > 0
                                || n_tied_covering.or(n_tied_candidate).unwrap_or(0) > 0) =>
                    {
                        EligibilityReason::UnresolvedAssignment
                    }
                    SiteState::Present
                        if strict
                            && n_covering.expect("strict exact coverage checked above")
                                < options.min_covering =>
                    {
                        EligibilityReason::LowCovering
                    }
                    SiteState::Present if n_callable < options.min_callable => {
                        EligibilityReason::LowCallable
                    }
                    SiteState::Present
                        if strict
                            && candidate_rate.expect("strict positive coverage checked above")
                                < options.min_candidate_rate =>
                    {
                        EligibilityReason::LowCandidateRate
                    }
                    SiteState::Present
                        if strict
                            && callable_rate.expect("strict positive coverage checked above")
                                < options.min_callable_rate =>
                    {
                        EligibilityReason::LowCallableRate
                    }
                    SiteState::Present => EligibilityReason::Ok,
                };
                let mod_fraction =
                    fraction_is_defined.then(|| n_modified as f64 / n_callable as f64);
                let (ci_low, ci_high) = if fraction_is_defined {
                    wilson_interval(n_modified, n_callable)
                        .map(|(low, high)| (Some(low), Some(high)))
                        .unwrap_or((None, None))
                } else {
                    (None, None)
                };
                sites.push(IsoformModSiteRow {
                    assay_id: universe_key.assay_id.clone(),
                    analysis_threshold: threshold,
                    sample: sample.clone(),
                    group: sample_row.group.clone(),
                    gene: universe_key.gene.clone(),
                    isoform_id: isoform.name.clone(),
                    site_id: universe_key.site.site_id(),
                    site: universe_key.site.clone(),
                    context: context.clone(),
                    site_state,
                    coverage_basis: if has_exact_coverage {
                        CoverageBasis::BamExact
                    } else {
                        CoverageBasis::Unavailable
                    },
                    eligibility_profile: options.eligibility_profile,
                    n_assigned: n_assigned
                        .get(&(sample.clone(), isoform.name.clone()))
                        .copied()
                        .unwrap_or(0)
                        - n_excluded_assigned,
                    n_covering,
                    n_not_candidate,
                    n_candidate,
                    candidate_rate,
                    n_callable,
                    callable_rate,
                    n_modified,
                    n_unmodified,
                    n_unknown,
                    mod_fraction,
                    mean_probability,
                    ci_low,
                    ci_high,
                    assignment_qc,
                    eligibility_reason: reason,
                });
            }
        }
    }
    sites.sort_by(|left, right| {
        left.assay_id
            .cmp(&right.assay_id)
            .then_with(|| left.sample.cmp(&right.sample))
            .then_with(|| left.gene.cmp(&right.gene))
            .then_with(|| left.isoform_id.cmp(&right.isoform_id))
            .then_with(|| left.site.cmp(&right.site))
    });
    let design = sites
        .iter()
        .map(|row| IsoformModDesignRow {
            assay_id: row.assay_id.clone(),
            analysis_threshold: row.analysis_threshold,
            sample: row.sample.clone(),
            group: row.group.clone(),
            gene: row.gene.clone(),
            site_id: row.site_id.clone(),
            mod_code: row.site.mod_code.clone(),
            isoform_id: row.isoform_id.clone(),
            n_modified: row.n_modified,
            n_unmodified: row.n_unmodified,
            mod_fraction: row
                .eligibility_reason
                .is_eligible()
                .then_some(row.mod_fraction)
                .flatten(),
            eligibility_reason: row.eligibility_reason,
        })
        .collect();

    Ok(AggregateResult {
        join_qc,
        site_join_qc,
        excluded_reads,
        sites,
        design,
    })
}

fn optional<T: ToString>(value: Option<T>) -> String {
    value
        .map(|value| value.to_string())
        .unwrap_or_else(|| "NA".to_owned())
}

/// Write join/QC rows as deterministic TSV.
pub fn write_join_qc_tsv<W: Write>(writer: W, rows: &[JoinQcRow]) -> anyhow::Result<()> {
    write_join_qc_with_scope(writer, rows, None, 0.0)
}

pub(crate) fn write_join_qc_with_scope<W: Write>(
    writer: W,
    rows: &[JoinQcRow],
    scope: Option<&str>,
    minimum: f64,
) -> anyhow::Result<()> {
    let mut output = WriterBuilder::new()
        .delimiter(b'\t')
        .has_headers(false)
        .from_writer(writer);
    let mut header = vec![
        "assay_id",
        "analysis_threshold",
        "sample",
        "input_rows",
        "valid_rows",
        "projected_rows",
        "joined_rows",
        "joined_reads",
        "assigned_reads",
        "read_join_rate",
        "observation_join_rate",
        "unknown_read",
        "unknown_sample",
        "unknown_isoform",
        "duplicate_exact",
        "duplicate_conflict",
        "unprojectable",
        "invalid_probability",
        "candidate_observations_complete",
    ];
    if scope.is_some() {
        header.extend(["input_scope", "join_status", "qc_schema_version"]);
    }
    header.extend([
        "assignment_basis",
        "retained_reads",
        "retained_joined_reads",
        "retained_read_join_rate",
        "excluded_shared_reads",
        "excluded_gene_tie_reads",
        "excluded_unverified_reads",
        "excluded_weak_structure_reads",
    ]);
    output.write_record(header)?;
    for row in rows {
        let mut values = vec![
            row.assay_id.clone(),
            row.analysis_threshold.to_string(),
            row.sample.clone(),
            row.input_rows.to_string(),
            row.valid_rows.to_string(),
            row.projected_rows.to_string(),
            row.joined_rows.to_string(),
            row.joined_reads.to_string(),
            row.assigned_reads.to_string(),
            if scope.is_some() && row.assigned_reads == 0 {
                "NA".to_owned()
            } else {
                row.read_join_rate.to_string()
            },
            row.observation_join_rate.to_string(),
            row.unknown_read.to_string(),
            row.unknown_sample.to_string(),
            row.unknown_isoform.to_string(),
            row.duplicate_exact.to_string(),
            row.duplicate_conflict.to_string(),
            row.unprojectable.to_string(),
            row.invalid_probability.to_string(),
            row.candidate_observations_complete.to_string(),
        ];
        if let Some(scope) = scope {
            values.extend([
                scope.to_owned(),
                if row.assigned_reads == 0 {
                    "no_assigned_reads"
                } else if row.read_join_rate < minimum
                    || row
                        .retained_read_join_rate
                        .is_some_and(|rate| rate < minimum)
                {
                    "low_join"
                } else if row.retained_reads == 0 {
                    "no_retained_reads"
                } else {
                    "ok"
                }
                .to_owned(),
                "2".to_owned(),
            ]);
        }
        values.extend([
            row.assignment_basis.to_owned(),
            row.retained_reads.to_string(),
            row.retained_joined_reads.to_string(),
            optional(row.retained_read_join_rate),
            row.excluded_reads.shared.to_string(),
            row.excluded_reads.gene_tie.to_string(),
            row.excluded_reads.unverified.to_string(),
            row.excluded_reads.weak_structure.to_string(),
        ]);
        output.write_record(values)?;
    }
    output.flush().context("flush modification join QC")?;
    Ok(())
}

/// Write site-local join/QC rows as deterministic TSV.
pub fn write_site_join_qc_tsv<W: Write>(writer: W, rows: &[SiteJoinQcRow]) -> anyhow::Result<()> {
    let mut output = WriterBuilder::new()
        .delimiter(b'\t')
        .has_headers(false)
        .from_writer(writer);
    output.write_record([
        "assay_id",
        "sample",
        "site_id",
        "chrom",
        "pos0",
        "strand",
        "mod_code",
        "input_rows",
        "joined_rows",
        "observation_join_rate",
        "passes_min_join_rate",
    ])?;
    for row in rows {
        output.write_record([
            row.assay_id.clone(),
            row.sample.clone(),
            row.site_id.clone(),
            row.site.chrom.clone(),
            row.site.pos0.to_string(),
            row.site.strand.as_char().to_string(),
            row.site.mod_code.clone(),
            row.input_rows.to_string(),
            row.joined_rows.to_string(),
            row.observation_join_rate.to_string(),
            row.passes_min_join_rate.to_string(),
        ])?;
    }
    output
        .flush()
        .context("flush modification site-local join QC")?;
    Ok(())
}

/// Write one row for every excluded molecule and assay, including reads without observations.
pub fn write_excluded_reads_tsv<W: Write>(writer: W, rows: &[ExcludedRead]) -> anyhow::Result<()> {
    let mut output = WriterBuilder::new().delimiter(b'\t').from_writer(writer);
    output.write_record(["assay_id", "sample", "read_id", "reason"])?;
    for row in rows {
        output.write_record([&row.assay_id, &row.sample, &row.read_id, row.reason])?;
    }
    output.flush().context("flush modification exclusions")
}

/// Write complete sample/isoform/site rows as deterministic TSV.
pub fn write_isoform_mod_sites_tsv<W: Write>(
    writer: W,
    rows: &[IsoformModSiteRow],
) -> anyhow::Result<()> {
    let mut output = WriterBuilder::new()
        .delimiter(b'\t')
        .has_headers(false)
        .from_writer(writer);
    output.write_record(super::site_summary::site_columns())?;
    for row in rows {
        output.write_record([
            row.assay_id.clone(),
            row.analysis_threshold.to_string(),
            row.sample.clone(),
            optional(row.group.clone()),
            row.gene.clone(),
            row.isoform_id.clone(),
            row.site_id.clone(),
            row.site.chrom.clone(),
            row.site.pos0.to_string(),
            row.site.strand.as_char().to_string(),
            row.site.mod_code.clone(),
            optional(row.context.clone()),
            row.site_state.to_string(),
            row.coverage_basis.to_string(),
            row.eligibility_profile.to_string(),
            row.n_assigned.to_string(),
            optional(row.n_covering),
            optional(row.n_not_candidate),
            row.n_candidate.to_string(),
            optional(row.candidate_rate),
            row.n_callable.to_string(),
            optional(row.callable_rate),
            row.n_modified.to_string(),
            row.n_unmodified.to_string(),
            row.n_unknown.to_string(),
            optional(row.mod_fraction),
            optional(row.mean_probability),
            optional(row.ci_low),
            optional(row.ci_high),
            if row.eligibility_reason.is_eligible() {
                "eligible"
            } else {
                "ineligible"
            }
            .to_owned(),
            row.eligibility_reason.to_string(),
            row.assignment_qc.basis.to_owned(),
            row.assignment_qc.n_excluded_assigned.to_string(),
            optional(row.assignment_qc.n_excluded_covering),
            row.assignment_qc.n_excluded_candidate.to_string(),
            row.assignment_qc.n_excluded_callable.to_string(),
            row.assignment_qc.n_excluded_modified.to_string(),
            row.assignment_qc.n_shared_callable.to_string(),
            row.assignment_qc.n_gene_tie_callable.to_string(),
            row.assignment_qc.n_unverified_callable.to_string(),
            row.assignment_qc.n_weak_structure_callable.to_string(),
            optional(row.assignment_qc.all_assigned_mod_fraction),
            optional(row.assignment_qc.n_tied_covering),
            optional(row.assignment_qc.n_tied_candidate),
            optional(row.assignment_qc.n_tied_callable),
            optional(row.assignment_qc.n_tied_modified),
            optional(row.assignment_qc.sensitivity_low),
            optional(row.assignment_qc.sensitivity_high),
        ])?;
    }
    output.flush().context("flush isoform modification sites")?;
    Ok(())
}

/// Write compact comparison-ready integer counts as deterministic TSV.
pub fn write_isoform_mod_design_tsv<W: Write>(
    writer: W,
    rows: &[IsoformModDesignRow],
) -> anyhow::Result<()> {
    let mut output = WriterBuilder::new()
        .delimiter(b'\t')
        .has_headers(false)
        .from_writer(writer);
    output.write_record([
        "assay_id",
        "analysis_threshold",
        "sample",
        "group",
        "gene",
        "site_id",
        "mod_code",
        "isoform_id",
        "n_modified",
        "n_unmodified",
        "mod_fraction",
        "eligibility",
        "eligibility_reason",
    ])?;
    for row in rows {
        output.write_record([
            row.assay_id.clone(),
            row.analysis_threshold.to_string(),
            row.sample.clone(),
            optional(row.group.clone()),
            row.gene.clone(),
            row.site_id.clone(),
            row.mod_code.clone(),
            row.isoform_id.clone(),
            row.n_modified.to_string(),
            row.n_unmodified.to_string(),
            optional(row.mod_fraction),
            if row.eligibility_reason.is_eligible() {
                "eligible"
            } else {
                "ineligible"
            }
            .to_owned(),
            row.eligibility_reason.to_string(),
        ])?;
    }
    output
        .flush()
        .context("flush isoform modification design")?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use crate::io::coverage::{BamCoverageResult, ReadCoverage};
    use crate::io::mod_calls::ObservationReadResult;
    use crate::model::{Bed12Attrs, Interval};
    use crate::modification::{ModObservation, ModObservationKey, MODIFICATION_SCHEMA_VERSION};

    use super::*;

    fn transcript(name: &str, gene: &str, exons: &[(u32, u32)]) -> Transcript {
        let intervals = exons
            .iter()
            .map(|&(start, end)| Interval::new(Coord::new(start), Coord::new(end)).unwrap())
            .collect::<Vec<_>>();
        Transcript::new(
            "chr1".to_owned(),
            Strand::Plus,
            intervals[0].start,
            intervals.last().unwrap().end,
            name.to_owned(),
            intervals,
            Bed12Attrs {
                score: 0,
                thick_start: Coord::new(exons[0].0),
                thick_end: Coord::new(exons.last().unwrap().1),
                item_rgb: "0".to_owned(),
                extra_fields: vec![
                    "none".to_owned(),
                    "none".to_owned(),
                    "none".to_owned(),
                    "none".to_owned(),
                    "isoform".to_owned(),
                    gene.to_owned(),
                    "none".to_owned(),
                    "none".to_owned(),
                ],
            },
        )
        .unwrap()
    }

    fn metadata(complete: bool) -> AssayMetadata {
        AssayMetadata {
            schema_version: MODIFICATION_SCHEMA_VERSION,
            assay_id: "a1".to_owned(),
            caller: "test".to_owned(),
            caller_version: "1".to_owned(),
            model_id: "model".to_owned(),
            chemistry: "RNA004".to_owned(),
            candidate_rule: "DRACH".to_owned(),
            source_emission_threshold: Some(0.1),
            source_site_filter: "none".to_owned(),
            candidate_observations_complete: complete,
            provenance_status: ProvenanceStatus::UserDeclared,
            dorado_provenance: None,
            implicit_skip_policy: ImplicitSkipPolicy::LowProbability,
            coordinate_source: "genome".to_owned(),
            read_id_mapping: "test".to_owned(),
            source_files: Vec::new(),
        }
    }

    fn observation(
        read: &str,
        pos0: u32,
        state: ObservationState,
        probability: Option<f64>,
    ) -> ModObservation {
        ModObservation {
            key: ModObservationKey {
                assay_id: "a1".to_owned(),
                sample: "S1".to_owned(),
                read_id: read.to_owned(),
                site: ModSiteKey {
                    chrom: "chr1".to_owned(),
                    pos0,
                    strand: Strand::Plus,
                    mod_code: "A+a".to_owned(),
                },
            },
            probability,
            observation_state: state,
            context: Some("DRACH".to_owned()),
            source_transcript_id: None,
            source_pos0: None,
        }
    }

    fn run(complete: bool) -> AggregateResult {
        let samples = vec![SampleRow {
            sample: "S1".to_owned(),
            group: Some("control".to_owned()),
            reads: "unused.bed".into(),
        }];
        let isoforms = vec![
            transcript("iso1", "GENE1", &[(100, 120), (200, 220)]),
            transcript("iso2", "GENE1", &[(100, 120), (300, 320)]),
        ];
        let assignments = vec![
            ("S1::r1".to_owned(), "iso1".to_owned()),
            ("S1::r2".to_owned(), "iso1".to_owned()),
            ("S1::r3".to_owned(), "iso1".to_owned()),
        ];
        let observations = vec![
            observation(
                "S1::r1",
                110,
                ObservationState::ExplicitProbability,
                Some(0.9),
            ),
            observation(
                "S1::r2",
                110,
                ObservationState::ExplicitProbability,
                Some(0.2),
            ),
            observation("S1::r3", 110, ObservationState::Unknown, None),
            observation(
                "S1::r1",
                210,
                ObservationState::ImplicitBelowEmissionThreshold,
                None,
            ),
        ];
        let inputs = vec![ModSampleInput {
            sample: "S1".to_owned(),
            assay_id: "a1".to_owned(),
            metadata: metadata(complete),
            observations: ObservationReadResult {
                input_rows: observations.len(),
                duplicate_exact: 0,
                observations,
            },
            coverage: None,
        }];
        aggregate_modifications(
            &samples,
            &isoforms,
            &assignments,
            &inputs,
            &AggregateOptions {
                analysis_thresholds: BTreeMap::from([("a1".to_owned(), 0.5)]),
                min_callable: 1,
                min_read_join_rate: 1.0,
                allow_low_join: false,
                reference_bases: None,
                ..AggregateOptions::default()
            },
        )
        .unwrap()
    }

    #[test]
    fn exact_bam_coverage_counts_assigned_reads_independently_of_candidates() {
        let samples = vec![SampleRow {
            sample: "S1".to_owned(),
            group: None,
            reads: "unused.bed".into(),
        }];
        let isoforms = vec![transcript("iso1", "GENE1", &[(100, 120)])];
        let assignments = vec![
            ("S1::r1".to_owned(), "iso1".to_owned()),
            ("S1::r2".to_owned(), "iso1".to_owned()),
        ];
        let coverage = BamCoverageResult {
            reads: vec![
                ReadCoverage {
                    read_id: "S1::r1".to_owned(),
                    chrom: "chr1".to_owned(),
                    strand: Strand::Plus,
                    match_blocks: vec![Interval::new(Coord::new(100), Coord::new(120)).unwrap()],
                    aligned_exons: vec![Interval::new(Coord::new(100), Coord::new(120)).unwrap()],
                },
                ReadCoverage {
                    read_id: "S1::r2".to_owned(),
                    chrom: "chr1".to_owned(),
                    strand: Strand::Plus,
                    match_blocks: vec![Interval::new(Coord::new(105), Coord::new(115)).unwrap()],
                    aligned_exons: vec![Interval::new(Coord::new(105), Coord::new(115)).unwrap()],
                },
            ],
            total_records: 2,
            ..BamCoverageResult::default()
        };
        let inputs = vec![ModSampleInput {
            sample: "S1".to_owned(),
            assay_id: "a1".to_owned(),
            metadata: metadata(true),
            observations: ObservationReadResult {
                input_rows: 1,
                duplicate_exact: 0,
                observations: vec![observation(
                    "S1::r1",
                    110,
                    ObservationState::ExplicitProbability,
                    Some(0.9),
                )],
            },
            coverage: Some(coverage),
        }];
        let result = aggregate_modifications(
            &samples,
            &isoforms,
            &assignments,
            &inputs,
            &AggregateOptions {
                analysis_thresholds: BTreeMap::from([("a1".to_owned(), 0.5)]),
                min_callable: 1,
                min_read_join_rate: 0.0,
                allow_low_join: false,
                reference_bases: None,
                ..AggregateOptions::default()
            },
        )
        .unwrap();
        assert_eq!(result.sites.len(), 1);
        assert_eq!(result.sites[0].coverage_basis, CoverageBasis::BamExact);
        assert_eq!(result.sites[0].n_assigned, 2);
        assert_eq!(result.sites[0].n_covering, Some(2));
        assert_eq!(result.sites[0].n_candidate, 1);
    }

    #[test]
    fn wilson_interval_contains_boundary_fractions_exactly() {
        assert_eq!(wilson_interval(0, 3).unwrap().0, 0.0);
        assert_eq!(wilson_interval(3, 3).unwrap().1, 1.0);
    }

    #[test]
    fn aggregation_distinguishes_zero_na_unknown_and_structural_absence() {
        let result = run(true);
        let shared_iso1 = result
            .sites
            .iter()
            .find(|row| row.isoform_id == "iso1" && row.site.pos0 == 110)
            .unwrap();
        assert_eq!(
            (
                shared_iso1.n_candidate,
                shared_iso1.n_callable,
                shared_iso1.n_modified,
                shared_iso1.n_unmodified,
                shared_iso1.n_unknown
            ),
            (3, 2, 1, 1, 1)
        );
        assert_eq!(shared_iso1.mod_fraction, None);
        assert_eq!(
            shared_iso1.eligibility_reason,
            EligibilityReason::UnknownDenominator
        );

        let shared_iso2 = result
            .sites
            .iter()
            .find(|row| row.isoform_id == "iso2" && row.site.pos0 == 110)
            .unwrap();
        assert_eq!(shared_iso2.n_callable, 0);
        assert_eq!(shared_iso2.mod_fraction, None);
        assert_eq!(
            shared_iso2.eligibility_reason,
            EligibilityReason::LowCallable
        );

        let specific_iso1 = result
            .sites
            .iter()
            .find(|row| row.isoform_id == "iso1" && row.site.pos0 == 210)
            .unwrap();
        assert_eq!(specific_iso1.n_callable, 1);
        assert_eq!(specific_iso1.n_modified, 0);
        assert_eq!(specific_iso1.mod_fraction, Some(0.0));

        let absent_iso2 = result
            .sites
            .iter()
            .find(|row| row.isoform_id == "iso2" && row.site.pos0 == 210)
            .unwrap();
        assert_eq!(absent_iso2.site_state, SiteState::StructurallyAbsent);
        assert_eq!(absent_iso2.mod_fraction, None);
        assert_eq!(
            absent_iso2.eligibility_reason,
            EligibilityReason::SiteAbsent
        );
    }

    #[test]
    fn junction_adjacent_context_is_descriptive_but_ineligible() {
        let samples = vec![SampleRow {
            sample: "S1".to_owned(),
            group: None,
            reads: "unused".into(),
        }];
        let isoforms = vec![transcript("iso1", "GENE1", &[(100, 120), (200, 220)])];
        let assignments = vec![("S1::r1".to_owned(), "iso1".to_owned())];
        let inputs = vec![ModSampleInput {
            sample: "S1".to_owned(),
            assay_id: "a1".to_owned(),
            metadata: metadata(true),
            observations: ObservationReadResult {
                input_rows: 1,
                duplicate_exact: 0,
                observations: vec![observation(
                    "S1::r1",
                    100,
                    ObservationState::ExplicitProbability,
                    Some(0.9),
                )],
            },
            coverage: None,
        }];
        let result = aggregate_modifications(
            &samples,
            &isoforms,
            &assignments,
            &inputs,
            &AggregateOptions {
                analysis_thresholds: BTreeMap::from([("a1".to_owned(), 0.5)]),
                min_callable: 1,
                min_read_join_rate: 1.0,
                allow_low_join: false,
                reference_bases: None,
                ..AggregateOptions::default()
            },
        )
        .unwrap();

        let row = &result.sites[0];
        assert_eq!(row.site_state, SiteState::ContextDependent);
        assert_eq!((row.n_callable, row.n_modified), (1, 1));
        assert_eq!(row.mod_fraction, Some(1.0));
        assert_eq!(row.eligibility_reason, EligibilityReason::ContextDependent);
        assert_eq!(result.design[0].mod_fraction, None);
    }

    #[test]
    fn low_join_fails_by_default_or_emits_ineligible_rows_when_allowed() {
        let samples = vec![SampleRow {
            sample: "S1".to_owned(),
            group: None,
            reads: "unused".into(),
        }];
        let isoforms = vec![transcript("iso1", "GENE1", &[(100, 120)])];
        let assignments = vec![
            ("S1::r1".to_owned(), "iso1".to_owned()),
            ("S1::r2".to_owned(), "iso1".to_owned()),
        ];
        let observations = vec![
            observation(
                "S1::r1",
                110,
                ObservationState::ExplicitProbability,
                Some(0.9),
            ),
            observation(
                "S1::missing",
                110,
                ObservationState::ExplicitProbability,
                Some(0.1),
            ),
        ];
        let inputs = vec![ModSampleInput {
            sample: "S1".to_owned(),
            assay_id: "a1".to_owned(),
            metadata: metadata(true),
            observations: ObservationReadResult {
                input_rows: observations.len(),
                duplicate_exact: 0,
                observations,
            },
            coverage: None,
        }];
        let mut options = AggregateOptions {
            analysis_thresholds: BTreeMap::from([("a1".to_owned(), 0.5)]),
            min_callable: 1,
            min_read_join_rate: 0.75,
            allow_low_join: false,
            reference_bases: None,
            ..AggregateOptions::default()
        };

        let error = aggregate_modifications(&samples, &isoforms, &assignments, &inputs, &options)
            .unwrap_err()
            .to_string();
        assert!(error.contains("read join rate 0.500000"), "{error}");

        options.allow_low_join = true;
        let result =
            aggregate_modifications(&samples, &isoforms, &assignments, &inputs, &options).unwrap();
        assert_eq!(result.join_qc[0].read_join_rate, 0.5);
        assert_eq!(result.join_qc[0].assigned_reads, 2);
        assert_eq!(result.join_qc[0].joined_reads, 1);
        assert_eq!(result.join_qc[0].unknown_read, 1);
        assert_eq!(
            result.sites[0].eligibility_reason,
            EligibilityReason::JoinRateLow
        );
    }

    #[test]
    fn unassigned_site_observations_are_audited_without_gating_eligibility() {
        let samples = vec![SampleRow {
            sample: "S1".to_owned(),
            group: None,
            reads: "unused".into(),
        }];
        let isoforms = vec![transcript("iso1", "GENE1", &[(100, 320)])];
        let mut assignments = Vec::new();
        let mut observations = Vec::new();
        for index in 0..100 {
            let read = format!("S1::bulk-{index}");
            assignments.push((read.clone(), "iso1".to_owned()));
            observations.push(observation(
                &read,
                110,
                ObservationState::ExplicitProbability,
                Some(0.9),
            ));
        }
        assignments.push(("S1::local-joined".to_owned(), "iso1".to_owned()));
        observations.push(observation(
            "S1::local-joined",
            210,
            ObservationState::ExplicitProbability,
            Some(0.9),
        ));
        for index in 0..3 {
            observations.push(observation(
                &format!("S1::local-missing-{index}"),
                210,
                ObservationState::ExplicitProbability,
                Some(0.1),
            ));
        }
        observations.push(observation(
            "S1::zero-join",
            310,
            ObservationState::ExplicitProbability,
            Some(0.1),
        ));
        let inputs = vec![ModSampleInput {
            sample: "S1".to_owned(),
            assay_id: "a1".to_owned(),
            metadata: metadata(true),
            observations: ObservationReadResult {
                input_rows: observations.len(),
                duplicate_exact: 0,
                observations,
            },
            coverage: None,
        }];
        let result = aggregate_modifications(
            &samples,
            &isoforms,
            &assignments,
            &inputs,
            &AggregateOptions {
                analysis_thresholds: BTreeMap::from([("a1".to_owned(), 0.5)]),
                min_callable: 1,
                min_read_join_rate: 0.9,
                allow_low_join: false,
                reference_bases: None,
                ..AggregateOptions::default()
            },
        )
        .unwrap();

        assert!(result.join_qc[0].read_join_rate > 0.9);
        assert_eq!(result.join_qc[0].assigned_reads, 101);
        assert_eq!(result.join_qc[0].joined_reads, 101);
        let local = result
            .sites
            .iter()
            .find(|row| row.site.pos0 == 210)
            .unwrap();
        assert_eq!(local.eligibility_reason, EligibilityReason::Ok);
        let local_join = result
            .site_join_qc
            .iter()
            .find(|row| row.site.pos0 == 210)
            .unwrap();
        assert!(!local_join.passes_min_join_rate);
        assert_eq!(local_join.joined_rows, 1);
        assert_eq!(local_join.observation_join_rate, 0.25);
        let zero_join = result
            .site_join_qc
            .iter()
            .find(|row| row.site.pos0 == 310)
            .unwrap();
        assert_eq!(zero_join.joined_rows, 0);
        assert!(!zero_join.passes_min_join_rate);
    }

    #[test]
    fn unassigned_observation_reads_do_not_enter_the_join_rate_denominator() {
        let samples = vec![SampleRow {
            sample: "S1".to_owned(),
            group: None,
            reads: "unused".into(),
        }];
        let isoforms = vec![transcript("iso1", "GENE1", &[(100, 120)])];
        let assignments = vec![("S1::kept".to_owned(), "iso1".to_owned())];
        let mut observations = vec![observation(
            "S1::kept",
            110,
            ObservationState::ExplicitProbability,
            Some(0.9),
        )];
        for index in 0..20 {
            observations.push(observation(
                &format!("S1::downsampled-{index}"),
                110,
                ObservationState::ExplicitProbability,
                Some(0.1),
            ));
        }
        let inputs = vec![ModSampleInput {
            sample: "S1".to_owned(),
            assay_id: "a1".to_owned(),
            metadata: metadata(true),
            observations: ObservationReadResult {
                input_rows: observations.len(),
                duplicate_exact: 0,
                observations,
            },
            coverage: None,
        }];
        let result = aggregate_modifications(
            &samples,
            &isoforms,
            &assignments,
            &inputs,
            &AggregateOptions {
                analysis_thresholds: BTreeMap::from([("a1".to_owned(), 0.5)]),
                min_callable: 1,
                min_read_join_rate: 0.9,
                allow_low_join: false,
                reference_bases: None,
                ..AggregateOptions::default()
            },
        )
        .unwrap();

        assert_eq!(result.join_qc[0].assigned_reads, 1);
        assert_eq!(result.join_qc[0].joined_reads, 1);
        assert_eq!(result.join_qc[0].unknown_read, 20);
        assert_eq!(result.join_qc[0].read_join_rate, 1.0);
        assert!((result.join_qc[0].observation_join_rate - (1.0 / 21.0)).abs() < f64::EPSILON);
        assert!(!result.site_join_qc[0].passes_min_join_rate);
        assert_eq!(result.sites[0].eligibility_reason, EligibilityReason::Ok);
    }

    #[test]
    fn reference_base_mismatch_is_audited_and_not_callable() {
        let samples = vec![SampleRow {
            sample: "S1".to_owned(),
            group: None,
            reads: "unused".into(),
        }];
        let isoforms = vec![transcript("iso1", "GENE1", &[(100, 120)])];
        let assignments = vec![("S1::r1".to_owned(), "iso1".to_owned())];
        let input_observation = observation(
            "S1::r1",
            110,
            ObservationState::ExplicitProbability,
            Some(0.9),
        );
        let site = input_observation.key.site.clone();
        let inputs = vec![ModSampleInput {
            sample: "S1".to_owned(),
            assay_id: "a1".to_owned(),
            metadata: metadata(true),
            observations: ObservationReadResult {
                input_rows: 1,
                duplicate_exact: 0,
                observations: vec![input_observation],
            },
            coverage: None,
        }];
        let result = aggregate_modifications(
            &samples,
            &isoforms,
            &assignments,
            &inputs,
            &AggregateOptions {
                analysis_thresholds: BTreeMap::from([("a1".to_owned(), 0.5)]),
                min_callable: 1,
                min_read_join_rate: 1.0,
                allow_low_join: false,
                reference_bases: Some(BTreeMap::from([(site, b'C')])),
                ..AggregateOptions::default()
            },
        )
        .unwrap();

        let row = &result.sites[0];
        assert_eq!(row.site_state, SiteState::ReferenceBaseMismatch);
        assert_eq!((row.n_candidate, row.n_callable, row.n_unknown), (1, 0, 1));
        assert_eq!(row.mod_fraction, None);
        assert_eq!(
            row.eligibility_reason,
            EligibilityReason::ReferenceBaseMismatch
        );
    }

    #[test]
    fn incomplete_candidate_universe_suppresses_fraction_but_keeps_counts_and_scores() {
        let result = run(false);
        let row = result
            .sites
            .iter()
            .find(|row| row.isoform_id == "iso1" && row.site.pos0 == 110)
            .unwrap();
        assert_eq!((row.n_modified, row.n_unmodified), (1, 1));
        assert_eq!(row.mean_probability, Some(0.55));
        assert_eq!(row.mod_fraction, None);
        assert_eq!(
            row.eligibility_reason,
            EligibilityReason::IncompleteCandidateUniverse
        );
    }

    #[test]
    fn implicit_skip_policy_is_part_of_assay_compatibility() {
        let complete = metadata(true);
        let mut sample_specific = metadata(false);
        sample_specific.implicit_skip_policy = ImplicitSkipPolicy::Unknown;
        assert!(!assay_compatible(&complete, &sample_specific));

        let mut different_model = sample_specific;
        different_model.model_id = "other-model".to_owned();
        assert!(!assay_compatible(&complete, &different_model));
    }

    #[test]
    fn not_applicable_and_unknown_emission_policies_are_distinct_assays() {
        let mut unknown = metadata(true);
        unknown.source_emission_threshold = None;
        unknown.implicit_skip_policy = ImplicitSkipPolicy::Unknown;
        let mut verified = unknown.clone();
        verified.dorado_provenance = Some(crate::modification::DoradoProvenanceEvidence {
            canonical_header_sha256: "sha256:test".to_owned(),
            primary_records_checked: 1,
            used_read_groups: BTreeMap::from([("rg1".to_owned(), 1)]),
            ungrouped_primary_records: 0,
            caller_program_ids: vec!["caller".to_owned()],
            model_sources: vec!["RG:rg1".to_owned()],
            mod_code: "A+a".to_owned(),
            emission_policy: crate::modification::DoradoEmissionPolicy::NotApplicableMotif,
            emission_policy_basis: None,
            command_thresholds: Vec::new(),
        });
        assert!(!assay_compatible(&unknown, &verified));
        let mut another_sample = verified.clone();
        let evidence = another_sample.dorado_provenance.as_mut().unwrap();
        evidence.primary_records_checked = 2;
        evidence.canonical_header_sha256 = "sha256:other".to_owned();
        assert!(assay_compatible(&verified, &another_sample));
    }

    #[test]
    fn explicit_only_site_with_unknown_skip_policy_has_a_known_denominator() {
        let samples = vec![SampleRow {
            sample: "S1".to_owned(),
            group: None,
            reads: "unused".into(),
        }];
        let isoforms = vec![transcript("iso1", "GENE1", &[(100, 120)])];
        let assignments = vec![("S1::r1".to_owned(), "iso1".to_owned())];
        let mut assay = metadata(true);
        assay.implicit_skip_policy = ImplicitSkipPolicy::Unknown;
        assay.source_emission_threshold = None;
        let inputs = vec![ModSampleInput {
            sample: "S1".to_owned(),
            assay_id: "a1".to_owned(),
            metadata: assay,
            observations: ObservationReadResult {
                input_rows: 1,
                duplicate_exact: 0,
                observations: vec![observation(
                    "S1::r1",
                    110,
                    ObservationState::ExplicitProbability,
                    Some(0.9),
                )],
            },
            coverage: None,
        }];
        let result = aggregate_modifications(
            &samples,
            &isoforms,
            &assignments,
            &inputs,
            &AggregateOptions {
                analysis_thresholds: BTreeMap::from([("a1".to_owned(), 0.5)]),
                min_read_join_rate: 1.0,
                ..AggregateOptions::default()
            },
        )
        .unwrap();
        assert_eq!(result.sites[0].eligibility_reason, EligibilityReason::Ok);
        assert_eq!(result.sites[0].mod_fraction, Some(1.0));
    }

    #[allow(clippy::type_complexity)]
    fn strict_representation_fixture(
        include_coverage: bool,
        include_reference: bool,
    ) -> (
        Vec<SampleRow>,
        Vec<Transcript>,
        Vec<(String, String)>,
        Vec<ModSampleInput>,
        AggregateOptions,
    ) {
        let samples = vec![SampleRow {
            sample: "S1".to_owned(),
            group: None,
            reads: "unused".into(),
        }];
        let isoforms = vec![transcript("iso1", "GENE1", &[(100, 120)])];
        let assignments = (0..100)
            .map(|index| (format!("S1::r{index}"), "iso1".to_owned()))
            .collect::<Vec<_>>();
        let coverage = include_coverage.then(|| BamCoverageResult {
            reads: (0..100)
                .map(|index| ReadCoverage {
                    read_id: format!("S1::r{index}"),
                    chrom: "chr1".to_owned(),
                    strand: Strand::Plus,
                    match_blocks: vec![Interval::new(Coord::new(100), Coord::new(120)).unwrap()],
                    aligned_exons: vec![Interval::new(Coord::new(100), Coord::new(120)).unwrap()],
                })
                .collect(),
            total_records: 100,
            ..BamCoverageResult::default()
        });
        let site = ModSiteKey {
            chrom: "chr1".to_owned(),
            pos0: 110,
            strand: Strand::Plus,
            mod_code: "A+a".to_owned(),
        };
        let inputs = vec![ModSampleInput {
            sample: "S1".to_owned(),
            assay_id: "a1".to_owned(),
            metadata: metadata(true),
            observations: ObservationReadResult {
                input_rows: 1,
                duplicate_exact: 0,
                observations: vec![observation(
                    "S1::r0",
                    110,
                    ObservationState::ExplicitProbability,
                    Some(0.9),
                )],
            },
            coverage,
        }];
        let options = AggregateOptions {
            analysis_thresholds: BTreeMap::from([("a1".to_owned(), 0.5)]),
            eligibility_profile: EligibilityProfile::Strict,
            min_covering: 20,
            min_callable: 1,
            min_candidate_rate: 0.8,
            min_callable_rate: 0.8,
            min_read_join_rate: 0.0,
            allow_low_join: false,
            reference_bases: include_reference.then(|| BTreeMap::from([(site, b'A')])),
        };
        (samples, isoforms, assignments, inputs, options)
    }

    #[test]
    fn strict_profile_requires_coverage_and_reference_validation() {
        let (samples, isoforms, assignments, inputs, options) =
            strict_representation_fixture(false, false);
        let result =
            aggregate_modifications(&samples, &isoforms, &assignments, &inputs, &options).unwrap();
        assert_eq!(
            result.sites[0].eligibility_reason,
            EligibilityReason::CoverageUnavailable
        );

        let (samples, isoforms, assignments, inputs, options) =
            strict_representation_fixture(true, false);
        let result =
            aggregate_modifications(&samples, &isoforms, &assignments, &inputs, &options).unwrap();
        assert_eq!(
            result.sites[0].eligibility_reason,
            EligibilityReason::ReferenceUnvalidated
        );
    }

    #[test]
    fn assigned_observations_require_their_own_coverage_in_every_profile() {
        for profile in [EligibilityProfile::Exploratory, EligibilityProfile::Strict] {
            for mismatch in ["gap", "outside", "chromosome", "strand"] {
                let (samples, isoforms, assignments, mut inputs, mut options) =
                    strict_representation_fixture(true, true);
                options.eligibility_profile = profile;
                let read = &mut inputs[0].coverage.as_mut().unwrap().reads[0];
                match mismatch {
                    "gap" => {
                        read.match_blocks = vec![
                            Interval::new(Coord::new(100), Coord::new(110)).unwrap(),
                            Interval::new(Coord::new(115), Coord::new(120)).unwrap(),
                        ]
                    }
                    "outside" => {
                        read.match_blocks =
                            vec![Interval::new(Coord::new(111), Coord::new(120)).unwrap()]
                    }
                    "chromosome" => read.chrom = "chr2".to_owned(),
                    "strand" => read.strand = Strand::Minus,
                    _ => unreachable!(),
                }
                // The other 99 assigned reads cover this site but have no calls.
                let error =
                    aggregate_modifications(&samples, &isoforms, &assignments, &inputs, &options)
                        .unwrap_err()
                        .to_string();
                assert!(
                    error.contains("outside its primary BAM match blocks"),
                    "{profile:?}/{mismatch}: {error}"
                );
            }
        }
    }

    #[test]
    fn strict_profile_rejects_sparse_candidate_representation() {
        let (samples, isoforms, assignments, inputs, options) =
            strict_representation_fixture(true, true);
        let result =
            aggregate_modifications(&samples, &isoforms, &assignments, &inputs, &options).unwrap();
        let row = &result.sites[0];
        assert_eq!(row.n_covering, Some(100));
        assert_eq!(row.n_not_candidate, Some(99));
        assert_eq!(row.candidate_rate, Some(0.01));
        assert_eq!(row.callable_rate, Some(0.01));
        assert_eq!(row.eligibility_reason, EligibilityReason::LowCandidateRate);
        assert_eq!(result.design[0].mod_fraction, None);
    }

    #[test]
    fn strict_profile_requires_verified_dorado_program_provenance() {
        let (samples, isoforms, assignments, mut inputs, options) =
            strict_representation_fixture(true, true);
        inputs[0].metadata.caller = "dorado".to_owned();
        let result =
            aggregate_modifications(&samples, &isoforms, &assignments, &inputs, &options).unwrap();
        assert_eq!(
            result.sites[0].eligibility_reason,
            EligibilityReason::ProvenanceUnverified
        );

        inputs[0].metadata.provenance_status = ProvenanceStatus::VerifiedFromPg;
        let result =
            aggregate_modifications(&samples, &isoforms, &assignments, &inputs, &options).unwrap();
        assert_eq!(
            result.sites[0].eligibility_reason,
            EligibilityReason::LowCandidateRate
        );
    }

    #[test]
    fn rejects_nonunique_mapping() {
        let samples = vec![SampleRow {
            sample: "S1".to_owned(),
            group: None,
            reads: "unused".into(),
        }];
        let isoforms = vec![
            transcript("iso1", "GENE1", &[(100, 120)]),
            transcript("iso2", "GENE1", &[(100, 120)]),
        ];
        let duplicate = vec![
            ("S1::r1".to_owned(), "iso1".to_owned()),
            ("S1::r1".to_owned(), "iso2".to_owned()),
        ];
        let options = AggregateOptions {
            analysis_thresholds: BTreeMap::from([("a1".to_owned(), 0.5)]),
            ..AggregateOptions::default()
        };
        let inputs = vec![ModSampleInput {
            sample: "S1".to_owned(),
            assay_id: "a1".to_owned(),
            metadata: metadata(true),
            observations: ObservationReadResult {
                input_rows: 1,
                duplicate_exact: 0,
                observations: vec![observation(
                    "S1::r1",
                    110,
                    ObservationState::ExplicitProbability,
                    Some(0.9),
                )],
            },
            coverage: None,
        }];
        let error = aggregate_modifications(&samples, &isoforms, &duplicate, &inputs, &options)
            .unwrap_err()
            .to_string();
        assert!(error.contains("maps to multiple isoforms"), "{error}");
    }

    #[test]
    fn rejects_analysis_threshold_below_source_emission_threshold() {
        let samples = vec![SampleRow {
            sample: "S1".to_owned(),
            group: None,
            reads: "unused".into(),
        }];
        let isoforms = vec![transcript("iso1", "GENE1", &[(100, 120)])];
        let assignments = vec![("S1::r1".to_owned(), "iso1".to_owned())];
        let inputs = vec![ModSampleInput {
            sample: "S1".to_owned(),
            assay_id: "a1".to_owned(),
            metadata: metadata(true),
            observations: ObservationReadResult {
                input_rows: 1,
                duplicate_exact: 0,
                observations: vec![observation(
                    "S1::r1",
                    110,
                    ObservationState::ExplicitProbability,
                    Some(0.9),
                )],
            },
            coverage: None,
        }];
        let options = AggregateOptions {
            analysis_thresholds: BTreeMap::from([("a1".to_owned(), 0.05)]),
            ..AggregateOptions::default()
        };
        let error = aggregate_modifications(&samples, &isoforms, &assignments, &inputs, &options)
            .unwrap_err()
            .to_string();
        assert!(
            error.contains("below source emission threshold 0.1"),
            "{error}"
        );
    }

    #[test]
    fn writers_emit_na_and_stable_headers() {
        let result = run(true);
        let mut join = Vec::new();
        write_join_qc_tsv(&mut join, &result.join_qc).unwrap();
        assert!(String::from_utf8(join)
            .unwrap()
            .starts_with("assay_id\tanalysis_threshold\tsample\tinput_rows\tvalid_rows\tprojected_rows\tjoined_rows\tjoined_reads\tassigned_reads\tread_join_rate\t"));

        let mut sites = Vec::new();
        write_isoform_mod_sites_tsv(&mut sites, &result.sites).unwrap();
        let sites = String::from_utf8(sites).unwrap();
        assert!(sites.starts_with("assay_id\tanalysis_threshold\tsample\tgroup\tgene"));
        assert!(sites.contains("\tunavailable\t"));
        assert!(sites.contains("\tNA\t"));

        let mut design = Vec::new();
        write_isoform_mod_design_tsv(&mut design, &result.design).unwrap();
        assert!(String::from_utf8(design)
            .unwrap()
            .contains("\teligible\tok\n"));
    }

    #[test]
    fn generic_centered_iupac_rules_define_structural_flanks() {
        assert_eq!(context_flank(Some("DRACH"), "unused"), 2);
        assert_eq!(context_flank(Some("NNRAYNN"), "unused"), 3);
        assert_eq!(context_flank(Some("NN?NN"), "unused"), 0);
        assert_eq!(context_flank(Some("NNNN"), "unused"), 0);
    }
}

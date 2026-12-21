//! Optional filtering of an existing guided catalog. The flow command is unchanged.
use crate::cluster::refinement as evidence;
use crate::flow::artifact_manifest::{sha256_file, ToolIdentity};
use std::path::PathBuf;

#[derive(clap::ValueEnum, Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Preset {
    Balanced,
    Strict,
}

#[derive(clap::ValueEnum, Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum LibraryType {
    #[value(name = "drna", alias = "direct-rna")]
    DirectRna,
    #[value(name = "pcr-cdna")]
    PcrCdna,
}

#[derive(clap::Args, Debug, Clone)]
pub struct Args {
    /// Genome-aligned reads on the transcript strand, one primary alignment per read.
    #[arg(long)]
    pub(crate) bam: PathBuf,
    /// Also export positive models to discovery.bed and fragment_review.bed.
    /// Only pcr-cdna screens contained chains. Never changes counts or assignments.
    #[arg(long, value_enum)]
    pub(crate) library_type: Option<LibraryType>,
    /// Write cassette_events.tsv with exact exon skipping and complete inclusion
    /// counts from primary reads, even if no full isoform survives filtering.
    /// This diagnostic never changes models or assignments.
    #[arg(long)]
    pub(crate) report_cassette_events: bool,
    /// Export exact paired read ends of accepted dRNA chains for a separate panel.
    #[arg(long, requires = "reject_deletion", conflicts_with_all = ["replicate_evidence", "confirm_chain_ends","allow_low_depth"])]
    pub(crate) write_chain_ends: bool,
    /// Experimental dRNA rescue. Supply at least two independent first-pass directories
    /// with --write-chain-ends. Only exact, previously dropped local reads are eligible.
    #[arg(
        long,
        value_name = "DIR",
        requires = "reject_deletion",
        conflicts_with = "allow_low_depth"
    )]
    pub(crate) confirm_chain_ends: Vec<PathBuf>,
    /// Uncompressed reference FASTA with adjacent .fai.
    #[arg(long)]
    pub(crate) genome: PathBuf,
    /// The exact visible annotation BED used by flow.
    #[arg(long)]
    pub(crate) reference: PathBuf,
    /// Original flow isoform BED.
    #[arg(long)]
    pub(crate) models: PathBuf,
    /// Original flow read_to_isoform.unique.tsv. One target per assigned molecule.
    #[arg(long)]
    pub(crate) assignments: PathBuf,
    /// Publish the new catalog, assignments and reasons in this directory.
    /// Derived counts only. Keep native flow assignments and evidence for modification and poly(A) analysis.
    #[arg(long, short = 'o')]
    pub(crate) out_dir: PathBuf,
    /// Choose the level of splice evidence required for a new chain.
    #[arg(long, value_enum, default_value = "balanced")]
    pub(crate) preset: Preset,
    /// Recover coherent shorter or nearby splice chains from exact alignments.
    #[arg(long)]
    pub(crate) rescue: bool,
    /// Experimental short terminal exon recovery using soft clips and visible junctions.
    #[arg(long)]
    pub(crate) terminal: bool,
    /// Flag a new chain when >=80% of its reads have the same splice-like deletion of >=20 nt.
    #[arg(long)]
    pub(crate) reject_deletion: bool,
    /// Optional minimum percent of the strongest raw chain sharing an intron (0 disables).
    #[arg(long,default_value_t=0,value_parser=clap::value_parser!(u8).range(0..=100))]
    pub(crate) min_local_percent: u8,
    /// Stable biological sample ID, shared by all runs of the same sample.
    #[arg(long, value_name = "SAMPLE")]
    pub(crate) recurrence_id: Option<String>,
    /// First pass. Export non-reference exact-chain witnesses before any rescue.
    #[arg(long, requires_all = ["recurrence_id","reject_deletion","library_type"], conflicts_with_all = ["recurrence_peer","allow_low_depth","confirm_chain_ends","replicate_evidence","multi_anchor"])]
    pub(crate) write_recurrence: bool,
    /// Confirm low local fractions with a different first-pass sample. Repeat per sample.
    #[arg(long, value_name = "DIR", requires_all = ["recurrence_id","reject_deletion","library_type"], conflicts_with_all = ["allow_low_depth","write_chain_ends","confirm_chain_ends","multi_anchor"])]
    pub(crate) recurrence_peer: Vec<PathBuf>,
    /// Also test independently recurring low-depth models with at least two exact reads.
    #[arg(
        long,
        requires = "recurrence_peer",
        conflicts_with = "write_recurrence"
    )]
    pub(crate) recurrence_depth: bool,
    /// Admit a weaker junction only with a second well-anchored novel intron and coherent ends.
    #[arg(long)]
    pub(crate) multi_anchor: bool,
    /// Exploratory low-depth tier with exact new junctions, coherent ends and A-rich clips.
    #[arg(long)]
    pub(crate) allow_low_depth: bool,
    /// Optionally reconsider discarded spliced reads only. NT is the per-boundary tolerance.
    /// Only a unique best, already expressed model in the same gene can receive a read.
    #[arg(long,value_name="NT",value_parser=clap::value_parser!(u32).range(0..=15))]
    pub(crate) reassign_dropped: Option<u32>,
    /// Optional first-pass filter directory from a distinct matched replicate. Repeat per peer.
    /// Restore only exact-chain, originally assigned reads still dropped after reassignment.
    #[arg(long, value_name = "DIR")]
    pub(crate) replicate_evidence: Vec<PathBuf>,
    /// Write chain_review.tsv for non-reference spliced chains with at least N
    /// primary MAPQ>=10 exact-chain reads, including absent and discarded chains.
    #[arg(long, value_name = "N", value_parser = clap::value_parser!(u32).range(1..))]
    pub(crate) review_min_reads: Option<u32>,
    /// Require N junctions unused by both the visible annotation and the
    /// pre-review positive catalog for eligibility. All review rows remain.
    #[arg(long, requires = "review_min_reads", value_name = "N", value_parser = clap::value_parser!(u32).range(1..))]
    pub(crate) review_min_new_junctions: Option<u32>,
    /// Experimental. Restore only coherent replicated multi-junction models lost
    /// to local abundance filtering. Never displace assigned reads. Minimum 10.
    #[arg(long, requires_all = ["review_min_reads", "replicate_evidence", "reject_deletion"])]
    pub(crate) restore_reviewed: bool,
    /// Skip malformed alignments not in the assignment table. Count and report all skips.
    #[arg(long)]
    pub(crate) skip_invalid: bool,
}
pub fn run(a: Args) -> anyhow::Result<()> {
    let mut index = a.genome.as_os_str().to_owned();
    index.push(".fai");
    let mut request = serde_json::json!({
        "tool":ToolIdentity::current(),"binary":sha256_file(&std::env::current_exe()?)?,
        "scope":"single_library","derived_counts":true,"mode":"chain_audit_v3","multi_anchor":a.multi_anchor,"allow_low_depth":a.allow_low_depth,"reject_deletion":a.reject_deletion,"min_local_percent":a.min_local_percent,"bam":sha256_file(&a.bam)?,
        "reference":sha256_file(&a.reference)?,"genome":sha256_file(&a.genome)?,
        "index":sha256_file(std::path::Path::new(&index))?,
        "models":sha256_file(&a.models)?,"assignments":sha256_file(&a.assignments)?,
        "preset":format!("{:?}",a.preset),"rescue":a.rescue,"terminal":a.terminal,"skip_invalid":a.skip_invalid
    });
    let mut files = vec![
        "models.bed",
        "counts.csv",
        "read_to_isoform.tsv",
        "changes.tsv",
        "decisions.tsv",
        "audit.json",
    ];
    if a.report_cassette_events {
        request["cassette_events"] = serde_json::json!({
            "version":1, "coordinates":"0-based-half-open", "min_mapq":10,
            "strict_min_mapq":50, "strict_min_flank":12, "source":"primary_cigar_N"
        });
        files.push("cassette_events.tsv");
    }
    if let Some(lib) = a.library_type {
        request["library_type"] = match lib {
            LibraryType::DirectRna => serde_json::json!("drna"),
            LibraryType::PcrCdna => serde_json::json!("pcr-cdna"),
        };
        request["structure_report"] = serde_json::json!("positive_chains_v1");
        if lib == LibraryType::PcrCdna {
            request["fragment_policy"] = evidence::fragment_policy();
        }
        files.extend(["discovery.bed", "fragment_review.bed", "library_chains.tsv"]);
    }
    if let Some(n) = a.review_min_reads {
        request["chain_review"] = serde_json::json!({
            "min_reads":n, "restore":a.restore_reviewed, "policy":"coherent_replicated_local_v2",
            "min_new_junctions":a.review_min_new_junctions
        });
        files.push("chain_review.tsv");
    }
    if a.restore_reviewed {
        files.push("review_restored.tsv");
    }
    if let Some(nt) = a.reassign_dropped {
        request["reassign_dropped"] = serde_json::json!(nt);
        request["reassign_policy"] = serde_json::json!("unique_active_v2");
        files.push("reassignment.tsv");
    }
    if !a.replicate_evidence.is_empty() {
        let manifests = evidence::peer_manifests(&a, &request)?;
        request["replicate_evidence"] = serde_json::json!(manifests);
        request["replicate_policy"] = serde_json::json!("visible_sites_exact_v2");
        files.push("replicate.tsv");
    }
    if a.write_chain_ends || !a.confirm_chain_ends.is_empty() {
        anyhow::ensure!(
            a.library_type == Some(LibraryType::DirectRna) && a.preset == Preset::Balanced,
            "chain ends require --library-type drna --preset balanced"
        );
        if a.write_chain_ends {
            request["chain_ends"] = serde_json::json!("accepted_exact_tail_mapq30_v1");
            files.push("chain_ends.tsv");
        } else {
            let panel = evidence::end_manifests(&a, &request)?;
            request["confirm_chain_ends"] = serde_json::json!({"inputs":panel,
                "rule":"visible_gaps_paired_ends50_min2x2_v1"});
            files.push("end_confirmations.tsv");
        }
    }
    // A conflicting clap argument can suppress a transitive 'requires' check.
    // Validate the entire two-pass contract even when building Args programmatically.
    anyhow::ensure!(
        !a.recurrence_depth || !a.recurrence_peer.is_empty(),
        "--recurrence-depth requires a recurrence peer"
    );
    if a.write_recurrence || !a.recurrence_peer.is_empty() {
        anyhow::ensure!(a.recurrence_id.is_some() && a.library_type.is_some() && a.reject_deletion
            && !a.allow_low_depth && !a.multi_anchor && a.confirm_chain_ends.is_empty(),
            "recurrence requires a sample ID, library type, deletion checks and the standard depth/anchor policy");
        anyhow::ensure!(
            !a.write_recurrence
                || (a.recurrence_peer.is_empty() && a.replicate_evidence.is_empty()),
            "first-pass recurrence exports cannot use peer evidence"
        );
    }
    if let Some(id) = &a.recurrence_id {
        anyhow::ensure!(
            a.write_recurrence || !a.recurrence_peer.is_empty(),
            "--recurrence-id requires --write-recurrence or --recurrence-peer"
        );
        anyhow::ensure!(
            a.preset == Preset::Balanced && a.min_local_percent > 0,
            "recurrence requires balanced and a nonzero local percent"
        );
        anyhow::ensure!(
            evidence::valid_sample_id(id),
            "invalid recurrence sample ID"
        );
        request["recurrence_id"] = serde_json::json!(id);
        if a.write_recurrence {
            request["recurrence_export"] = serde_json::json!(evidence::RECURRENCE_VERSION);
            files.push("recurrence_witnesses.tsv");
        } else {
            let panel = evidence::recurrence_manifests(&a, &request)?;
            request["recurrence"] = serde_json::json!({
                "version":evidence::RECURRENCE_VERSION, "panels":panel, "depth":a.recurrence_depth
            });
            files.extend(["recurrence.tsv", "recurrence_reads.tsv"]);
        }
    }
    super::verified_dir::publish(&a.out_dir, &request, &files, |dir| {
        evidence::filter(&a, dir)
    })
}

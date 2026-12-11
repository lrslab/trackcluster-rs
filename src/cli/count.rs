use std::path::{Path, PathBuf};

use anyhow::Context;

#[derive(clap::Args, Debug)]
pub struct Args {
    /// Existing flow/cluster-batch output directory containing per-gene folders
    #[arg(short = 'o', long = "output-root")]
    pub output_root: Option<PathBuf>,

    /// Prefix for merged outputs like `<prefix>_isoform.bed`
    #[arg(long = "prefix")]
    pub prefix: Option<String>,

    /// Clustering algorithm that produced the catalog: clusterj (strict SL cutoff) or cluster (inclusive)
    #[arg(long = "cluster-mode", default_value_t = crate::flow::full::ClusterMode::Clusterj)]
    pub cluster_mode: crate::flow::full::ClusterMode,

    /// Reads BED (standalone isoform-BED mode)
    #[arg(short = 's', long = "reads")]
    pub reads: Option<PathBuf>,

    /// Reference BED (optional with --assign-against-catalog)
    #[arg(
        short = 'r',
        long = "reference",
        required_unless_present = "assign_against_catalog"
    )]
    pub reference: Option<PathBuf>,

    /// Isoform BED (clustered isoforms or a fixed catalog)
    #[arg(short = 'i', long = "isoform")]
    pub isoform: Option<PathBuf>,

    /// Optional read-to-isoform TSV mapping (legacy low-level mode)
    #[arg(long = "read-to-isoform")]
    pub read_to_isoform: Option<PathBuf>,

    /// Skip discovery and assign every input read to its nearest catalog isoform
    #[arg(
        long = "assign-against-catalog",
        requires_all = ["reads", "isoform"],
        conflicts_with_all = ["read_to_isoform", "output_root", "prefix"]
    )]
    pub assign_against_catalog: bool,

    /// How reads with multiple isoform candidates are counted: fractional or unique
    #[arg(long = "assignment-mode", default_value_t = crate::count::AssignmentMode::Unique)]
    pub assignment_mode: crate::count::AssignmentMode,

    /// Junction tolerance in bp used only for unique read-to-isoform assignment; a read
    /// end reaching at most this far into an intron counts as ending at the exon boundary;
    /// defaults to 15, or with --output-root to the value recorded for that run
    #[arg(long = "unique-assignment-junction-offset")]
    pub unique_assignment_junction_offset: Option<u32>,

    /// 3' end tolerance in bp for unique assignment of clustered reads: a read's 3' end
    /// within this distance of two isoforms' 3' ends is as near to either; keep it below
    /// --same-junction-3prime-offset so isoforms kept apart for their 3' ends stay apart;
    /// defaults to 30, or with --output-root to the value recorded for that run; not
    /// taken with --assign-against-catalog, which ranks every isoform and has no use
    /// for it
    #[arg(
        long = "unique-assignment-3prime-offset",
        conflicts_with = "assign_against_catalog"
    )]
    pub unique_assignment_three_prime_offset: Option<u32>,

    /// How far in bp a read without introns may run past an isoform's 3' end in unique
    /// assignment, when counting from --reads and --isoform; repeat the value the isoforms
    /// were clustered with; defaults to 50
    #[arg(
        long = "same-junction-3prime-offset",
        allow_hyphen_values = true,
        value_parser = crate::config::parse_base_pair_offset,
        conflicts_with_all = ["output_root", "assign_against_catalog"]
    )]
    pub same_junction_3prime_offset: Option<u32>,

    /// Smith-Waterman score cutoff for SL-supported 5' ends in unique assignment, when
    /// counting from --reads and --isoform; repeat the discovery cutoff and --cluster-mode.
    /// A negative cutoff disables SL evidence.
    #[arg(
        long = "sw-score",
        allow_hyphen_values = true,
        conflicts_with_all = ["output_root", "assign_against_catalog"]
    )]
    pub sw_score: Option<i64>,

    /// Output CSV for standalone isoform-BED mode
    #[arg(long = "out")]
    pub out: Option<PathBuf>,
}

impl Args {
    /// The settings for unique assignment, with the default for each one not given.
    fn unique_assignment_options(&self) -> crate::count::UniqueAssignmentOptions {
        let defaults = crate::count::UniqueAssignmentOptions::default();
        crate::count::UniqueAssignmentOptions {
            junction_offset: self
                .unique_assignment_junction_offset
                .unwrap_or(defaults.junction_offset),
            three_prime_offset: self
                .unique_assignment_three_prime_offset
                .unwrap_or(defaults.three_prime_offset),
            three_prime_reach: self
                .same_junction_3prime_offset
                .unwrap_or(defaults.three_prime_reach),
            sw_score: self.sw_score.unwrap_or(defaults.sw_score),
        }
    }
}

fn guess_mapping_path(isoform: &Path) -> Option<PathBuf> {
    let candidate = isoform.with_extension("read_to_isoform.tsv");
    if candidate.exists() {
        return Some(candidate);
    }

    let file_name = isoform.file_name()?.to_string_lossy();
    let prefix = file_name.strip_suffix("_isoform.bed")?;
    let candidate = isoform.with_file_name(format!("{prefix}_read_to_isoform.tsv"));
    candidate.exists().then_some(candidate)
}

fn remove_optional_output(path: &Path, kind: &str) -> anyhow::Result<()> {
    match std::fs::remove_file(path) {
        Ok(()) => Ok(()),
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => Ok(()),
        Err(error) => Err(error).with_context(|| format!("remove stale {kind} output {path:?}")),
    }
}

fn run_output_root_count(args: Args, output_root: PathBuf) -> anyhow::Result<()> {
    let has_legacy_inputs =
        args.reads.is_some() || args.isoform.is_some() || args.read_to_isoform.is_some();
    if has_legacy_inputs || args.out.is_some() {
        if args.prefix.is_none() {
            anyhow::bail!(
                "count: -o/--output-root is for recounting an output folder; \
use --out for legacy standalone isoform-BED count output"
            );
        }
        anyhow::bail!(
            "count: --output-root mode reads per-gene cluster outputs; \
do not combine it with --reads, --isoform, --read-to-isoform, or --out"
        );
    }
    let assignment_mode = args.assignment_mode;
    let counting = crate::flow::config::CountingConfig {
        assignment_mode,
        unique_assignment: args.unique_assignment_options(),
        recount_keeps_junction_offset: args.unique_assignment_junction_offset.is_none(),
        recount_keeps_three_prime_offset: args.unique_assignment_three_prime_offset.is_none(),
    };
    let prefix = args
        .prefix
        .ok_or_else(|| anyhow::anyhow!("count: --output-root requires --prefix"))?;

    let result = crate::flow::full::run_full_flow(crate::flow::full::FullFlowOptions {
        cluster_mode: args.cluster_mode,
        reads: None,
        manifest: None,
        reference: args
            .reference
            .context("count: --output-root requires --reference")?,
        output_root,
        prefix,
        prepare: crate::flow::config::PrepareConfig::default(),
        clustering: crate::flow::config::ClusteringConfig::default(),
        counting,
        runtime: crate::flow::config::RuntimeConfig {
            heartbeat_seconds: 0,
            ..crate::flow::config::RuntimeConfig::default()
        },
        downsample: crate::flow::config::DownsampleConfig {
            max_reads_per_gene: 0,
            ..crate::flow::config::DownsampleConfig::default()
        },
        emit_pooled_reads: false,
        count_only: true,
        novel_genes: None,
    })?;

    if assignment_mode == crate::count::AssignmentMode::Unique {
        eprintln!(
            "count: isoform={:?} count={:?} unique_mapping={:?}",
            result.isoform_bed,
            result.count_csv,
            result.count_csv.with_file_name(format!(
                "{}_read_to_isoform.unique.tsv",
                result
                    .desc_prefix
                    .file_name()
                    .unwrap_or_default()
                    .to_string_lossy()
            ))
        );
    } else {
        eprintln!(
            "count: isoform={:?} count={:?}",
            result.isoform_bed, result.count_csv
        );
    }
    Ok(())
}

fn run_legacy_isoform_count(args: Args) -> anyhow::Result<()> {
    anyhow::ensure!(
        args.assignment_mode == crate::count::AssignmentMode::Unique
            || (args.same_junction_3prime_offset.is_none() && args.sw_score.is_none()),
        "count: --same-junction-3prime-offset and --sw-score require --assignment-mode unique"
    );
    let reference = args
        .reference
        .as_deref()
        .context("count: --reference is required unless --assign-against-catalog is used")?;
    let unique_assignment_options = args.unique_assignment_options();
    let reads_path = args.reads.as_ref().ok_or_else(|| {
        anyhow::anyhow!("count: provide --output-root/--prefix, or provide legacy --reads")
    })?;
    let isoform_path = args.isoform.as_ref().ok_or_else(|| {
        anyhow::anyhow!("count: provide --output-root/--prefix, or provide legacy --isoform")
    })?;
    if args.prefix.is_some() {
        anyhow::bail!("count: --prefix is only valid with --output-root");
    }

    let out = args
        .out
        .clone()
        .unwrap_or_else(|| PathBuf::from("isoform_count.csv"));
    let provenance = out.with_extension("provenance.tsv");
    let mapping_path = args
        .read_to_isoform
        .clone()
        .or_else(|| guess_mapping_path(isoform_path));
    let mut inputs = vec![
        ("reads input", reads_path.as_path()),
        ("reference input", reference),
        ("isoform input", isoform_path.as_path()),
    ];
    if let Some(path) = mapping_path.as_deref() {
        inputs.push(("read-to-isoform input", path));
    }
    super::ensure_distinct_inputs_and_outputs(
        &inputs,
        &[
            ("count CSV output", out.as_path()),
            ("assignment-provenance output", provenance.as_path()),
        ],
    )?;

    let isoforms: Vec<crate::model::Transcript> = crate::io::bed::read_bed12(isoform_path)?
        .collect::<Result<Vec<_>, crate::io::bed::BedError>>(
    )?;

    let records = if let Some(mapping_path) = mapping_path.as_ref() {
        let mut pairs = crate::count::read_read_to_isoform_tsv(mapping_path)
            .with_context(|| format!("read mapping {mapping_path:?}"))?;
        if args.assignment_mode == crate::count::AssignmentMode::Unique {
            let reads: Vec<crate::model::Transcript> = crate::io::bed::read_bed12(reads_path)
                .with_context(|| format!("open reads {:?}", reads_path))?
                .collect::<Result<Vec<_>, crate::io::bed::BedError>>()
                .with_context(|| format!("parse reads {:?}", reads_path))?;
            let selection = crate::count::select_unique_assignments_for_mode(
                &reads,
                &isoforms,
                &pairs,
                unique_assignment_options,
                args.cluster_mode,
            )?;
            if let Some(summary) = crate::count::unplaced_reads_summary(&selection.unplaced_reads) {
                eprintln!("count: {summary}");
            }
            if let Some(summary) = crate::count::shared_reads_summary(
                selection.shared_reads.len(),
                selection.read_to_isoform.len(),
            ) {
                eprintln!("count: {summary}");
            }
            pairs = selection.read_to_isoform;
        }
        crate::count::count_by_read_to_isoform(&isoforms, &pairs)?
    } else {
        let has_subreads = crate::count::has_embedded_subreads(&isoforms)?;
        if !has_subreads {
            anyhow::bail!(
                "count: no --read-to-isoform provided and no mapping file found next to {:?}; \
this isoform BED does not embed read IDs (likely from --name2-mode coverage|none). \
Provide --read-to-isoform, re-run clustering with --name2-mode full, or use --assign-against-catalog to assign all reads directly.",
                isoform_path
            );
        }

        let refs: Vec<crate::model::Transcript> = crate::io::bed::read_bed12(reference)?
            .collect::<Result<Vec<_>, crate::io::bed::BedError>>()?;
        if args.assignment_mode == crate::count::AssignmentMode::Unique {
            let reads: Vec<crate::model::Transcript> = crate::io::bed::read_bed12(reads_path)
                .with_context(|| format!("open reads {:?}", reads_path))?
                .collect::<Result<Vec<_>, crate::io::bed::BedError>>()
                .with_context(|| format!("parse reads {:?}", reads_path))?;
            let pairs = crate::count::read_to_isoform_from_subreads(&isoforms, &refs)?;
            let selection = crate::count::select_unique_assignments_for_mode(
                &reads,
                &isoforms,
                &pairs,
                unique_assignment_options,
                args.cluster_mode,
            )?;
            if let Some(summary) = crate::count::unplaced_reads_summary(&selection.unplaced_reads) {
                eprintln!("count: {summary}");
            }
            if let Some(summary) = crate::count::shared_reads_summary(
                selection.shared_reads.len(),
                selection.read_to_isoform.len(),
            ) {
                eprintln!("count: {summary}");
            }
            crate::count::count_by_read_to_isoform(&isoforms, &selection.read_to_isoform)?
        } else {
            crate::count::count_by_subreads(&isoforms, &refs)?
        }
    };
    crate::flow::artifact_manifest::atomic_write_with(&out, |temporary| {
        crate::count::write_counts_csv_to_writer(temporary, &records).map_err(Into::into)
    })?;
    if args.assignment_mode == crate::count::AssignmentMode::Unique {
        crate::flow::artifact_manifest::atomic_write_with(&provenance, |temporary| {
            crate::count::write_clustered_assignment_provenance_for_mode(
                temporary,
                &std::collections::BTreeSet::from([unique_assignment_options]),
                args.cluster_mode,
            )
            .map_err(Into::into)
        })
        .with_context(|| format!("write unique-assignment provenance {provenance:?}"))?;
    } else {
        remove_optional_output(&provenance, "unique-assignment provenance")?;
    }

    Ok(())
}

fn run_catalog_count(args: Args) -> anyhow::Result<()> {
    use crate::count::catalog::{assign_reads_to_catalog, CatalogOutputPaths};

    anyhow::ensure!(
        args.assignment_mode == crate::count::AssignmentMode::Unique,
        "count: --assign-against-catalog requires --assignment-mode unique"
    );
    let reads_path = args
        .reads
        .as_deref()
        .context("count: --assign-against-catalog requires --reads")?;
    let isoform_path = args
        .isoform
        .as_deref()
        .context("count: --assign-against-catalog requires --isoform")?;
    let out = args
        .out
        .as_deref()
        .unwrap_or_else(|| Path::new("isoform_count.csv"));
    let reports = CatalogOutputPaths::for_count(out);
    let mut inputs = vec![("reads input", reads_path), ("isoform input", isoform_path)];
    if let Some(reference) = args.reference.as_deref() {
        inputs.push(("reference input", reference));
    }
    let mut outputs = vec![("count CSV output", out)];
    outputs.extend(reports.labeled_paths());
    super::ensure_distinct_inputs_and_outputs(&inputs, &outputs)?;

    let reads = crate::io::bed::read_bed12(reads_path)?
        .collect::<Result<Vec<_>, crate::io::bed::BedError>>()?;
    let isoforms = crate::io::bed::read_bed12(isoform_path)?
        .collect::<Result<Vec<_>, crate::io::bed::BedError>>()?;
    let options = args.unique_assignment_options();
    let assignment = assign_reads_to_catalog(&reads, &isoforms, options)?;
    let counts = crate::count::count_by_read_to_isoform(&isoforms, &assignment.read_to_isoform)?;
    crate::flow::artifact_manifest::atomic_write_with(out, |writer| {
        crate::count::write_counts_csv_to_writer(writer, &counts).map_err(Into::into)
    })?;
    reports.write(&assignment, options)?;
    eprintln!(
        "count: fixed_catalog isoforms={} assigned={} unassigned={} count={out:?} mapping={:?} unassigned_reads={:?}",
        isoforms.len(), assignment.read_to_isoform.len(), assignment.unassigned_reads.len(), reports.mapping, reports.unassigned
    );
    Ok(())
}

pub fn run(args: Args) -> anyhow::Result<()> {
    if args.assign_against_catalog {
        return run_catalog_count(args);
    }
    if let Some(output_root) = args.output_root.clone() {
        return run_output_root_count(args, output_root);
    }
    run_legacy_isoform_count(args)
}

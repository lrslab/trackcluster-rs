//! Counting, assignment, and description stages for merged flow artifacts.

use std::collections::{BTreeMap, HashMap};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use anyhow::Context;

use crate::annotate::desc::{describe, DescOpts, DescResult, UnclassifiedReason};
use crate::count::multi::MultiSampleOutputPaths;
use crate::count::{count_by_read_to_isoform, CountRecord};
use crate::flow::artifact_layout::append_suffix;
use crate::flow::artifact_manifest::{atomic_copy, EffectiveOptions};
use crate::flow::config::CountingConfig;
use crate::flow::full::ClusterMode;
use crate::flow::path_key::{gene_artifact_path, GeneId};
use crate::io::bed::{read_bed12, BedError};
use crate::io::manifest::SampleRow;
use crate::model::Transcript;

static STAGING_SEQUENCE: AtomicU64 = AtomicU64::new(0);

pub(crate) struct StagingDir(PathBuf);

impl StagingDir {
    pub(crate) fn create(destination: &Path) -> anyhow::Result<Self> {
        let parent = destination
            .parent()
            .filter(|path| !path.as_os_str().is_empty())
            .unwrap_or_else(|| Path::new("."));
        std::fs::create_dir_all(parent)
            .with_context(|| format!("create derived-output parent {parent:?}"))?;
        for _ in 0..1_000 {
            let sequence = STAGING_SEQUENCE.fetch_add(1, Ordering::Relaxed);
            let path = parent.join(format!(
                ".trackcluster-stage-{}-{sequence}",
                std::process::id()
            ));
            match std::fs::create_dir(&path) {
                Ok(()) => return Ok(Self(path)),
                Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => continue,
                Err(error) => {
                    return Err(error)
                        .with_context(|| format!("create derived-output staging dir {path:?}"));
                }
            }
        }
        anyhow::bail!("could not reserve a unique derived-output staging directory")
    }

    pub(crate) fn path(&self) -> &Path {
        &self.0
    }
}

impl Drop for StagingDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// Validate the complete staged set before publishing any file. Publication then uses one
/// sync-and-rename per destination. Portable filesystems cannot provide a transaction spanning
/// multiple names, but generation and staging failures preserve the complete previous set.
fn publish_staged_files(files: &[(PathBuf, PathBuf)]) -> anyhow::Result<()> {
    for (staged, _) in files {
        let metadata = std::fs::symlink_metadata(staged)
            .with_context(|| format!("validate staged derived output {staged:?}"))?;
        if metadata.file_type().is_symlink() || !metadata.is_file() {
            anyhow::bail!("staged derived output is not a regular file: {staged:?}");
        }
    }
    for (staged, destination) in files {
        atomic_copy(staged, destination).with_context(|| {
            format!("atomically publish derived output {staged:?} -> {destination:?}")
        })?;
    }
    Ok(())
}

fn scale_for_gene_field(gene_field: &str, scales: &HashMap<String, f64>) -> Option<f64> {
    let gene_field = gene_field.trim();
    if gene_field.is_empty() || gene_field == "none" {
        return None;
    }
    let mut scale = None;
    for gene in gene_field
        .split("||")
        .map(str::trim)
        .filter(|gene| !gene.is_empty() && *gene != "none")
    {
        let Some(candidate) = scales.get(gene).copied() else {
            continue;
        };
        if scale.replace(candidate).is_some() {
            return None;
        }
    }
    scale
}

pub(super) fn read_bed12_records(path: &Path, kind: &str) -> anyhow::Result<Vec<Transcript>> {
    read_bed12(path)
        .with_context(|| format!("open {kind} {path:?}"))?
        .collect::<Result<Vec<_>, BedError>>()
        .with_context(|| format!("parse {kind} {path:?}"))
}

fn read_read_records(
    path: &Path,
    invalid_read_policy: crate::flow::config::InvalidReadPolicy,
) -> anyhow::Result<Vec<Transcript>> {
    let mut reader =
        read_bed12(path).with_context(|| format!("open prepared gene reads {path:?}"))?;
    let mut records = Vec::new();
    loop {
        let next = match invalid_read_policy {
            crate::flow::config::InvalidReadPolicy::Skip => reader.next_recovering_read(),
            crate::flow::config::InvalidReadPolicy::Fail => reader.next_strict_read(),
        }
        .with_context(|| format!("parse prepared gene reads {path:?}"))?;
        let Some(record) = next else {
            break;
        };
        records.push(record);
    }
    Ok(records)
}

/// The options recorded when this gene was clustered, if a run manifest exists.
fn recorded_options(output_root: &Path, gene: &GeneId) -> Option<EffectiveOptions> {
    let manifest = crate::flow::path_key::gene_dir_path(output_root, gene)
        .ok()?
        .join(crate::flow::artifact_manifest::MANIFEST_FILE_NAME);
    crate::flow::artifact_manifest::read_run_manifest(&manifest)
        .ok()
        .map(|manifest| manifest.request.options)
}

/// Assign the reads of each gene to its isoforms. `recount` says that the gene folders
/// are those of an earlier run, which is counted again.
pub(super) fn select_unique_read_to_isoform_by_gene(
    output_root: &Path,
    genes: &[String],
    cluster_mode: ClusterMode,
    counting: CountingConfig,
    recount: bool,
    invalid_read_policy: crate::flow::config::InvalidReadPolicy,
    mut evidence: Option<&mut crate::count::evidence::EvidenceWriter<'_>>,
) -> anyhow::Result<crate::count::UniqueSelection> {
    let mut selected = crate::count::UniqueSelection::default();
    if genes.is_empty() {
        // Novel-gene discovery can end without a gene. No gene then says which options
        // apply, and the provenance states the given ones.
        selected.applied_options.insert(counting.unique_assignment);
    }
    let mut gene_row_ends: Vec<(usize, &str)> = Vec::with_capacity(genes.len());
    for gene in genes {
        let gene_id = GeneId::parse(gene)?;
        let reads_path = gene_artifact_path(output_root, &gene_id, "_nano.bed")?;
        let isoform_path = gene_artifact_path(
            output_root,
            &gene_id,
            cluster_mode.per_gene_isoform_suffix(),
        )?;
        let mapping_path = gene_artifact_path(output_root, &gene_id, "_read_to_isoform.tsv")?;
        let required = [&reads_path, &isoform_path, &mapping_path];
        if let Some(missing) = required.iter().find(|path| !path.is_file()) {
            anyhow::bail!(
                "unique assignment requires every selected gene artifact; gene {gene:?} is missing {missing:?}"
            );
        }

        let reads = read_read_records(&reads_path, invalid_read_policy)?;
        let isoforms = read_bed12_records(&isoform_path, "per-gene isoforms")?;
        let read_to_isoform = crate::count::read_read_to_isoform_tsv(&mapping_path)
            .with_context(|| format!("read per-gene read_to_isoform {mapping_path:?}"))?;
        // A recount must not depend on the options of its run being repeated on the
        // command line.
        let mut gene_options = counting.unique_assignment;
        if let Some(recorded) = recorded_options(output_root, &gene_id) {
            // Reads carry SL evidence by the cutoff their gene was clustered with, and a
            // read without introns ends where an isoform ends as far from it as that
            // clustering took 3' ends to be the same end.
            gene_options.sw_score = recorded.sw_score;
            gene_options.three_prime_reach = recorded.same_junction_three_prime_offset;
            // The other two do not affect clustering. They are read back for a recount
            // only: `flow-gene` records the defaults here, whatever it was given.
            if recount && counting.recount_keeps_junction_offset {
                gene_options.junction_offset = recorded.unique_assignment_junction_offset;
            }
            if recount && counting.recount_keeps_three_prime_offset {
                gene_options.three_prime_offset = recorded.unique_assignment_three_prime_offset;
            }
        }
        let gene_selection = crate::count::select_with_evidence(
            &reads,
            &isoforms,
            &read_to_isoform,
            gene_options,
            cluster_mode,
            evidence.as_deref_mut(),
        )?;
        selected
            .read_to_isoform
            .extend(gene_selection.read_to_isoform);
        selected
            .unplaced_reads
            .extend(gene_selection.unplaced_reads);
        selected.shared_reads.extend(gene_selection.shared_reads);
        selected
            .applied_options
            .extend(gene_selection.applied_options);
        gene_row_ends.push((selected.read_to_isoform.len(), gene.as_str()));
    }
    reject_cross_gene_selections(&selected.read_to_isoform, &gene_row_ends)?;
    Ok(selected)
}

/// Preparation gives every molecule to one gene, so per-gene selections cannot
/// disagree. Gene folders assembled by hand or by an older version can still hold one
/// read under two genes; counting it in both would divide it between isoforms that
/// were never compared with each other.
fn reject_cross_gene_selections(
    selected: &[(String, String)],
    gene_row_ends: &[(usize, &str)],
) -> anyhow::Result<()> {
    let gene_of = |row: usize| {
        let index = gene_row_ends.partition_point(|&(end, _)| end <= row);
        gene_row_ends
            .get(index)
            .map_or("unknown", |&(_, gene)| gene)
    };
    let mut first_row: HashMap<&str, usize> = HashMap::with_capacity(selected.len());
    for (row, (read_id, isoform_id)) in selected.iter().enumerate() {
        let previous = *first_row.entry(read_id.as_str()).or_insert(row);
        if selected[previous].1 != *isoform_id {
            anyhow::bail!(
                "unique assignment found read {read_id:?} in the prepared reads of genes {:?} and {:?} (isoforms {:?} and {isoform_id:?}); every molecule must belong to one gene folder. Prepare the reads again with this version by running flow without --count-only",
                gene_of(previous),
                gene_of(row),
                selected[previous].1
            );
        }
    }
    Ok(())
}

/// One log line saying how many isoforms have no `class12` row, how many reads they
/// hold, and why. `None` when every isoform has a row.
///
/// `class12` leaves out isoforms that are neither a Figure 2 event, `reference` nor
/// `novel_gene`. That is by design, so the log is where the omission shows.
pub(super) fn unclassified_isoforms_summary(
    descriptions: &DescResult,
    counts: &[CountRecord],
) -> Option<String> {
    let reads_by_isoform: HashMap<&str, f64> = counts
        .iter()
        .map(|record| (record.isoform_id.as_str(), record.count))
        .collect();
    let unclassified =
        descriptions.unclassified(counts.iter().map(|record| record.isoform_id.as_str()));
    if unclassified.is_empty() {
        return None;
    }
    let mut by_reason: BTreeMap<UnclassifiedReason, (usize, f64)> = BTreeMap::new();
    for (isoform_id, reason) in &unclassified {
        let entry = by_reason.entry(*reason).or_default();
        entry.0 += 1;
        entry.1 += reads_by_isoform.get(isoform_id).copied().unwrap_or(0.0);
    }
    let reads: f64 = by_reason.values().map(|(_, reads)| reads).sum();
    let reasons = by_reason
        .iter()
        .map(|(reason, (isoforms, reads))| {
            format!(
                "{}={isoforms} ({} reads)",
                reason.as_str(),
                format_read_count(*reads)
            )
        })
        .collect::<Vec<_>>()
        .join(", ");
    Some(format!(
        "{} of {} isoform(s), holding {} read(s), have no class12 row: {reasons}",
        unclassified.len(),
        counts.len(),
        format_read_count(reads)
    ))
}

/// A read count for the log: whole when it is whole, else to one decimal place.
fn format_read_count(reads: f64) -> String {
    if reads.fract() == 0.0 {
        format!("{reads:.0}")
    } else {
        format!("{reads:.1}")
    }
}

pub(super) fn run_count_and_desc(
    isoforms: &[Transcript],
    refs: &[Transcript],
    read_to_isoform: &[(String, String)],
    count_csv: &Path,
    desc_prefix: &Path,
    downsample_scales: Option<&HashMap<String, f64>>,
    desc_opts: DescOpts,
) -> anyhow::Result<()> {
    let mut counts = count_by_read_to_isoform(isoforms, read_to_isoform)?;
    if let Some(scales) = downsample_scales {
        for (record, isoform) in counts.iter_mut().zip(isoforms.iter()) {
            let gene_field = isoform.metadata().gene_id().unwrap_or("").trim();
            if let Some(scale) = scale_for_gene_field(gene_field, scales) {
                record.count *= scale;
            }
        }
    }
    let descriptions = describe(isoforms, refs, desc_opts);
    if let Some(summary) = unclassified_isoforms_summary(&descriptions, &counts) {
        eprintln!("flow: {summary}");
    }
    let staging = StagingDir::create(count_csv)?;
    let staged_count = staging.path().join("isoform_count.csv");
    crate::count::write_counts_csv(&staged_count, &counts)
        .with_context(|| format!("stage count csv {staged_count:?}"))?;
    let staged_desc = crate::annotate::desc_output::write_desc_outputs(
        &staging.path().join("description"),
        &descriptions,
    )?;
    crate::annotate::desc_output::remove_retired_description_outputs(desc_prefix)?;
    publish_staged_files(&[
        (staged_count, count_csv.to_path_buf()),
        (staged_desc.desc, append_suffix(desc_prefix, "_desc.txt")),
        (
            staged_desc.class4,
            append_suffix(desc_prefix, "_class4.txt"),
        ),
        (
            staged_desc.fusion,
            append_suffix(desc_prefix, "_fusion.txt"),
        ),
        (
            staged_desc.class12,
            append_suffix(desc_prefix, "_class12.txt"),
        ),
    ])
}

pub(super) fn run_count_multi_atomic(
    sample_rows: &[SampleRow],
    isoforms: &[Transcript],
    read_to_isoform: &[(String, String)],
    out_prefix: &Path,
    downsample_scales: Option<&HashMap<String, f64>>,
) -> anyhow::Result<MultiSampleOutputPaths> {
    if let Some(parent) = out_prefix
        .parent()
        .filter(|path| !path.as_os_str().is_empty())
    {
        std::fs::create_dir_all(parent).with_context(|| format!("create output dir {parent:?}"))?;
    }
    let mut result =
        crate::count::multi::count_multi_by_read_to_isoform(isoforms, read_to_isoform, sample_rows)
            .with_context(|| format!("count-multi {out_prefix:?}"))?;
    if let Some(scales) = downsample_scales {
        for row in &mut result.matrix_rows {
            let Some(scale) = scale_for_gene_field(&row.gene, scales) else {
                continue;
            };
            for count in &mut row.counts {
                *count *= scale;
            }
        }
        for row in &mut result.long_rows {
            let Some(scale) = scale_for_gene_field(&row.gene, scales) else {
                continue;
            };
            row.count *= scale;
            row.gene_total *= scale;
        }
        for row in &mut result.group_rows {
            let Some(scale) = scale_for_gene_field(&row.gene, scales) else {
                continue;
            };
            row.count *= scale;
            row.gene_total *= scale;
        }
    }

    let count_csv = append_suffix(out_prefix, ".isoform_count.csv");
    let long_tsv = append_suffix(out_prefix, ".isoform_usage.long.tsv");
    let matrix_tsv = append_suffix(out_prefix, ".isoform_counts.matrix.tsv");
    let staging = StagingDir::create(&count_csv)?;
    let staged_count = staging.path().join("isoform_count.csv");
    let staged_long = staging.path().join("isoform_usage.long.tsv");
    let staged_matrix = staging.path().join("isoform_counts.matrix.tsv");
    let count_records =
        crate::count::multi::total_count_records_from_matrix_rows(&result.matrix_rows);
    crate::count::write_counts_csv(&staged_count, &count_records)
        .with_context(|| format!("stage aggregate count output {staged_count:?}"))?;
    let include_group = sample_rows.iter().any(|sample| sample.group.is_some());
    crate::count::multi::write_usage_long_tsv(&staged_long, &result.long_rows, include_group)
        .with_context(|| format!("stage long output {staged_long:?}"))?;
    crate::count::multi::write_counts_matrix_tsv(&staged_matrix, &result.matrix_rows, sample_rows)
        .with_context(|| format!("stage matrix output {staged_matrix:?}"))?;
    let mut files = vec![
        (staged_count, count_csv.clone()),
        (staged_long, long_tsv.clone()),
        (staged_matrix, matrix_tsv.clone()),
    ];
    let group_tsv = if include_group {
        let destination = append_suffix(out_prefix, ".isoform_usage.group.tsv");
        let staged = staging.path().join("isoform_usage.group.tsv");
        crate::count::multi::write_group_usage_tsv(&staged, &result.group_rows)
            .with_context(|| format!("stage group output {staged:?}"))?;
        files.push((staged, destination.clone()));
        Some(destination)
    } else {
        None
    };
    publish_staged_files(&files)?;

    if group_tsv.is_none() {
        let stale_group = append_suffix(out_prefix, ".isoform_usage.group.tsv");
        if stale_group.exists() {
            std::fs::remove_file(&stale_group)
                .with_context(|| format!("remove stale group output {stale_group:?}"))?;
        }
    }
    Ok(MultiSampleOutputPaths {
        count_csv,
        long_tsv,
        matrix_tsv,
        group_tsv,
        unique_assignment_provenance_tsv: None,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_fused_gene_field_is_not_scaled_ambiguously() {
        let scales = HashMap::from([("A".to_owned(), 2.0), ("B".to_owned(), 3.0)]);
        assert_eq!(scale_for_gene_field("A", &scales), Some(2.0));
        assert_eq!(scale_for_gene_field("A||B", &scales), None);
        assert_eq!(scale_for_gene_field("none", &scales), None);
    }

    fn pair(read: &str, isoform: &str) -> (String, String) {
        (read.to_owned(), isoform.to_owned())
    }

    #[test]
    fn the_log_says_which_isoforms_have_no_class12_row_and_why() {
        use crate::annotate::desc::{Class12Row, Class4Row};

        let record = |isoform_id: &str, count: f64| CountRecord {
            gene: "G".to_owned(),
            isoform_id: isoform_id.to_owned(),
            count,
        };
        let class4 = |isoform_id: &str, class: &str| Class4Row {
            isoform_id: isoform_id.to_owned(),
            class: class.to_owned(),
        };
        let counts = [
            record("ref", 3.0),
            record("early_end", 6.0),
            record("other_end", 2.5),
            record("no_gene", 1.0),
        ];
        let mut descriptions = DescResult {
            class4_rows: vec![
                class4("ref", "all_matched>=_ref"),
                class4("early_end", "all_matched_<_ref"),
                class4("other_end", "all_matched_<_ref"),
            ],
            class12_rows: vec![Class12Row {
                isoform_id: "ref".to_owned(),
                class: "reference".to_owned(),
            }],
            ..DescResult::default()
        };
        assert_eq!(
            unclassified_isoforms_summary(&descriptions, &counts).as_deref(),
            Some(
                "3 of 4 isoform(s), holding 9.5 read(s), have no class12 row: \
matched_splice_chain_within_5_percent=2 (8.5 reads), no_reference_at_locus=1 (1 reads)"
            )
        );

        // Nothing is said when every isoform has a row.
        for isoform_id in ["early_end", "other_end", "no_gene"] {
            descriptions.class12_rows.push(Class12Row {
                isoform_id: isoform_id.to_owned(),
                class: "full_matched<".to_owned(),
            });
        }
        assert_eq!(unclassified_isoforms_summary(&descriptions, &counts), None);
    }

    #[test]
    fn selections_from_two_genes_must_not_disagree_about_a_read() {
        let gene_row_ends = [(2, "A"), (2, "EMPTY"), (4, "B")];

        let disjoint = [
            pair("r1", "a1"),
            pair("r2", "a2"),
            pair("r3", "b1"),
            pair("r4", "b1"),
        ];
        reject_cross_gene_selections(&disjoint, &gene_row_ends).unwrap();

        // A reference annotated to both genes is the same catalog record in each.
        let same_isoform = [
            pair("r1", "a1"),
            pair("r2", "ab"),
            pair("r2", "ab"),
            pair("r4", "b1"),
        ];
        reject_cross_gene_selections(&same_isoform, &gene_row_ends).unwrap();

        let conflicting = [
            pair("r1", "a1"),
            pair("r2", "a2"),
            pair("r3", "b1"),
            pair("r2", "b2"),
        ];
        let message = reject_cross_gene_selections(&conflicting, &gene_row_ends)
            .unwrap_err()
            .to_string();
        assert!(
            message.contains("read \"r2\"")
                && message.contains("genes \"A\" and \"B\"")
                && message.contains("isoforms \"a2\" and \"b2\""),
            "{message}"
        );
    }

    #[test]
    fn staging_validation_failure_preserves_every_existing_destination() {
        let dir = std::env::temp_dir().join(format!(
            "trackcluster-counting-stage-{}-{}",
            std::process::id(),
            STAGING_SEQUENCE.fetch_add(1, Ordering::Relaxed)
        ));
        std::fs::create_dir_all(&dir).unwrap();
        let staged = dir.join("staged-one");
        let missing = dir.join("missing-two");
        let first = dir.join("first");
        let second = dir.join("second");
        std::fs::write(&staged, "new-one").unwrap();
        std::fs::write(&first, "old-one").unwrap();
        std::fs::write(&second, "old-two").unwrap();
        let error = publish_staged_files(&[(staged, first.clone()), (missing, second.clone())])
            .expect_err("missing staged file must fail preflight");
        assert!(format!("{error:#}").contains("missing-two"));
        assert_eq!(std::fs::read_to_string(&first).unwrap(), "old-one");
        assert_eq!(std::fs::read_to_string(&second).unwrap(), "old-two");
        std::fs::remove_dir_all(dir).unwrap();
    }
}

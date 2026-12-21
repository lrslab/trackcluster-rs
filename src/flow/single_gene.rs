//! Single-locus preparation with the same global alignment selection as preparedir.

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fs::{self, File};
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::time::{SystemTime, UNIX_EPOCH};

use anyhow::{bail, Context};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

use crate::annotate::addgene::{overlaps_reference, update_best_alignment, AddGeneOpts};
use crate::flow::artifact_layout::validate_pipeline_gene_namespace;
use crate::flow::artifact_manifest::{
    atomic_copy, atomic_write_with, sha256_file, InputArtifact, ToolIdentity,
};
use crate::flow::config::InvalidReadPolicy;
use crate::flow::full::FullFlowOptions;
use crate::flow::path_key::{
    ensure_destination_within, gene_artifact_path, gene_dir_path, write_gene_id_marker,
    write_gene_path_map, GeneId, SafePathComponent,
};
use crate::io::bed::{read_bed12, write_bed12_to_writer, Bed12Reader, RejectedReadRecord};
use crate::io::manifest::SampleRow;
use crate::model::{Strand, Transcript};

const SCHEMA_VERSION: u32 = 1;
// v2: a read lying in the exons of a target transcript is selected even when it
// covers too little of the transcript span. A v1 snapshot lacks those reads.
const SELECTION_POLICY: &str = "global_longest_first_span_or_exon_overlap_v2";
const SORT_POLICY: &str = "chrom_start_end_name_v1";

#[derive(Clone, Debug, Default)]
pub(crate) struct SingleGeneOptions {
    pub gene_label: Option<String>,
    pub selection_provenance: Option<PathBuf>,
    pub discovery_arguments: BTreeMap<String, String>,
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub(crate) struct Span {
    pub chrom: String,
    pub strand: String,
    pub start: u32,
    pub end: u32,
}

impl Span {
    fn of(tx: &Transcript) -> Self {
        Self {
            chrom: tx.chrom.clone(),
            strand: tx.strand.as_char().to_string(),
            start: tx.tx_start.get(),
            end: tx.tx_end.get(),
        }
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub(crate) struct SelectionSample {
    pub sample: Option<String>,
    pub group: Option<String>,
    pub source: InputArtifact,
    pub snapshot: InputArtifact,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub(crate) struct ReferenceMapping {
    transcript: String,
    original_metadata: Vec<String>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub(crate) struct SelectionManifest {
    pub schema_version: u32,
    pub status: String,
    pub selection_policy: String,
    pub sort_policy: String,
    pub invalid_read_policy: String,
    pub tool: ToolIdentity,
    pub output_root: String,
    pub gene: String,
    pub gene_label_source: String,
    pub reference_spans: Vec<Span>,
    pub original_reference: InputArtifact,
    pub reference_mapping: Vec<ReferenceMapping>,
    pub normalized_reference: InputArtifact,
    pub selected_reads: InputArtifact,
    pub samples: Vec<SelectionSample>,
    pub source_manifest: Option<InputArtifact>,
    pub snapshot_manifest: Option<InputArtifact>,
    pub parent_provenance: Option<InputArtifact>,
    pub historical_sources: Vec<InputArtifact>,
    pub fraction_read: f64,
    pub fraction_ref: f64,
    pub discovery_arguments: BTreeMap<String, String>,
    pub requested_threads: usize,
    pub effective_clustering_threads: usize,
    pub source_passes_match: bool,
}

#[derive(Clone, Debug)]
pub(crate) struct PreparedGene {
    pub gene: String,
    pub reference: PathBuf,
    pub reads: PathBuf,
    pub selection: PathBuf,
    pub rejected_read_tracks: usize,
}

#[derive(Default, Serialize)]
struct SelectionStats {
    sample: String,
    source_alignment_rows: usize,
    valid_alignment_rows: usize,
    rejected_alignment_rows: usize,
    unknown_strand_alignment_rows: usize,
    target_chrom_alignment_rows: usize,
    candidate_molecules: usize,
    dedup_rejected_molecules: usize,
    selected_molecules: usize,
    outside_five_prime_molecules: usize,
    outside_three_prime_molecules: usize,
    max_five_prime_extension: u32,
    max_three_prime_extension: u32,
}

pub(crate) fn selection_path(root: &Path, prefix: &str) -> PathBuf {
    root.join(format!("{prefix}_selection.json"))
}

pub(crate) fn load_selection(path: &Path) -> anyhow::Result<SelectionManifest> {
    let manifest: SelectionManifest = serde_json::from_reader(
        File::open(path).with_context(|| format!("open selection provenance {path:?}"))?,
    )
    .with_context(|| format!("parse selection provenance {path:?}"))?;
    if manifest.schema_version != SCHEMA_VERSION
        || manifest.selection_policy != SELECTION_POLICY
        || manifest.sort_policy != SORT_POLICY
        || manifest.status != "complete"
        || !manifest.source_passes_match
    {
        bail!("selection provenance is incomplete or incompatible: {path:?}; rerun flow-gene from complete reads");
    }
    Ok(manifest)
}

fn write_json(path: &Path, value: &SelectionManifest) -> anyhow::Result<()> {
    atomic_write_with(path, |file| {
        serde_json::to_writer_pretty(&mut *file, value)?;
        writeln!(file)?;
        Ok(())
    })
}

fn sorted_records(records: &mut [Transcript]) {
    records.sort_by(|a, b| {
        a.chrom
            .cmp(&b.chrom)
            .then(a.tx_start.cmp(&b.tx_start))
            .then(a.tx_end.cmp(&b.tx_end))
            .then(a.name.cmp(&b.name))
    });
}

fn bed_bytes(records: &[Transcript]) -> anyhow::Result<Vec<u8>> {
    let mut bytes = Vec::new();
    write_bed12_to_writer(&mut bytes, records.iter())?;
    Ok(bytes)
}

struct NormalizedReference {
    gene: GeneId,
    label_source: &'static str,
    refs: Vec<Transcript>,
    mapping: Vec<ReferenceMapping>,
    spans: Vec<Span>,
}

fn normalize_reference(path: &Path, label: Option<&str>) -> anyhow::Result<NormalizedReference> {
    let mut refs = read_bed12(path)?.collect::<Result<Vec<_>, _>>()?;
    let first = refs
        .first()
        .context("flow-gene: reference must contain at least one transcript")?;
    if first.strand == Strand::Unknown {
        bail!("flow-gene: reference strand must be + or -");
    }
    let mut ids = HashSet::new();
    let mut genes = BTreeSet::new();
    for tx in &refs {
        if tx.chrom != first.chrom || tx.strand != first.strand {
            bail!("flow-gene: all reference transcripts must have the same chromosome and known strand");
        }
        if tx.name.trim().is_empty() || !ids.insert(&tx.name) {
            bail!(
                "flow-gene: reference transcript IDs must be nonempty and unique: {:?}",
                tx.name
            );
        }
        if let Some(gene) = tx
            .metadata()
            .gene_id_field()
            .map(str::trim)
            .filter(|g| !g.is_empty() && !matches!(*g, "none" | "." | "NA"))
        {
            genes.insert(gene.to_owned());
        }
    }
    if label.is_none() && (genes.len() > 1 || genes.iter().any(|g| g.contains("||"))) {
        bail!("flow-gene: conflicting reference gene IDs; use --gene-label for an intentional single analysis unit");
    }
    let start = refs.iter().map(|tx| tx.tx_start.get()).min().unwrap();
    let end = refs.iter().map(|tx| tx.tx_end.get()).max().unwrap();
    let generated = format!(
        "locus_{}_{}_{}_{}",
        first.chrom,
        start,
        end,
        if first.strand == Strand::Plus {
            "plus"
        } else {
            "minus"
        }
    );
    let value = label
        .or_else(|| genes.first().map(String::as_str))
        .unwrap_or(&generated);
    if value.contains("||") || matches!(value, "none" | "." | "NA") || value.trim() != value {
        bail!("flow-gene: --gene-label must be a single non-missing gene label");
    }
    let gene = GeneId::parse(value)?;
    let label_source = if label.is_some() {
        "explicit_override"
    } else if genes.is_empty() {
        "generated_locus"
    } else {
        "reference_gene_id"
    };
    let mapping = refs
        .iter()
        .map(|tx| ReferenceMapping {
            transcript: tx.name.clone(),
            original_metadata: tx.extra_fields.clone(),
        })
        .collect();
    for tx in &mut refs {
        tx.metadata_mut().set_gene_id(gene.as_str());
    }
    sorted_records(&mut refs);
    let spans = refs
        .iter()
        .map(Span::of)
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    Ok(NormalizedReference {
        gene,
        label_source,
        refs,
        mapping,
        spans,
    })
}

struct HashingRead<R> {
    inner: R,
    hash: Sha256,
    bytes: u64,
}
impl<R: Read> Read for HashingRead<R> {
    fn read(&mut self, bytes: &mut [u8]) -> std::io::Result<usize> {
        let n = self.inner.read(bytes)?;
        self.hash.update(&bytes[..n]);
        self.bytes += n as u64;
        Ok(n)
    }
}

fn scan_reads(
    path: &Path,
    policy: InvalidReadPolicy,
    mut visit: impl FnMut(Transcript),
) -> anyhow::Result<(InputArtifact, Vec<RejectedReadRecord>)> {
    let mut source = HashingRead {
        inner: File::open(path).with_context(|| format!("open reads {path:?}"))?,
        hash: Sha256::new(),
        bytes: 0,
    };
    let mut reader =
        Bed12Reader::from_reader(path, BufReader::with_capacity(1024 * 1024, &mut source));
    loop {
        let next = match policy {
            InvalidReadPolicy::Skip => reader.next_recovering_read(),
            InvalidReadPolicy::Fail => reader.next_strict_read(),
        }?;
        let Some(tx) = next else { break };
        visit(tx);
    }
    let rejected = reader.take_rejected_reads();
    drop(reader);
    Ok((
        InputArtifact {
            role: "source_reads".to_owned(),
            path: fs::canonicalize(path)?.to_string_lossy().into_owned(),
            sha256: format!("sha256:{:x}", source.hash.finalize()),
            bytes: source.bytes,
        },
        rejected,
    ))
}

fn select_reads(
    path: &Path,
    refs: &[Transcript],
    opts: AddGeneOpts,
    policy: InvalidReadPolicy,
    sample: Option<&str>,
) -> anyhow::Result<(
    Vec<Transcript>,
    InputArtifact,
    SelectionStats,
    Vec<RejectedReadRecord>,
)> {
    let mut stats = SelectionStats {
        sample: sample.unwrap_or("single").to_owned(),
        ..Default::default()
    };
    let mut candidates = HashSet::new();
    let matches = |tx: &Transcript| {
        tx.chrom == refs[0].chrom
            && tx.strand == refs[0].strand
            && refs
                .iter()
                .any(|reference| overlaps_reference(tx, reference, opts))
    };
    let (before, rejected) = scan_reads(path, policy, |tx| {
        stats.valid_alignment_rows += 1;
        stats.unknown_strand_alignment_rows += usize::from(tx.strand == Strand::Unknown);
        stats.target_chrom_alignment_rows += usize::from(tx.chrom == refs[0].chrom);
        if matches(&tx) {
            candidates.insert(tx.name);
        }
    })?;
    stats.rejected_alignment_rows = rejected.len();
    stats.source_alignment_rows = stats.valid_alignment_rows + rejected.len();
    stats.candidate_molecules = candidates.len();
    let mut winners: HashMap<String, Transcript> = HashMap::new();
    let (after, _) = scan_reads(path, policy, |tx| {
        if candidates.contains(&tx.name) {
            match winners.entry(tx.name.clone()) {
                std::collections::hash_map::Entry::Vacant(slot) => {
                    slot.insert(tx);
                }
                std::collections::hash_map::Entry::Occupied(mut slot) => {
                    update_best_alignment(slot.get_mut(), &tx);
                }
            }
        }
    })?;
    if before != after {
        bail!("flow-gene: reads changed between selection passes: {path:?}");
    }
    let start = refs.iter().map(|tx| tx.tx_start.get()).min().unwrap();
    let end = refs.iter().map(|tx| tx.tx_end.get()).max().unwrap();
    let reads = winners
        .into_values()
        .filter(matches)
        .inspect(|tx| {
            let left = start.saturating_sub(tx.tx_start.get());
            let right = tx.tx_end.get().saturating_sub(end);
            let (five, three) = if tx.strand == Strand::Plus {
                (left, right)
            } else {
                (right, left)
            };
            stats.outside_five_prime_molecules += usize::from(five > 0);
            stats.outside_three_prime_molecules += usize::from(three > 0);
            stats.max_five_prime_extension = stats.max_five_prime_extension.max(five);
            stats.max_three_prime_extension = stats.max_three_prime_extension.max(three);
        })
        .collect::<Vec<_>>();
    stats.selected_molecules = reads.len();
    stats.dedup_rejected_molecules = stats.candidate_molecules - reads.len();
    Ok((reads, before, stats, rejected))
}

fn same_content(left: &InputArtifact, right: &InputArtifact) -> bool {
    left.sha256 == right.sha256 && left.bytes == right.bytes
}

fn fingerprint(role: &str, path: &Path) -> anyhow::Result<InputArtifact> {
    InputArtifact::from_file(role, &fs::canonicalize(path)?)
}

struct StageDir(PathBuf);
impl Drop for StageDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

pub(crate) fn prepare(
    opts: &FullFlowOptions,
    single: &SingleGeneOptions,
    sample_rows: Option<&[SampleRow]>,
) -> anyhow::Result<PreparedGene> {
    let prefix = SafePathComponent::parse("output prefix", &opts.prefix)?;
    let original_reference = fingerprint("original_reference", &opts.reference)?;
    let NormalizedReference {
        gene,
        label_source,
        refs,
        mapping: reference_mapping,
        spans: reference_spans,
    } = normalize_reference(&opts.reference, single.gene_label.as_deref())?;
    if original_reference != fingerprint("original_reference", &opts.reference)? {
        bail!("flow-gene: reference changed while being normalized");
    }
    validate_pipeline_gene_namespace(std::slice::from_ref(&gene), Some(&prefix))?;
    gene_dir_path(&opts.output_root, &gene)?;
    let parent_provenance = single
        .selection_provenance
        .as_deref()
        .map(|path| fingerprint("parent_selection", path))
        .transpose()?;
    let parent = single
        .selection_provenance
        .as_deref()
        .map(load_selection)
        .transpose()?;
    let output_root = fs::canonicalize(&opts.output_root)?;
    if let Some(parent) = &parent {
        if output_root.starts_with(&parent.output_root) {
            bail!("flow-gene: snapshot reuse requires an output root outside the previous output tree");
        }
    }
    if let Some(parent) = &parent {
        if parent.reference_spans != reference_spans
            || opts.prepare.fraction_read < parent.fraction_read
            || opts.prepare.fraction_ref < parent.fraction_ref
            || opts.runtime.invalid_read_policy.to_string() != parent.invalid_read_policy
        {
            bail!("flow-gene: snapshot reference spans, thresholds or selection policy are incompatible; rerun from complete reads");
        }
    }
    let sources: Vec<(Option<String>, Option<String>, PathBuf)> = if let Some(rows) = sample_rows {
        rows.iter()
            .map(|row| {
                (
                    Some(row.sample.clone()),
                    row.group.clone(),
                    row.reads.clone(),
                )
            })
            .collect()
    } else {
        vec![(
            None,
            None,
            opts.reads
                .clone()
                .context("flow-gene: reads required for selection")?,
        )]
    };
    if let Some(parent) = &parent {
        let identities = sources.iter().map(|(s, g, _)| (s, g)).collect::<Vec<_>>();
        let expected = parent
            .samples
            .iter()
            .map(|s| (&s.sample, &s.group))
            .collect::<Vec<_>>();
        if identities != expected {
            bail!("flow-gene: snapshot samples/groups differ from provenance");
        }
    }
    let source_manifest = opts
        .manifest
        .as_deref()
        .map(|path| fingerprint("source_manifest", path))
        .transpose()?;
    if let Some(path) = opts.manifest.as_deref() {
        // Bind the earlier parsed identities and paths to the captured manifest bytes.
        if Some(crate::io::manifest::read_manifest_tsv(path)?.as_slice()) != sample_rows {
            bail!("flow-gene: sample manifest changed before selection");
        }
    }
    if let Some(parent) = &parent {
        match (&source_manifest, &parent.snapshot_manifest) {
            (Some(actual), Some(expected)) if same_content(actual, expected) => {}
            (None, None) => {}
            _ => bail!("flow-gene: snapshot manifest differs from provenance"),
        }
    }
    let nonce = SystemTime::now().duration_since(UNIX_EPOCH)?.as_nanos();
    let staging = StageDir(
        opts.output_root
            .join(format!(".flow-gene-stage-{}-{nonce}", std::process::id())),
    );
    fs::create_dir(&staging.0)?;
    let reference_path = gene_artifact_path(&opts.output_root, &gene, "_gff.bed")?;
    let reads_path = gene_artifact_path(&opts.output_root, &gene, "_nano.bed")?;
    let selection = selection_path(&opts.output_root, &opts.prefix);
    let samples_dir = opts
        .output_root
        .join(format!("{}_selected_reads", opts.prefix));
    let samples_manifest_path = opts
        .output_root
        .join(format!("{}_selected_samples.tsv", opts.prefix));
    let staged_ref = staging.0.join("reference.bed");
    fs::write(&staged_ref, bed_bytes(&refs)?)?;
    let mut publications = vec![(staged_ref, reference_path.clone())];
    let mut samples = Vec::new();
    let mut all_reads = Vec::new();
    let mut stats = Vec::new();
    let mut rejections = Vec::new();
    let mut snapshot_rows = Vec::new();
    for (index, (sample, group, path)) in sources.iter().enumerate() {
        let (mut reads, source, stat, rejected) = select_reads(
            path,
            &refs,
            AddGeneOpts::for_reads(opts.prepare.fraction_read, opts.prepare.fraction_ref),
            opts.runtime.invalid_read_policy,
            sample.as_deref(),
        )?;
        if let Some(parent) = &parent {
            if !same_content(&source, &parent.samples[index].snapshot) {
                bail!("flow-gene: snapshot reads differ from provenance for sample {sample:?}");
            }
        }
        for tx in &mut reads {
            tx.metadata_mut().set_gene_id(gene.as_str());
        }
        sorted_records(&mut reads);
        let staged = staging.0.join(format!("sample-{index}.bed"));
        fs::write(&staged, bed_bytes(&reads)?)?;
        let snapshot_path = if let Some(sample) = sample {
            // Sample identifiers follow manifest rules, which allow more than gene IDs.
            // The s~ namespace cannot collide with plain or g~-encoded gene path keys.
            let key = GeneId::parse(sample)
                .map(|id| id.path_key().as_str().to_owned())
                .unwrap_or_else(|_| format!("s~h~{:x}", Sha256::digest(sample.as_bytes())));
            // The ordinal also separates sample IDs that differ only by case on
            // case-insensitive filesystems. Manifest order is part of provenance.
            samples_dir.join(format!("{:06}-{key}.bed", index + 1))
        } else {
            reads_path.clone()
        };
        let mut snapshot = fingerprint("selected_sample_reads", &staged)?;
        snapshot.path = snapshot_path.to_string_lossy().into_owned();
        samples.push(SelectionSample {
            sample: sample.clone(),
            group: group.clone(),
            source,
            snapshot,
        });
        if let Some(sample) = sample {
            snapshot_rows.push((sample.clone(), group.clone(), snapshot_path.clone()));
            publications.push((staged, snapshot_path));
            for tx in &mut reads {
                tx.name = crate::sample::tagged_read_name(sample, &tx.name);
            }
        }
        all_reads.extend(reads);
        stats.push(stat);
        rejections.extend(rejected);
    }
    sorted_records(&mut all_reads);
    let staged_reads = staging.0.join("reads.bed");
    fs::write(&staged_reads, bed_bytes(&all_reads)?)?;
    publications.push((staged_reads, reads_path.clone()));
    let mut snapshot_manifest = None;
    if sample_rows.is_some() {
        let staged = staging.0.join("samples.tsv");
        // The shared parser uses plain TSV and treats leading '#' as a comment.
        // Put a './'-prefixed path first so every accepted sample ID stays data.
        let mut writer = BufWriter::new(File::create(&staged)?);
        writeln!(writer, "reads\tsample\tgroup")?;
        for (sample, group, path) in &snapshot_rows {
            let relative = path.strip_prefix(&opts.output_root)?;
            // Keep leading whitespace in the prefix away from field trimming.
            writeln!(
                writer,
                "./{}\t{sample}\t{}",
                relative.to_str().context("non-UTF8 snapshot path")?,
                group.as_deref().unwrap_or(""),
            )?;
        }
        writer.flush()?;
        let mut artifact = fingerprint("snapshot_manifest", &staged)?;
        artifact.path = samples_manifest_path.to_string_lossy().into_owned();
        snapshot_manifest = Some(artifact);
        publications.push((staged, samples_manifest_path));
    }
    let staged_stats = staging.0.join("selection.tsv");
    let mut writer = csv::WriterBuilder::new()
        .delimiter(b'\t')
        .from_path(&staged_stats)?;
    for row in &stats {
        writer.serialize(row)?;
    }
    writer.flush()?;
    publications.push((
        staged_stats,
        opts.output_root
            .join(format!("{}_selection.tsv", opts.prefix)),
    ));
    let staged_rejected = staging.0.join("rejected.tsv");
    crate::io::bed::write_rejected_reads_tsv(&staged_rejected, &rejections)?;
    publications.push((
        staged_rejected,
        opts.output_root
            .join(format!("{}_rejected_reads.tsv", opts.prefix)),
    ));
    // There is no competing gene in this reference. Replace any earlier full-flow
    // tie report at the same prefix, including for a later count-only replay.
    let ties = staging.0.join("gene_id_ties.tsv");
    crate::count::evidence::tie_writer(File::create(&ties)?)?.flush()?;
    publications.push((
        ties,
        opts.output_root.join(format!(
            "{}{}",
            opts.prefix,
            crate::count::evidence::GENE_TIES_SUFFIX
        )),
    ));
    let normalized_reference = artifact_at_destination(&publications[0])?;
    let selected_reads = artifact_at_destination(
        publications
            .iter()
            .find(|(_, dest)| dest == &reads_path)
            .unwrap(),
    )?;
    if sample_rows.is_none() {
        samples[0].snapshot = selected_reads.clone();
    }
    let mut manifest = SelectionManifest {
        schema_version: SCHEMA_VERSION,
        status: "publishing".to_owned(),
        selection_policy: SELECTION_POLICY.to_owned(),
        sort_policy: SORT_POLICY.to_owned(),
        invalid_read_policy: opts.runtime.invalid_read_policy.to_string(),
        tool: ToolIdentity::current(),
        output_root: output_root.to_string_lossy().into_owned(),
        gene: gene.as_str().to_owned(),
        gene_label_source: label_source.to_owned(),
        reference_spans,
        original_reference,
        reference_mapping,
        normalized_reference,
        selected_reads,
        samples,
        source_manifest,
        snapshot_manifest,
        parent_provenance,
        historical_sources: Vec::new(),
        fraction_read: opts.prepare.fraction_read,
        fraction_ref: opts.prepare.fraction_ref,
        discovery_arguments: single.discovery_arguments.clone(),
        requested_threads: opts.runtime.threads,
        effective_clustering_threads: 1,
        source_passes_match: true,
    };
    manifest.historical_sources = parent
        .map(|m| m.historical_sources)
        .unwrap_or_else(|| manifest.samples.iter().map(|s| s.source.clone()).collect());
    // Validate small metadata again before making the new selection visible.
    if manifest.original_reference != fingerprint("original_reference", &opts.reference)? {
        bail!("flow-gene: reference changed during selection");
    }
    if let Some(source) = &manifest.source_manifest {
        if !same_content(
            source,
            &fingerprint("source_manifest", opts.manifest.as_deref().unwrap())?,
        ) {
            bail!("flow-gene: sample manifest changed during selection");
        }
    }
    if let Some(source) = &manifest.parent_provenance {
        if !same_content(
            source,
            &fingerprint(
                "parent_selection",
                single.selection_provenance.as_deref().unwrap(),
            )?,
        ) {
            bail!("flow-gene: parent provenance changed during selection");
        }
    }
    for (_, dest) in &publications {
        ensure_destination_within(&opts.output_root, dest)?;
    }
    ensure_destination_within(&opts.output_root, &selection)?;
    let gene_list = opts.output_root.join(format!("{}_gene.txt", opts.prefix));
    write_json(&selection, &manifest)?;
    atomic_write_with(&gene_list, |_| Ok(()))?;
    let directory = gene_dir_path(&opts.output_root, &gene)?;
    fs::create_dir_all(&directory)?;
    write_gene_id_marker(&directory, &gene)?;
    for (source, dest) in &publications {
        if let Some(parent) = dest.parent() {
            fs::create_dir_all(parent)?;
        }
        atomic_copy(source, dest)?;
    }
    for suffix in ["_dedup.bed", "_novel.bed", "_pooled_reads.bed"] {
        let path = opts.output_root.join(format!("{}{suffix}", opts.prefix));
        match fs::symlink_metadata(&path) {
            Ok(metadata) if metadata.is_file() => fs::remove_file(path)?,
            Ok(_) => bail!("flow-gene: stale preparation output is not a regular file: {path:?}"),
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
            Err(e) => return Err(e.into()),
        }
    }
    write_gene_path_map(
        &opts
            .output_root
            .join(format!("{}_gene_paths.tsv", opts.prefix)),
        std::slice::from_ref(&gene),
    )?;
    if all_reads.is_empty() {
        manifest.status = "no_selected_reads".to_owned();
        write_json(&selection, &manifest)?;
        bail!("flow-gene: no selected reads; see selection diagnostics; check chromosome names (chr1 versus 1), '.' read strand, thresholds and genome assembly");
    }
    atomic_write_with(&gene_list, |file| {
        writeln!(file, "{}", gene.as_str())?;
        Ok(())
    })?;
    manifest.status = "complete".to_owned();
    write_json(&selection, &manifest)?;
    Ok(PreparedGene {
        gene: gene.as_str().to_owned(),
        reference: reference_path,
        reads: reads_path,
        selection,
        rejected_read_tracks: rejections.len(),
    })
}

fn artifact_at_destination(
    (staged, destination): &(PathBuf, PathBuf),
) -> anyhow::Result<InputArtifact> {
    let mut artifact = fingerprint("prepared", staged)?;
    artifact.path = destination.to_string_lossy().into_owned();
    Ok(artifact)
}

pub(crate) fn validate_count_only(
    opts: &FullFlowOptions,
    single: &SingleGeneOptions,
    rows: Option<&[SampleRow]>,
) -> anyhow::Result<PreparedGene> {
    let selection = selection_path(&opts.output_root, &opts.prefix);
    let saved = load_selection(&selection)?;
    let NormalizedReference { gene, refs, .. } =
        normalize_reference(&opts.reference, single.gene_label.as_deref())?;
    if gene.as_str() != saved.gene
        || format!("sha256:{:x}", Sha256::digest(bed_bytes(&refs)?))
            != saved.normalized_reference.sha256
        || opts.prepare.fraction_read != saved.fraction_read
        || opts.prepare.fraction_ref != saved.fraction_ref
        || opts.runtime.invalid_read_policy.to_string() != saved.invalid_read_policy
        || single.discovery_arguments != saved.discovery_arguments
    {
        bail!("flow-gene: count-only reference or discovery configuration differs; rerun without --count-only");
    }
    let samples = rows
        .map(|rows| {
            rows.iter()
                .map(|r| (Some(r.sample.clone()), r.group.clone()))
                .collect::<Vec<_>>()
        })
        .unwrap_or_else(|| vec![(None, None)]);
    let expected = saved
        .samples
        .iter()
        .map(|s| (s.sample.clone(), s.group.clone()))
        .collect::<Vec<_>>();
    if samples != expected {
        bail!("flow-gene: count-only sample/group identities differ from selection");
    }
    let reference = gene_artifact_path(&opts.output_root, &gene, "_gff.bed")?;
    let reads = gene_artifact_path(&opts.output_root, &gene, "_nano.bed")?;
    if sha256_file(&reference)? != saved.normalized_reference.sha256
        || sha256_file(&reads)? != saved.selected_reads.sha256
    {
        bail!("flow-gene: prepared inputs changed since selection; rerun without --count-only");
    }
    Ok(PreparedGene {
        gene: saved.gene,
        reference,
        reads,
        selection,
        rejected_read_tracks: 0,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;

    fn temporary_root() -> StageDir {
        let nonce = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let path = std::env::temp_dir().join(format!(
            "trackcluster-single-selection-{}-{nonce}",
            std::process::id()
        ));
        fs::create_dir(&path).unwrap();
        StageDir(path)
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(48))]
        #[test]
        fn two_pass_selection_equals_preparedir(
            tracks in prop::collection::vec((0u8..12, 0u8..3, 0u8..3, 0u32..320, 6u32..100, any::<bool>()), 0..70),
            minus in any::<bool>(),
            read_fraction in prop::sample::select(vec![0.0, 0.01, 0.5, 1.0]),
            ref_fraction in prop::sample::select(vec![0.0, 0.05, 0.5, 1.0]),
        ) {
            let root = temporary_root();
            let path = root.0.join("reads.bed");
            let mut bytes = String::new();
            for (id, chr, strand, start, width, spliced) in tracks {
                let strand = ["+", "-", "."][strand as usize];
                let end = start + width;
                let (count, sizes, starts) = if spliced {
                    (2, format!("{0},{0},", width / 3), format!("0,{},", width - width / 3))
                } else { (1, format!("{width},"), "0,".to_owned()) };
                bytes.push_str(&format!("chr{chr}\t{start}\t{end}\tr{id}\t0\t{strand}\t0\t0\t0\t{count}\t{sizes}\t{starts}\n"));
            }
            fs::write(&path, bytes).unwrap();
            let reference_path = root.0.join("ref.bed");
            let strand = if minus { "-" } else { "+" };
            fs::write(&reference_path, format!(
                "chr1\t100\t220\tref1\t0\t{strand}\t0\t0\t0\t1\t120,\t0,\nchr1\t120\t180\tref2\t0\t{strand}\t0\t0\t0\t1\t60,\t0,\n"
            )).unwrap();
            let NormalizedReference { refs, .. } = normalize_reference(&reference_path, Some("GENE")).unwrap();
            let opts = AddGeneOpts::for_reads(read_fraction, ref_fraction);
            let (mut selected, fingerprint, _, _) = select_reads(&path, &refs, opts, InvalidReadPolicy::Skip, None).unwrap();
            prop_assert_eq!(fingerprint.sha256, sha256_file(&path).unwrap());
            for tx in &mut selected { tx.metadata_mut().set_gene_id("GENE"); }
            sorted_records(&mut selected);
            let raw = read_bed12(&path).unwrap().collect::<Result<Vec<_>, _>>().unwrap();
            let output = root.0.join("prepared");
            let prepared = crate::flow::preparedir::prepare_dir_for_test(&raw, &refs, &output, "all", opts).unwrap();
            let expected = if prepared.genes.is_empty() { Vec::new() } else {
                read_bed12(output.join("GENE/GENE_nano.bed")).unwrap().collect::<Result<Vec<_>, _>>().unwrap()
            };
            prop_assert_eq!(selected, expected);
        }
    }
}

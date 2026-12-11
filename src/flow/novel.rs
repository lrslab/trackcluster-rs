//! TrackCluster's strand-aware interval merging, support filtering and region marks.
//!
//! Based on Runsheng/trackcluster at 04042cf7d2da046424c82e1d2e5abdf5b2d56d9c:
//! `pre.py` (merge/subtract/mergedbed2bigg), `flow.py` and `batch.py`.
//! No external process is needed. Region marks delimit discovery without adding evidence.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

use anyhow::{bail, Context};
use serde::{Deserialize, Serialize};

use crate::annotate::addgene::{
    gene_name as reference_gene_field, overlaps_reference, AddGeneOpts,
};
use crate::flow::artifact_layout::validate_pipeline_gene_namespace;
use crate::flow::artifact_manifest::{
    atomic_copy, atomic_write_with, InputArtifact, ToolIdentity, MANIFEST_FILE_NAME,
};
use crate::flow::config::NovelGeneConfig;
use crate::flow::full::BatchRunOptions;
use crate::flow::path_key::{
    ensure_destination_within, gene_artifact_path, gene_dir_path, validate_gene_ids, GeneId,
    SafePathComponent,
};
use crate::flow::preparedir::{
    create_gene_directory, invalidate_prepared_gene_list, publish_prepared_gene_list,
    write_prepared_gene_path_map, GeneWriterCache, PrepareTempDir,
};
use crate::interval::{intersect_pairs, IntersectOpts, StrandMode};
use crate::io::bed::{read_bed12, write_bed12_to_writer};
use crate::model::{Bed12Attrs, Coord, Interval, Strand, Transcript};

pub(super) const SELECTION_SUFFIX: &str = "_novel_discovery.json";
pub(super) const UNUSED_SUFFIX: &str = "_novel_unused.bed";
pub(super) const ISOFORMS_SUFFIX: &str = "_isoform_novel.bed";
const ARTIFACT_SUFFIXES: &[&str] = &[
    "_novel.bed",
    "_novel_regions.bed",
    "_novel_loci.tsv",
    UNUSED_SUFFIX,
];

#[derive(Clone, Debug, Serialize, Deserialize)]
pub(super) struct Selection {
    schema_version: u32,
    config: NovelGeneConfig,
    fraction_read: f64,
    fraction_ref: f64,
    pub(super) genes: Vec<String>,
    pub(super) novel_genes: Vec<String>,
    artifacts: Vec<InputArtifact>,
    #[serde(default)]
    gene_runs: Vec<InputArtifact>,
    tool: ToolIdentity,
}

pub(super) fn path(root: &Path, prefix: &str, suffix: &str) -> anyhow::Result<PathBuf> {
    let prefix = SafePathComponent::parse("output prefix", prefix)?;
    let path = root.join(format!("{}{suffix}", prefix.as_str()));
    ensure_destination_within(root, &path)?;
    Ok(path)
}

/// Recount reads the committed selection, never guesses discovery from directory names.
pub(super) fn load(root: &Path, prefix: &str) -> anyhow::Result<Option<Selection>> {
    let manifest = path(root, prefix, SELECTION_SUFFIX)?;
    if !manifest.try_exists()? {
        if path(root, prefix, "_novel_loci.tsv")?.try_exists()?
            || path(root, prefix, "_novel_regions.bed")?.try_exists()?
        {
            bail!("novel-gene selection is missing; rerun flow without --count-only");
        }
        return Ok(None);
    }
    InputArtifact::from_file("novel selection", &manifest)?;
    let selection: Selection = serde_json::from_slice(&fs::read(&manifest)?)
        .with_context(|| format!("read novel-gene selection {manifest:?}"))?;
    if selection.schema_version != 2 {
        bail!("unsupported novel-gene selection schema; rerun flow without --count-only");
    }
    selection.config.validate()?;
    AddGeneOpts::span_only(selection.fraction_read, selection.fraction_ref).validate()?;
    validate_gene_ids(selection.genes.iter().map(String::as_str))?;
    validate_gene_ids(selection.novel_genes.iter().map(String::as_str))?;
    let selected: HashSet<_> = selection.genes.iter().collect();
    if selected.len() != selection.genes.len()
        || !selection.novel_genes.iter().all(|g| selected.contains(g))
    {
        bail!("novel-gene selection is inconsistent; rerun flow without --count-only");
    }
    if selection.artifacts.len() != ARTIFACT_SUFFIXES.len() {
        bail!("novel-gene selection has incomplete artifact evidence");
    }
    for suffix in ARTIFACT_SUFFIXES {
        let recorded = selection
            .artifacts
            .iter()
            .find(|a| a.role == *suffix)
            .context("novel-gene selection is missing an artifact")?;
        // Resolve current files under this prefix, independent of the producer's cwd.
        let current = InputArtifact::from_file(suffix, &path(root, prefix, suffix)?)?;
        if current.sha256 != recorded.sha256 || current.bytes != recorded.bytes {
            bail!(
                "novel-gene selection artifact {suffix} changed; rerun flow without --count-only"
            );
        }
    }
    // The retained region marks are independent, hashed evidence of which genes
    // belong in the novel-only catalog, including a legitimately empty selection.
    let mut novel: HashSet<_> = selection.novel_genes.iter().map(String::as_str).collect();
    if novel.len() != selection.novel_genes.len() {
        bail!("duplicate gene in novel-gene selection; rerun flow without --count-only");
    }
    for region in read_bed12(path(root, prefix, "_novel_regions.bed")?)? {
        if !novel.remove(region?.name.as_str()) {
            bail!("novel-gene selection differs from retained regions; rerun flow without --count-only");
        }
    }
    if !novel.is_empty() {
        bail!(
            "novel-gene selection differs from retained regions; rerun flow without --count-only"
        );
    }
    if selection.gene_runs.len() != selection.genes.len() {
        bail!("novel-gene selection has incomplete gene run evidence; rerun flow without --count-only");
    }
    for (gene, recorded) in selection.genes.iter().zip(&selection.gene_runs) {
        let current = gene_run(root, gene)?;
        if recorded.role != *gene
            || recorded.sha256 != current.sha256
            || recorded.bytes != current.bytes
        {
            bail!("novel-gene selection for prefix {prefix:?} no longer matches the completed run for gene {gene:?}; rerun flow without --count-only");
        }
    }
    Ok(Some(selection))
}

fn gene_run(root: &Path, gene: &str) -> anyhow::Result<InputArtifact> {
    let manifest = gene_dir_path(root, &GeneId::parse(gene)?)?.join(MANIFEST_FILE_NAME);
    InputArtifact::from_file(gene, &manifest).with_context(|| {
        format!("verify completed run for gene {gene:?}; rerun flow without --count-only")
    })
}

pub(super) fn complete(root: &Path, prefix: &str, mut selection: Selection) -> anyhow::Result<()> {
    selection.gene_runs = selection
        .genes
        .iter()
        .map(|gene| gene_run(root, gene))
        .collect::<anyhow::Result<_>>()?;
    atomic_write_with(&path(root, prefix, SELECTION_SUFFIX)?, |w| {
        serde_json::to_writer_pretty(&mut *w, &selection)?;
        writeln!(w)?;
        Ok(())
    })?;
    publish_prepared_gene_list(
        root,
        &SafePathComponent::parse("output prefix", prefix)?,
        &selection.genes,
    )
}

pub(super) fn clear(root: &Path, prefix: &str) -> anyhow::Result<()> {
    for suffix in [
        SELECTION_SUFFIX,
        "_novel_regions.bed",
        "_novel_loci.tsv",
        UNUSED_SUFFIX,
        ISOFORMS_SUFFIX,
    ] {
        let target = path(root, prefix, suffix)?;
        match fs::remove_file(&target) {
            Ok(()) => {}
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
            Err(e) => {
                return Err(e).with_context(|| format!("remove stale novel-gene output {target:?}"))
            }
        }
    }
    Ok(())
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct SpanSupport {
    end: u32,
    reads: usize,
}

// Keep only merged spans in memory. Full reads are streamed again for preparation.
type Regions = BTreeMap<(String, Strand), BTreeMap<u32, SpanSupport>>;

fn add_span(spans: &mut BTreeMap<u32, SpanSupport>, mut start: u32, mut end: u32) {
    let mut reads = 1;
    if let Some((&left, &span)) = spans.range(..=start).next_back() {
        if span.end >= start {
            spans.remove(&left);
            start = left;
            end = end.max(span.end);
            reads += span.reads;
        }
    }
    // bedtools merge includes book-ended intervals and transitive bridges.
    while let Some((&next, &span)) = spans.range(start..=end).next() {
        spans.remove(&next);
        end = end.max(span.end);
        reads += span.reads;
    }
    spans.insert(start, SpanSupport { end, reads });
}

struct Candidate {
    marker: Transcript,
    support: usize,
    selected_reads: usize,
    status: &'static str,
}

fn marker(chrom: &str, strand: Strand, start: u32, end: u32) -> anyhow::Result<Transcript> {
    let direction = match strand {
        Strand::Plus => "f",
        Strand::Minus => "r",
        Strand::Unknown => "u",
    };
    let name = format!("NOVEL_{chrom}_{start}_{end}_{direction}");
    let mut tx = Transcript::new(
        chrom.to_owned(),
        strand,
        Coord::new(start),
        Coord::new(end),
        name.clone(),
        vec![Interval::new(Coord::new(start), Coord::new(end))?],
        Bed12Attrs {
            score: 0,
            thick_start: Coord::new(start),
            thick_end: Coord::new(start),
            item_rgb: "0".to_owned(),
            extra_fields: Vec::new(),
        },
    )?;
    tx.metadata_mut().set_gene_id(name);
    tx.metadata_mut().set_transcript_type("region_mark");
    Ok(tx)
}

fn supported_isoforms(
    args: &BatchRunOptions,
    genes: &[String],
    minimum: usize,
) -> anyhow::Result<Vec<Transcript>> {
    let mut supported = Vec::new();
    for name in genes {
        let gene = GeneId::parse(name)?;
        let mapping = gene_artifact_path(&args.output_root, &gene, "_read_to_isoform.tsv")?;
        let mut support: HashMap<String, HashSet<String>> = HashMap::new();
        for line in BufReader::new(File::open(&mapping)?).lines() {
            let line = line?;
            if line.is_empty() {
                continue;
            }
            let (read, isoform) = line
                .split_once('\t')
                .context("invalid verified discovery mapping")?;
            let names = support.entry(isoform.to_owned()).or_default();
            // Enough to decide the threshold; never count a molecule twice.
            if names.len() < minimum {
                names.insert(read.to_owned());
            }
        }
        let catalog = gene_artifact_path(
            &args.output_root,
            &gene,
            args.cluster_mode.per_gene_isoform_suffix(),
        )?;
        for tx in read_bed12(catalog)? {
            let tx = tx?;
            if support.get(&tx.name).is_some_and(|s| s.len() >= minimum) {
                supported.push(tx);
            }
        }
    }
    Ok(supported)
}

/// Prepare the second pass from the original unmatched snapshot. The caller runs
/// these genes with the same clustering, sampling and completion checks as known genes.
pub(super) fn prepare(
    args: &BatchRunOptions,
    prefix: &str,
    config: NovelGeneConfig,
    reference: &Path,
    known_genes: &[String],
    verified_genes: &[String],
) -> anyhow::Result<Selection> {
    config.validate()?;
    let component = SafePathComponent::parse("output prefix", prefix)?;
    let source = path(&args.input_root, prefix, "_novel.bed")?;
    let before = InputArtifact::from_file("unmatched reads", &source)?;
    let mut regions = Regions::new();
    for tx in read_bed12(&source)? {
        let tx = tx?;
        add_span(
            regions.entry((tx.chrom, tx.strand)).or_default(),
            tx.tx_start.get(),
            tx.tx_end.get(),
        );
    }
    let mut candidates = Vec::new();
    for ((chrom, strand), spans) in regions {
        for (start, span) in spans {
            candidates.push(Candidate {
                marker: marker(&chrom, strand, start, span.end)?,
                support: span.reads,
                selected_reads: 0,
                status: if strand == Strand::Unknown {
                    "unknown_strand"
                } else if span.reads < config.min_reads {
                    "low_support"
                } else {
                    "retained"
                },
            });
        }
    }
    // A region lying in the exons of a supported isoform belongs to that isoform's
    // gene however long the isoform is, so exclusion also applies the exon rule. A
    // region mark has no exons of its own: its reads are selected by span alone.
    let exclusion = AddGeneOpts::for_reads(args.prepare.fraction_read, args.prepare.fraction_ref);
    let options = AddGeneOpts::span_only(args.prepare.fraction_read, args.prepare.fraction_ref);
    let supported = supported_isoforms(args, verified_genes, config.min_reads)?;
    let markers: Vec<_> = candidates.iter().map(|c| c.marker.clone()).collect();
    for (i, j) in intersect_pairs(
        &markers,
        &supported,
        &IntersectOpts {
            strand_mode: StrandMode::Match,
            min_overlap_bp: None,
        },
    ) {
        if candidates[i].status == "retained"
            && overlaps_reference(&markers[i], &supported[j], exclusion)
        {
            candidates[i].status = "supported_isoform_overlap";
        }
    }

    // Validate against all annotated IDs, including genes without reads. A real
    // annotation named like a synthetic region must never have its files replaced.
    let mut namespace: Vec<String> = known_genes.to_vec();
    {
        for tx in read_bed12(reference)? {
            let tx = tx?;
            namespace.extend(
                reference_gene_field(&tx)
                    .split("||")
                    .map(str::trim)
                    .filter(|g| !g.is_empty() && *g != "none")
                    .map(str::to_owned),
            );
        }
    }
    namespace.sort();
    namespace.dedup();
    let mut names: HashSet<_> = namespace.iter().cloned().collect();
    for candidate in candidates.iter().filter(|c| c.status == "retained") {
        if !names.insert(candidate.marker.name.clone()) {
            bail!(
                "novel gene ID collides with reference gene {:?}",
                candidate.marker.name
            );
        }
        namespace.push(candidate.marker.name.clone());
    }
    let ids = validate_gene_ids(namespace.iter().map(String::as_str))?;
    validate_pipeline_gene_namespace(&ids, Some(&component))?;
    for gene in &ids {
        gene_dir_path(&args.output_root, gene)?;
    }

    let staging = PrepareTempDir::create(&args.output_root)?;
    let mut lookup: BTreeMap<(String, Strand), BTreeMap<u32, usize>> = BTreeMap::new();
    for (i, candidate) in candidates.iter().enumerate() {
        lookup
            .entry((candidate.marker.chrom.clone(), candidate.marker.strand))
            .or_default()
            .insert(candidate.marker.tx_start.get(), i);
    }
    let mut writers = GeneWriterCache::new(128);
    let unused_path = staging.path().join("unused.bed");
    let mut unused = BufWriter::new(File::create(&unused_path)?);
    for tx in read_bed12(&source)? {
        let mut tx = tx?;
        let idx = lookup
            .get(&(tx.chrom.clone(), tx.strand))
            .and_then(|spans| spans.range(..=tx.tx_start.get()).next_back())
            .map(|(_, i)| *i)
            .context("unmatched input changed while selecting novel genes")?;
        let candidate = &mut candidates[idx];
        if candidate.status != "retained" || !overlaps_reference(&tx, &candidate.marker, options) {
            write_bed12_to_writer(&mut unused, std::iter::once(&tx))?;
            continue;
        }
        let gene = GeneId::parse(&candidate.marker.name)?;
        if candidate.selected_reads == 0 {
            create_gene_directory(staging.path(), &gene)?;
        }
        let reads_path = gene_artifact_path(staging.path(), &gene, "_nano.bed")?;
        let writer =
            writers.get_or_open(gene.as_str(), &reads_path, candidate.selected_reads == 0)?;
        tx.metadata_mut().set_gene_id(gene.as_str());
        write_bed12_to_writer(writer, std::iter::once(&tx))?;
        candidate.selected_reads += 1;
    }
    writers.flush_all()?;
    unused.flush()?;
    drop(writers);
    drop(unused);
    if before != InputArtifact::from_file("unmatched reads", &source)? {
        bail!("unmatched input changed while preparing novel genes");
    }
    for candidate in &mut candidates {
        if candidate.status == "retained" && candidate.selected_reads == 0 {
            candidate.status = "no_selected_reads";
        }
        if candidate.status == "retained" {
            let gene = GeneId::parse(&candidate.marker.name)?;
            atomic_write_with(
                &gene_artifact_path(staging.path(), &gene, "_gff.bed")?,
                |w| {
                    write_bed12_to_writer(w, std::iter::once(&candidate.marker)).map_err(Into::into)
                },
            )?;
        }
    }
    let novel_genes: Vec<_> = candidates
        .iter()
        .filter(|c| c.status == "retained")
        .map(|c| c.marker.name.clone())
        .collect();
    let mut genes = known_genes.to_vec();
    genes.extend(novel_genes.iter().cloned());
    genes.sort();
    let regions_path = staging.path().join("regions.bed");
    atomic_write_with(&regions_path, |w| {
        write_bed12_to_writer(
            w,
            candidates
                .iter()
                .filter(|c| c.status == "retained")
                .map(|c| &c.marker),
        )
        .map_err(Into::into)
    })?;
    let audit_path = staging.path().join("loci.tsv");
    atomic_write_with(&audit_path, |w| {
        writeln!(
            w,
            "gene\tchrom\tstart\tend\tstrand\tread_support\tselected_reads\tstatus"
        )?;
        for c in &candidates {
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                c.marker.name,
                c.marker.chrom,
                c.marker.tx_start,
                c.marker.tx_end,
                c.marker.strand.as_char(),
                c.support,
                c.selected_reads,
                c.status
            )?;
        }
        Ok(())
    })?;
    // Validate every destination before invalidating the prepared-generation marker.
    for suffix in ARTIFACT_SUFFIXES
        .iter()
        .copied()
        .chain([SELECTION_SUFFIX, ISOFORMS_SUFFIX])
    {
        path(&args.output_root, prefix, suffix)?;
    }
    for name in &novel_genes {
        let gene = GeneId::parse(name)?;
        for suffix in ["_gff.bed", "_nano.bed"] {
            gene_artifact_path(&args.output_root, &gene, suffix)?;
        }
    }
    invalidate_prepared_gene_list(&args.output_root, &component)?;
    clear(&args.output_root, prefix)?;
    for name in &novel_genes {
        let gene = GeneId::parse(name)?;
        create_gene_directory(&args.output_root, &gene)?;
        for suffix in ["_gff.bed", "_nano.bed"] {
            atomic_copy(
                &gene_artifact_path(staging.path(), &gene, suffix)?,
                &gene_artifact_path(&args.output_root, &gene, suffix)?,
            )?;
        }
    }
    for (staged, suffix) in [
        (&regions_path, "_novel_regions.bed"),
        (&audit_path, "_novel_loci.tsv"),
        (&unused_path, UNUSED_SUFFIX),
    ] {
        atomic_copy(staged, &path(&args.output_root, prefix, suffix)?)?;
    }
    let selection = Selection {
        schema_version: 2,
        config,
        fraction_read: options.fraction_read,
        fraction_ref: options.fraction_ref,
        genes,
        novel_genes,
        tool: ToolIdentity::current(),
        gene_runs: Vec::new(),
        artifacts: ARTIFACT_SUFFIXES
            .iter()
            .map(|suffix| {
                InputArtifact::from_file(suffix, &path(&args.output_root, prefix, suffix)?)
            })
            .collect::<anyhow::Result<_>>()?,
    };
    write_prepared_gene_path_map(&args.output_root, &component, &selection.genes)?;
    eprintln!(
        "novel-gene discovery: candidates={} retained={} min_reads={}",
        candidates.len(),
        selection.novel_genes.len(),
        config.min_reads
    );
    Ok(selection)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn interval_union_is_order_independent_and_merges_bookends_and_bridges() {
        let spans = [(10, 20), (40, 50), (20, 40), (12, 18), (70, 80)];
        let mut forward = BTreeMap::new();
        let mut reverse = BTreeMap::new();
        for (start, end) in spans {
            add_span(&mut forward, start, end);
        }
        for (start, end) in spans.into_iter().rev() {
            add_span(&mut reverse, start, end);
        }
        assert_eq!(forward, reverse);
        assert_eq!(
            forward,
            BTreeMap::from([
                (10, SpanSupport { end: 50, reads: 4 }),
                (70, SpanSupport { end: 80, reads: 1 })
            ])
        );
    }
}

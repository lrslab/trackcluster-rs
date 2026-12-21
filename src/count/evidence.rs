//! Evidence for the chosen isoform before abundance sharing.
//!
//! Stream it while the per-gene catalog and read structures are in memory.
//! The two-column assignment and the sparse shared-read report stay unchanged.

use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};

use anyhow::{ensure, Context};
use csv::{ReaderBuilder, Writer, WriterBuilder};

use super::{gene_name, ReadFits, Transcript};
use crate::flow::artifact_manifest::sha256_file;

pub(crate) const GENE_TIES_SUFFIX: &str = "_gene_id_ties.tsv";
pub(crate) const EVIDENCE_SUFFIX: &str = "_assignment_evidence.tsv";
const TIE_HEADER: [&str; 3] = ["read_id", "gene", "other_tied_genes"];
pub(super) const SHARED_HEADER: [&str; 4] = ["read_id", "gene", "isoform_id", "isoforms_fit"];
const EVIDENCE_HEADER: [&str; 5] = [
    "read_id",
    "isoform_id",
    "other_best_isoforms",
    "gene_id_tie",
    "aligned_exons",
];

pub(crate) fn tie_writer<W: Write>(writer: W) -> anyhow::Result<Writer<W>> {
    let mut output = WriterBuilder::new().delimiter(b'\t').from_writer(writer);
    output.write_record(TIE_HEADER)?;
    Ok(output)
}

fn read_gene_ties(path: &Path) -> anyhow::Result<Option<HashMap<String, String>>> {
    // A manually assembled cluster batch may have no preparation record. Mark its
    // assignments unverified instead of claiming there were no gene ties.
    if !path.try_exists()? {
        return Ok(None);
    }
    let mut input = ReaderBuilder::new().delimiter(b'\t').from_path(path)?;
    ensure!(
        input.headers()?.iter().eq(TIE_HEADER),
        "invalid gene tie header in {path:?}"
    );
    let mut ties = HashMap::new();
    for row in input.records() {
        let row = row?;
        ensure!(
            !row[0].is_empty()
                && !row[1].is_empty()
                && !row[2].is_empty()
                && ties.insert(row[0].to_owned(), row[1].to_owned()).is_none(),
            "invalid or duplicate gene tie for {:?} in {path:?}",
            &row[0]
        );
    }
    Ok(Some(ties))
}

pub(crate) struct EvidenceWriter<'a> {
    output: Writer<&'a mut File>,
    gene_ties: Option<HashMap<String, String>>,
}

impl<'a> EvidenceWriter<'a> {
    pub(crate) fn new(file: &'a mut File, ties: &Path) -> anyhow::Result<Self> {
        let mut output = WriterBuilder::new().delimiter(b'\t').from_writer(file);
        output.write_record(EVIDENCE_HEADER)?;
        let gene_ties =
            read_gene_ties(ties).with_context(|| format!("read gene choice evidence {ties:?}"))?;
        Ok(Self { output, gene_ties })
    }

    pub(super) fn record(
        &mut self,
        read: &ReadFits<'_>,
        selected: usize,
        isoforms: &[Transcript],
    ) -> anyhow::Result<()> {
        let isoform = &isoforms[selected];
        let mut others: Vec<_> = read
            .fits
            .iter()
            .filter(|fit| fit.isoform != selected)
            .map(|fit| isoforms[fit.isoform].name.as_str())
            .collect();
        others.sort_unstable();
        let tie = match &self.gene_ties {
            None => "NA",
            Some(ties) => match ties.get(read.id) {
                Some(gene) => {
                    ensure!(
                        gene_name(isoform) == Some(gene.as_str()),
                        "gene tie for {:?} belongs to {gene:?}, inconsistent with isoform {:?}",
                        read.id,
                        isoform.name
                    );
                    "true"
                }
                None => "false",
            },
        };
        let exons: Vec<_> = read
            .structure
            .into_iter()
            .flat_map(|tx| &tx.exons)
            .map(|exon| [exon.start.get(), exon.end.get()])
            .collect();
        self.output.write_record([
            read.id,
            &isoform.name,
            &serde_json::to_string(&others)?,
            tie,
            &serde_json::to_string(&exons)?,
        ])?;
        Ok(())
    }

    pub(crate) fn finish(mut self) -> anyhow::Result<()> {
        self.output.flush().context("flush assignment evidence")
    }
}

/// A truncated sparse tie table could otherwise promote reads on a recount.
pub(crate) fn check_recorded_ties(provenance: &Path, ties: &Path) -> anyhow::Result<()> {
    if let Some(digest) = recorded_digest(provenance, "gene_id_ties_sha256")? {
        ensure!(
            sha256_file(ties).with_context(|| format!("read recorded gene ties {ties:?}"))?
                == digest,
            "gene ties {ties:?} fail hash validation against {provenance:?}, rerun preparation"
        );
    }
    Ok(())
}

fn recorded_digest(provenance: &Path, field: &str) -> anyhow::Result<Option<String>> {
    if !provenance.try_exists()? {
        return Ok(None);
    }
    Ok(std::fs::read_to_string(provenance)?
        .lines()
        .filter_map(|line| line.split_once('\t'))
        .find_map(|(key, value)| (key == field).then(|| value.to_owned())))
}

/// Pseudo-samples can carry either a full table or a sparse list. The checksum
/// file records which was included in the atomic publication.
fn bundle_evidence(mapping: &Path) -> anyhow::Result<Option<(PathBuf, String, PathBuf)>> {
    let provenance = mapping.with_file_name("subsample_provenance.json");
    if !provenance.try_exists()? {
        return Ok(None);
    }
    let bundle: serde_json::Value = serde_json::from_reader(File::open(provenance)?)?;
    if !bundle["source_assignment_evidence"].is_string() {
        return Ok(None);
    }
    let sums = mapping.with_file_name("SHA256SUMS");
    let records = std::fs::read_to_string(&sums)?;
    let (digest, name) = records
        .lines()
        .filter_map(|line| line.split_once("  "))
        .find(|(_, name)| matches!(*name, "assignment_evidence.tsv" | "shared_reads.tsv"))
        .context("missing assignment evidence digest in pseudo-sample bundle")?;
    Ok(Some((
        sums,
        format!("sha256:{digest}"),
        mapping.with_file_name(name),
    )))
}

/// Pair the ordinary flow and pseudo-sample names. Older workflows only wrote
/// a sparse list of shared reads. Never downgrade a recorded full table silently.
pub(crate) fn resolve(
    mapping: &Path,
    explicit: Option<PathBuf>,
) -> anyhow::Result<Option<PathBuf>> {
    let Some(name) = mapping.file_name().and_then(|n| n.to_str()) else {
        return Ok(explicit);
    };
    let Some(prefix) = name
        .strip_suffix("read_to_isoform.unique.tsv")
        .filter(|p| p.is_empty() || p.ends_with('_'))
    else {
        return Ok(explicit);
    };
    let sibling = |suffix: &str| mapping.with_file_name(format!("{prefix}{suffix}"));
    let full = sibling("assignment_evidence.tsv");
    let recorded = if prefix.is_empty() {
        bundle_evidence(mapping)?
    } else {
        let provenance = sibling("unique_assignment.provenance.tsv");
        recorded_digest(&provenance, "assignment_evidence_sha256")?
            .map(|digest| (provenance, digest, full.clone()))
    };
    if let Some((provenance, expected, recorded_path)) = recorded {
        let path = explicit.unwrap_or(recorded_path);
        ensure!(
            sha256_file(&path)
                .with_context(|| format!("read recorded assignment evidence {path:?}"))?
                == expected,
            "assignment evidence {path:?} fails hash validation against {provenance:?}"
        );
        return Ok(Some(path));
    }
    if explicit.is_some() {
        return Ok(explicit);
    }
    for path in [full, sibling("shared_reads.tsv")] {
        match std::fs::symlink_metadata(&path) {
            Ok(_) => return Ok(Some(path)),
            Err(error) if error.kind() == std::io::ErrorKind::NotFound => {}
            Err(error) => {
                return Err(error).with_context(|| format!("inspect assignment evidence {path:?}"))
            }
        }
    }
    Ok(None)
}

/// Read-level evidence retained after checking the raw table against the mapping
/// and the catalog. Borrow alternative IDs from the catalog to avoid duplicating long names.
#[derive(Debug)]
pub(crate) struct ReadEvidence<'a> {
    pub alternatives: Vec<&'a str>,
    pub gene_tie: Option<bool>,
    pub exons: Vec<crate::model::Interval>,
}

pub(crate) enum Evidence<'a> {
    Full(HashMap<&'a str, ReadEvidence<'a>>),
    Shared(HashSet<&'a str>),
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Format {
    Full,
    Shared,
}

impl Format {
    pub(crate) fn isoform(self, row: &csv::StringRecord) -> anyhow::Result<&str> {
        match self {
            Self::Full => Ok(&row[1]),
            Self::Shared => {
                ensure!(
                    !row[1].is_empty() && row[3].parse::<usize>().is_ok_and(|n| n >= 2),
                    "invalid shared-read entry for {:?}",
                    &row[0]
                );
                Ok(&row[2])
            }
        }
    }
}

pub(crate) fn evidence_reader(path: &Path) -> anyhow::Result<(csv::Reader<File>, Format)> {
    let mut input = ReaderBuilder::new().delimiter(b'\t').from_path(path)?;
    let header = input.headers()?;
    let format = if header.iter().eq(EVIDENCE_HEADER) {
        Format::Full
    } else if header.iter().eq(SHARED_HEADER) {
        Format::Shared
    } else {
        anyhow::bail!("invalid assignment evidence header in {path:?}");
    };
    Ok((input, format))
}

/// A missing row must never turn an ambiguous assignment into a unique fit.
pub(crate) fn read_evidence<'a>(
    path: &Path,
    assignments: &'a HashMap<String, String>,
    catalog: &HashMap<&'a str, (&Transcript, String)>,
) -> anyhow::Result<Evidence<'a>> {
    use crate::model::{Coord, Interval};
    let (mut input, format) = evidence_reader(path)?;
    let mut records = HashMap::new();
    let mut shared = HashSet::new();
    for result in input.records() {
        let row = result?;
        let (read, chosen) = assignments
            .get_key_value(&row[0])
            .with_context(|| format!("assignment evidence has unmapped read {:?}", &row[0]))?;
        let isoform_id = format.isoform(&row)?;
        ensure!(
            isoform_id == chosen,
            "assignment evidence for {read:?} names {:?}, expected {chosen:?}",
            isoform_id
        );
        if format == Format::Shared {
            ensure!(
                shared.insert(read.as_str()),
                "duplicate shared read {read:?}"
            );
            let (_, gene) = &catalog[chosen.as_str()];
            ensure!(
                &row[1] == "none" || &row[1] == gene,
                "shared read {read:?} has the wrong gene"
            );
            continue;
        }
        let alternatives: Vec<String> = serde_json::from_str(&row[2])
            .with_context(|| format!("invalid other_best_isoforms for {read:?}"))?;
        let (isoform, gene) = &catalog[chosen.as_str()];
        ensure!(
            alternatives.windows(2).all(|pair| pair[0] < pair[1])
                && alternatives.iter().all(|id| id != chosen
                    && catalog.get(id.as_str()).is_some_and(|(other, g)| {
                        g == gene && other.chrom == isoform.chrom && other.strand == isoform.strand
                    })),
            "invalid alternative isoform(s) in assignment evidence for {read:?}"
        );
        let gene_tie = match &row[3] {
            "true" => Some(true),
            "false" => Some(false),
            "NA" => None,
            _ => anyhow::bail!("invalid gene_id_tie for {read:?}"),
        };
        let intervals: Vec<[u32; 2]> = serde_json::from_str(&row[4])
            .with_context(|| format!("invalid aligned_exons for {read:?}"))?;
        ensure!(
            intervals.iter().all(|[a, b]| a < b)
                && intervals.windows(2).all(|pair| pair[0][1] < pair[1][0]),
            "invalid aligned exon order in assignment evidence for {read:?}"
        );
        let evidence = ReadEvidence {
            alternatives: alternatives
                .iter()
                .map(|id| {
                    *catalog
                        .get_key_value(id.as_str())
                        .expect("validated alternative")
                        .0
                })
                .collect(),
            gene_tie,
            exons: intervals
                .into_iter()
                .map(|[a, b]| Interval {
                    start: Coord::new(a),
                    end: Coord::new(b),
                })
                .collect(),
        };
        ensure!(
            records.insert(read.as_str(), evidence).is_none(),
            "duplicate assignment evidence for {read:?}"
        );
    }
    if format == Format::Shared {
        return Ok(Evidence::Shared(shared));
    }
    ensure!(
        records.len() == assignments.len(),
        "incomplete assignment evidence: found {} rows for {} assigned reads",
        records.len(),
        assignments.len()
    );
    Ok(Evidence::Full(records))
}

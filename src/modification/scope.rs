//! Explicit single-gene input scope and its generation-bound read diagnostics.

use std::collections::HashSet;
use std::path::Path;

use anyhow::bail;
use serde::{Deserialize, Serialize};

use crate::flow::artifact_manifest::{atomic_write_with, InputArtifact};
use crate::flow::single_gene::{load_selection, PreparedGene, Span};
use crate::io::mod_calls::ObservationReadResult;
use crate::modification::ModSiteKey;

pub(crate) const INPUT_SCOPE: &str = "selected_read_span_union_v1";

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub(crate) struct ScopeDefinition {
    pub input_scope: String,
    pub qc_schema_version: u32,
    pub zero_assignment_policy: String,
    pub intervals: Vec<Span>,
}

#[derive(Clone, Debug)]
pub(crate) struct AnalysisScope {
    pub definition: ScopeDefinition,
    pub inputs: Vec<InputArtifact>,
}

impl AnalysisScope {
    pub(crate) fn from_prepared(prepared: &PreparedGene) -> anyhow::Result<Self> {
        let selection_path = std::fs::canonicalize(&prepared.selection)?;
        let reads_path = std::fs::canonicalize(&prepared.reads)?;
        let selection_before = InputArtifact::from_file("single_gene_selection", &selection_path)?;
        let saved = load_selection(&selection_path)?;
        let reads_before = InputArtifact::from_file("single_gene_selected_reads", &reads_path)?;
        let reads = crate::io::bed::read_bed12(&reads_path)?.collect::<Result<Vec<_>, _>>()?;
        let mut spans = reads
            .iter()
            .map(|tx| Span {
                chrom: tx.chrom.clone(),
                strand: tx.strand.as_char().to_string(),
                start: tx.tx_start.get(),
                end: tx.tx_end.get(),
            })
            .collect::<Vec<_>>();
        spans.sort();
        let mut intervals: Vec<Span> = Vec::new();
        for span in spans {
            if let Some(last) = intervals.last_mut() {
                if last.chrom == span.chrom && last.strand == span.strand && span.start <= last.end
                {
                    last.end = last.end.max(span.end);
                    continue;
                }
            }
            intervals.push(span);
        }
        if reads_before.sha256 != saved.selected_reads.sha256
            || reads_before != InputArtifact::from_file("single_gene_selected_reads", &reads_path)?
            || selection_before
                != InputArtifact::from_file("single_gene_selection", &selection_path)?
        {
            bail!("single-gene selection changed while building the modification scope");
        }
        Ok(Self {
            definition: ScopeDefinition {
                input_scope: INPUT_SCOPE.to_owned(),
                qc_schema_version: 1,
                zero_assignment_policy: "no_assigned_reads_na_v1".to_owned(),
                intervals,
            },
            inputs: vec![selection_before, reads_before],
        })
    }

    pub(crate) fn current_inputs(&self) -> anyhow::Result<Vec<InputArtifact>> {
        self.inputs
            .iter()
            .map(|input| InputArtifact::from_file(&input.role, Path::new(&input.path)))
            .collect()
    }

    fn contains(&self, site: &ModSiteKey) -> bool {
        let strand = site.strand.as_char().to_string();
        let at = self.definition.intervals.partition_point(|span| {
            (span.chrom.as_str(), span.strand.as_str(), span.start)
                <= (site.chrom.as_str(), strand.as_str(), site.pos0)
        });
        at > 0 && {
            let span = &self.definition.intervals[at - 1];
            span.chrom == site.chrom && span.strand == strand && site.pos0 < span.end
        }
    }

    pub(crate) fn read_observations(
        &self,
        path: &Path,
        sample: &str,
        assay: &str,
        assigned: &HashSet<String>,
    ) -> anyhow::Result<(ObservationReadResult, FilterStats)> {
        let mut stats = FilterStats {
            sample: sample.to_owned(),
            assay_id: assay.to_owned(),
            input_scope: INPUT_SCOPE.to_owned(),
            ..Default::default()
        };
        let observations = crate::io::mod_calls::read_observations_tsv_filtered(
            path,
            |observation| {
                stats.source_rows += 1;
                if observation.key.sample != sample || observation.key.assay_id != assay {
                    bail!("observation sample/assay does not match modification manifest");
                }
                let keep = self.contains(&observation.key.site);
                if !keep && assigned.contains(&observation.key.read_id) {
                    bail!("assigned read {:?} has an observation outside selected-read scope; check BED/observations chromosome, coordinates and strand",
                    observation.key.read_id);
                }
                if keep {
                    stats.in_scope_rows += 1;
                } else {
                    stats.out_of_scope_rows += 1;
                }
                Ok(keep)
            },
        )?;
        stats.valid_rows = observations.observations.len();
        stats.duplicate_exact = observations.duplicate_exact;
        Ok((observations, stats))
    }
}

#[derive(Clone, Debug, Default, Serialize)]
pub(crate) struct FilterStats {
    pub sample: String,
    pub assay_id: String,
    pub input_scope: String,
    pub source_rows: usize,
    pub in_scope_rows: usize,
    pub out_of_scope_rows: usize,
    pub valid_rows: usize,
    pub duplicate_exact: usize,
    pub coverage_total_records: Option<usize>,
    pub coverage_requested_reads: Option<usize>,
    pub coverage_retained_reads: Option<usize>,
}

pub(crate) fn write_filter_stats(path: &Path, rows: &[FilterStats]) -> anyhow::Result<()> {
    atomic_write_with(path, |file| {
        let mut output = csv::WriterBuilder::new().delimiter(b'\t').from_writer(file);
        output.write_record([
            "sample",
            "assay_id",
            "input_scope",
            "source_rows",
            "in_scope_rows",
            "out_of_scope_rows",
            "valid_rows",
            "duplicate_exact",
            "coverage_total_records",
            "coverage_requested_reads",
            "coverage_retained_reads",
        ])?;
        for row in rows {
            let optional = |value: Option<usize>| {
                value
                    .map(|v| v.to_string())
                    .unwrap_or_else(|| "NA".to_owned())
            };
            output.write_record([
                row.sample.clone(),
                row.assay_id.clone(),
                row.input_scope.clone(),
                row.source_rows.to_string(),
                row.in_scope_rows.to_string(),
                row.out_of_scope_rows.to_string(),
                row.valid_rows.to_string(),
                row.duplicate_exact.to_string(),
                optional(row.coverage_total_records),
                optional(row.coverage_requested_reads),
                optional(row.coverage_retained_reads),
            ])?;
        }
        output.flush()?;
        Ok(())
    })
}

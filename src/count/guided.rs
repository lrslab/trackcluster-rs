//! Evidence grading and conservative reassignment for an existing guided flow.
use super::{
    assignment_score, catalog_assignment_candidate, retained_regions_for,
    retained_regions_supported_by_read, transcript_gene_tokens, AssignmentScore,
};
use crate::identity::NOVEL_ISOFORM_PREFIX;
use crate::model::{Interval, Strand, Transcript};
use anyhow::Context;
use std::cmp::Ordering;
use std::collections::{BTreeMap, HashMap};
use std::path::Path;

#[derive(Default)]
pub(crate) struct Evidence {
    pub(crate) original: usize,
    pub(crate) shared_weight: f64,
    pub(crate) exact: usize,
    pub(crate) retained: bool,
    pub(crate) final_count: usize,
    pub(crate) fragment_parent: Option<usize>,
    pub(crate) possible_parents: usize,
}

impl Evidence {
    pub(crate) fn original_count(&self) -> f64 {
        self.original as f64 + self.shared_weight
    }
    pub(crate) fn final_amount(&self) -> f64 {
        if self.retained {
            self.final_count as f64 + self.shared_weight
        } else {
            0.0
        }
    }
}

pub(crate) struct Shared {
    pub(crate) targets: Vec<usize>,
    seen: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Decision {
    Kept,
    Reassigned(usize),
    NoCandidate,
    Tied,
}

pub(crate) struct Allocation {
    pub(crate) original: usize,
    pub(crate) decision: Decision,
    seen: bool,
}

pub(crate) struct Refinement {
    pub(crate) evidence: Vec<Evidence>,
    pub(crate) assignments: HashMap<String, Allocation>,
    pub(crate) shared: BTreeMap<String, Shared>,
}

pub(crate) fn novel(tx: &Transcript) -> bool {
    tx.name.starts_with(NOVEL_ISOFORM_PREFIX)
}

fn exact_chain(read: &Transcript, model: &Transcript) -> bool {
    read.chrom == model.chrom
        && read.strand == model.strand
        && read.exons.len() == model.exons.len()
        && same_junctions(&read.exons, &model.exons)
}

fn same_junctions(left: &[Interval], right: &[Interval]) -> bool {
    left.windows(2)
        .zip(right.windows(2))
        .all(|(a, b)| a[0].end == b[0].end && a[1].start == b[1].start)
}

// A proper subchain sharing the same 3' end may also be a genuine alternative
// start. Only annotate this relationship; it does not determine retention.
fn five_prime_fragment(child: &Transcript, parent: &Transcript, window: u32) -> bool {
    let n = child.exons.len();
    if n < 2
        || n >= parent.exons.len()
        || child.chrom != parent.chrom
        || child.strand != parent.strand
    {
        return false;
    }
    let aligned = match child.strand {
        Strand::Plus => {
            let suffix = &parent.exons[parent.exons.len() - n..];
            if child.tx_end.get().abs_diff(parent.tx_end.get()) > window
                || child.tx_start < suffix[0].start
            {
                return false;
            }
            suffix
        }
        Strand::Minus => {
            let prefix = &parent.exons[..n];
            if child.tx_start.get().abs_diff(parent.tx_start.get()) > window
                || child.tx_end > prefix[n - 1].end
            {
                return false;
            }
            prefix
        }
        Strand::Unknown => return false,
    };
    same_junctions(&child.exons, aligned)
}

fn scan_reads(
    path: &Path,
    mut visit: impl FnMut(Transcript) -> anyhow::Result<()>,
) -> anyhow::Result<()> {
    let mut reader = crate::io::bed::read_bed12(path)?;
    while let Some(read) = reader.next_strict_read()? {
        visit(read)?;
    }
    Ok(())
}

fn rescue(
    read: &Transcript,
    models: &[Transcript],
    candidates: &[usize],
    regions: &[Vec<Interval>],
    offset: u32,
) -> Decision {
    let mut best: Option<AssignmentScore> = None;
    let mut decision = Decision::NoCandidate;
    for &i in candidates {
        let model = &models[i];
        if read.tx_start >= model.tx_end
            || model.tx_start >= read.tx_end
            || !catalog_assignment_candidate(
                read,
                model,
                super::UniqueAssignmentOptions {
                    junction_offset: offset,
                    ..Default::default()
                },
            )
            || (!regions[i].is_empty() && !retained_regions_supported_by_read(read, &regions[i]))
        {
            continue;
        }
        let score = assignment_score(read, model, offset);
        match best.as_ref().map(|b| score.cmp(b)) {
            None | Some(Ordering::Less) => {
                best = Some(score);
                decision = Decision::Reassigned(i);
            }
            Some(Ordering::Equal) => decision = Decision::Tied,
            Some(Ordering::Greater) => {}
        }
    }
    decision
}

/// Refinement uses one native library at a time. A manifest can pool the
/// catalog for discovery, but cannot pool support for these post-processing rules.
#[derive(Default)]
pub(crate) struct SingleLibrary(Option<String>);

impl SingleLibrary {
    pub(crate) fn observe(&mut self, name: &str) -> anyhow::Result<()> {
        let sample = crate::sample::split_tagged_read_name(name).map_or("", |(s, _)| s);
        let first = self.0.get_or_insert_with(|| sample.to_string());
        anyhow::ensure!(first == sample,
            "refinement requires one library per run. Split pooled or mixed sample::read inputs first");
        Ok(())
    }
}

pub(crate) fn refine(
    models: &[Transcript],
    reads: &Path,
    pairs: Vec<(String, String)>,
    min_support: usize,
    end_window: u32,
    junction_offset: u32,
) -> anyhow::Result<Refinement> {
    let mut library = SingleLibrary::default();
    crate::identity::validate_isoform_ids(models)?;
    let indices: HashMap<_, _> = models
        .iter()
        .enumerate()
        .map(|(i, m)| (m.name.as_str(), i))
        .collect();
    let mut evidence: Vec<_> = models.iter().map(|_| Evidence::default()).collect();
    let mut assignments: HashMap<String, Allocation> = HashMap::with_capacity(pairs.len());
    let mut shared: BTreeMap<String, Shared> = BTreeMap::new();
    for (read, isoform) in pairs {
        library.observe(&read)?;
        let &i = indices
            .get(isoform.as_str())
            .with_context(|| format!("unknown assigned model {isoform:?}"))?;
        if let Some(a) = shared.get_mut(&read) {
            if !a.targets.contains(&i) {
                a.targets.push(i);
            }
        } else {
            match assignments.entry(read) {
                std::collections::hash_map::Entry::Vacant(entry) => {
                    entry.insert(Allocation {
                        original: i,
                        decision: Decision::Kept,
                        seen: false,
                    });
                }
                std::collections::hash_map::Entry::Occupied(entry) if entry.get().original != i => {
                    let (read, old) = entry.remove_entry();
                    shared.insert(
                        read,
                        Shared {
                            targets: vec![old.original, i],
                            seen: false,
                        },
                    );
                }
                _ => {} // The native count format deduplicates identical membership pairs.
            }
        }
    }
    for a in assignments.values() {
        evidence[a.original].original += 1;
    }
    for a in shared.values_mut() {
        a.targets
            .sort_unstable_by(|&i, &j| models[i].name.cmp(&models[j].name));
        let weight = 1.0 / a.targets.len() as f64;
        for &i in &a.targets {
            evidence[i].shared_weight += weight;
        }
    }
    scan_reads(reads, |read| {
        library.observe(&read.name)?;
        if let Some(a) = assignments.get_mut(&read.name) {
            anyhow::ensure!(
                !a.seen,
                "duplicate primary alignment for assigned molecule {:?}",
                read.name
            );
            a.seen = true;
            let m = &models[a.original];
            anyhow::ensure!(
                m.chrom == read.chrom && m.strand == read.strand,
                "read {:?} and assigned model have different loci",
                read.name
            );
            if m.exons.len() > 1 && exact_chain(&read, m) {
                evidence[a.original].exact += 1;
            }
        } else if let Some(a) = shared.get_mut(&read.name) {
            anyhow::ensure!(
                !a.seen,
                "duplicate primary alignment for shared molecule {:?}",
                read.name
            );
            anyhow::ensure!(
                a.targets
                    .iter()
                    .all(|&i| models[i].chrom == read.chrom && models[i].strand == read.strand),
                "shared molecule {:?} and its assigned models have different loci",
                read.name
            );
            a.seen = true;
        }
        Ok(())
    })?;
    if let Some((name, _)) = shared.iter().find(|(_, a)| !a.seen) {
        anyhow::bail!("missing raw alignment for shared molecule {name:?}");
    }
    if let Some((name, _)) = assignments.iter().find(|(_, a)| !a.seen) {
        anyhow::bail!("missing raw alignment for assigned molecule {name:?}");
    }

    let mut expressed_by_gene: HashMap<&str, Vec<usize>> = HashMap::new();
    for (i, (m, e)) in models.iter().zip(&mut evidence).enumerate() {
        e.retained = !novel(m) || m.exons.len() == 1 || e.exact >= min_support;
        if e.retained && e.original > 0 {
            for gene in transcript_gene_tokens(m) {
                expressed_by_gene.entry(gene).or_default().push(i);
            }
        }
    }
    let mut domains = vec![Vec::new(); models.len()];
    for (i, m) in models
        .iter()
        .enumerate()
        .filter(|(_, m)| novel(m) && m.exons.len() > 1)
    {
        let candidates = &mut domains[i];
        for gene in transcript_gene_tokens(m) {
            if let Some(ids) = expressed_by_gene.get(gene) {
                candidates.extend(
                    ids.iter()
                        .copied()
                        .filter(|&j| models[j].chrom == m.chrom && models[j].strand == m.strand),
                );
            }
        }
        candidates.sort_unstable();
        candidates.dedup();
        let mut parent = None;
        let mut possible = 0;
        for &j in candidates.iter() {
            if evidence[j].exact < min_support || !five_prime_fragment(m, &models[j], end_window) {
                continue;
            }
            possible += 1;
            if parent.is_none_or(|k: usize| {
                evidence[j].exact > evidence[k].exact
                    || (evidence[j].exact == evidence[k].exact && models[j].name < models[k].name)
            }) {
                parent = Some(j);
            }
        }
        evidence[i].fragment_parent = parent;
        evidence[i].possible_parents = possible;
    }
    if evidence.iter().any(|e| !e.retained && e.original > 0) {
        let regions =
            retained_regions_for(models, (0..models.len()).filter(|&i| evidence[i].retained));
        scan_reads(reads, |read| {
            library.observe(&read.name)?;
            if let Some(a) = assignments.get_mut(&read.name) {
                if !evidence[a.original].retained {
                    a.decision = rescue(
                        &read,
                        models,
                        &domains[a.original],
                        &regions,
                        junction_offset,
                    );
                }
            }
            Ok(())
        })?;
    }
    for a in assignments.values() {
        match a.decision {
            Decision::Kept => evidence[a.original].final_count += 1,
            Decision::Reassigned(j) => evidence[j].final_count += 1,
            Decision::Tied | Decision::NoCandidate => {}
        }
    }
    Ok(Refinement {
        evidence,
        assignments,
        shared,
    })
}

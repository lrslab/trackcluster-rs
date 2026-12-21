//! Separate expression assignments from evidence for isoform-specific measurements.
//! No probability, read-name ordering, or abundance is used to admit a molecule.

use std::collections::{HashMap, HashSet};

use anyhow::Context;

use super::aggregate::ModSampleInput;
use super::sensitivity::TiedReads;
use crate::count::evidence::Evidence;
use crate::io::coverage::ReadCoverage;
use crate::model::{Bed12Attrs, Coord, Interval, Transcript};

pub(crate) const POLICY: &str = "unique_best_fit_and_local_retention_v1";
const WINDOW: u32 = 12;
const MIN_MATCHES: u32 = 10;
const MIN_RETAINED_PERCENT: u64 = 90;

/// Mutually exclusive reasons, in priority order. In particular an abundance tie
/// remains a tie even when all its reads ended up with a single representative.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Exclusion {
    GeneTie,
    Shared,
    Unverified,
    WeakStructure,
}

impl Exclusion {
    pub(super) fn as_str(self) -> &'static str {
        match self {
            Self::GeneTie => "gene_tie",
            Self::Shared => "shared",
            Self::Unverified => "unverified",
            Self::WeakStructure => "weak_structure",
        }
    }
}

struct Events {
    /// Actual introns of this model, in genomic order.
    introns: Vec<Interval>,
    /// Introns of other models lying inside one exon of this model.
    retained: Vec<Interval>,
    /// Introns of this model retained by at least one other model in this locus.
    spliced: Vec<Interval>,
}

pub(super) struct CatalogEvents<'a> {
    by_name: HashMap<&'a str, (usize, usize)>,
    loci: Vec<Vec<Events>>,
}

impl<'a> CatalogEvents<'a> {
    pub fn new(isoforms: &'a [Transcript]) -> Self {
        let mut by_name = HashMap::new();
        let mut loci: Vec<Vec<Events>> = Vec::new();
        let mut index = HashMap::new();
        let retained = crate::count::retained_regions_by_isoform(isoforms);
        for (tx, mut retained) in isoforms.iter().zip(retained) {
            // An isoform starting or ending at an intron boundary is not a
            // retention event. Its exon must include both flanks.
            retained.retain(|region| {
                tx.exons
                    .iter()
                    .any(|exon| exon.start < region.start && region.end < exon.end)
            });
            let key = (tx.metadata().gene_id(), tx.chrom.as_str(), tx.strand);
            let locus = *index.entry(key).or_insert_with(|| {
                loci.push(Vec::new());
                loci.len() - 1
            });
            by_name.insert(tx.name.as_str(), (locus, loci[locus].len()));
            loci[locus].push(Events {
                introns: tx.introns(),
                retained,
                spliced: Vec::new(),
            });
        }
        for locus in &mut loci {
            let competing = locus
                .iter()
                .flat_map(|tx| tx.retained.iter().copied())
                .collect::<HashSet<_>>();
            for tx in locus {
                tx.spliced
                    .extend(tx.introns.iter().filter(|i| competing.contains(i)));
            }
        }
        Self { by_name, loci }
    }

    fn supported(&self, name: &str, exons: &[Interval], blocks: &[Interval]) -> bool {
        let (locus, index) = self.by_name[name];
        let models = &self.loci[locus];
        models[index].supported(models, exons, blocks)
    }
}

fn matched_bases(blocks: &[Interval], region: Interval) -> u64 {
    let first = blocks.partition_point(|block| block.end <= region.start);
    blocks[first..]
        .iter()
        .take_while(|block| block.start < region.end)
        .map(|block| u64::from(block.overlap_len(region)))
        .sum()
}

fn left(position: Coord) -> Interval {
    Interval {
        start: Coord::new(position.get().saturating_sub(WINDOW)),
        end: position,
    }
}

fn right(position: Coord) -> Interval {
    Interval {
        start: position,
        end: Coord::new(position.get().saturating_add(WINDOW)),
    }
}

fn anchored(blocks: &[Interval], region: Interval) -> bool {
    matched_bases(blocks, region) >= u64::from(MIN_MATCHES)
}

fn supports_retention(exons: &[Interval], blocks: &[Interval], region: Interval) -> bool {
    // An N anywhere through the intron is disqualifying. A D counts towards
    // neither the anchors nor the minimum fraction of aligned intron bases.
    let inside = |window: Interval| {
        matched_bases(
            blocks,
            Interval {
                start: region.start.max(window.start),
                end: region.end.min(window.end),
            },
        ) >= u64::from(MIN_MATCHES.min(region.len()))
    };
    exons
        .iter()
        .any(|exon| exon.start < region.start && region.end < exon.end)
        && anchored(blocks, left(region.start))
        && anchored(blocks, right(region.end))
        && inside(right(region.start))
        && inside(left(region.end))
        && matched_bases(blocks, region) * 100 >= u64::from(region.len()) * MIN_RETAINED_PERCENT
}

fn supports_splice(exons: &[Interval], blocks: &[Interval], region: Interval) -> bool {
    exons
        .windows(2)
        .any(|pair| pair[0].end == region.start && pair[1].start == region.end)
        && anchored(blocks, left(region.start))
        && anchored(blocks, right(region.end))
}

impl Events {
    fn splices(&self, region: &Interval) -> bool {
        self.introns.binary_search(region).is_ok()
    }

    fn supported(&self, models: &[Self], exons: &[Interval], blocks: &[Interval]) -> bool {
        let (Some(first), Some(last)) = (exons.first(), exons.last()) else {
            return false;
        };
        let reached = |region: &&Interval| first.start < region.end && region.start < last.end;
        let weak_retained: Vec<_> = self
            .retained
            .iter()
            .filter(reached)
            .filter(|&&region| !supports_retention(exons, blocks, region))
            .collect();
        let weak_spliced: Vec<_> = self
            .spliced
            .iter()
            .filter(reached)
            .filter(|&&region| !supports_splice(exons, blocks, region))
            .collect();
        if weak_retained.is_empty() && weak_spliced.is_empty() {
            return true;
        }

        // A weak boundary cannot distinguish retention from splicing. Require
        // independent evidence against *each* rival with the opposite event.
        // For example, if two introns differ, one well-anchored junction can
        // rule out that rival even if a deletion obscures the other junction.
        let observed_splices: Vec<_> = self
            .introns
            .iter()
            .filter(|&&region| supports_splice(exons, blocks, region))
            .collect();
        let observed_retentions: Vec<_> = self
            .retained
            .iter()
            .filter(reached)
            .filter(|region| !weak_retained.contains(region))
            .collect();
        models.iter().all(|rival| {
            let competes = weak_retained.iter().any(|i| rival.splices(i))
                || weak_spliced
                    .iter()
                    .any(|i| rival.retained.binary_search(i).is_ok());
            !competes
                || observed_splices.iter().any(|i| !rival.splices(i))
                || observed_retentions.iter().any(|i| rival.splices(i))
        })
    }
}

/// For a two-column external mapping, aggregation can recover read
/// structure from the primary BAM. Use the ordinary clustered-read fit with
/// default tolerances and no SL evidence. Never move a call to another isoform.
fn recheck_bam(
    reads: &[ReadCoverage],
    assignments: &HashMap<String, String>,
    isoforms: &[Transcript],
) -> anyhow::Result<HashMap<String, Vec<usize>>> {
    let mut structures = Vec::new();
    let mut pairs = Vec::new();
    for read in reads {
        let Some(id) = assignments.get(&read.read_id) else {
            continue;
        };
        let start = read
            .aligned_exons
            .first()
            .context("missing aligned BAM exons")?
            .start;
        let end = read.aligned_exons.last().unwrap().end;
        structures.push(Transcript::new(
            read.chrom.clone(),
            read.strand,
            start,
            end,
            read.read_id.clone(),
            read.aligned_exons.clone(),
            Bed12Attrs {
                score: 0,
                thick_start: start,
                thick_end: end,
                item_rgb: "0".to_owned(),
                extra_fields: Vec::new(),
            },
        )?);
        pairs.push((read.read_id.clone(), id.clone()));
    }
    crate::count::best_fit_indices(&structures, isoforms, &pairs)
}

/// One decision per assigned read within this sample and assay, including
/// molecules with no call. Coverage and observations must use the same decision.
pub(super) struct Audit<'a> {
    pub basis: &'static str,
    pub excluded: HashMap<&'a str, Exclusion>,
    pub excluded_by_isoform: HashMap<&'a str, u64>,
    pub tied: Option<TiedReads<'a>>,
}

impl<'a> Audit<'a> {
    pub fn build(
        input: &ModSampleInput,
        assignments: &'a HashMap<String, String>,
        isoforms: &'a [Transcript],
        events: &CatalogEvents<'_>,
        evidence: Option<&Evidence<'a>>,
        by_read: &HashMap<&str, &ReadCoverage>,
    ) -> anyhow::Result<Self> {
        let bam = input.coverage.as_ref();
        let basis = match (evidence, bam) {
            (Some(Evidence::Full(_)), Some(_)) => "flow_bam",
            (Some(Evidence::Full(_)), None) => "flow_bed",
            (Some(Evidence::Shared(_)), Some(_)) => "shared_list_bam",
            (Some(Evidence::Shared(_)), None) => "shared_list",
            (None, Some(_)) => "bam_rechecked",
            (None, None) => "provided",
        };
        let mut audit = Self {
            basis,
            excluded: HashMap::new(),
            excluded_by_isoform: HashMap::new(),
            // Sparse lists do not record the original alternative identities.
            tied: matches!(
                (evidence, bam),
                (Some(Evidence::Full(_)), _) | (None, Some(_))
            )
            .then(TiedReads::default),
        };
        if evidence.is_none() && bam.is_none() {
            return Ok(audit);
        }
        let rechecked = match (evidence, bam) {
            (None | Some(Evidence::Shared(_)), Some(bam)) => {
                recheck_bam(&bam.reads, assignments, isoforms)?
            }
            _ => HashMap::new(),
        };
        for (id, isoform) in assignments {
            if crate::sample::split_tagged_read_name(id).unwrap().0 != input.sample {
                continue;
            }
            let fit = match evidence {
                Some(Evidence::Full(rows)) => Some(&rows[id.as_str()]),
                _ => None,
            };
            let covered = by_read.get(id.as_str()).copied();
            let reason = match fit {
                Some(row) if row.gene_tie == Some(true) => Some(Exclusion::GeneTie),
                Some(row) if !row.alternatives.is_empty() => Some(Exclusion::Shared),
                Some(row) if row.gene_tie.is_none() || row.exons.is_empty() => {
                    Some(Exclusion::Unverified)
                }
                Some(row) if covered.is_some_and(|r| r.aligned_exons != row.exons) => {
                    Some(Exclusion::Unverified)
                }
                _ if matches!(evidence, Some(Evidence::Shared(ids)) if ids.contains(id.as_str())) =>
                    Some(Exclusion::Shared),
                _ => rechecked.get(id).and_then(|indices| {
                    if !indices.iter().any(|&i| isoforms[i].name == *isoform) {
                        Some(Exclusion::Unverified)
                    } else {
                        (indices.len() > 1).then_some(Exclusion::Shared)
                    }
                }),
            }
            .or_else(|| {
                let (exons, blocks) = match (covered, fit) {
                    (Some(read), _) => (&read.aligned_exons, &read.match_blocks),
                    (None, Some(row)) => (&row.exons, &row.exons),
                    (None, None) => return None, // legacy shared list without a BAM
                };
                (!events.supported(isoform.as_str(), exons, blocks))
                    .then_some(Exclusion::WeakStructure)
            });
            if let (Some(Exclusion::Shared), Some(tied)) = (reason, &mut audit.tied) {
                if let Some(row) = fit {
                    let best =
                        std::iter::once(isoform.as_str()).chain(row.alternatives.iter().copied());
                    tied.add(id, best, covered);
                } else {
                    let best = rechecked[id].iter().map(|&i| isoforms[i].name.as_str());
                    tied.add(id, best, covered);
                }
            }
            if let Some(reason) = reason {
                audit.excluded.insert(id, reason);
                *audit.excluded_by_isoform.entry(isoform).or_default() += 1;
            }
        }
        Ok(audit)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn interval(start: u32, end: u32) -> Interval {
        Interval::new(Coord::new(start), Coord::new(end)).unwrap()
    }

    fn spliced(i: Interval) -> Events {
        Events {
            introns: vec![i],
            retained: vec![],
            spliced: vec![i],
        }
    }

    fn retained(i: Interval) -> Events {
        Events {
            introns: vec![],
            retained: vec![i],
            spliced: vec![],
        }
    }

    #[test]
    fn neither_terminal_overhang_nor_deletion_alone_identifies_retention() {
        let i = interval(200, 300);
        let opposite = [spliced(i)];
        for bases in [1, 15, 16, 90, 100, 109] {
            // The two aligned ends model opposite strand orientations.
            for exons in [[interval(300 - bases, 400)], [interval(100, 200 + bases)]] {
                assert!(!retained(i).supported(&opposite, &exons, &exons), "{bases}");
            }
        }
        let full = [interval(100, 400)];
        let deleted = [interval(100, 200), interval(300, 400)];
        assert!(!retained(i).supported(&opposite, &full, &deleted));
        assert!(!spliced(i).supported(&[retained(i)], &full, &deleted));
        assert!(spliced(i).supported(&[retained(i)], &deleted, &deleted));
        assert!(!retained(i).supported(&opposite, &deleted, &deleted));
        assert!(retained(i).supported(&opposite, &full, &full));
    }

    #[test]
    fn retention_requires_interior_coverage_and_both_boundary_anchors() {
        let region = interval(200, 300);
        let exons = [interval(100, 400)];
        for (a, b, expected) in [
            (240, 250, true),
            (240, 251, false), // 90% or 89% observed
            (200, 202, true),
            (200, 203, false),
            (297, 300, false), // inner flanks
            (197, 200, false),
            (300, 303, false), // outer flanks
        ] {
            let blocks = [interval(100, a), interval(b, 400)];
            assert_eq!(
                supports_retention(&exons, &blocks, region),
                expected,
                "{a}..{b}"
            );
        }
        let short = interval(230, 235);
        assert!(supports_retention(&exons, &exons, short));
        let micro_gap = [interval(100, 232), interval(233, 400)];
        assert!(!supports_retention(&micro_gap, &micro_gap, short));
    }

    #[test]
    fn unrelated_weak_anchor_does_not_erase_a_diagnostic_junction() {
        let first = interval(200, 300);
        let second = interval(400, 500);
        let target = Events {
            introns: vec![first, second],
            retained: vec![],
            spliced: vec![first, second],
        };
        let exons = [interval(100, 200), interval(300, 400), interval(500, 600)];
        let blocks = [interval(100, 197), interval(300, 400), interval(500, 600)];
        let neither = Events {
            introns: vec![],
            retained: vec![first, second],
            spliced: vec![],
        };
        // The second observed junction rules out the transcript retaining both.
        assert!(target.supported(&[neither], &exons, &blocks));
        // A model that splices the second intron cannot be ruled out this way.
        let second_only = Events {
            introns: vec![second],
            retained: vec![first],
            spliced: vec![second],
        };
        assert!(!target.supported(&[second_only], &exons, &blocks));
        // Symmetric check for a retained intron with a one-base terminal overhang.
        let partial = [interval(299, 400), interval(500, 600)];
        let target = Events {
            introns: vec![second],
            retained: vec![first],
            spliced: vec![],
        };
        assert!(target.supported(&[spliced(first)], &partial, &partial));
        let both = Events {
            introns: vec![first, second],
            retained: vec![],
            spliced: vec![first, second],
        };
        assert!(!target.supported(&[both], &partial, &partial));
    }
}

use std::collections::{BTreeSet, HashMap};

use crate::interval::refine::exonic_overlap_bp;
use crate::interval::{intersect_pairs, sort_by_coord, IntersectOpts, StrandMode};
use crate::model::Transcript;

/// Share of a read's exonic bases that must lie in one transcript's exons for the
/// exon rule of [`AddGeneOpts::for_reads`].
pub const DEFAULT_EXON_FRACTION_READ: f64 = 0.5;

#[derive(Clone, Copy, Debug)]
pub struct AddGeneOpts {
    /// Minimum span overlap as a fraction of the read span.
    pub fraction_read: f64,
    /// Minimum span overlap as a fraction of the reference transcript span.
    pub fraction_ref: f64,
    /// Exon rule: a transcript also matches a read when at least this fraction of
    /// the read's exonic bases lie in the transcript's exons, however little of the
    /// transcript span the read covers. `None` leaves the two span fractions alone.
    ///
    /// The span fractions count introns, so `fraction_ref` rejects a read that is
    /// short next to a long gene even when the whole read lies in an annotated exon.
    pub exon_fraction_read: Option<f64>,
}

impl Default for AddGeneOpts {
    fn default() -> Self {
        Self::for_reads(0.01, 0.05)
    }
}

impl AddGeneOpts {
    /// How reads are matched to genes: the span fractions, or the exon rule.
    pub fn for_reads(fraction_read: f64, fraction_ref: f64) -> Self {
        Self {
            fraction_read,
            fraction_ref,
            exon_fraction_read: Some(DEFAULT_EXON_FRACTION_READ),
        }
    }

    /// The span fractions alone, for comparisons that are about how much of each
    /// record the other covers rather than about where a read came from.
    pub fn span_only(fraction_read: f64, fraction_ref: f64) -> Self {
        Self {
            fraction_read,
            fraction_ref,
            exon_fraction_read: None,
        }
    }

    /// Validate overlap fractions before gene assignment.
    pub fn validate(self) -> Result<(), crate::config::ParameterError> {
        crate::config::UnitFraction::new("read overlap fraction", self.fraction_read)?;
        crate::config::UnitFraction::new("reference overlap fraction", self.fraction_ref)?;
        if let Some(fraction) = self.exon_fraction_read {
            crate::config::UnitFraction::new("read exon overlap fraction", fraction)?;
        }
        Ok(())
    }
}

pub(crate) fn exon_len(tx: &Transcript) -> u64 {
    tx.exons.iter().map(|exon| u64::from(exon.len())).sum()
}

/// Equal lengths keep the first alignment. Duplicate observations of that same
/// alignment can supply stronger SL evidence without replacing its annotations.
pub(crate) fn update_best_alignment(existing: &mut Transcript, candidate: &Transcript) {
    if exon_len(candidate) > exon_len(existing) {
        existing.clone_from(candidate);
    } else if candidate.score > existing.score
        && crate::identity::same_read_alignment(existing, candidate)
    {
        existing.score = candidate.score;
    }
}

/// Shared preparation predicate: whether a reference transcript makes its gene a
/// candidate for a read. The spans must overlap by both span fractions, or the read
/// must lie in the transcript's exons (`AddGeneOpts::exon_fraction_read`). When
/// several genes pass, preparation keeps the one the read's structure matches best
/// (see `gene_choice`).
pub(crate) fn overlaps_reference(
    read: &Transcript,
    reference: &Transcript,
    opts: AddGeneOpts,
) -> bool {
    if read.chrom != reference.chrom || read.strand != reference.strand {
        return false;
    }
    let overlap = read
        .tx_end
        .get()
        .min(reference.tx_end.get())
        .saturating_sub(read.tx_start.get().max(reference.tx_start.get()));
    let read_len = read.tx_end.get().saturating_sub(read.tx_start.get());
    let ref_len = reference
        .tx_end
        .get()
        .saturating_sub(reference.tx_start.get());
    if overlap == 0 || read_len == 0 || ref_len == 0 {
        return false;
    }
    let spans_overlap_enough = f64::from(overlap) / f64::from(read_len) >= opts.fraction_read
        && f64::from(overlap) / f64::from(ref_len) >= opts.fraction_ref;
    spans_overlap_enough
        || opts
            .exon_fraction_read
            .is_some_and(|minimum| lies_in_exons(read, reference, minimum))
}

/// Whether at least `minimum` of the read's exonic bases lie in exons of `reference`.
/// The caller has already matched chromosome and strand.
fn lies_in_exons(read: &Transcript, reference: &Transcript, minimum: f64) -> bool {
    let shared = exonic_overlap_bp(read, reference);
    let read_exons = exon_len(read);
    // u64 -> f64 is exact here: exonic lengths are far below 2^53.
    shared > 0 && read_exons > 0 && f64::from(shared) / read_exons as f64 >= minimum
}

/// Gene field of a reference transcript; a transcript without one is its own gene.
pub(crate) fn gene_name(tx: &Transcript) -> &str {
    tx.metadata().gene_id_field().unwrap_or(tx.name.as_str())
}

pub fn dedup_longest_by_name(reads: &[Transcript]) -> Vec<Transcript> {
    let mut out: Vec<Transcript> = Vec::new();
    let mut pos: HashMap<String, usize> = HashMap::new();

    for read in reads {
        match pos.get(&read.name).copied() {
            None => {
                out.push(read.clone());
                pos.insert(read.name.clone(), out.len() - 1);
            }
            Some(existing_idx) => {
                update_best_alignment(&mut out[existing_idx], read);
            }
        }
    }

    out
}

fn add_gene_no_dedup_impl(
    reads: &[Transcript],
    references: &[Transcript],
    opts: AddGeneOpts,
) -> Vec<Transcript> {
    let mut reads = reads.to_vec();
    for read in &mut reads {
        read.metadata_mut().set_gene_id("none");
    }

    let mut reads_sorted = reads.clone();
    let mut refs_sorted: Vec<Transcript> = references.to_vec();
    sort_by_coord(&mut reads_sorted);
    sort_by_coord(&mut refs_sorted);

    let candidates = intersect_pairs(
        &reads_sorted,
        &refs_sorted,
        &IntersectOpts {
            strand_mode: StrandMode::Match,
            min_overlap_bp: None,
        },
    );

    let mut genes_by_read: HashMap<&str, BTreeSet<&str>> = HashMap::new();
    for (read_idx, ref_idx) in candidates {
        let read = &reads_sorted[read_idx];
        let reference = &refs_sorted[ref_idx];

        if !overlaps_reference(read, reference, opts) {
            continue;
        }

        genes_by_read
            .entry(read.name.as_str())
            .or_default()
            .insert(gene_name(reference));
    }

    for read in &mut reads {
        let Some(genes) = genes_by_read.get(read.name.as_str()) else {
            continue;
        };
        if genes.is_empty() {
            continue;
        }

        let joined = genes.iter().copied().collect::<Vec<_>>().join("||");
        read.metadata_mut().set_gene_id(joined);
    }

    reads
}

/// Assign genes without deduplicating reads, returning invalid option errors.
pub fn try_add_gene_no_dedup(
    reads: &[Transcript],
    references: &[Transcript],
    opts: AddGeneOpts,
) -> Result<Vec<Transcript>, crate::config::ParameterError> {
    opts.validate()?;
    Ok(add_gene_no_dedup_impl(reads, references, opts))
}

pub fn add_gene_no_dedup(
    reads: &[Transcript],
    references: &[Transcript],
    opts: AddGeneOpts,
) -> Vec<Transcript> {
    try_add_gene_no_dedup(reads, references, opts)
        .unwrap_or_else(|error| panic!("invalid gene-assignment options: {error}"))
}

/// Deduplicate and assign genes, returning invalid option errors.
pub fn try_add_gene(
    reads: &[Transcript],
    references: &[Transcript],
    opts: AddGeneOpts,
) -> Result<Vec<Transcript>, crate::config::ParameterError> {
    opts.validate()?;
    let reads = dedup_longest_by_name(reads);
    Ok(add_gene_no_dedup_impl(&reads, references, opts))
}

pub fn add_gene(
    reads: &[Transcript],
    references: &[Transcript],
    opts: AddGeneOpts,
) -> Vec<Transcript> {
    try_add_gene(reads, references, opts)
        .unwrap_or_else(|error| panic!("invalid gene-assignment options: {error}"))
}

#[cfg(test)]
mod tests {
    use crate::model::{Bed12Attrs, Coord, Interval, Strand, Transcript};

    use super::*;

    fn make_tx(
        name: &str,
        start: u32,
        end: u32,
        exons: &[(u32, u32)],
        gene_name: &str,
    ) -> Transcript {
        let exons = exons
            .iter()
            .map(|(s, e)| Interval::new(Coord::new(*s), Coord::new(*e)).unwrap())
            .collect::<Vec<_>>();

        Transcript::new(
            "chr1".to_owned(),
            Strand::Plus,
            Coord::new(start),
            Coord::new(end),
            name.to_owned(),
            exons,
            Bed12Attrs {
                score: 0,
                thick_start: Coord::new(start),
                thick_end: Coord::new(end),
                item_rgb: "0".to_owned(),
                extra_fields: vec![
                    "none".to_owned(),
                    "none".to_owned(),
                    "none".to_owned(),
                    "-1,".to_owned(),
                    "isoform_anno".to_owned(),
                    gene_name.to_owned(),
                    "none".to_owned(),
                    "none".to_owned(),
                ],
            },
        )
        .unwrap()
    }

    #[test]
    fn assigns_gene_name_when_overlap_passes_thresholds() {
        let refs = vec![make_tx("ref", 100, 200, &[(100, 150), (160, 200)], "GENE1")];
        let reads = vec![make_tx("read1", 120, 180, &[(120, 180)], "none")];

        let out = add_gene(&reads, &refs, AddGeneOpts::default());
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].metadata().gene_id(), Some("GENE1"));
    }

    #[test]
    fn deduplicates_reads_by_longest_exon_sum() {
        let refs = vec![make_tx("ref", 0, 1000, &[(0, 1000)], "GENE1")];
        let reads = vec![
            make_tx("dup", 100, 150, &[(100, 120), (130, 150)], "none"),
            make_tx("dup", 100, 200, &[(100, 200)], "none"),
        ];

        let out = add_gene(&reads, &refs, AddGeneOpts::default());
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].tx_end.get(), 200);
    }

    #[test]
    fn preparation_combines_scores_only_for_the_same_molecule_alignment() {
        let first = make_tx("dup", 100, 150, &[(100, 150)], "G");
        let mut split = make_tx("dup", 100, 150, &[(100, 125), (125, 150)], "G");
        split.score = 11;
        let mut other = make_tx("dup", 200, 250, &[(200, 250)], "G");
        other.score = 20;
        for pair in [[&first, &split], [&split, &first]] {
            let reads = [pair[0].clone(), other.clone(), pair[1].clone()];
            let kept = dedup_longest_by_name(&reads);
            assert_eq!(kept.len(), 1);
            assert_eq!(kept[0].score, 11);
            assert_eq!(kept[0].exons, pair[0].exons);
        }
    }

    #[test]
    fn add_gene_no_dedup_preserves_duplicate_reads() {
        let refs = vec![make_tx("ref", 0, 1000, &[(0, 1000)], "GENE1")];
        let reads = vec![
            make_tx("dup", 100, 150, &[(100, 150)], "none"),
            make_tx("dup", 100, 200, &[(100, 200)], "none"),
        ];

        let out = add_gene_no_dedup(&reads, &refs, AddGeneOpts::default());
        assert_eq!(out.len(), 2);
        assert_eq!(out[0].metadata().gene_id(), Some("GENE1"));
        assert_eq!(out[1].metadata().gene_id(), Some("GENE1"));
    }

    #[test]
    fn add_gene_marks_unassigned_reads_as_none() {
        let reads = vec![make_tx("unmatched", 100, 200, &[(100, 200)], "STALE_GENE")];

        let out = add_gene_no_dedup(&reads, &[], AddGeneOpts::default());
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].metadata().gene_id_field(), Some("none"));
    }

    #[test]
    fn rejects_invalid_overlap_fractions_at_library_boundary() {
        for opts in [
            AddGeneOpts::for_reads(f64::NAN, 0.05),
            AddGeneOpts::span_only(-0.1, 0.05),
            AddGeneOpts::for_reads(0.01, 1.1),
            AddGeneOpts {
                exon_fraction_read: Some(1.5),
                ..AddGeneOpts::default()
            },
            AddGeneOpts {
                exon_fraction_read: Some(f64::NAN),
                ..AddGeneOpts::default()
            },
        ] {
            assert!(try_add_gene(&[], &[], opts).is_err());
            assert!(try_add_gene_no_dedup(&[], &[], opts).is_err());
        }
    }

    /// A 40 kb gene: any read spanning less than 2 kb fails the 5% span fraction.
    fn long_gene() -> Vec<Transcript> {
        vec![make_tx(
            "long",
            1_000,
            41_000,
            &[(1_000, 1_300), (20_000, 20_200), (40_000, 41_000)],
            "LONG",
        )]
    }

    fn gene_of(read: Transcript, refs: &[Transcript], opts: AddGeneOpts) -> String {
        let out = add_gene(&[read], refs, opts);
        out[0].metadata().gene_id_field().unwrap().to_owned()
    }

    fn read(start: u32, end: u32, exons: &[(u32, u32)]) -> Transcript {
        make_tx("read", start, end, exons, "none")
    }

    #[test]
    fn a_short_read_inside_an_exon_of_a_long_gene_belongs_to_the_gene() {
        let refs = long_gene();
        let fragment = read(40_110, 40_908, &[(40_110, 40_908)]);
        assert_eq!(
            gene_of(fragment.clone(), &refs, AddGeneOpts::default()),
            "LONG"
        );
        // The span fractions alone reject it: 798 bp is 2% of the 40 kb span.
        assert_eq!(
            gene_of(fragment, &refs, AddGeneOpts::span_only(0.01, 0.05)),
            "none"
        );
    }

    #[test]
    fn a_short_spliced_read_on_annotated_exons_belongs_to_the_gene() {
        let refs = long_gene();
        // 100 bp at the end of the first exon spliced to 100 bp of a novel exon.
        let two_exons = read(1_200, 5_100, &[(1_200, 1_300), (5_000, 5_100)]);
        assert_eq!(
            gene_of(two_exons.clone(), &refs, AddGeneOpts::default()),
            "LONG"
        );
        assert_eq!(
            gene_of(two_exons, &refs, AddGeneOpts::span_only(0.01, 0.05)),
            "LONG",
            "this read already covers 9.75% of the gene span"
        );
        // Short enough to fail the span fractions; half of its bases are annotated.
        let tiny = read(1_250, 1_500, &[(1_250, 1_300), (1_450, 1_500)]);
        assert_eq!(gene_of(tiny.clone(), &refs, AddGeneOpts::default()), "LONG");
        assert_eq!(
            gene_of(tiny, &refs, AddGeneOpts::span_only(0.01, 0.05)),
            "none"
        );
    }

    #[test]
    fn a_short_intronic_read_of_a_long_gene_stays_unmatched() {
        let refs = long_gene();
        let intronic = read(30_000, 30_800, &[(30_000, 30_800)]);
        assert_eq!(gene_of(intronic, &refs, AddGeneOpts::default()), "none");
    }

    #[test]
    fn the_exon_rule_needs_half_of_the_read_in_annotated_exons() {
        let refs = long_gene();
        // Reads running out of the last exon into the downstream region.
        let half_inside = read(40_600, 41_400, &[(40_600, 41_400)]);
        let mostly_outside = read(40_601, 41_402, &[(40_601, 41_402)]);
        assert_eq!(gene_of(half_inside, &refs, AddGeneOpts::default()), "LONG");
        assert_eq!(
            gene_of(mostly_outside.clone(), &refs, AddGeneOpts::default()),
            "none"
        );
        let lenient = AddGeneOpts {
            exon_fraction_read: Some(0.25),
            ..AddGeneOpts::default()
        };
        assert_eq!(gene_of(mostly_outside, &refs, lenient), "LONG");
    }

    #[test]
    fn the_exon_rule_compares_exons_not_the_read_span() {
        let refs = long_gene();
        // 500 of 800 exonic bases lie in the last exon; the other exon is 50 kb away,
        // so the span overlap is under 1% of the read span.
        let far_exon = read(40_500, 91_300, &[(40_500, 41_000), (91_000, 91_300)]);
        assert_eq!(
            gene_of(far_exon.clone(), &refs, AddGeneOpts::default()),
            "LONG"
        );
        assert_eq!(
            gene_of(far_exon, &refs, AddGeneOpts::span_only(0.01, 0.05)),
            "none"
        );
        // A read whose exons miss the gene's exons is not rescued because its intron
        // spans one of them. Its span covers 25% of the gene, under the 30% asked here.
        let spanning_intron = read(15_000, 25_000, &[(15_000, 15_400), (24_600, 25_000)]);
        assert_eq!(
            gene_of(spanning_intron, &refs, AddGeneOpts::for_reads(0.01, 0.3)),
            "none"
        );
    }

    #[test]
    fn the_exon_rule_respects_strand_and_chromosome() {
        let refs = long_gene();
        let mut minus = read(40_110, 40_908, &[(40_110, 40_908)]);
        minus.strand = Strand::Minus;
        assert_eq!(gene_of(minus, &refs, AddGeneOpts::default()), "none");
        let mut elsewhere = read(40_110, 40_908, &[(40_110, 40_908)]);
        elsewhere.chrom = "chr2".to_owned();
        assert_eq!(gene_of(elsewhere, &refs, AddGeneOpts::default()), "none");
    }
}

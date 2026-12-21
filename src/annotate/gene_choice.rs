//! Choose one gene for a read whose span overlaps several annotated genes.
//!
//! Preparation offers a gene to a read when their spans overlap enough. Span overlap
//! is a weak signal: a gene nested in a host intron and two overlapping same-strand
//! genes both pass it. A molecule still comes from one locus, so preparation keeps
//! the gene whose annotation the read matches best and drops the others. Copying the
//! read into every candidate would let each gene cluster and count it independently.
//!
//! Candidates are narrowed in this order:
//!
//! 1. most ordered donor-acceptor pairs on one transcript, then most exact pairs;
//! 2. most read splice sites that are annotated in the gene;
//! 3. exons that cover about as much of the read as the best candidate's;
//! 4. the nearest annotated transcript 3' end, then 5' end;
//! 5. the most exonic overlap;
//! 6. the smallest gene ID.
//!
//! Step 3 keeps near-equal candidates on purpose. Annotated transcript ends are
//! approximate and read ends are ragged, so a read of a small gene lying inside an
//! exon of a larger one usually sticks out of the small gene by a few bases. Counting
//! those bases would hand every such read to the larger gene. Reads are anchored at
//! the poly(A) site, which makes the 3' end the better evidence between two genes
//! that both cover the read.

use std::collections::HashMap;

use crate::model::{Interval, Strand, Transcript};

/// A read splice site this close to an annotated one counts as the same site. Reads
/// are compared before junction correction, so this is the default correction window.
const SHARED_SITE_OFFSET: u32 = crate::cluster::clusterj::DEFAULT_JUNCTION_CORRECTION_OFFSET;

/// Two genes cover a read about equally when their exonic overlaps differ by at most
/// one fifth of the read's exonic length.
const COVERAGE_TIE_DIVISOR: u64 = 5;

/// Split a `||`-joined gene field into its gene identifiers.
fn gene_tokens(field: &str) -> impl Iterator<Item = &str> {
    field
        .split("||")
        .map(str::trim)
        .filter(|gene| !gene.is_empty() && *gene != "none")
}

/// Annotation of one gene on one chromosome and strand.
struct GeneLocus {
    chrom: String,
    strand: Strand,
    /// Distinct ordered junction chains, one per annotated splice pattern.
    chains: Vec<Vec<Interval>>,
    /// Left intron boundaries, sorted and distinct.
    intron_starts: Vec<u32>,
    /// Right intron boundaries, sorted and distinct.
    intron_ends: Vec<u32>,
    /// Union of the annotated exons, sorted and non-overlapping.
    exons: Vec<Interval>,
    /// Annotated transcript spans as (start, end).
    spans: Vec<(u32, u32)>,
}

impl GeneLocus {
    fn new(chrom: &str, strand: Strand) -> Self {
        Self {
            chrom: chrom.to_owned(),
            strand,
            chains: Vec::new(),
            intron_starts: Vec::new(),
            intron_ends: Vec::new(),
            exons: Vec::new(),
            spans: Vec::new(),
        }
    }

    fn add(&mut self, transcript: &Transcript) {
        self.spans
            .push((transcript.tx_start.get(), transcript.tx_end.get()));
        self.exons.extend(transcript.exons.iter().copied());
        let introns = transcript.introns();
        for intron in &introns {
            self.intron_starts.push(intron.start.get());
            self.intron_ends.push(intron.end.get());
        }
        if !introns.is_empty() {
            self.chains.push(introns);
        }
    }

    fn finish(&mut self) {
        self.chains.sort_unstable();
        self.chains.dedup();
        for sites in [&mut self.intron_starts, &mut self.intron_ends] {
            sites.sort_unstable();
            sites.dedup();
        }
        self.exons
            .sort_unstable_by_key(|exon| (exon.start, exon.end));
        let mut merged: Vec<Interval> = Vec::with_capacity(self.exons.len());
        for exon in self.exons.drain(..) {
            match merged.last_mut() {
                Some(last) if exon.start <= last.end => last.end = last.end.max(exon.end),
                _ => merged.push(exon),
            }
        }
        self.exons = merged;
    }

    fn evidence(&self, read: &Transcript) -> Evidence {
        let introns = read.introns();
        let paired = self
            .chains
            .iter()
            .map(|chain| {
                (
                    paired_sites(&introns, chain, SHARED_SITE_OFFSET),
                    paired_sites(&introns, chain, 0),
                )
            })
            .max()
            .unwrap_or_default();
        let mut shared_sites = 0usize;
        for intron in introns {
            shared_sites += usize::from(has_site_near(&self.intron_starts, intron.start.get()));
            shared_sites += usize::from(has_site_near(&self.intron_ends, intron.end.get()));
        }

        let mut exon_overlap = 0u64;
        for read_exon in &read.exons {
            let first = self
                .exons
                .partition_point(|exon| exon.end <= read_exon.start);
            exon_overlap += self.exons[first..]
                .iter()
                .take_while(|exon| exon.start < read_exon.end)
                .map(|exon| u64::from(exon.overlap_len(*read_exon)))
                .sum::<u64>();
        }

        let (read_start, read_end) = (read.tx_start.get(), read.tx_end.get());
        let end_distance = self
            .spans
            .iter()
            .map(|&(start, end)| {
                let left = u64::from(read_start.abs_diff(start));
                let right = u64::from(read_end.abs_diff(end));
                match self.strand {
                    Strand::Plus => (right, left),
                    Strand::Minus => (left, right),
                    Strand::Unknown => (left + right, 0),
                }
            })
            .min()
            .unwrap_or(Evidence::NONE.end_distance);

        Evidence {
            paired,
            shared_sites,
            exon_overlap,
            end_distance,
        }
    }
}

/// Count whole junctions on a single transcript. Both coordinates increase
/// together, so the earliest compatible pair always leaves the longest remaining
/// suffix. A boundary can be used just once, even for closely spaced introns.
fn paired_sites(read: &[Interval], chain: &[Interval], offset: u32) -> usize {
    let mut remaining = chain;
    let mut matched = 0;
    for intron in read {
        while let Some((candidate, rest)) = remaining.split_first() {
            if candidate.start.get().saturating_add(offset) < intron.start.get()
                || candidate.end.get().saturating_add(offset) < intron.end.get()
            {
                remaining = rest;
                continue;
            }
            if candidate.start.get() <= intron.start.get().saturating_add(offset)
                && candidate.end.get() <= intron.end.get().saturating_add(offset)
            {
                matched += 1;
                remaining = rest;
            }
            break;
        }
    }
    matched
}

fn has_site_near(sorted_sites: &[u32], position: u32) -> bool {
    let low = position.saturating_sub(SHARED_SITE_OFFSET);
    let high = position.saturating_add(SHARED_SITE_OFFSET);
    let first = sorted_sites.partition_point(|&site| site < low);
    sorted_sites.get(first).is_some_and(|&site| site <= high)
}

/// How one gene's annotation relates to a read.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Evidence {
    /// Number of paired junctions within tolerance and exactly, on one transcript.
    paired: (usize, usize),
    /// Read splice sites that are annotated in the gene.
    shared_sites: usize,
    /// Read exon bases inside the gene's annotated exons.
    exon_overlap: u64,
    /// Distance from the read's 3' end, then its 5' end, to the ends of the annotated
    /// transcript that is nearest in that order. Without a strand the two distances
    /// are summed.
    end_distance: (u64, u64),
}

impl Evidence {
    /// A candidate with no annotation on the read's chromosome and strand.
    const NONE: Self = Self {
        paired: (0, 0),
        shared_sites: 0,
        exon_overlap: 0,
        end_distance: (u64::MAX, u64::MAX),
    };
}

/// The gene chosen for a read that had several candidates.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct GeneChoice<'a> {
    pub gene: &'a str,
    /// Other genes with equal evidence, ordered by ID.
    pub alternatives: Vec<&'a str>,
}

/// Per-gene annotation summaries used to choose between candidate genes.
pub(crate) struct GeneModels {
    by_gene: HashMap<String, Vec<GeneLocus>>,
}

impl GeneModels {
    /// Summarize reference transcripts by gene. A transcript annotated to several
    /// genes (`A||B`) contributes to each of them.
    pub(crate) fn build(references: &[Transcript]) -> Self {
        let mut by_gene: HashMap<String, Vec<GeneLocus>> = HashMap::new();
        for reference in references {
            for gene in gene_tokens(super::addgene::gene_name(reference)) {
                let loci = by_gene.entry(gene.to_owned()).or_default();
                let position = loci
                    .iter()
                    .position(|locus| {
                        locus.strand == reference.strand && locus.chrom == reference.chrom
                    })
                    .unwrap_or_else(|| {
                        loci.push(GeneLocus::new(&reference.chrom, reference.strand));
                        loci.len() - 1
                    });
                loci[position].add(reference);
            }
        }
        for locus in by_gene.values_mut().flatten() {
            locus.finish();
        }
        Self { by_gene }
    }

    fn evidence(&self, read: &Transcript, gene: &str) -> Evidence {
        self.by_gene
            .get(gene)
            .and_then(|loci| {
                loci.iter()
                    .find(|locus| locus.strand == read.strand && locus.chrom == read.chrom)
            })
            .map_or(Evidence::NONE, |locus| locus.evidence(read))
    }

    /// Pick the candidate gene that explains `read` best (see the module docs for the
    /// order of evidence). The result does not depend on the order of `candidates`.
    pub(crate) fn choose<'a>(
        &self,
        read: &Transcript,
        candidates: &[&'a str],
    ) -> Option<GeneChoice<'a>> {
        let mut scored: Vec<(&'a str, Evidence)> = candidates
            .iter()
            .map(|&gene| (gene, self.evidence(read, gene)))
            .collect();
        scored.sort_unstable_by_key(|&(gene, _)| gene);
        scored.dedup_by_key(|&mut (gene, _)| gene);

        let splice_score = |e: &Evidence| (e.paired, e.shared_sites);
        let best_splice = scored.iter().map(|(_, e)| splice_score(e)).max()?;
        scored.retain(|(_, e)| splice_score(e) == best_splice);

        let read_exon_len: u64 = read.exons.iter().map(|exon| u64::from(exon.len())).sum();
        let slack = read_exon_len / COVERAGE_TIE_DIVISOR;
        let best_overlap = scored.iter().map(|(_, e)| e.exon_overlap).max()?;
        scored.retain(|(_, e)| e.exon_overlap + slack >= best_overlap);

        let nearest_ends = scored.iter().map(|(_, e)| e.end_distance).min()?;
        scored.retain(|(_, e)| e.end_distance == nearest_ends);

        let most_overlap = scored.iter().map(|(_, e)| e.exon_overlap).max()?;
        scored.retain(|(_, e)| e.exon_overlap == most_overlap);

        // `scored` is ordered by gene ID.
        scored.first().map(|&(gene, _)| GeneChoice {
            gene,
            alternatives: scored[1..].iter().map(|&(gene, _)| gene).collect(),
        })
    }
}

#[cfg(test)]
mod tests {
    use crate::model::{Bed12Attrs, Coord};

    use super::*;

    fn tx(name: &str, strand: Strand, exons: &[(u32, u32)], gene: &str) -> Transcript {
        let exons = exons
            .iter()
            .map(|&(start, end)| Interval::new(Coord::new(start), Coord::new(end)).unwrap())
            .collect::<Vec<_>>();
        let start = exons.first().unwrap().start;
        let end = exons.last().unwrap().end;
        let mut extra_fields = vec!["none".to_owned(); 8];
        extra_fields[5] = gene.to_owned();
        Transcript::new(
            "chr1".to_owned(),
            strand,
            start,
            end,
            name.to_owned(),
            exons,
            Bed12Attrs {
                score: 0,
                thick_start: start,
                thick_end: end,
                item_rgb: "0".to_owned(),
                extra_fields,
            },
        )
        .unwrap()
    }

    fn choose(references: &[Transcript], read: &Transcript, candidates: &[&str]) -> (String, bool) {
        let choice = GeneModels::build(references)
            .choose(read, candidates)
            .unwrap();
        (choice.gene.to_owned(), !choice.alternatives.is_empty())
    }

    #[test]
    fn spliced_host_read_is_not_given_to_a_gene_nested_in_its_intron() {
        let references = [
            tx("host", Strand::Plus, &[(1000, 1200), (5000, 5300)], "HOST"),
            tx("nested", Strand::Plus, &[(2000, 2600)], "NESTED"),
        ];
        let host_read = tx("r1", Strand::Plus, &[(1010, 1203), (4996, 5290)], "none");
        assert_eq!(
            choose(&references, &host_read, &["HOST", "NESTED"]),
            ("HOST".to_owned(), false)
        );
        // Candidate order does not matter.
        assert_eq!(
            choose(&references, &host_read, &["NESTED", "HOST"]),
            ("HOST".to_owned(), false)
        );

        let nested_read = tx("r2", Strand::Plus, &[(2050, 2590)], "none");
        assert_eq!(
            choose(&references, &nested_read, &["HOST", "NESTED"]),
            ("NESTED".to_owned(), false)
        );
    }

    #[test]
    fn junctions_from_separate_transcripts_do_not_make_a_matching_chain() {
        for strand in [Strand::Plus, Strand::Minus] {
            let chain = [(100, 200), (300, 400), (500, 600)];
            let references = [
                tx("left", strand, &[(100, 200), (300, 600)], "A"),
                tx("right", strand, &[(100, 400), (500, 600)], "A"),
                tx("both", strand, &chain, "B"),
            ];
            let read = tx("r", strand, &chain, "none");
            assert_eq!(
                choose(&references, &read, &["A", "B"]),
                ("B".to_owned(), false)
            );
        }
    }

    #[test]
    fn known_splice_sites_in_a_new_combination_still_count() {
        // The read skips the middle exon of gene A: neither intron of A matches as a
        // whole, but both of the read's splice sites are annotated in A. Gene B
        // overlaps more of the read's exons (270 against 200 bases) and shares no
        // site with it.
        let references = [
            tx(
                "a1",
                Strand::Plus,
                &[(1000, 1100), (2000, 2100), (3000, 3100)],
                "A",
            ),
            tx("b1", Strand::Plus, &[(900, 1150), (2950, 3400)], "B"),
        ];
        let read = tx("r1", Strand::Plus, &[(980, 1100), (3000, 3150)], "none");
        assert_eq!(
            choose(&references, &read, &["A", "B"]),
            ("A".to_owned(), false)
        );
    }

    #[test]
    fn exon_overlap_decides_when_one_gene_covers_clearly_more_of_the_read() {
        let references = [
            tx("a1", Strand::Plus, &[(1000, 2000)], "A"),
            tx("b1", Strand::Plus, &[(1900, 3000)], "B"),
        ];
        // 500 of 550 read bases are in A and 150 are in B.
        let read = tx("r1", Strand::Plus, &[(1500, 2050)], "none");
        assert_eq!(
            choose(&references, &read, &["A", "B"]),
            ("A".to_owned(), false)
        );
    }

    fn host_with_gene_inside_its_last_exon(strand: Strand) -> [Transcript; 2] {
        [
            tx(
                "host",
                strand,
                &[(100, 400), (2000, 2250), (5000, 8000)],
                "HOST",
            ),
            tx("nested", strand, &[(6000, 6600)], "NESTED"),
        ]
    }

    #[test]
    fn a_few_bases_of_overhang_do_not_move_a_read_to_the_containing_gene() {
        let references = host_with_gene_inside_its_last_exon(Strand::Plus);
        // All 613 bases lie in the HOST exon and 600 in NESTED: about equal coverage,
        // and the read ends 8 bases from the NESTED 3' end, 1392 from the HOST one.
        let ragged_nested = tx("r1", Strand::Plus, &[(5995, 6608)], "none");
        assert_eq!(
            choose(&references, &ragged_nested, &["HOST", "NESTED"]),
            ("NESTED".to_owned(), false)
        );

        // A host fragment ending at the host poly(A) site covers NESTED only in passing.
        let host_fragment = tx("r2", Strand::Plus, &[(6300, 8000)], "none");
        assert_eq!(
            choose(&references, &host_fragment, &["HOST", "NESTED"]),
            ("HOST".to_owned(), false)
        );

        // Ending near the NESTED 3' end is not enough when most of the read lies
        // outside NESTED.
        let upstream_fragment = tx("r3", Strand::Plus, &[(5200, 6650)], "none");
        assert_eq!(
            choose(&references, &upstream_fragment, &["HOST", "NESTED"]),
            ("HOST".to_owned(), false)
        );
    }

    #[test]
    fn the_three_prime_end_follows_the_strand() {
        // The read lies in the overlap of two single-exon genes, so both cover it.
        let genes = |strand| {
            [
                tx("a1", strand, &[(1000, 2000)], "A"),
                tx("b1", strand, &[(1700, 3000)], "B"),
            ]
        };
        let read = |strand| tx("r1", strand, &[(1700, 2005)], "none");

        // Plus strand: the 3' end is the right end, 5 bases from A's.
        assert_eq!(
            choose(&genes(Strand::Plus), &read(Strand::Plus), &["A", "B"]),
            ("A".to_owned(), false)
        );
        // Minus strand: the 3' end is the left end, which is B's.
        assert_eq!(
            choose(&genes(Strand::Minus), &read(Strand::Minus), &["A", "B"]),
            ("B".to_owned(), false)
        );
        // Without a strand both ends count: 705 bases from A's ends, 995 from B's.
        assert_eq!(
            choose(&genes(Strand::Unknown), &read(Strand::Unknown), &["A", "B"]),
            ("A".to_owned(), false)
        );
    }

    #[test]
    fn the_five_prime_end_decides_between_genes_sharing_their_last_exon() {
        // A truncated read inside the shared exon fits both genes; it goes to the gene
        // whose annotated start is nearer.
        let references = [
            tx("a1", Strand::Plus, &[(1000, 1100), (3000, 3500)], "A"),
            tx("b1", Strand::Plus, &[(2000, 2100), (3000, 3500)], "B"),
        ];
        let read = tx("r1", Strand::Plus, &[(3100, 3500)], "none");
        assert_eq!(
            choose(&references, &read, &["A", "B"]),
            ("B".to_owned(), false)
        );
    }

    #[test]
    fn equal_ends_fall_back_to_exon_overlap() {
        let references = [
            tx("a1", Strand::Plus, &[(100, 200)], "A"),
            tx("b1", Strand::Plus, &[(100, 140), (150, 200)], "B"),
        ];
        // 100 read bases are in A and 90 in B: about equal coverage, identical ends.
        let read = tx("r1", Strand::Plus, &[(100, 200)], "none");
        assert_eq!(
            choose(&references, &read, &["B", "A"]),
            ("A".to_owned(), false)
        );
    }

    #[test]
    fn nearest_transcript_ends_separate_a_gene_from_a_readthrough_model() {
        // The readthrough model contains every exon and splice site of gene A, so
        // splice sites and coverage tie for a gene A molecule.
        let references = [
            tx("a1", Strand::Plus, &[(1000, 1100), (2000, 2300)], "A"),
            tx(
                "through",
                Strand::Plus,
                &[(1000, 1100), (2000, 2300), (6000, 6500)],
                "A-B",
            ),
        ];
        let read = tx("r1", Strand::Plus, &[(1020, 1100), (2000, 2295)], "none");
        assert_eq!(
            choose(&references, &read, &["A", "A-B"]),
            ("A".to_owned(), false)
        );
    }

    #[test]
    fn identical_annotations_tie_and_gene_id_order_decides() {
        let references = [
            tx("b1", Strand::Plus, &[(100, 200)], "GENEB"),
            tx("a1", Strand::Plus, &[(100, 200)], "GENEA"),
        ];
        let read = tx("r1", Strand::Plus, &[(120, 180)], "none");
        for candidates in [["GENEA", "GENEB"], ["GENEB", "GENEA"]] {
            assert_eq!(
                choose(&references, &read, &candidates),
                ("GENEA".to_owned(), true)
            );
        }
        // Naming a candidate twice is not a tie.
        assert_eq!(
            choose(&references[1..], &read, &["GENEA", "GENEA"]),
            ("GENEA".to_owned(), false)
        );
    }

    #[test]
    fn a_transcript_annotated_to_two_genes_supports_both() {
        let references = [tx(
            "shared",
            Strand::Plus,
            &[(100, 200), (300, 400)],
            "GENEA||GENEB",
        )];
        let read = tx("r1", Strand::Plus, &[(100, 200), (300, 400)], "none");
        assert_eq!(
            choose(&references, &read, &["GENEA", "GENEB"]),
            ("GENEA".to_owned(), true)
        );
    }

    #[test]
    fn only_annotation_on_the_read_strand_is_evidence() {
        let references = [
            tx("plus", Strand::Plus, &[(100, 200), (300, 400)], "A"),
            tx("minus", Strand::Minus, &[(100, 200), (300, 400)], "A"),
            tx("b1", Strand::Minus, &[(150, 420)], "B"),
        ];
        let models = GeneModels::build(&references);
        let read = tx("r1", Strand::Minus, &[(100, 200), (300, 400)], "none");
        assert_eq!(
            models.evidence(&read, "A"),
            Evidence {
                paired: (1, 1),
                shared_sites: 2,
                exon_overlap: 200,
                end_distance: (0, 0),
            },
            "minus-strand annotation of A is used"
        );
        let unknown = tx("r2", Strand::Unknown, &[(100, 200), (300, 400)], "none");
        assert_eq!(models.evidence(&unknown, "A"), Evidence::NONE);
        assert_eq!(models.evidence(&read, "MISSING"), Evidence::NONE);
        // A candidate without annotation on the read's strand never wins.
        assert_eq!(
            models.choose(&read, &["MISSING", "B"]).map(|c| c.gene),
            Some("B")
        );
    }

    #[test]
    fn site_tolerance_is_inclusive_and_sides_are_not_mixed() {
        let references = [tx("a1", Strand::Plus, &[(100, 200), (300, 400)], "A")];
        let models = GeneModels::build(&references);
        let at_limit = tx(
            "r1",
            Strand::Plus,
            &[
                (100, 200 + SHARED_SITE_OFFSET),
                (300 - SHARED_SITE_OFFSET, 400),
            ],
            "none",
        );
        assert_eq!(models.evidence(&at_limit, "A").shared_sites, 2);
        let beyond = tx(
            "r2",
            Strand::Plus,
            &[
                (100, 200 + SHARED_SITE_OFFSET + 1),
                (300 - SHARED_SITE_OFFSET - 1, 400),
            ],
            "none",
        );
        assert_eq!(models.evidence(&beyond, "A").shared_sites, 0);
        // A read intron that ends where an annotated intron starts shares no site.
        let swapped = tx("r3", Strand::Plus, &[(20, 50), (200, 250)], "none");
        assert_eq!(models.evidence(&swapped, "A").shared_sites, 0);
    }

    #[test]
    fn exon_overlap_uses_the_union_of_a_gene_s_transcripts() {
        let references = [
            tx("a1", Strand::Plus, &[(100, 200), (300, 400)], "A"),
            tx("a2", Strand::Plus, &[(150, 260)], "A"),
        ];
        let models = GeneModels::build(&references);
        let read = tx("r1", Strand::Plus, &[(120, 280), (290, 350)], "none");
        // Union exons are 100-260 and 300-400; the read covers 120-260 and 300-350.
        assert_eq!(models.evidence(&read, "A").exon_overlap, 190);
    }

    #[test]
    fn end_distance_uses_the_nearest_transcript_three_prime_end_first() {
        let references = [
            tx("long", Strand::Plus, &[(100, 900)], "A"),
            tx("short", Strand::Plus, &[(500, 700)], "A"),
        ];
        let models = GeneModels::build(&references);
        let read = tx("r1", Strand::Plus, &[(480, 890)], "none");
        // `long` ends 10 bases away (start 380 away); `short` ends 190 away.
        assert_eq!(models.evidence(&read, "A").end_distance, (10, 380));
    }
}

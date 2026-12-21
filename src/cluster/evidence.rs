//! Evidence for **new intron chains** in a finished long-read catalog.
//!
//! Evidence is measured before splice-site correction and without consulting
//! cluster memberships. A pile of reads ending inside a gene does not validate
//! a chain assembled from independently supported sites.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::path::Path;

use anyhow::{ensure, Context};
use noodles_sam::alignment::record::cigar::op::Kind;

use crate::io::bam::{scan_bam, BamToBiggOptions, InvalidRecordPolicy};
use crate::io::fasta::IndexedFasta;
use crate::model::{Interval, JunctionSignature, Strand, Transcript};

const FLANK: usize = 4;
const END_WINDOW: u32 = 25;
const DONOR_WINDOW: u32 = 20;
const LONG_DELETION: usize = 10;

#[derive(Clone, Copy)]
pub(crate) struct Thresholds {
    pub min_chain: usize,
    pub min_end: usize,
    pub min_clean: usize,
    pub min_fraction: f64,
}

/// A recurring canonical deletion. Nearby includes the exact matches.
#[derive(Clone, Copy, Debug)]
pub(crate) struct SuspectGap {
    pub start: u32,
    pub end: u32,
    pub exact: usize,
    pub nearby: usize,
}

#[derive(Debug)]
pub(crate) struct Decision {
    pub class: &'static str,
    pub chain_reads: Option<usize>,
    pub end_reads: Option<usize>,
    pub novel_introns: usize,
    pub min_clean: Option<usize>,
    pub suspect_gaps: Vec<SuspectGap>,
    pub reasons: Vec<&'static str>,
}

impl Decision {
    fn pass_through(class: &'static str) -> Self {
        Self {
            class,
            chain_reads: None,
            end_reads: None,
            novel_introns: 0,
            min_clean: None,
            suspect_gaps: Vec::new(),
            reasons: Vec::new(),
        }
    }
}

fn tes(tx: &Transcript) -> u32 {
    match tx.strand {
        Strand::Plus => tx.tx_end.get(),
        Strand::Minus => tx.tx_start.get(),
        Strand::Unknown => unreachable!("unstranded models rejected on input"),
    }
}

/// Genomic sequence in BAM alignment order, even for a reverse-strand read.
struct Junction {
    index: usize,
    canonical: bool,
    bases: Option<[u8; 2 * FLANK]>,
    clean: usize,
}

fn canonical_motif(
    fa: &mut IndexedFasta,
    key: &JunctionSignature,
    a: u32,
    b: u32,
) -> anyhow::Result<bool> {
    if b - a < 4 {
        return Ok(false);
    }
    let mut positions = [a, a + 1, b - 2, b - 1];
    if key.strand == Strand::Minus {
        positions.reverse();
    }
    let mut motif = [0; 4];
    for (base, pos) in motif.iter_mut().zip(positions) {
        *base = fa.oriented_base(&key.chrom, pos, key.strand)?;
    }
    Ok(matches!(&motif, b"GTAG" | b"GCAG" | b"ATAC"))
}

impl Junction {
    fn new(fa: &mut IndexedFasta, key: &JunctionSignature, index: usize) -> anyhow::Result<Self> {
        let iv = key.introns[index];
        let (a, b) = (iv.start.get(), iv.end.get());
        let chr = &key.chrom;
        let canonical = canonical_motif(fa, key, a, b)?;
        let mut bases = None;
        if a >= FLANK as u32 && u64::from(b) + FLANK as u64 <= fa.length(chr)? {
            let mut seq = [0; 2 * FLANK];
            for i in 0..FLANK {
                seq[i] = fa.base(chr, a - FLANK as u32 + i as u32)?;
                seq[FLANK + i] = fa.base(chr, b + i as u32)?;
            }
            if seq.iter().all(|base| b"ACGT".contains(base)) {
                bases = Some(seq);
            }
        }
        Ok(Self {
            index,
            canonical,
            bases,
            clean: 0,
        })
    }
}

#[derive(Default)]
struct Observations {
    novel: Vec<Junction>,
    ends: Vec<u32>,
    deletions: BTreeMap<(u32, u32), usize>,
    warnings: Vec<SuspectGap>,
}

// A short D can jitter a few bases in error-prone reads. Anchor on an
// observed exact interval, never on a motif found by searching the genome.
// Two flanked D operations of length >=10 in one read cannot both start
// within this six-base window, so a neighborhood counts molecules once.
const GAP_JITTER: u32 = 3;
const SHORT_GAP_MAX: u32 = 60;
fn recurrent_gaps(deletions: &BTreeMap<(u32, u32), usize>, n: usize) -> Vec<SuspectGap> {
    let mut sites = Vec::new();
    for (&(a, b), &exact) in deletions {
        if exact < 2 {
            continue;
        }
        let legacy = exact >= 3 && exact > n / 2;
        if !legacy && (b - a > SHORT_GAP_MAX || exact < n.div_ceil(3)) {
            continue;
        }
        let nearby = deletions
            .range((a.saturating_sub(GAP_JITTER), 0)..=(a.saturating_add(GAP_JITTER), u32::MAX))
            .filter(|((_, right), _)| right.abs_diff(b) <= GAP_JITTER)
            .map(|(_, count)| *count)
            .sum::<usize>();
        if legacy || (nearby >= 3 && nearby > n / 2) {
            sites.push(SuspectGap {
                start: a,
                end: b,
                exact,
                nearby,
            });
        }
    }
    sites
}

impl Observations {
    fn observe(&mut self, rec: &noodles_bam::Record, start: u32, end: u32) -> anyhow::Result<()> {
        self.ends.push(end);
        let mut pos = start;
        let mut deletion = None;
        // A single pass over CIGAR. Merge adjacent M/= operations, but
        // never bridge a mismatch, indel, clip or another intron.
        let seq = rec.sequence();
        let mut query = 0usize;
        let mut continuous = 0usize;
        let mut ordinal = 0;
        let mut next = self.novel.iter_mut().peekable();
        let mut pending: Option<&mut Junction> = None;
        for op in rec.cigar().iter() {
            let op = op?;
            if matches!(op.kind(), Kind::Match | Kind::SequenceMatch) {
                continuous += op.len();
                if continuous >= FLANK {
                    if let Some(gap) = deletion.take() {
                        *self.deletions.entry(gap).or_default() += 1;
                    }
                    if let Some(j) = pending.take() {
                        let start = query + op.len() - continuous - FLANK;
                        if let Some(bases) = j.bases {
                            if bases.iter().enumerate().all(|(i, &expected)| {
                                seq.get(start + i)
                                    .is_some_and(|b| b == expected || b == b'=')
                            }) {
                                j.clean += 1;
                            }
                        }
                    }
                }
            } else {
                pending = None;
                deletion = None;
                if op.kind() == Kind::Deletion && op.len() >= LONG_DELETION && continuous >= FLANK {
                    // The converter already checked every reference-consuming operation.
                    deletion = Some((pos, pos + op.len() as u32));
                }
                if op.kind() == Kind::Skip {
                    if next.peek().is_some_and(|j| j.index == ordinal) {
                        let j = next.next();
                        if continuous >= FLANK {
                            pending = j;
                        }
                    }
                    ordinal += 1;
                }
                continuous = 0;
            }
            if op.kind().consumes_reference() {
                pos += op.len() as u32;
            }
            if op.kind().consumes_read() {
                query += op.len();
            }
        }
        ensure!(
            seq.len() == query,
            "BAM record lacks the sequence required by its CIGAR"
        );
        Ok(())
    }

    fn decide(&self, end: u32, t: Thresholds) -> Decision {
        let n = self.ends.len();
        let in_window = self
            .ends
            .partition_point(|&v| v <= end.saturating_add(END_WINDOW))
            - self
                .ends
                .partition_point(|&v| v < end.saturating_sub(END_WINDOW));
        let mut reasons = Vec::new();
        if n < t.min_chain {
            reasons.push("low_chain_support");
        }
        if in_window < t.min_end {
            reasons.push("low_end_support");
        }
        if self.novel.iter().any(|j| !j.canonical) {
            reasons.push("noncanonical_junction");
        }
        let min_clean = self.novel.iter().map(|j| j.clean).min();
        if let Some(v) = min_clean {
            if v < t.min_clean || v as f64 / (n.max(1) as f64) < t.min_fraction {
                reasons.push("weak_junction_flanks");
            }
        }
        Decision {
            class: "novel_chain",
            chain_reads: Some(n),
            end_reads: Some(in_window),
            novel_introns: self.novel.len(),
            min_clean,
            suspect_gaps: Vec::new(),
            reasons,
        }
    }
}

/// Only a longer chain on the same chromosome and strand can explain a partial chain.
/// Use the common outer intron as an index, then verify every interior intron.
type Parents<'a> = HashMap<(&'a str, Strand, Interval), Vec<&'a JunctionSignature>>;

fn outer(key: &JunctionSignature, five: bool) -> (&str, Strand, Interval) {
    let i = if (key.strand == Strand::Plus) == five {
        0
    } else {
        key.introns.len() - 1
    };
    (&key.chrom, key.strand, key.introns[i])
}

fn near_next_donor(key: &JunctionSignature, end: u32, longer: &JunctionSignature) -> bool {
    let n = key.introns.len();
    let j = &longer.introns;
    if j.len() <= n {
        return false;
    }
    let donor = if key.strand == Strand::Plus {
        if !j.starts_with(&key.introns) {
            return false;
        }
        j[n].start.get()
    } else {
        if !j.ends_with(&key.introns) {
            return false;
        }
        j[j.len() - n - 1].end.get()
    };
    donor.abs_diff(end) <= DONOR_WINDOW
}

fn same_suffix(key: &JunctionSignature, longer: &JunctionSignature) -> bool {
    longer.introns.len() > key.introns.len()
        && if key.strand == Strand::Plus {
            longer.introns.ends_with(&key.introns)
        } else {
            longer.introns.starts_with(&key.introns)
        }
}

/// Optional context from the very same guide and eligible BAM records used
/// by the audit. Static dispatch makes observation free for the filter.
pub(crate) trait Observer {
    /// Supplemental candidates must never change how the native calls are audited.
    fn use_as_parent(&self, _key: &JunctionSignature) -> bool {
        true
    }
    fn reference(&mut self, _tx: &Transcript, _key: &JunctionSignature) {}
    fn read(&mut self, _tx: &Transcript, _key: &JunctionSignature, _candidate: bool) {}
}
impl Observer for () {}

pub(crate) fn evaluate(
    models: &[Transcript],
    reference: &Path,
    bam: &Path,
    fa: &mut IndexedFasta,
    min_mapq: u8,
    thresholds: Thresholds,
) -> anyhow::Result<Vec<Decision>> {
    evaluate_with(models, reference, bam, fa, min_mapq, thresholds, &mut ())
}

pub(crate) fn evaluate_with(
    models: &[Transcript],
    reference: &Path,
    bam: &Path,
    fa: &mut IndexedFasta,
    min_mapq: u8,
    thresholds: Thresholds,
    observer: &mut impl Observer,
) -> anyhow::Result<Vec<Decision>> {
    // Check even a catalog with no new chains. A contig naming mismatch must
    // not masquerade as an absence of molecule support.
    let header = noodles_bam::io::Reader::new(std::fs::File::open(bam)?)
        .read_header()
        .with_context(|| format!("read BAM header {bam:?}"))?;
    let sizes: HashMap<_, _> = header
        .reference_sequences()
        .iter()
        .map(|(name, seq)| (name.to_string(), usize::from(seq.length()) as u64))
        .collect();
    for chrom in models
        .iter()
        .map(|tx| tx.chrom.as_str())
        .collect::<std::collections::BTreeSet<_>>()
    {
        let length = sizes
            .get(chrom)
            .with_context(|| format!("BAM header has no sequence {chrom:?}"))?;
        ensure!(
            *length == fa.length(chrom)?,
            "BAM and FASTA lengths disagree for {chrom}"
        );
    }
    let mut known: HashMap<JunctionSignature, Vec<u32>> = HashMap::new();
    let mut has_reference = false;
    for row in crate::io::bed::read_bed12(reference)? {
        let tx = row?;
        if tx.metadata().transcript_type() == Some("region_mark") {
            continue;
        }
        has_reference = true;
        let k = tx.junction_signature();
        if !k.introns.is_empty() {
            ensure!(
                tx.strand != Strand::Unknown,
                "unstranded reference {:?}",
                tx.name
            );
            observer.reference(&tx, &k);
            known.entry(k).or_default().push(tes(&tx));
        }
    }
    ensure!(has_reference, "reference BED contains no transcripts");
    let annotated: HashSet<_> = known
        .keys()
        .flat_map(|k| {
            k.introns
                .iter()
                .map(move |&iv| (k.chrom.as_str(), k.strand, iv))
        })
        .collect();
    let mut observed = HashMap::new();
    let mut ids = HashSet::new();
    for tx in models {
        ensure!(
            !tx.name.trim().is_empty() && ids.insert(&tx.name),
            "empty or duplicated model ID {:?}",
            tx.name
        );
        ensure!(
            tx.strand != Strand::Unknown,
            "unstranded model {:?}",
            tx.name
        );
        ensure!(
            u64::from(tx.tx_end.get()) <= fa.length(&tx.chrom)?,
            "model {:?} outside FASTA sequence {}",
            tx.name,
            tx.chrom
        );
        let key = tx.junction_signature();
        if key.introns.is_empty() || known.contains_key(&key) || observed.contains_key(&key) {
            continue;
        }
        let mut obs = Observations::default();
        for (index, &iv) in key.introns.iter().enumerate() {
            if !annotated.contains(&(key.chrom.as_str(), key.strand, iv)) {
                obs.novel.push(Junction::new(fa, &key, index)?);
            }
        }
        observed.insert(key, obs);
    }
    drop(annotated);
    if !observed.is_empty() {
        let opts = BamToBiggOptions {
            min_mapq,
            invalid_record_policy: InvalidRecordPolicy::Fail,
            ..Default::default()
        };
        let mut seen = HashSet::new();
        scan_bam(bam, &opts, |tx, rec| {
            if rec.flags().is_duplicate()
                || rec.flags().is_qc_fail()
                || rec.mapping_quality().is_none()
                || tx.exons.len() < 2
            {
                return Ok(());
            }
            let key = tx.junction_signature();
            let matching = observed.get_mut(&key);
            observer.read(&tx, &key, matching.is_some());
            if let Some(obs) = matching {
                let end = tes(&tx);
                ensure!(
                    seen.insert(tx.name),
                    "repeated primary BAM query name among novel chains"
                );
                obs.observe(rec, tx.tx_start.get(), end)?;
            }
            Ok(())
        })
        .with_context(|| format!("measure chain support in {bam:?}"))?;
    }
    let mut prefix = Parents::new();
    let mut suffix = Parents::new();
    for k in known.keys().filter(|k| k.introns.len() > 1) {
        prefix.entry(outer(k, true)).or_default().push(k);
        suffix.entry(outer(k, false)).or_default().push(k);
    }
    // A majority-supported D at a splice motif may represent a short
    // intron or a genomic deletion. Flag the ambiguity without changing
    // D into N, introducing splice sites or reassigning molecules.
    for (key, obs) in &mut observed {
        obs.ends.sort_unstable();
        for site in recurrent_gaps(&obs.deletions, obs.ends.len()) {
            if canonical_motif(fa, key, site.start, site.end)? {
                obs.warnings.push(site);
            }
        }
    }
    for (k, obs) in &observed {
        if k.introns.len() > 1
            && obs.ends.len() >= thresholds.min_chain
            && observer.use_as_parent(k)
        {
            prefix.entry(outer(k, true)).or_default().push(k);
        }
    }
    Ok(models
        .iter()
        .map(|tx| {
            let k = tx.junction_signature();
            if k.introns.is_empty() {
                return Decision::pass_through("unspliced");
            }
            if known.contains_key(&k) {
                return Decision::pass_through("annotated_chain");
            }
            let end = tes(tx);
            let mut decision = observed[&k].decide(end, thresholds);
            if prefix
                .get(&outer(&k, true))
                .is_some_and(|v| v.iter().any(|p| near_next_donor(&k, end, p)))
            {
                decision.reasons.push("end_near_next_donor");
            }
            if suffix.get(&outer(&k, false)).is_some_and(|v| {
                v.iter().any(|p| {
                    same_suffix(&k, p) && known[*p].iter().any(|&t| t.abs_diff(end) <= END_WINDOW)
                })
            }) {
                decision.reasons.push("annotated_suffix_same_end");
            }
            for site in &observed[&k].warnings {
                if tx.tx_start.get() < site.start && site.end < tx.tx_end.get() {
                    decision.suspect_gaps.push(*site);
                }
            }
            if !decision.suspect_gaps.is_empty() {
                decision.reasons.push("recurrent_splice_like_deletion");
            }
            decision
        })
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::Coord;

    #[test]
    fn deletion_cluster_needs_coherent_boundaries_and_a_repeated_seed() {
        let jitter = BTreeMap::from([((100, 122), 2), ((101, 124), 1), ((97, 125), 1)]);
        let g = recurrent_gaps(&jitter, 6);
        assert_eq!(g.len(), 1);
        assert_eq!(
            (g[0].start, g[0].end, g[0].exact, g[0].nearby),
            (100, 122, 2, 4)
        );
        assert!(recurrent_gaps(&jitter, 8).is_empty());
        assert!(recurrent_gaps(&BTreeMap::from([((10, 29), 2), ((11, 34), 2)]), 5).is_empty());
        assert!(recurrent_gaps(
            &BTreeMap::from([((5, 19), 1), ((6, 20), 1), ((7, 21), 1)]),
            3
        )
        .is_empty());
        assert!(recurrent_gaps(&BTreeMap::from([((5, 19), 2)]), 2).is_empty());
        let long = BTreeMap::from([((40, 180), 3), ((41, 181), 2)]);
        assert!(recurrent_gaps(&long, 6).is_empty());
        assert_eq!(recurrent_gaps(&long, 5)[0].exact, 3);
    }

    // All test coordinates are written in transcript order on a plus strand.
    // The same examples must have the same answer when mirrored.
    fn chain(strand: Strand, pairs: &[(u32, u32)]) -> JunctionSignature {
        let mut introns: Vec<_> = pairs
            .iter()
            .map(|&(a, b)| {
                let (a, b) = if strand == Strand::Plus {
                    (a, b)
                } else {
                    (1000 - b, 1000 - a)
                };
                Interval::new(Coord::new(a), Coord::new(b)).unwrap()
            })
            .collect();
        introns.sort();
        JunctionSignature {
            chrom: "chr1".into(),
            strand,
            introns,
        }
    }

    #[test]
    fn donor_test_requires_a_proper_prefix_and_the_next_splice_boundary() {
        for strand in [Strand::Plus, Strand::Minus] {
            let longer = chain(strand, &[(10, 25), (50, 70), (150, 210), (250, 300)]);
            let prefix = chain(strand, &[(10, 25), (50, 70)]);
            let altered = chain(strand, &[(10, 25), (51, 70)]);
            let at = |x| if strand == Strand::Plus { x } else { 1000 - x };
            for pos in [130, 150, 170] {
                assert!(near_next_donor(&prefix, at(pos), &longer));
                assert!(!near_next_donor(&altered, at(pos), &longer));
            }
            for pos in [129, 171, 210, 250] {
                assert!(!near_next_donor(&prefix, at(pos), &longer));
            }
            assert!(!near_next_donor(&prefix, at(150), &prefix));
        }
    }

    #[test]
    fn suffix_excludes_single_shared_introns_and_mismatched_interior_sites() {
        for strand in [Strand::Plus, Strand::Minus] {
            let longer = chain(strand, &[(10, 25), (50, 70), (150, 210)]);
            let tail = chain(strand, &[(50, 70), (150, 210)]);
            assert!(same_suffix(&tail, &longer));
            assert!(!same_suffix(&tail, &tail));
            assert!(!same_suffix(
                &chain(strand, &[(50, 71), (150, 210)]),
                &longer
            ));
            assert!(!same_suffix(&chain(strand, &[(10, 25), (50, 70)]), &longer));
        }
    }

    #[test]
    fn limits_are_inclusive_and_novel_introns_are_scored_separately() {
        let mut o = Observations {
            ends: vec![0, 0, 0, 25, 25, 26, 27, 28, 29, 30],
            ..Default::default()
        };
        let thresholds = Thresholds {
            min_chain: 10,
            min_end: 5,
            min_clean: 2,
            min_fraction: 0.2,
        };
        for (i, n) in [3, 2].into_iter().enumerate() {
            o.novel.push(Junction {
                index: i,
                canonical: true,
                bases: None,
                clean: n,
            });
        }
        assert!(o.decide(0, thresholds).reasons.is_empty());
        assert_eq!(o.decide(0, thresholds).end_reads, Some(5));
        assert_eq!(
            o.decide(u32::MAX, thresholds).reasons,
            vec!["low_end_support"]
        );
        o.novel[1].clean = 1;
        assert_eq!(
            o.decide(0, thresholds).reasons,
            vec!["weak_junction_flanks"]
        );
        o.novel[1].canonical = false;
        assert!(o
            .decide(0, thresholds)
            .reasons
            .contains(&"noncanonical_junction"));
    }
}

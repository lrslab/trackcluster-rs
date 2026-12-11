use std::collections::{HashMap, HashSet};

use crate::annotate::addgene::{add_gene, gene_name as reference_gene_field, AddGeneOpts};
use crate::model::{Strand, Transcript};

const FIGURE2_UTR_MIN_PERCENT: u128 = 5;

/// `class12` value of an isoform whose gene has no reference record.
pub const NOVEL_GENE_CLASS12: &str = "novel_gene";
/// `class4` value of an isoform whose gene has no reference record.
pub const NO_REFERENCE_CLASS4: &str = "no_reference";
/// Reference ID written for an isoform that has no reference to be compared with.
const NO_REFERENCE_ID: &str = "none";
/// Missing and extra features of an isoform that has no reference to be compared with.
const NO_REFERENCE_FEATURES: &str = "No reference.";

#[derive(Clone, Copy, Debug)]
pub struct DescOpts {
    /// How far apart two splice boundaries may be and still count as the same one.
    pub offset_bp: u32,
    pub end_shift_bp: u32,
    pub fusion_fraction_read: f64,
    pub fusion_fraction_ref: f64,
    /// The isoforms' splice sites are settled: clustering has corrected stray sites and
    /// kept supported ones apart ([`DescOpts::for_settled_junctions`]).
    ///
    /// An isoform whose splice chain equals a reference's within `offset_bp`, but not
    /// exactly, then differs from it by a splice site of its own. It is described as an
    /// alternative splice site (Figure 2L, `new_junction`) and not as spliced like the
    /// reference. Off by default: on tracks whose junctions were not corrected, a
    /// difference of a few bases is alignment noise.
    pub junctions_settled: bool,
}

impl Default for DescOpts {
    fn default() -> Self {
        Self {
            offset_bp: 10,
            end_shift_bp: 0,
            fusion_fraction_read: 0.1,
            fusion_fraction_ref: 0.1,
            junctions_settled: false,
        }
    }
}

impl DescOpts {
    /// Options for a catalog whose splice sites clustering has already settled.
    ///
    /// Junction-mode clustering corrects a stray splice site to a supported one and keeps
    /// a supported site apart even a few bases from an annotated one. An isoform that
    /// was kept for such a site must not be described as spliced like the reference,
    /// which is what the fuzzy comparison alone would say.
    pub fn for_settled_junctions() -> Self {
        Self {
            junctions_settled: true,
            ..Self::default()
        }
    }

    /// Validate fusion overlap fractions and materialize typed offsets.
    pub fn validate(self) -> Result<(), crate::config::ParameterError> {
        let _ = crate::config::BasePairOffset::new(self.offset_bp);
        let _ = crate::config::BasePairOffset::new(self.end_shift_bp);
        crate::config::UnitFraction::new(
            "fusion read overlap fraction",
            self.fusion_fraction_read,
        )?;
        crate::config::UnitFraction::new(
            "fusion reference overlap fraction",
            self.fusion_fraction_ref,
        )?;
        Ok(())
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DescRow {
    pub isoform_id: String,
    pub ref_id: String,
    pub gene: String,
    pub miss: String,
    pub extra: String,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Class4Row {
    pub isoform_id: String,
    pub class: String,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FusionRow {
    pub isoform_id: String,
    pub genes: Vec<String>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Class12Row {
    pub isoform_id: String,
    pub class: String,
}

#[derive(Clone, Debug, Default)]
pub struct DescResult {
    pub desc_rows: Vec<DescRow>,
    pub class4_rows: Vec<Class4Row>,
    pub fusion_rows: Vec<FusionRow>,
    pub class12_rows: Vec<Class12Row>,
}

/// Why an isoform has no `class12` row.
///
/// `class12` holds the Figure 2 events, `reference` and `novel_gene`; an isoform that is
/// none of these is left out on purpose.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum UnclassifiedReason {
    /// Its splice chain matches a reference and its summed exon length differs from the
    /// reference's by less than 5%, so it is not a Figure 2I UTR event.
    MatchedWithinUtrThreshold,
    /// It has no gene, or its gene has no reference on its chromosome and strand.
    NoReferenceAtLocus,
    /// It was compared with a reference and no Figure 2 rule applies.
    NoFigure2Event,
}

impl UnclassifiedReason {
    fn from_class4(class: &str) -> Self {
        if class.starts_with("all_matched") {
            Self::MatchedWithinUtrThreshold
        } else {
            Self::NoFigure2Event
        }
    }

    /// Stable identifier used in the run log.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::MatchedWithinUtrThreshold => "matched_splice_chain_within_5_percent",
            Self::NoReferenceAtLocus => "no_reference_at_locus",
            Self::NoFigure2Event => "no_figure2_event",
        }
    }
}

impl DescResult {
    /// The reason `isoform_id` has no `class12` row, or `None` when it has one.
    pub fn unclassified_reason(&self, isoform_id: &str) -> Option<UnclassifiedReason> {
        if self
            .class12_rows
            .iter()
            .any(|row| row.isoform_id == isoform_id)
        {
            return None;
        }
        let mut reason = UnclassifiedReason::NoReferenceAtLocus;
        for row in self
            .class4_rows
            .iter()
            .filter(|row| row.isoform_id == isoform_id)
        {
            reason = UnclassifiedReason::from_class4(&row.class);
            if reason == UnclassifiedReason::MatchedWithinUtrThreshold {
                break;
            }
        }
        Some(reason)
    }

    /// Every isoform in `isoform_ids` without a `class12` row, with the reason.
    pub fn unclassified<'a>(
        &self,
        isoform_ids: impl IntoIterator<Item = &'a str>,
    ) -> Vec<(&'a str, UnclassifiedReason)> {
        let classified: HashSet<&str> = self
            .class12_rows
            .iter()
            .map(|row| row.isoform_id.as_str())
            .collect();
        let mut reasons = HashMap::new();
        for row in &self.class4_rows {
            let reason = UnclassifiedReason::from_class4(&row.class);
            let entry = reasons.entry(row.isoform_id.as_str()).or_insert(reason);
            if reason == UnclassifiedReason::MatchedWithinUtrThreshold {
                *entry = reason;
            }
        }
        isoform_ids
            .into_iter()
            .filter(|isoform_id| !classified.contains(isoform_id))
            .map(|id| {
                (
                    id,
                    reasons
                        .get(id)
                        .copied()
                        .unwrap_or(UnclassifiedReason::NoReferenceAtLocus),
                )
            })
            .collect()
    }
}

fn ttype(tx: &Transcript) -> Option<&str> {
    tx.metadata().transcript_type()
}

fn is_isoform_anno(tx: &Transcript) -> bool {
    matches!(ttype(tx), Some("isoform_anno"))
}

fn gene_name(tx: &Transcript) -> &str {
    tx.metadata().gene_id().unwrap_or("none")
}

fn genes(gene_field: &str) -> impl Iterator<Item = &str> {
    gene_field
        .split("||")
        .map(str::trim)
        .filter(|gene| !gene.is_empty() && *gene != "none")
}

fn same_comparison_locus(tx: &Transcript, reference: &Transcript) -> bool {
    tx.chrom == reference.chrom
        && (tx.strand == Strand::Unknown
            || reference.strand == Strand::Unknown
            || tx.strand == reference.strand)
}

fn junction_positions(tx: &Transcript) -> Vec<u32> {
    let mut boundaries: Vec<u32> = Vec::with_capacity(tx.exons.len() * 2);
    for exon in &tx.exons {
        boundaries.push(exon.start.get());
        boundaries.push(exon.end.get());
    }

    match tx.strand {
        Strand::Plus | Strand::Unknown => {}
        Strand::Minus => boundaries.reverse(),
    }

    if boundaries.len() <= 2 {
        return Vec::new();
    }

    boundaries[1..boundaries.len() - 1].to_vec()
}

fn ordered_boundary_matches(a: &[u32], b: &[u32], offset: u32) -> Vec<(usize, usize)> {
    crate::matching::ordered_one_to_one_matches_by(a.len(), b.len(), |a_idx, b_idx| {
        let delta = a[a_idx].abs_diff(b[b_idx]);
        (delta <= offset).then_some(u64::from(delta))
    })
}

fn junctions_equal(a: &[u32], b: &[u32], offset: u32) -> bool {
    a.len() == b.len() && ordered_boundary_matches(a, b, offset).len() == a.len()
}

fn compare_ei_by_boundary(a: &[u32], reference: &[u32], offset: u32) -> (Vec<usize>, Vec<usize>) {
    let matches = ordered_boundary_matches(a, reference, offset);
    let mut matched_a = vec![false; a.len()];
    let mut matched_reference = vec![false; reference.len()];
    for (a_idx, reference_idx) in matches {
        matched_a[a_idx] = true;
        matched_reference[reference_idx] = true;
    }

    let missed_order = matched_reference
        .iter()
        .enumerate()
        .filter_map(|(idx, matched)| (!matched).then_some(idx))
        .collect();
    let extra_order = matched_a
        .iter()
        .enumerate()
        .filter_map(|(idx, matched)| (!matched).then_some(idx))
        .collect();

    (missed_order, extra_order)
}

fn group_site(indices: &[usize]) -> Vec<Vec<usize>> {
    let mut groups: Vec<Vec<usize>> = Vec::new();
    for &idx in indices {
        match groups.last_mut() {
            Some(group) if idx == group.last().copied().unwrap_or(idx).saturating_add(1) => {
                group.push(idx);
            }
            _ => groups.push(vec![idx]),
        }
    }
    groups
}

fn has_new_junction(tx: &Transcript, refs: &[Transcript], offset: u32) -> bool {
    let junctions = junction_positions(tx);
    if junctions.is_empty() {
        return false;
    }

    let mut ref_junctions: Vec<u32> = Vec::new();
    for reference in refs {
        ref_junctions.extend(junction_positions(reference));
    }
    ref_junctions.sort_unstable();
    ref_junctions.dedup();
    if tx.strand == Strand::Minus {
        ref_junctions.reverse();
    }

    ordered_boundary_matches(&junctions, &ref_junctions, offset).len() != junctions.len()
}

/// The preliminary class of `tx` against the references of its gene.
///
/// Of several references with the splice chain of `tx`, the one with the nearest ends
/// is named, then the one with the smaller ID: the order in which
/// [`find_nearest_ref`] chooses among them for `_desc.txt`. The first one in the
/// reference file used to be named, so the class changed with the order of the
/// reference rows, and an annotated isoform could be classed against another one.
fn class4(tx: &Transcript, refs: &[Transcript], offset: u32) -> String {
    if has_new_junction(tx, refs, offset) {
        return "new_junction".to_owned();
    }

    let tx_j = junction_positions(tx);
    let end_displacement = |reference: &Transcript| {
        u64::from(tx.tx_start.get().abs_diff(reference.tx_start.get()))
            + u64::from(tx.tx_end.get().abs_diff(reference.tx_end.get()))
    };
    let matched = refs
        .iter()
        .filter(|reference| {
            junctions_equal(&tx_j, &junction_positions(reference), offset)
                && (!tx_j.is_empty() || crate::interval::exonic_overlap_bp(tx, reference) > 0)
        })
        .min_by(|left, right| {
            end_displacement(left)
                .cmp(&end_displacement(right))
                .then_with(|| left.name.cmp(&right.name))
        });
    let Some(reference) = matched else {
        return "new_combination".to_owned();
    };
    let tx_len = tx.tx_end.get().abs_diff(tx.tx_start.get());
    let ref_len = reference.tx_end.get().abs_diff(reference.tx_start.get());
    if tx_len >= ref_len {
        format!("all_matched>=_{}", reference.name)
    } else {
        format!("all_matched_<_{}", reference.name)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Figure2UtrClass {
    Extra,
    Missing,
}

fn summed_exon_len(tx: &Transcript) -> u64 {
    tx.exons.iter().map(|exon| u64::from(exon.len())).sum()
}

/// Figure 2I contains two UTR buckets, not separate 5'/3' end buckets.
/// The paper requires a difference of at least 5% of the reference's
/// summed exon length.
fn figure2_utr_class(
    tx: &Transcript,
    reference: &Transcript,
    offset: u32,
) -> Option<Figure2UtrClass> {
    let tx_j = junction_positions(tx);
    let ref_j = junction_positions(reference);
    if !junctions_equal(&tx_j, &ref_j, offset)
        || (tx_j.is_empty() && crate::interval::exonic_overlap_bp(tx, reference) == 0)
    {
        return None;
    }

    let tx_len = summed_exon_len(tx);
    let ref_len = summed_exon_len(reference);
    let difference = tx_len.abs_diff(ref_len);
    if difference == 0
        || u128::from(difference) * 100 < u128::from(ref_len) * FIGURE2_UTR_MIN_PERCENT
    {
        return None;
    }

    if tx_len > ref_len {
        Some(Figure2UtrClass::Extra)
    } else {
        Some(Figure2UtrClass::Missing)
    }
}

/// Detect the Figure 2L shape: one or more splice boundaries are replaced at
/// the same ordinal positions, without adding or removing a complete exon.
fn is_alternative_splice_site(
    tx: &Transcript,
    reference: &Transcript,
    locus_refs: &[Transcript],
    offset: u32,
) -> bool {
    if !has_new_junction(tx, locus_refs, offset) {
        return false;
    }

    let tx_j = junction_positions(tx);
    let ref_j = junction_positions(reference);
    if tx_j.is_empty() || tx_j.len() != ref_j.len() {
        return false;
    }

    let (missed, extra) = compare_ei_by_boundary(&tx_j, &ref_j, offset);
    !missed.is_empty() && missed == extra
}

/// A retained intron is a reference intron spanned by one query exon.  This
/// geometric test also covers retention of the first or last intron, which a
/// boundary-index-only rule can otherwise mistake for a terminal missing exon.
fn retains_reference_intron(tx: &Transcript, reference: &Transcript) -> bool {
    reference.exons.windows(2).any(|pair| {
        let intron_start = pair[0].end;
        let intron_end = pair[1].start;
        tx.exons
            .iter()
            .any(|exon| exon.start < intron_start && exon.end > intron_end)
    })
}

/// The references whose splice chain is exactly the isoform's. Empty for an isoform
/// without introns: it has no splice site to tell references apart by.
fn references_with_exact_splice_chain(tx: &Transcript, refs: &[Transcript]) -> Vec<Transcript> {
    let tx_j = junction_positions(tx);
    if tx_j.is_empty() {
        return Vec::new();
    }
    refs.iter()
        .filter(|reference| junction_positions(reference) == tx_j)
        .cloned()
        .collect()
}

/// Whether the isoform's splice chain equals the reference's within `offset` and still
/// differs from it. With settled junctions that difference is a splice site of the
/// isoform's own, one for one with a site of the reference.
fn is_near_site_variant(tx: &Transcript, reference: &Transcript, offset: u32) -> bool {
    let tx_j = junction_positions(tx);
    let ref_j = junction_positions(reference);
    !tx_j.is_empty() && tx_j != ref_j && junctions_equal(&tx_j, &ref_j, offset)
}

fn find_nearest_ref<'a>(tx: &Transcript, refs: &'a [Transcript], offset: u32) -> &'a Transcript {
    let tx_j = junction_positions(tx);
    let mut best_idx: usize = 0;

    let (best_missed, best_extra) =
        compare_ei_by_boundary(&tx_j, &junction_positions(&refs[0]), offset);
    let mut best_metric = (
        group_site(&best_extra).len(),
        best_extra.len(),
        group_site(&best_missed).len(),
        best_missed.len(),
    );
    let mut best_end_delta_sum = u64::from(tx.tx_start.get().abs_diff(refs[0].tx_start.get()))
        + u64::from(tx.tx_end.get().abs_diff(refs[0].tx_end.get()));

    for (idx, reference) in refs.iter().enumerate().skip(1) {
        let (missed, extra) = compare_ei_by_boundary(&tx_j, &junction_positions(reference), offset);
        let metric = (
            group_site(&extra).len(),
            extra.len(),
            group_site(&missed).len(),
            missed.len(),
        );
        let end_delta_sum = u64::from(tx.tx_start.get().abs_diff(reference.tx_start.get()))
            + u64::from(tx.tx_end.get().abs_diff(reference.tx_end.get()));

        let better = metric < best_metric
            || (metric == best_metric
                && (end_delta_sum < best_end_delta_sum
                    || (end_delta_sum == best_end_delta_sum
                        && reference.name < refs[best_idx].name)));

        if better {
            best_idx = idx;
            best_metric = metric;
            best_end_delta_sum = end_delta_sum;
        }
    }

    &refs[best_idx]
}

fn idx_minus_two_or_last(group: &[usize]) -> usize {
    if group.len() >= 2 {
        group[group.len() - 2]
    } else {
        group[group.len() - 1]
    }
}

fn desc_ei_by_boundary(
    tx: &Transcript,
    reference: &Transcript,
    offset: u32,
    end_shift_bp: u32,
) -> (Vec<String>, Vec<String>) {
    let tx_j = junction_positions(tx);
    let ref_j = junction_positions(reference);

    let (missed, extra) = compare_ei_by_boundary(&tx_j, &ref_j, offset);
    let group_miss = group_site(&missed);
    let group_extra = group_site(&extra);
    let splice_equal = group_miss.is_empty() && group_extra.is_empty();

    let ref_last_exon_no = ref_j.len() / 2 + 1;

    let mut miss_desc: Vec<String> = Vec::new();
    let mut extra_desc: Vec<String> = Vec::new();

    if group_miss.is_empty() {
        miss_desc.push("No miss exon.".to_owned());
    }

    for junctions in group_miss {
        if junctions[0] == 0 {
            miss_desc.push(format!(
                "5 primer miss: exon 1 to {}",
                junctions[junctions.len() - 1] / 2 + 1
            ));
        }

        if junctions[junctions.len() - 1] == ref_j.len().saturating_sub(1) {
            miss_desc.push(format!(
                "3 primer miss: exon {} to {}",
                junctions[0] / 2 + 2,
                ref_last_exon_no
            ));
        }

        if junctions[0] != 0 && junctions[junctions.len() - 1] != ref_j.len().saturating_sub(1) {
            let end = idx_minus_two_or_last(&junctions);
            if junctions[0] % 2 == 0 {
                miss_desc.push(format!(
                    "Intron retention: intron {} to {}",
                    junctions[0] / 2 + 1,
                    end / 2 + 1
                ));
            } else {
                miss_desc.push(format!(
                    "Exon miss: exon {} to {}",
                    junctions[0] / 2 + 2,
                    end / 2 + 2
                ));
            }
        }
    }

    if group_extra.is_empty() {
        extra_desc.push("No extra exon.".to_owned());
    }

    for junctions in group_extra {
        if junctions[0] == 0 {
            extra_desc.push(format!(
                "5 primer extra: exon 1 to {}",
                junctions[junctions.len() - 1] / 2 + 1
            ));
        }

        if junctions[junctions.len() - 1] == tx_j.len().saturating_sub(1) {
            let end = idx_minus_two_or_last(&junctions);
            extra_desc.push(format!(
                "3 primer extra: exon {} to {}",
                junctions[0] / 2 + 2,
                end / 2 + 2
            ));
        }

        if junctions[0] != 0 && junctions[junctions.len() - 1] != tx_j.len().saturating_sub(1) {
            let end = idx_minus_two_or_last(&junctions);
            if junctions[0] % 2 == 0 {
                extra_desc.push(format!(
                    "Intron extra: intron {} to {}",
                    junctions[0] / 2 + 1,
                    end / 2 + 1
                ));
            } else {
                extra_desc.push(format!(
                    "Exon extra: exon {} to {}",
                    junctions[0] / 2 + 2,
                    end / 2 + 2
                ));
            }
        }
    }

    if splice_equal {
        push_end_shift_tags(tx, reference, end_shift_bp, &mut miss_desc, &mut extra_desc);
    }

    (miss_desc, extra_desc)
}

fn push_end_shift_tags(
    tx: &Transcript,
    reference: &Transcript,
    end_shift_bp: u32,
    miss_desc: &mut Vec<String>,
    extra_desc: &mut Vec<String>,
) {
    if end_shift_bp == 0 {
        return;
    }

    let threshold = end_shift_bp as i64;

    let strand = match tx.strand {
        Strand::Unknown => reference.strand,
        strand => strand,
    };

    match strand {
        Strand::Minus => {
            let diff_5p = tx.tx_end.get() as i64 - reference.tx_end.get() as i64;
            if diff_5p >= threshold {
                extra_desc.push(format!("5 end extension: {}bp", diff_5p as u32));
            } else if diff_5p <= -threshold {
                miss_desc.push(format!("5 end truncation: {}bp", (-diff_5p) as u32));
            }

            let diff_3p = tx.tx_start.get() as i64 - reference.tx_start.get() as i64;
            if diff_3p <= -threshold {
                extra_desc.push(format!("3 end extension: {}bp", (-diff_3p) as u32));
            } else if diff_3p >= threshold {
                miss_desc.push(format!("3 end truncation: {}bp", diff_3p as u32));
            }
        }
        Strand::Plus | Strand::Unknown => {
            let diff_5p = tx.tx_start.get() as i64 - reference.tx_start.get() as i64;
            if diff_5p <= -threshold {
                extra_desc.push(format!("5 end extension: {}bp", (-diff_5p) as u32));
            } else if diff_5p >= threshold {
                miss_desc.push(format!("5 end truncation: {}bp", diff_5p as u32));
            }

            let diff_3p = tx.tx_end.get() as i64 - reference.tx_end.get() as i64;
            if diff_3p >= threshold {
                extra_desc.push(format!("3 end extension: {}bp", diff_3p as u32));
            } else if diff_3p <= -threshold {
                miss_desc.push(format!("3 end truncation: {}bp", (-diff_3p) as u32));
            }
        }
    }
}

fn desc_to_text(desc: &[String]) -> String {
    desc.join(";")
}

fn flow_desc(tx: &Transcript, refs: &[Transcript], opts: DescOpts) -> DescRow {
    let reference = find_nearest_ref(tx, refs, opts.offset_bp);
    let (miss_desc, extra_desc) =
        desc_ei_by_boundary(tx, reference, opts.offset_bp, opts.end_shift_bp);

    DescRow {
        isoform_id: tx.name.clone(),
        ref_id: reference.name.clone(),
        gene: reference_gene_field(reference).to_owned(),
        miss: desc_to_text(&miss_desc),
        extra: desc_to_text(&extra_desc),
    }
}

fn describe_impl(isoforms: &[Transcript], references: &[Transcript], opts: DescOpts) -> DescResult {
    // Blocks that abut are one exon: nothing is spliced out where they meet. Isoforms
    // and references are compared with such blocks joined, so that the meeting point is
    // neither a splice boundary nor an intron of no length that an exon could retain,
    // and exons are numbered as exons, not as blocks.
    let with_exons_joined = |tx: &Transcript| {
        let mut tx = tx.clone();
        tx.join_exons_that_abut();
        tx
    };

    let mut ref_by_gene: HashMap<String, Vec<Transcript>> = HashMap::new();
    for tx in references {
        for gene in genes(reference_gene_field(tx)) {
            ref_by_gene
                .entry(gene.to_owned())
                .or_default()
                .push(with_exons_joined(tx));
        }
    }

    let mut reference = HashSet::new();
    let mut iso_by_gene: HashMap<String, Vec<Transcript>> = HashMap::new();
    for tx in isoforms {
        // A BED12 reference copied into the catalog has neither type nor gene metadata.
        // Identify that copy by its original ID and geometry before supplying its gene.
        let plain_reference = tx.metadata().gene_id_field().is_none()
            && ttype(tx).is_none()
            && ref_by_gene.get(&tx.name).is_some_and(|refs| {
                refs.iter().any(|r| {
                    r.name == tx.name
                        && r.chrom == tx.chrom
                        && r.strand == tx.strand
                        && r.tx_start == tx.tx_start
                        && r.tx_end == tx.tx_end
                        && r.intron_intervals().eq(tx.intron_intervals())
                        && r.metadata().gene_id_field().is_none()
                })
            });
        if plain_reference || is_isoform_anno(tx) {
            reference.insert(tx.name.clone());
        }
        let field = if plain_reference {
            tx.name.as_str()
        } else {
            gene_name(tx)
        };
        for gene in genes(field) {
            iso_by_gene
                .entry(gene.to_owned())
                .or_default()
                .push(with_exons_joined(tx));
        }
    }

    let mut class4_rows: Vec<Class4Row> = Vec::new();
    let mut desc_rows: Vec<DescRow> = Vec::new();

    // An isoform of a gene without any reference record, such as a gene found by
    // `flow --find-novel-genes`, has nothing to be compared with. It is recorded as
    // such, so that every isoform with a gene is in the description files.
    let mut novel_gene: HashSet<String> = HashSet::new();
    for tx in isoforms {
        let mut tx_genes = genes(gene_name(tx)).peekable();
        if reference.contains(&tx.name)
            || tx_genes.peek().is_none()
            || tx_genes.any(|gene| ref_by_gene.contains_key(gene))
            || !novel_gene.insert(tx.name.clone())
        {
            continue;
        }
        class4_rows.push(Class4Row {
            isoform_id: tx.name.clone(),
            class: NO_REFERENCE_CLASS4.to_owned(),
        });
        desc_rows.push(DescRow {
            isoform_id: tx.name.clone(),
            ref_id: NO_REFERENCE_ID.to_owned(),
            gene: gene_name(tx).to_owned(),
            miss: NO_REFERENCE_FEATURES.to_owned(),
            extra: NO_REFERENCE_FEATURES.to_owned(),
        });
    }

    let mut fullmatch_more: HashSet<String> = HashSet::new();
    let mut fullmatch_less: HashSet<String> = HashSet::new();
    let mut alternative_splice_site: HashSet<String> = HashSet::new();
    let mut geometric_intron_retention: HashSet<String> = HashSet::new();
    let mut genes: Vec<String> = iso_by_gene.keys().cloned().collect();
    genes.sort();

    for gene in genes {
        let Some(refs) = ref_by_gene.get(&gene) else {
            continue;
        };
        if refs.is_empty() {
            continue;
        }

        let Some(isoforms) = iso_by_gene.get(&gene) else {
            continue;
        };

        for tx in isoforms {
            let locus_refs: Vec<Transcript> = refs
                .iter()
                .filter(|reference| same_comparison_locus(tx, reference))
                .cloned()
                .collect();
            if locus_refs.is_empty() {
                continue;
            }

            // With settled junctions, a reference with exactly the isoform's splice
            // chain is the one it matches, ahead of a reference that is only near it.
            let exact_refs: Vec<Transcript> = if opts.junctions_settled {
                references_with_exact_splice_chain(tx, &locus_refs)
            } else {
                Vec::new()
            };
            let compared_refs: &[Transcript] = if exact_refs.is_empty() {
                &locus_refs
            } else {
                &exact_refs
            };

            let nearest_ref = find_nearest_ref(tx, compared_refs, opts.offset_bp);
            if opts.junctions_settled
                && exact_refs.is_empty()
                && is_near_site_variant(tx, nearest_ref, opts.offset_bp)
            {
                // Clustering kept this isoform for a splice site of its own, a few
                // bases from the reference's: Figure 2L, not a matched splice chain.
                alternative_splice_site.insert(tx.name.clone());
                class4_rows.push(Class4Row {
                    isoform_id: tx.name.clone(),
                    class: "new_junction".to_owned(),
                });
                let (miss_desc, extra_desc) =
                    desc_ei_by_boundary(tx, nearest_ref, 0, opts.end_shift_bp);
                desc_rows.push(DescRow {
                    isoform_id: tx.name.clone(),
                    ref_id: nearest_ref.name.clone(),
                    gene: reference_gene_field(nearest_ref).to_owned(),
                    miss: desc_to_text(&miss_desc),
                    extra: desc_to_text(&extra_desc),
                });
                continue;
            }

            match figure2_utr_class(tx, nearest_ref, opts.offset_bp) {
                Some(Figure2UtrClass::Extra) => {
                    fullmatch_more.insert(tx.name.clone());
                }
                Some(Figure2UtrClass::Missing) => {
                    fullmatch_less.insert(tx.name.clone());
                }
                None => {}
            }
            if is_alternative_splice_site(tx, nearest_ref, &locus_refs, opts.offset_bp) {
                alternative_splice_site.insert(tx.name.clone());
            }
            if retains_reference_intron(tx, nearest_ref) {
                geometric_intron_retention.insert(tx.name.clone());
            }

            class4_rows.push(Class4Row {
                isoform_id: tx.name.clone(),
                class: class4(tx, compared_refs, opts.offset_bp),
            });
            desc_rows.push(flow_desc(tx, compared_refs, opts));
        }
    }

    class4_rows.sort_by(|a, b| {
        a.isoform_id
            .cmp(&b.isoform_id)
            .then_with(|| a.class.cmp(&b.class))
    });
    desc_rows.sort_by(|a, b| {
        a.isoform_id
            .cmp(&b.isoform_id)
            .then_with(|| a.ref_id.cmp(&b.ref_id))
    });
    let mut fusion_rows: Vec<FusionRow> = Vec::new();
    let mut fusion: HashSet<String> = HashSet::new();
    let mut isoforms_for_fusion: Vec<Transcript> = isoforms.to_vec();
    for tx in &mut isoforms_for_fusion {
        tx.metadata_mut().set_gene_id("none");
    }
    let fusion_annotated = add_gene(
        &isoforms_for_fusion,
        references,
        // A fusion needs each gene to cover a real share of the isoform span, so the
        // exon rule for short reads does not apply.
        AddGeneOpts::span_only(opts.fusion_fraction_read, opts.fusion_fraction_ref),
    );
    for tx in &fusion_annotated {
        let genes: Vec<String> = gene_name(tx)
            .split("||")
            .map(str::trim)
            .filter(|g| !g.is_empty() && *g != "none")
            .map(|g| g.to_owned())
            .collect();
        if genes.len() > 1 {
            fusion.insert(tx.name.clone());
            fusion_rows.push(FusionRow {
                isoform_id: tx.name.clone(),
                genes,
            });
        }
    }

    fusion_rows.sort_by(|a, b| a.isoform_id.cmp(&b.isoform_id));

    // A fusion is Figure 2M, not a UTR change against either participating
    // gene.  Keep the legacy priority order below while making those evidence
    // sets biologically disjoint.
    fullmatch_more.retain(|isoform_id| !fusion.contains(isoform_id));
    fullmatch_less.retain(|isoform_id| !fusion.contains(isoform_id));

    let new_junction: HashSet<String> = class4_rows
        .iter()
        .filter(|row| row.class.contains("new_junction"))
        .map(|row| row.isoform_id.clone())
        .collect();

    let mut extra3: HashSet<String> = desc_rows
        .iter()
        .filter(|row| row.extra.contains("3 primer extra"))
        .map(|row| row.isoform_id.clone())
        .collect();
    let mut extra5: HashSet<String> = desc_rows
        .iter()
        .filter(|row| row.extra.contains("5 primer extra"))
        .map(|row| row.isoform_id.clone())
        .collect();
    let mut intron_retention: HashSet<String> = desc_rows
        .iter()
        .filter(|row| row.miss.contains("Intron retention"))
        .map(|row| row.isoform_id.clone())
        .collect();
    let mut exon_miss: HashSet<String> = desc_rows
        .iter()
        .filter(|row| row.miss.contains("Exon miss"))
        .map(|row| row.isoform_id.clone())
        .collect();
    let mut exon_extra: HashSet<String> = desc_rows
        .iter()
        .filter(|row| row.extra.contains("Exon extra"))
        .map(|row| row.isoform_id.clone())
        .collect();
    let mut miss3: HashSet<String> = desc_rows
        .iter()
        .filter(|row| row.miss.contains("3 primer miss"))
        .map(|row| row.isoform_id.clone())
        .collect();
    let mut miss5: HashSet<String> = desc_rows
        .iter()
        .filter(|row| row.miss.contains("5 primer miss"))
        .map(|row| row.isoform_id.clone())
        .collect();

    intron_retention.extend(geometric_intron_retention);

    // A one-for-one boundary replacement is Figure 2L.  The legacy textual
    // parity descriptions can also resemble terminal/exon/retention events;
    // remove those secondary interpretations so `new_junction` survives the
    // documented later-wins bucketization.
    for set in [
        &mut miss5,
        &mut miss3,
        &mut extra5,
        &mut extra3,
        &mut intron_retention,
        &mut exon_miss,
        &mut exon_extra,
    ] {
        set.retain(|isoform_id| !alternative_splice_site.contains(isoform_id));
    }

    let mut isoform_ids: Vec<String> = isoforms.iter().map(|tx| tx.name.clone()).collect();
    isoform_ids.sort();
    isoform_ids.dedup();

    let mut class12_rows: Vec<Class12Row> = Vec::new();
    for isoform_id in isoform_ids {
        let mut class: Option<&str> = None;
        // Figure 2 evidence is ordered from low to high priority.  This loop
        // deliberately does not break: when several rules match, each later
        // match overwrites the earlier one (legacy TrackCluster behavior).
        // `novel_gene` is not a Figure 2 event and comes first: an isoform of a
        // gene without a reference has no other evidence, except that fusion
        // detection ignores the gene field and can still find it spans two genes.
        for (label, set) in [
            (NOVEL_GENE_CLASS12, &novel_gene),
            ("new_junction", &new_junction),
            ("5'missing", &miss5),
            ("3'missing", &miss3),
            ("5'extra", &extra5),
            ("3'extra", &extra3),
            ("intron_retention", &intron_retention),
            ("inner_miss_exon", &exon_miss),
            ("inner_extra_exon", &exon_extra),
            ("fusion_gene", &fusion),
            ("full_matched<", &fullmatch_less),
            ("full_matched>=", &fullmatch_more),
            ("reference", &reference),
        ] {
            if set.contains(&isoform_id) {
                class = Some(label);
            }
        }
        let Some(class) = class else {
            continue;
        };
        class12_rows.push(Class12Row {
            isoform_id,
            class: class.to_owned(),
        });
    }

    class12_rows.sort_by(|a, b| a.isoform_id.cmp(&b.isoform_id));

    DescResult {
        desc_rows,
        class4_rows,
        fusion_rows,
        class12_rows,
    }
}

/// Describe isoforms, returning invalid option errors at the library boundary.
pub fn try_describe(
    isoforms: &[Transcript],
    references: &[Transcript],
    opts: DescOpts,
) -> Result<DescResult, crate::config::ParameterError> {
    opts.validate()?;
    Ok(describe_impl(isoforms, references, opts))
}

pub fn describe(isoforms: &[Transcript], references: &[Transcript], opts: DescOpts) -> DescResult {
    try_describe(isoforms, references, opts)
        .unwrap_or_else(|error| panic!("invalid description options: {error}"))
}

#[cfg(test)]
mod tests {
    use crate::model::{Bed12Attrs, Coord, Interval, Strand, Transcript};

    use super::*;

    fn make_tx(name: &str, exons: &[(u32, u32)], ttype: &str, gene: &str) -> Transcript {
        make_tx_strand(name, Strand::Plus, exons, ttype, gene)
    }

    fn make_tx_strand(
        name: &str,
        strand: Strand,
        exons: &[(u32, u32)],
        ttype: &str,
        gene: &str,
    ) -> Transcript {
        let tx_start = exons.iter().map(|(s, _)| *s).min().unwrap_or(0);
        let tx_end = exons.iter().map(|(_, e)| *e).max().unwrap_or(0);
        let exons = exons
            .iter()
            .map(|(s, e)| Interval::new(Coord::new(*s), Coord::new(*e)).unwrap())
            .collect::<Vec<_>>();

        Transcript::new(
            "chr1".to_owned(),
            strand,
            Coord::new(tx_start),
            Coord::new(tx_end),
            name.to_owned(),
            exons,
            Bed12Attrs {
                score: 0,
                thick_start: Coord::new(tx_start),
                thick_end: Coord::new(tx_end),
                item_rgb: "0".to_owned(),
                extra_fields: vec![
                    "none".to_owned(),
                    "none".to_owned(),
                    "none".to_owned(),
                    "-1,".to_owned(),
                    ttype.to_owned(),
                    gene.to_owned(),
                    "none".to_owned(),
                    "none".to_owned(),
                ],
            },
        )
        .unwrap()
    }

    fn figure2_class(
        strand: Strand,
        query_exons: &[(u32, u32)],
        reference_exons: &[(u32, u32)],
    ) -> Option<String> {
        let query = make_tx_strand("query", strand, query_exons, "nanopore_read", "GENE1");
        let reference = make_tx_strand(
            "reference",
            strand,
            reference_exons,
            "isoform_anno",
            "GENE1",
        );
        describe(
            &[query],
            &[reference],
            DescOpts {
                offset_bp: 0,
                ..DescOpts::default()
            },
        )
        .class12_rows
        .into_iter()
        .find(|row| row.isoform_id == "query")
        .map(|row| row.class)
    }

    #[test]
    fn description_never_matches_a_reused_gene_id_across_chromosomes() {
        let local_reference = make_tx(
            "local_ref",
            &[(100, 110), (130, 140)],
            "isoform_anno",
            "SHARED_GENE",
        );
        let mut cross_chrom_reference = make_tx(
            "cross_chrom_exact",
            &[(100, 110), (120, 140)],
            "isoform_anno",
            "SHARED_GENE",
        );
        cross_chrom_reference.chrom = "chr2".to_owned();
        let query = make_tx(
            "query",
            &[(100, 110), (120, 140)],
            "nanopore_read",
            "SHARED_GENE",
        );

        let result = describe(
            &[query],
            &[cross_chrom_reference, local_reference],
            DescOpts {
                offset_bp: 0,
                ..DescOpts::default()
            },
        );
        assert_eq!(result.desc_rows[0].ref_id, "local_ref");
        assert_eq!(result.class4_rows[0].class, "new_junction");
    }

    #[test]
    fn known_strand_query_never_matches_opposite_strand_reference() {
        let wrong_strand_exact = make_tx_strand(
            "minus_exact",
            Strand::Minus,
            &[(100, 200)],
            "isoform_anno",
            "SHARED_GENE",
        );
        let right_strand_distant = make_tx_strand(
            "plus_local",
            Strand::Plus,
            &[(300, 400)],
            "isoform_anno",
            "SHARED_GENE",
        );
        let query = make_tx_strand(
            "plus_query",
            Strand::Plus,
            &[(100, 200)],
            "nanopore_read",
            "SHARED_GENE",
        );

        let result = describe(
            &[query],
            &[wrong_strand_exact, right_strand_distant],
            DescOpts {
                offset_bp: 0,
                ..DescOpts::default()
            },
        );
        assert_eq!(result.desc_rows[0].ref_id, "plus_local");
        assert_eq!(result.class4_rows[0].class, "new_combination");
    }

    #[test]
    fn class4_detects_new_junction() {
        let refs = vec![make_tx(
            "ref",
            &[(100, 110), (120, 130), (140, 150)],
            "isoform_anno",
            "GENE1",
        )];
        let novel = make_tx(
            "novel",
            &[(100, 110), (115, 130), (140, 150)],
            "nanopore_read",
            "GENE1",
        );

        let class = class4(&novel, &refs, 0);
        assert_eq!(class, "new_junction");
    }

    #[test]
    fn class4_names_the_nearest_matching_reference_in_any_reference_order() {
        // Two annotated isoforms with one splice chain and two 3' ends.
        let short = make_tx("G.a", &[(1000, 1100), (1300, 1500)], "isoform_anno", "G");
        let long = make_tx("G.c", &[(1000, 1100), (1300, 1700)], "isoform_anno", "G");
        let read = make_tx("read", &[(1010, 1100), (1300, 1690)], "nanopore_read", "G");
        for refs in [[short.clone(), long.clone()], [long.clone(), short.clone()]] {
            // Each annotated isoform is its own nearest reference.
            assert_eq!(class4(&short, &refs, 0), "all_matched>=_G.a");
            assert_eq!(class4(&long, &refs, 0), "all_matched>=_G.c");
            assert_eq!(class4(&read, &refs, 0), "all_matched_<_G.c");
            assert_eq!(find_nearest_ref(&read, &refs, 0).name, "G.c");
        }
    }

    #[test]
    fn fuzzy_boundary_matching_is_one_to_one() {
        // Every boundary has a nearby counterpart, but no one-to-one alignment
        // can cover all three: the first two query boundaries both depend on
        // reference boundary 100, while query boundary 111 is the only match
        // for both remaining reference boundaries.
        let query = [99, 101, 111];
        let reference = [100, 110, 112];

        assert!(!junctions_equal(&query, &reference, 2));
        let (missed, extra) = compare_ei_by_boundary(&query, &reference, 2);
        assert_eq!(missed.len(), 1);
        assert_eq!(extra.len(), 1);
    }

    #[test]
    fn fuzzy_boundary_matching_preserves_minus_strand_order() {
        let reference = make_tx_strand(
            "ref_minus",
            Strand::Minus,
            &[(100, 110), (120, 130), (140, 150)],
            "isoform_anno",
            "GENE1",
        );
        let query = make_tx_strand(
            "query_minus",
            Strand::Minus,
            &[(100, 111), (121, 131), (141, 150)],
            "nanopore_read",
            "GENE1",
        );

        assert!(!has_new_junction(
            &query,
            std::slice::from_ref(&reference),
            1
        ));
        assert!(class4(&query, &[reference], 1).starts_with("all_matched"));
    }

    #[test]
    fn flow_desc_mentions_5prime_miss_for_truncation() {
        let refs = vec![make_tx(
            "ref",
            &[(100, 110), (120, 130), (140, 150)],
            "isoform_anno",
            "GENE1",
        )];
        let trunc = make_tx("trunc", &[(120, 130), (140, 150)], "nanopore_read", "GENE1");

        let row = flow_desc(
            &trunc,
            &refs,
            DescOpts {
                offset_bp: 0,
                end_shift_bp: 0,
                ..DescOpts::default()
            },
        );
        assert!(row.miss.contains("5 primer miss"));
    }

    #[test]
    fn flow_desc_adds_end_shift_tags_on_plus_strand_when_enabled() {
        let refs = vec![make_tx(
            "ref",
            &[(100, 110), (120, 130), (140, 150)],
            "isoform_anno",
            "GENE1",
        )];
        let longer = make_tx(
            "longer",
            &[(90, 110), (120, 130), (140, 160)],
            "nanopore_read",
            "GENE1",
        );

        let row = flow_desc(
            &longer,
            &refs,
            DescOpts {
                offset_bp: 0,
                end_shift_bp: 5,
                ..DescOpts::default()
            },
        );
        assert!(row.extra.contains("5 end extension"));
        assert!(row.extra.contains("3 end extension"));
    }

    #[test]
    fn flow_desc_adds_end_shift_tags_on_minus_strand_when_enabled() {
        let refs = vec![make_tx_strand(
            "ref",
            Strand::Minus,
            &[(100, 110), (120, 130), (140, 150)],
            "isoform_anno",
            "GENE1",
        )];
        let longer = make_tx_strand(
            "longer",
            Strand::Minus,
            &[(90, 110), (120, 130), (140, 160)],
            "nanopore_read",
            "GENE1",
        );

        let row = flow_desc(
            &longer,
            &refs,
            DescOpts {
                offset_bp: 0,
                end_shift_bp: 5,
                ..DescOpts::default()
            },
        );
        assert!(row.extra.contains("5 end extension"));
        assert!(row.extra.contains("3 end extension"));
    }

    #[test]
    fn end_shift_is_disabled_when_threshold_is_zero() {
        let refs = vec![make_tx(
            "ref",
            &[(100, 110), (120, 130), (140, 150)],
            "isoform_anno",
            "GENE1",
        )];
        let longer = make_tx(
            "longer",
            &[(90, 110), (120, 130), (140, 160)],
            "nanopore_read",
            "GENE1",
        );

        let row = flow_desc(
            &longer,
            &refs,
            DescOpts {
                offset_bp: 0,
                end_shift_bp: 0,
                ..DescOpts::default()
            },
        );
        assert!(!row.extra.contains("end extension"));
        assert!(!row.miss.contains("end truncation"));
    }

    #[test]
    fn class12_matches_figure2_terminal_exon_events_on_both_strands() {
        let reference = [(100, 140), (200, 240), (300, 340), (400, 440)];

        let cases = [
            (
                Strand::Plus,
                vec![(200, 240), (300, 340), (400, 440)],
                "5'missing",
            ),
            (
                Strand::Plus,
                vec![(100, 140), (200, 240), (300, 340)],
                "3'missing",
            ),
            (
                Strand::Plus,
                vec![(20, 60), (100, 140), (200, 240), (300, 340), (400, 440)],
                "5'extra",
            ),
            (
                Strand::Plus,
                vec![(100, 140), (200, 240), (300, 340), (400, 440), (480, 520)],
                "3'extra",
            ),
            (
                Strand::Minus,
                vec![(100, 140), (200, 240), (300, 340)],
                "5'missing",
            ),
            (
                Strand::Minus,
                vec![(200, 240), (300, 340), (400, 440)],
                "3'missing",
            ),
            (
                Strand::Minus,
                vec![(100, 140), (200, 240), (300, 340), (400, 440), (480, 520)],
                "5'extra",
            ),
            (
                Strand::Minus,
                vec![(20, 60), (100, 140), (200, 240), (300, 340), (400, 440)],
                "3'extra",
            ),
        ];

        for (strand, query, expected) in cases {
            assert_eq!(
                figure2_class(strand, &query, &reference).as_deref(),
                Some(expected),
                "strand={strand:?}, query={query:?}"
            );
        }
    }

    #[test]
    fn class12_matches_figure2_internal_events_on_both_strands() {
        let reference = [(100, 140), (200, 240), (300, 340), (400, 440)];
        let reference_without_b = [(100, 140), (300, 340), (400, 440)];

        for strand in [Strand::Plus, Strand::Minus] {
            assert_eq!(
                figure2_class(strand, &[(100, 140), (300, 340), (400, 440)], &reference,)
                    .as_deref(),
                Some("inner_miss_exon")
            );
            assert_eq!(
                figure2_class(strand, &reference, &reference_without_b).as_deref(),
                Some("inner_extra_exon")
            );
            assert_eq!(
                figure2_class(strand, &[(100, 140), (200, 340), (400, 440)], &reference,)
                    .as_deref(),
                Some("intron_retention")
            );

            // Figure 2K also applies to the first and last intron.  These
            // cases used to be mistaken for terminal missing exons.
            assert_eq!(
                figure2_class(strand, &[(100, 240), (300, 340), (400, 440)], &reference,)
                    .as_deref(),
                Some("intron_retention")
            );
            assert_eq!(
                figure2_class(strand, &[(100, 140), (200, 240), (300, 440)], &reference,)
                    .as_deref(),
                Some("intron_retention")
            );

            // Figure 2L is a boundary replacement, not a whole-exon event.
            assert_eq!(
                figure2_class(
                    strand,
                    &[(100, 140), (210, 240), (300, 340), (400, 440)],
                    &reference,
                )
                .as_deref(),
                Some("new_junction")
            );
            assert_eq!(
                figure2_class(
                    strand,
                    &[(100, 140), (200, 250), (300, 340), (400, 440)],
                    &reference,
                )
                .as_deref(),
                Some("new_junction")
            );
        }
    }

    #[test]
    fn figure2_utr_classes_require_five_percent_summed_exon_difference() {
        let reference = [(100, 140), (200, 240), (300, 340), (400, 440)];

        for strand in [Strand::Plus, Strand::Minus] {
            // Reference summed exon length is 160 bp, so 8 bp is exactly 5%.
            assert_eq!(
                figure2_class(
                    strand,
                    &[(92, 140), (200, 240), (300, 340), (400, 440)],
                    &reference,
                )
                .as_deref(),
                Some("full_matched>=")
            );
            assert_eq!(
                figure2_class(
                    strand,
                    &[(108, 140), (200, 240), (300, 340), (400, 440)],
                    &reference,
                )
                .as_deref(),
                Some("full_matched<")
            );

            assert_eq!(
                figure2_class(
                    strand,
                    &[(93, 140), (200, 240), (300, 340), (400, 440)],
                    &reference,
                ),
                None
            );
            assert_eq!(figure2_class(strand, &reference, &reference), None);
        }
    }

    #[test]
    fn optional_end_shift_tags_do_not_change_figure2_class12() {
        let reference = make_tx(
            "reference",
            &[(100, 140), (200, 240), (300, 340), (400, 440)],
            "isoform_anno",
            "GENE1",
        );
        let query = make_tx(
            "query",
            &[(92, 140), (200, 240), (300, 340), (400, 440)],
            "nanopore_read",
            "GENE1",
        );

        let result = describe(
            &[query],
            &[reference],
            DescOpts {
                offset_bp: 0,
                end_shift_bp: 5,
                ..DescOpts::default()
            },
        );

        assert!(result.desc_rows[0].extra.contains("5 end extension"));
        assert_eq!(result.class12_rows[0].class, "full_matched>=");
    }

    #[test]
    fn class12_later_matching_terminal_rule_overwrites_earlier_rule() {
        let reference = [(100, 140), (200, 240), (300, 340), (400, 440)];
        let missing_both_ends = [(200, 240), (300, 340)];

        assert_eq!(
            figure2_class(Strand::Plus, &missing_both_ends, &reference).as_deref(),
            Some("3'missing")
        );
    }

    #[test]
    fn find_nearest_ref_breaks_metric_ties_by_end_delta_then_name() {
        let tx = make_tx(
            "tx",
            &[(90, 110), (120, 130), (140, 150)],
            "nanopore_read",
            "GENE1",
        );
        let ref_far = make_tx(
            "ref_far",
            &[(50, 110), (120, 130), (140, 150)],
            "isoform_anno",
            "GENE1",
        );
        let ref_near = make_tx(
            "ref_near",
            &[(100, 110), (120, 130), (140, 150)],
            "isoform_anno",
            "GENE1",
        );

        let refs = vec![ref_far.clone(), ref_near.clone()];
        let chosen = find_nearest_ref(&tx, &refs, 0);
        assert_eq!(chosen.name, "ref_near");

        let refs = vec![ref_near, ref_far];
        let chosen_name = find_nearest_ref(&tx, &refs, 0);
        assert_eq!(chosen_name.name, "ref_near");
    }

    #[test]
    fn find_nearest_ref_end_distance_covers_the_full_u32_coordinate_domain() {
        let tx = make_tx(
            "tx",
            &[(4_294_967_000, 4_294_967_100)],
            "nanopore_read",
            "GENE1",
        );
        let ref_far = make_tx("ref_far", &[(100, 200)], "isoform_anno", "GENE1");
        let ref_near = make_tx(
            "ref_near",
            &[(4_294_966_900, 4_294_967_000)],
            "isoform_anno",
            "GENE1",
        );

        let refs = [ref_far, ref_near];
        let chosen = find_nearest_ref(&tx, &refs, 0);
        assert_eq!(chosen.name, "ref_near");
    }

    #[test]
    fn describe_marks_fusion_when_isoform_overlaps_multiple_genes() {
        let refs = vec![
            make_tx("ref1", &[(100, 200)], "isoform_anno", "GENE1"),
            make_tx("ref2", &[(210, 310)], "isoform_anno", "GENE2"),
        ];
        let iso = make_tx("read1", &[(150, 260)], "nanopore_read", "none");

        let res = describe(&[iso], &refs, DescOpts::default());
        assert_eq!(res.fusion_rows.len(), 1);
        assert_eq!(res.fusion_rows[0].isoform_id, "read1");
        assert_eq!(res.fusion_rows[0].genes, vec!["GENE1", "GENE2"]);

        assert_eq!(res.class12_rows.len(), 1);
        assert_eq!(res.class12_rows[0].isoform_id, "read1");
        assert_eq!(res.class12_rows[0].class, "fusion_gene");
    }

    #[test]
    fn figure2_fusion_is_not_reclassified_as_a_utr_event() {
        let refs = vec![
            make_tx("ref1", &[(100, 200)], "isoform_anno", "GENE1"),
            make_tx("ref2", &[(210, 310)], "isoform_anno", "GENE2"),
        ];
        let iso = make_tx("read1", &[(100, 310)], "nanopore_read", "GENE1||GENE2");

        let result = describe(&[iso], &refs, DescOpts::default());
        assert_eq!(result.fusion_rows[0].isoform_id, "read1");
        assert_eq!(result.class12_rows[0].class, "fusion_gene");
    }

    #[test]
    fn annotated_reference_overwrites_other_class12_evidence() {
        let reference = make_tx(
            "reference",
            &[(100, 140), (200, 240), (300, 340)],
            "isoform_anno",
            "GENE1",
        );
        let annotated_with_new_site = make_tx(
            "annotated",
            &[(100, 140), (210, 240), (300, 340)],
            "isoform_anno",
            "GENE1",
        );

        let result = describe(
            &[annotated_with_new_site],
            &[reference],
            DescOpts {
                offset_bp: 0,
                ..DescOpts::default()
            },
        );
        assert_eq!(result.class12_rows[0].class, "reference");
    }

    #[test]
    fn describe_does_not_mark_fusion_without_overlap_even_if_gene_field_is_multi() {
        let refs = vec![
            make_tx("ref1", &[(100, 200)], "isoform_anno", "GENE1"),
            make_tx("ref2", &[(210, 310)], "isoform_anno", "GENE2"),
        ];
        let iso = make_tx("read1", &[(120, 180)], "nanopore_read", "GENE1||GENE2");

        let res = describe(&[iso], &refs, DescOpts::default());
        assert!(res.fusion_rows.is_empty());
        assert!(res
            .class12_rows
            .iter()
            .all(|row| row.class != "fusion_gene"));
    }

    fn class_of<'a>(result: &'a DescResult, isoform_id: &str) -> Option<&'a str> {
        result
            .class12_rows
            .iter()
            .find(|row| row.isoform_id == isoform_id)
            .map(|row| row.class.as_str())
    }

    fn class4_of<'a>(result: &'a DescResult, isoform_id: &str) -> Vec<&'a str> {
        result
            .class4_rows
            .iter()
            .filter(|row| row.isoform_id == isoform_id)
            .map(|row| row.class.as_str())
            .collect()
    }

    fn desc_of<'a>(result: &'a DescResult, isoform_id: &str) -> Vec<&'a DescRow> {
        result
            .desc_rows
            .iter()
            .filter(|row| row.isoform_id == isoform_id)
            .collect()
    }

    #[test]
    fn an_isoform_of_a_gene_without_a_reference_is_a_novel_gene_isoform() {
        let refs = [make_tx(
            "ref",
            &[(100, 200), (300, 400)],
            "isoform_anno",
            "KNOWN",
        )];
        let isoforms = [
            refs[0].clone(),
            make_tx(
                "spliced",
                &[(1000, 1100), (1200, 1300)],
                "nanopore_read",
                "NOVEL_1",
            ),
            make_tx("unspliced", &[(2000, 2300)], "nanopore_read", "NOVEL_2"),
            make_tx("known", &[(100, 200), (300, 380)], "nanopore_read", "KNOWN"),
            // One of its genes has a reference, so it is compared with that one.
            make_tx(
                "two_genes",
                &[(100, 200), (300, 390)],
                "nanopore_read",
                "KNOWN||NOVEL_1",
            ),
            make_tx("no_gene", &[(5000, 5100)], "nanopore_read", "none"),
        ];
        let result = describe(&isoforms, &refs, DescOpts::default());

        for (isoform_id, gene) in [("spliced", "NOVEL_1"), ("unspliced", "NOVEL_2")] {
            assert_eq!(class_of(&result, isoform_id), Some("novel_gene"));
            assert_eq!(class4_of(&result, isoform_id), ["no_reference"]);
            let rows = desc_of(&result, isoform_id);
            assert_eq!(rows.len(), 1, "{isoform_id}");
            assert_eq!(rows[0].ref_id, "none");
            assert_eq!(rows[0].gene, gene);
            assert_eq!(rows[0].miss, "No reference.");
            assert_eq!(rows[0].extra, "No reference.");
            assert_eq!(result.unclassified_reason(isoform_id), None);
        }

        // Isoforms of an annotated gene are described as before.
        assert_eq!(desc_of(&result, "known")[0].ref_id, "ref");
        assert_eq!(desc_of(&result, "two_genes").len(), 1);
        assert_eq!(desc_of(&result, "two_genes")[0].ref_id, "ref");
        assert_ne!(class_of(&result, "two_genes"), Some("novel_gene"));
        assert_eq!(class_of(&result, "ref"), Some("reference"));

        // Without a gene there is nothing to say, as before.
        assert!(desc_of(&result, "no_gene").is_empty());
        assert!(class4_of(&result, "no_gene").is_empty());
        assert_eq!(class_of(&result, "no_gene"), None);
        assert_eq!(
            result.unclassified_reason("no_gene"),
            Some(UnclassifiedReason::NoReferenceAtLocus)
        );
    }

    #[test]
    fn an_annotated_record_of_an_unreferenced_gene_stays_a_reference() {
        let refs = [make_tx("ref", &[(100, 200)], "isoform_anno", "KNOWN")];
        let isoforms = [make_tx(
            "other_annotation",
            &[(1000, 1100), (1200, 1300)],
            "isoform_anno",
            "ELSEWHERE",
        )];
        let result = describe(&isoforms, &refs, DescOpts::default());
        assert_eq!(class_of(&result, "other_annotation"), Some("reference"));
        assert!(class4_of(&result, "other_annotation").is_empty());
        assert!(desc_of(&result, "other_annotation").is_empty());
    }

    #[test]
    fn a_fusion_outranks_novel_gene() {
        let refs = [
            make_tx("ref1", &[(100, 400)], "isoform_anno", "GENE1"),
            make_tx("ref2", &[(500, 800)], "isoform_anno", "GENE2"),
        ];
        // Its own gene has no reference, but it covers both annotated genes.
        let isoforms = [make_tx(
            "spanning",
            &[(100, 400), (500, 800)],
            "nanopore_read",
            "NOVEL_1",
        )];
        let result = describe(&isoforms, &refs, DescOpts::default());
        assert_eq!(result.fusion_rows.len(), 1);
        assert_eq!(class_of(&result, "spanning"), Some("fusion_gene"));
        assert_eq!(class4_of(&result, "spanning"), ["no_reference"]);
    }

    /// The reference of the near-site tests, and the same transcript with one splice
    /// boundary moved by `shift` bases: the acceptor of the second exon or its donor.
    fn near_site_pair(strand: Strand, shift: u32, donor: bool) -> (Transcript, Transcript) {
        let reference = make_tx_strand(
            "ref",
            strand,
            &[(100, 200), (300, 400), (500, 600)],
            "isoform_anno",
            "GENE1",
        );
        let exons = if donor {
            [(100, 200), (300, 400 - shift), (500, 600)]
        } else {
            [(100, 200), (300 + shift, 400), (500, 600)]
        };
        let query = make_tx_strand("query", strand, &exons, "nanopore_read", "GENE1");
        (reference, query)
    }

    #[test]
    fn with_settled_junctions_a_nearby_site_is_an_alternative_splice_site() {
        for strand in [Strand::Plus, Strand::Minus] {
            for donor in [false, true] {
                let (reference, query) = near_site_pair(strand, 6, donor);
                let context = format!("{strand:?} donor={donor}");

                // The fuzzy comparison alone calls it spliced like the reference, and
                // six bases are under 5% of the exon length, so it has no class.
                let fuzzy = describe(
                    std::slice::from_ref(&query),
                    std::slice::from_ref(&reference),
                    DescOpts::default(),
                );
                assert_eq!(
                    class4_of(&fuzzy, "query"),
                    ["all_matched>=_ref"],
                    "{context}"
                );
                assert_eq!(class_of(&fuzzy, "query"), None, "{context}");
                assert_eq!(desc_of(&fuzzy, "query")[0].miss, "No miss exon.");
                assert_eq!(
                    fuzzy.unclassified_reason("query"),
                    Some(UnclassifiedReason::MatchedWithinUtrThreshold)
                );

                let settled = describe(
                    std::slice::from_ref(&query),
                    std::slice::from_ref(&reference),
                    DescOpts::for_settled_junctions(),
                );
                assert_eq!(class4_of(&settled, "query"), ["new_junction"], "{context}");
                assert_eq!(
                    class_of(&settled, "query"),
                    Some("new_junction"),
                    "{context}"
                );
                let rows = desc_of(&settled, "query");
                assert_eq!(rows.len(), 1, "{context}");
                assert_eq!(rows[0].ref_id, "ref", "{context}");
                assert_ne!(rows[0].miss, "No miss exon.", "{context}");
                assert_ne!(rows[0].extra, "No extra exon.", "{context}");
            }
        }
    }

    #[test]
    fn settled_junctions_leave_other_isoforms_as_they_were() {
        let reference = make_tx(
            "ref",
            &[(100, 200), (300, 400), (500, 600), (700, 800)],
            "isoform_anno",
            "GENE1",
        );
        let isoforms = [
            // The reference's splice chain exactly, with a shorter end.
            make_tx(
                "same_chain",
                &[(100, 200), (300, 400), (500, 600), (700, 790)],
                "nanopore_read",
                "GENE1",
            ),
            // A nearby site in an isoform that also lacks the first exon.
            make_tx(
                "truncated_near_site",
                &[(306, 400), (500, 600), (700, 800)],
                "nanopore_read",
                "GENE1",
            ),
            // A site farther away than the offset.
            make_tx(
                "far_site",
                &[(100, 200), (320, 400), (500, 600), (700, 800)],
                "nanopore_read",
                "GENE1",
            ),
            make_tx(
                "skips_exon",
                &[(100, 200), (500, 600), (700, 800)],
                "nanopore_read",
                "GENE1",
            ),
        ];
        let references = [reference];
        let fuzzy = describe(&isoforms, &references, DescOpts::default());
        let settled = describe(&isoforms, &references, DescOpts::for_settled_junctions());
        assert_eq!(fuzzy.desc_rows, settled.desc_rows);
        assert_eq!(fuzzy.class4_rows, settled.class4_rows);
        assert_eq!(fuzzy.class12_rows, settled.class12_rows);
    }

    #[test]
    fn with_settled_junctions_the_reference_with_the_exact_splice_chain_is_the_match() {
        // Two annotated transcripts differ by six bases at one acceptor. The query has
        // the splice chain of `second` and ends nearer to those of `first`.
        let first = make_tx(
            "first",
            &[(100, 200), (300, 400), (500, 600)],
            "isoform_anno",
            "GENE1",
        );
        let second = make_tx(
            "second",
            &[(80, 200), (306, 400), (500, 640)],
            "isoform_anno",
            "GENE1",
        );
        let query = make_tx(
            "query",
            &[(100, 200), (306, 400), (500, 600)],
            "nanopore_read",
            "GENE1",
        );
        let references = [first, second];

        let fuzzy = describe(
            std::slice::from_ref(&query),
            &references,
            DescOpts::default(),
        );
        assert_eq!(desc_of(&fuzzy, "query")[0].ref_id, "first");

        let settled = describe(
            std::slice::from_ref(&query),
            &references,
            DescOpts::for_settled_junctions(),
        );
        assert_eq!(desc_of(&settled, "query")[0].ref_id, "second");
        assert_eq!(class4_of(&settled, "query"), ["all_matched_<_second"]);
        assert_eq!(desc_of(&settled, "query")[0].miss, "No miss exon.");
        // Its length differs from `second`'s by 60 of 360 bases: a missing UTR.
        assert_eq!(class_of(&settled, "query"), Some("full_matched<"));
    }

    #[test]
    fn bulk_unclassified_reasons_preserve_input_order_and_match_priority() {
        let result = DescResult {
            class4_rows: [
                ("a", "all_matched"),
                ("b", "new_junction"),
                ("a", "other"),
                ("c", "other"),
                ("c", "all_matched_<_ref"),
            ]
            .into_iter()
            .map(|(id, class)| Class4Row {
                isoform_id: id.into(),
                class: class.into(),
            })
            .collect(),
            class12_rows: vec![Class12Row {
                isoform_id: "b".into(),
                class: "new_junction".into(),
            }],
            ..Default::default()
        };
        let ids = ["c", "b", "unknown", "a", "c"];
        let expected: Vec<_> = ids
            .iter()
            .filter_map(|&id| result.unclassified_reason(id).map(|reason| (id, reason)))
            .collect();
        assert_eq!(result.unclassified(ids), expected);
    }

    #[test]
    fn unclassified_isoforms_are_listed_with_the_reason() {
        let refs = [make_tx(
            "ref",
            &[(100, 200), (300, 400), (500, 600)],
            "isoform_anno",
            "GENE1",
        )];
        let isoforms = [
            refs[0].clone(),
            // Three bases shorter: the reference's splice chain, under 5% of 300 bases.
            make_tx(
                "nearly_ref",
                &[(100, 200), (300, 400), (500, 597)],
                "nanopore_read",
                "GENE1",
            ),
            make_tx(
                "skips_exon",
                &[(100, 200), (500, 600)],
                "nanopore_read",
                "GENE1",
            ),
            make_tx("no_gene", &[(100, 200)], "nanopore_read", "none"),
        ];
        let result = describe(&isoforms, &refs, DescOpts::default());
        let ids = isoforms.iter().map(|tx| tx.name.as_str());
        assert_eq!(
            result.unclassified(ids),
            [
                ("nearly_ref", UnclassifiedReason::MatchedWithinUtrThreshold),
                ("no_gene", UnclassifiedReason::NoReferenceAtLocus),
            ]
        );
        assert_eq!(
            UnclassifiedReason::MatchedWithinUtrThreshold.as_str(),
            "matched_splice_chain_within_5_percent"
        );
        assert_eq!(result.unclassified_reason("skips_exon"), None);
    }

    /// Every exon written as two blocks that meet in its middle.
    fn cut_in_two(exons: &[(u32, u32)]) -> Vec<(u32, u32)> {
        exons
            .iter()
            .flat_map(|&(start, end)| {
                let middle = start + (end - start) / 2;
                [(start, middle), (middle, end)]
            })
            .collect()
    }

    /// One reference of three exons, itself as a catalog record, and five isoforms
    /// made from reads. `cut_isoforms` and `cut_references` say whose exons are each
    /// written as two blocks that abut.
    fn describe_three_exon_gene(
        strand: Strand,
        opts: DescOpts,
        cut_isoforms: bool,
        cut_references: bool,
    ) -> DescResult {
        let written = |exons: &[(u32, u32)], cut: bool| {
            if cut {
                cut_in_two(exons)
            } else {
                exons.to_vec()
            }
        };
        let annotated = [(1000, 1200), (1400, 1600), (1800, 2200)];
        let reference = make_tx_strand(
            "R1",
            strand,
            &written(&annotated, cut_references),
            "isoform_anno",
            "G",
        );
        let mut isoforms = vec![make_tx_strand(
            "R1",
            strand,
            &written(&annotated, cut_isoforms),
            "isoform_anno",
            "G",
        )];
        for (name, exons) in [
            ("same", &annotated[..]),
            ("moved_site", &[(1000, 1200), (1400, 1600), (1850, 2200)]),
            ("retained", &[(1000, 1200), (1400, 2200)]),
            ("skipped", &[(1000, 1200), (1800, 2200)]),
            ("shorter", &[(1450, 1600), (1800, 2200)]),
        ] {
            isoforms.push(make_tx_strand(
                name,
                strand,
                &written(exons, cut_isoforms),
                "nanopore_read",
                "G",
            ));
        }
        describe(&isoforms, &[reference], opts)
    }

    #[test]
    fn bed12_reference_supplies_the_gene_for_its_splice_variant() {
        let mut known = make_tx("KNOWN", &[(100, 200), (300, 400)], "isoform_anno", "KNOWN");
        known.extra_fields.clear();
        let alt = make_tx("alt", &[(100, 180), (300, 400)], "nanopore_read", "KNOWN");
        let result = describe(
            &[known.clone(), alt],
            &[known],
            DescOpts::for_settled_junctions(),
        );
        assert_eq!(class_of(&result, "KNOWN"), Some("reference"));
        assert_eq!(class_of(&result, "alt"), Some("new_junction"));
        assert!(result
            .desc_rows
            .iter()
            .all(|row| row.gene == "KNOWN" && row.ref_id == "KNOWN"));
    }

    #[test]
    fn blocks_that_abut_are_described_as_one_exon() {
        for strand in [Strand::Plus, Strand::Minus] {
            for opts in [DescOpts::default(), DescOpts::for_settled_junctions()] {
                // Written with one block for each exon, the records are a reference, an
                // isoform spliced like it, and one Figure 2 event each.
                let plain = describe_three_exon_gene(strand, opts, false, false);
                assert_eq!(class4_of(&plain, "R1"), ["all_matched>=_R1"]);
                assert_eq!(class4_of(&plain, "same"), ["all_matched>=_R1"]);
                let truncated = if strand == Strand::Plus {
                    "5'missing"
                } else {
                    "3'missing"
                };
                for (isoform_id, class) in [
                    ("R1", Some("reference")),
                    ("same", None),
                    ("moved_site", Some("new_junction")),
                    ("retained", Some("intron_retention")),
                    ("skipped", Some("inner_miss_exon")),
                    ("shorter", Some(truncated)),
                ] {
                    assert_eq!(
                        class_of(&plain, isoform_id),
                        class,
                        "{isoform_id}, {strand:?}"
                    );
                }

                // Written with every exon as two blocks that abut, they are described
                // the same. The meeting point used to be taken for a splice boundary:
                // an annotated isoform was `new_junction` against itself, and an exon
                // across a meeting point retained an intron of no length.
                for (cut_isoforms, cut_references) in [(true, false), (false, true), (true, true)] {
                    let cut = describe_three_exon_gene(strand, opts, cut_isoforms, cut_references);
                    let context = format!(
                        "{strand:?}, settled junctions {}, isoforms cut {cut_isoforms}, \
                         references cut {cut_references}",
                        opts.junctions_settled
                    );
                    assert_eq!(cut.desc_rows, plain.desc_rows, "{context}");
                    assert_eq!(cut.class4_rows, plain.class4_rows, "{context}");
                    assert_eq!(cut.class12_rows, plain.class12_rows, "{context}");
                    assert_eq!(cut.fusion_rows, plain.fusion_rows, "{context}");
                }
            }
        }
    }

    #[test]
    fn rejects_invalid_fusion_fractions_at_library_boundary() {
        let opts = DescOpts {
            fusion_fraction_read: f64::INFINITY,
            ..DescOpts::default()
        };
        assert!(try_describe(&[], &[], opts).is_err());

        let opts = DescOpts {
            fusion_fraction_ref: -0.1,
            ..DescOpts::default()
        };
        assert!(try_describe(&[], &[], opts).is_err());
    }
}

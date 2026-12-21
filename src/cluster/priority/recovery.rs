//! Optional nominations from complete, uncorrected molecules. These are
//! additional hypotheses only. They do not assign reads or quantify a model.
use std::collections::{HashMap, HashSet};
use std::path::Path;

use anyhow::{ensure, Context};
use sha2::{Digest, Sha256};

use crate::io::bam::{scan_bam, BamToBiggOptions, InvalidRecordPolicy};
use crate::io::bed;
use crate::model::{Bed12Attrs, Coord, Interval, JunctionSignature, Transcript};

use super::Features;

/// Pick an observed end pair nearest to the componentwise medians. Choosing
/// one molecule avoids synthesizing an unobserved combination of ends.
fn representative(pairs: &[(Coord, Coord)]) -> (Coord, Coord) {
    let mid = (pairs.len() - 1) / 2;
    let mut left: Vec<_> = pairs.iter().map(|p| p.0.get()).collect();
    let mut right: Vec<_> = pairs.iter().map(|p| p.1.get()).collect();
    let x = *left.select_nth_unstable(mid).1;
    let y = *right.select_nth_unstable(mid).1;
    *pairs
        .iter()
        .min_by_key(|&&(a, b)| {
            (
                u64::from(a.get().abs_diff(x)) + u64::from(b.get().abs_diff(y)),
                a,
                b,
            )
        })
        .expect("two or more matching reads")
}

fn model(key: JunctionSignature, start: Coord, end: Coord) -> anyhow::Result<Transcript> {
    let mut h = Sha256::new();
    h.update(key.chrom.as_bytes());
    h.update([0, key.strand.as_char() as u8]);
    let mut exons = Vec::with_capacity(key.introns.len() + 1);
    let mut left = start;
    for iv in key.introns {
        h.update(iv.start.get().to_be_bytes());
        h.update(iv.end.get().to_be_bytes());
        exons.push(Interval::new(left, iv.start)?);
        left = iv.end;
    }
    exons.push(Interval::new(left, end)?);
    let name = format!("TC_recovery_{:x}", h.finalize());
    let attrs = Bed12Attrs {
        score: 0,
        thick_start: start,
        thick_end: start,
        item_rgb: "0".into(),
        extra_fields: Vec::new(),
    };
    Ok(Transcript::new(
        key.chrom, key.strand, start, end, name, exons, attrs,
    )?)
}

pub(super) fn nominate(
    models: &mut Vec<Transcript>,
    guide: &Path,
    bam: &Path,
) -> anyhow::Result<HashSet<JunctionSignature>> {
    // Exclude all original models, including zero-count variants.
    let mut known: HashSet<_> = models.iter().map(Transcript::junction_signature).collect();
    for record in bed::read_bed12(guide)? {
        let tx = record?;
        if tx.exons.len() > 1 && tx.metadata().transcript_type() != Some("region_mark") {
            known.insert(tx.junction_signature());
        }
    }
    let mut observed: HashMap<JunctionSignature, Vec<(Coord, Coord)>> = HashMap::new();
    let opts = BamToBiggOptions {
        min_mapq: 30,
        invalid_record_policy: InvalidRecordPolicy::Fail,
        ..Default::default()
    };
    scan_bam(bam, &opts, |tx, r| {
        if tx.exons.len() < 2
            || r.flags().is_duplicate()
            || r.flags().is_qc_fail()
            || r.mapping_quality().is_none()
        {
            return Ok(());
        }
        let k = tx.junction_signature();
        if !known.contains(&k) && k.introns.iter().all(|iv| iv.start < iv.end) {
            observed
                .entry(k)
                .or_default()
                .push((tx.tx_start, tx.tx_end));
        }
        Ok(())
    })
    .with_context(|| format!("collect additional candidate chains in {bam:?}"))?;
    drop(known);
    let mut added = HashSet::new();
    for (k, ends) in observed {
        if ends.len() < 2 {
            continue;
        }
        let (a, b) = representative(&ends);
        ensure!(added.insert(k.clone()), "duplicate recovery candidate");
        models.push(model(k, a, b)?);
    }
    Ok(added)
}

/// These tests apply only to provisional raw nominations. No native rows
/// are dropped. Independent exact flanks are counted per novel junction.
pub(super) fn eligible(f: &Features) -> bool {
    f.exact >= 2.0
        && f.end25 >= 2.0
        && f.both50 >= 2.0
        && f.noncanonical == 0.0
        && f.suspect_deletion == 0.0
        && f.next_donor == 0.0
        && f.partial == 0.0
        && f.min_clean >= 2.0
        && f.frac_clean >= 0.2
        && (f.nearest_shift > 6.0 || f.min_clean >= 3.0)
        // Do not extrapolate from heavily competed local connections.
        // With one intron there is no adjacent-pair check, so require
        // stronger evidence that the full structure actually recurs.
        && f.min_usage >= 0.05
        && f.weakest_pair_usage >= 0.02
        && f.chain_share >= 0.05
        && (f.introns >= 2.0 || (f.chain_share >= 0.2 && f.nearest_shift > 6.0))
}

/// Secondary nominations can have little relative support in deeply
/// sequenced loci. Require two different observed end pairs, a clean
/// flank observation at each novel intron and no stronger parent.
pub(super) fn additional(f: &Features) -> bool {
    let observed = f.exact >= 2.
        && f.distinct_pairs >= 2.
        && f.end25 >= 1.
        && f.both50 >= 1.
        && f.n_novel >= 1.
        && f.noncanonical == 0.
        && f.suspect_deletion == 0.
        && f.min_clean >= 1.;
    let unopposed = f.shifted_peak <= f.exact
        && f.parent_ratio <= 1.
        && f.next_donor == 0.
        && f.skip_internal == 0.
        && f.missing_gap == 0.
        && f.guide_skip == 0.
        && f.partial == 0.;
    if !observed || !unopposed {
        return false;
    }
    if f.introns > 1. {
        return f.nearest_shift > 6.;
    }
    // Single-intron candidates lack adjacent pairs as witnesses.
    f.introns == 1.
        && f.nearest_shift > 3.
        && f.min_clean >= 4.
        && f.frac_clean >= 0.2
        && f.both50 >= 2.
        && f.distinct_starts >= 2.
        && f.first_exon >= 25.
        && f.last_exon >= 25.
        && f.novel_share >= 0.25
        && f.novel_usage >= 0.01
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn minority_nomination_requires_distinct_observations_and_a_clear_path() {
        let mut f = Features {
            introns: 2.,
            n_novel: 1.,
            exact: 2.,
            distinct_pairs: 2.,
            end25: 1.,
            both50: 1.,
            min_clean: 1.,
            nearest_shift: 7.,
            parent_ratio: 1.,
            shifted_peak: 2.,
            ..Default::default()
        };
        assert!(!eligible(&f));
        assert!(additional(&f));
        f.distinct_pairs = 1.;
        assert!(!additional(&f));
        f.distinct_pairs = 2.;
        f.parent_ratio = 1.5;
        assert!(!additional(&f));
        f.parent_ratio = 0.;
        f.skip_internal = 1.;
        assert!(!additional(&f));
        f.skip_internal = 0.;
        f.missing_gap = 80.;
        assert!(!additional(&f));
        f.missing_gap = 0.;
        f.shifted_peak = 3.;
        assert!(!additional(&f));
        f.shifted_peak = 0.;
        f.nearest_shift = 6.;
        assert!(!additional(&f));
        f.introns = 1.;
        assert!(!additional(&f));
        f.exact = 4.;
        f.min_clean = 4.;
        f.frac_clean = 1.;
        f.both50 = 2.;
        f.distinct_starts = 2.;
        f.first_exon = 25.;
        f.last_exon = 25.;
        f.novel_share = 0.25;
        f.novel_usage = 0.01;
        assert!(additional(&f));
        f.distinct_starts = 1.;
        assert!(!additional(&f));
    }

    #[test]
    fn end_pair_is_observed_and_order_invariant() {
        let mut v = vec![
            (1u32.into(), 130u32.into()),
            (3u32.into(), 90u32.into()),
            (5u32.into(), 150u32.into()),
        ];
        let p = representative(&v);
        assert!(v.contains(&p));
        v.reverse();
        assert_eq!(p, representative(&v));
    }
}

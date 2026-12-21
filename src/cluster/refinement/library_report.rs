//! Library-specific views of the positive catalog. No mutation of models or reads.
use super::{bed, median, writer, Catalog, Chain, LibraryType, Scan, Site, Transcript};
use anyhow::Result;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::io::Write;
use std::path::Path;

const MIN_PARENT: usize = 5;
const MIN_EXTENSION: i64 = 20;

pub(crate) fn fragment_policy() -> serde_json::Value {
    serde_json::json!({"parent_min_exact":MIN_PARENT, "min_extension_nt":MIN_EXTENSION,
        "scope":"all_primary_spliced", "location":"upper_median", "annotation":"visible_only"})
}

fn exact(k: &Chain, scan: &Scan) -> usize {
    scan.all.get(k).map_or(0, |v| v.reads.len()) + scan.report_only.get(k).map_or(0, Vec::len)
}

fn endpoints(k: &Chain, scan: &Scan) -> Option<(u32, u32)> {
    let n = exact(k, scan);
    if n == 0 {
        return None;
    }
    let mut five = Vec::with_capacity(n);
    let mut three = Vec::with_capacity(n);
    if let Some(v) = scan.all.get(k) {
        for &(x, y, _, _) in &v.reads {
            five.push(x);
            three.push(y);
        }
    }
    if let Some(v) = scan.report_only.get(k) {
        for &(x, y) in v {
            five.push(x);
            three.push(y);
        }
    }
    Some((median(five), median(three)))
}

// Offset of a strict contiguous subsequence of introns. Coordinates are genomic.
pub(super) fn offset(child: &Chain, parent: &Chain) -> Option<usize> {
    if child.0 != parent.0 || child.1.is_empty() || child.1.len() >= parent.1.len() {
        return None;
    }
    parent.1.windows(child.1.len()).position(|a| a == child.1)
}

// Either end extending sufficiently into the neighboring intron distinguishes the short chain.
pub(super) fn extension(parent: &Chain, i: usize, len: usize, ends: (u32, u32)) -> i64 {
    let left = i64::from(ends.0.min(ends.1));
    let right = i64::from(ends.0.max(ends.1));
    let mut out = i64::MIN;
    if i > 0 {
        out = i64::from(parent.1[i - 1].1) - left;
    }
    if let Some(&(donor, _)) = parent.1.get(i + len) {
        out = out.max(right - i64::from(donor));
    }
    out
}

#[allow(clippy::too_many_arguments)]
pub(super) fn write_report(
    lib: LibraryType,
    dir: &Path,
    models: &[Transcript],
    keys: &[Chain],
    counts: &[usize],
    known: &Catalog,
    scan: &Scan,
    states: &BTreeMap<Chain, &'static str>,
) -> Result<()> {
    let pcr = lib == LibraryType::PcrCdna;
    let mut positive = BTreeMap::<&Chain, usize>::new();
    for (k, &n) in keys.iter().zip(counts) {
        if n > 0 && !k.1.is_empty() {
            *positive.entry(k).or_default() += n;
        }
    }
    // Freeze the parent index before splitting. Ties are deterministic by Chain order.
    let mut parents = HashMap::<Site, Vec<&Chain>>::new();
    if pcr {
        let mut eligible = BTreeSet::<&Chain>::new();
        eligible.extend(known.known.iter());
        eligible.extend(
            positive
                .keys()
                .copied()
                // A restored chain may itself be reviewed, but may never
                // turn a pre-existing discovery into a putative fragment.
                .filter(|p| {
                    exact(p, scan) >= MIN_PARENT
                        && !matches!(
                            states.get(*p).copied(),
                            Some("recurrent_fraction" | "recurrent_depth")
                        )
                }),
        );
        for p in eligible {
            if p.1.len() < 2 {
                continue;
            }
            for &g in &p.1 {
                parents.entry((p.0.clone(), g)).or_default().push(p);
            }
        }
    }
    let mut review = HashSet::<&Chain>::new();
    let mut w = writer(dir, "library_chains.tsv")?;
    writeln!(
        w,
        "chain\tassigned\tclass\treason\texact\tmedian5\tmedian3\tparents\tmin_extension\tparent"
    )?;
    for (k, n) in positive {
        let visible = known.known.contains(k);
        let ends = if pcr { endpoints(k, scan) } else { None };
        let mut matches = 0;
        let mut closest = None::<(Option<i64>, &Chain)>;
        if pcr && !visible {
            for &p in parents.get(&(k.0.clone(), k.1[0])).into_iter().flatten() {
                if let Some(i) = offset(k, p) {
                    matches += 1;
                    let distance = ends.map(|e| extension(p, i, k.1.len(), e));
                    if closest.is_none_or(|(old, _)| distance < old) {
                        closest = Some((distance, p));
                    }
                }
            }
        }
        let reason = if visible {
            "visible"
        } else if !pcr {
            "drna_passthrough"
        } else {
            match closest {
                None => "no_containing_model",
                Some((None, _)) => {
                    review.insert(k);
                    "contained_no_exact"
                }
                Some((Some(d), _)) if d < MIN_EXTENSION => {
                    review.insert(k);
                    "contained_no_extension"
                }
                _ => "independent_extension",
            }
        };
        let class = if review.contains(k) {
            "review"
        } else {
            "discovery"
        };
        let fmt = |x: Option<i64>| x.map_or_else(|| "NA".to_owned(), |v| v.to_string());
        let raw = if pcr {
            exact(k, scan).to_string()
        } else {
            "NA".to_owned()
        };
        let parent = closest.map_or_else(|| "NA".to_owned(), |(_, p)| p.text());
        writeln!(
            w,
            "{}\t{n}\t{class}\t{reason}\t{raw}\t{}\t{}\t{matches}\t{}\t{parent}",
            k.text(),
            fmt(ends.map(|e| i64::from(e.0))),
            fmt(ends.map(|e| i64::from(e.1))),
            fmt(closest.and_then(|(d, _)| d))
        )?;
    }
    w.flush()?;
    // Mono-exon models have no intron chain and pass through to discovery unchanged.
    for (name, flag) in [("discovery.bed", false), ("fragment_review.bed", true)] {
        bed::write_bed12(
            dir.join(name),
            models.iter().enumerate().filter_map(|(i, t)| {
                (counts[i] > 0 && review.contains(&keys[i]) == flag).then_some(t)
            }),
        )?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::Strand;
    #[test]
    fn containment_is_stranded_contiguous_and_strict() {
        let t = Chain(
            ("c".to_string(), Strand::Plus),
            vec![(10, 30), (50, 80), (115, 150)],
        );
        let mut q = Chain(t.0.clone(), vec![(50, 80)]);
        assert_eq!(offset(&q, &t), Some(1));
        assert_eq!(extension(&t, 1, 1, (11, 100)), 19);
        assert_eq!(extension(&t, 1, 1, (100, 10)), 20);
        assert_eq!(extension(&t, 1, 1, (30, 135)), 20);
        assert_eq!(extension(&t, 0, 2, (0, 105)), -10);
        assert_eq!(extension(&t, 1, 2, (40, 180)), -10);
        assert_eq!(offset(&t, &t), None);
        q.0 .1 = Strand::Minus;
        assert_eq!(offset(&q, &t), None);
        q.0 = t.0.clone();
        q.1 = vec![(10, 30), (115, 150)];
        assert_eq!(offset(&q, &t), None);
    }
}

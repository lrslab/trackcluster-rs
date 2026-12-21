//! Audit exact spliced evidence, including chains that never got an active model.
//! Entry to the report is independent of any assignment count or hidden truth.
use super::{assess, peers, support, writer, Args, Assignment, Catalog, Chain, Scan};
use crate::model::Transcript;
use anyhow::Result;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::Write;
use std::path::Path;

fn paired(five: u32, three: u32, p: u32, q: u32) -> bool {
    five.abs_diff(p) <= 15 && three.abs_diff(q) <= 10
}

fn is_fragment(k: &Chain, m: &Chain) -> bool {
    !k.1.is_empty()
        && k.0 == m.0
        && k.1.len() < m.1.len()
        && m.1.windows(k.1.len()).any(|x| x == k.1)
}

#[allow(clippy::too_many_arguments)]
pub(super) fn review(
    a: &Args,
    dir: &Path,
    minimum: usize,
    known: &Catalog,
    scan: &Scan,
    keys: &[Chain],
    models: &[Transcript],
    slots: &mut [Assignment],
    kept: &mut [bool],
    states: &mut BTreeMap<Chain, &'static str>,
) -> Result<()> {
    let mut audit = writer(dir, "chain_review.tsv")?;
    let mut restored = if a.restore_reviewed {
        Some(writer(dir, "review_restored.tsv")?)
    } else {
        None
    };
    writeln!(audit,"chain\texons\tjunctions\tinternal_boundaries\texact\tpaired\tmedian5\tmedian3\tinitial\tinitial_exact\tbefore\tstate\tother_checks\tnovel_junctions\tmin_exact5\tconcordant_peers\tavailable\tnew_vs_kept\tstatus\trestored")?;
    if let Some(log) = restored.as_mut() {
        writeln!(log, "read_id\tmodel_id\tchain")?;
    }
    let other = peers(a)?;
    let mut original = HashMap::<&Chain, usize>::new();
    let mut before = HashMap::<&Chain, usize>::new();
    for s in slots.iter() {
        *original.entry(&keys[s.old]).or_default() += 1;
        if let Some(j) = s.new {
            *before.entry(&keys[j]).or_default() += 1;
        }
    }
    // Freeze the positive catalog. Restoring one chain must not affect another.
    let in_kept: HashSet<_> = before
        .keys()
        .flat_map(|m| m.1.iter().map(move |g| (&m.0, *g)))
        .collect();
    let mut chains: Vec<_> = scan
        .all
        .iter()
        .filter(|(k, v)| !k.1.is_empty() && !known.known.contains(*k) && v.reads.len() >= minimum)
        .collect();
    chains.sort_unstable_by_key(|(k, _)| *k);
    let limit = minimum.max(10);
    for (k, v) in chains {
        let text = k.text();
        let state = states.get(k).copied().unwrap_or("absent");
        let old = original.get(k).copied().unwrap_or(0);
        let now = before.get(k).copied().unwrap_or(0);
        // The scan already excludes visible annotation gaps from v.novel.
        let new_vs_kept = v
            .novel
            .keys()
            .filter(|&&g| !in_kept.contains(&(&k.0, g)))
            .count();
        let n = v.reads.len();
        let (p, q, _, _) = support(v);
        let mut joint = 0;
        let mut on_chain = 0;
        let mut by_id = BTreeMap::<usize, Vec<usize>>::new();
        for &(x, y, _, slot) in &v.reads {
            let agree = paired(x, y, p, q);
            joint += usize::from(agree);
            let Some(i) = slot else { continue };
            let s = &slots[i];
            if &keys[s.old] != k {
                continue;
            }
            on_chain += 1;
            if !agree || s.new.is_some() {
                continue;
            }
            let (start, end) = k.ends(&models[s.old]);
            if start.abs_diff(p) <= 25 && end.abs_diff(q) <= 25 {
                by_id.entry(s.old).or_default().push(i);
            }
        }
        let eligible: Vec<_> = by_id.values().filter(|v| v.len() >= limit).collect();
        let available = by_id.values().map(|v| v.len()).max().unwrap_or(0);
        // Secondary checks suppress only abundance/depth gates. In particular,
        // an anchor, motif, shift, clipping or deletion failure is still a veto.
        let veto = assess(k, v, scan, a, true);
        let min_anchor = v.novel.values().map(|j| j.exact5).min().unwrap_or(0);
        let concordant = other
            .get(&text)
            .into_iter()
            .flatten()
            .filter(|r| {
                (r.pass || r.low)
                    && r.n >= limit
                    && r.five.abs_diff(p) <= 25
                    && r.three.abs_diff(q) <= 25
            })
            .count();
        let status = if now > 0 {
            "retained"
        } else if old == 0 {
            "no_positive_native"
        } else if state != "low_local_fraction" {
            "other_filter"
        } else if veto != "accepted" {
            "secondary_veto"
        } else if k.1.len() < 2 {
            "single_junction"
        } else if v.novel.is_empty() || min_anchor < 2 || min_anchor.saturating_mul(10) < n {
            "weak_or_shared_junctions"
        } else if joint < limit.max(n.div_ceil(2)) {
            "diffuse_ends"
        } else if concordant == 0 {
            "no_matched_peer"
        } else if eligible.len() != 1 {
            "no_unique_supported_model"
        } else if known.known.iter().any(|m| is_fragment(k, m)) {
            "visible_fragment"
        } else if new_vs_kept < a.review_min_new_junctions.unwrap_or(0) as usize {
            "shared_with_kept"
        } else {
            "eligible"
        };
        let mut added = 0;
        if status == "eligible" {
            if let Some(log) = restored.as_mut() {
                // Only the exact, endpoint-concordant reads still without an
                // assignment can return to their own original model.
                for &i in eligible[0] {
                    let s = &mut slots[i];
                    debug_assert!(s.new.is_none());
                    s.new = Some(s.old);
                    kept[s.old] = true;
                    added += 1;
                    writeln!(log, "{}\t{}\t{text}", s.read, models[s.old].name)?;
                }
                states.insert(k.clone(), "reviewed_local");
            }
        }
        let j = k.1.len();
        writeln!(audit,"{text}\t{}\t{j}\t{}\t{n}\t{joint}\t{p}\t{q}\t{old}\t{on_chain}\t{now}\t{state}\t{veto}\t{}\t{min_anchor}\t{concordant}\t{available}\t{new_vs_kept}\t{status}\t{added}", j+1,j*2,v.novel.len())?;
    }
    if let Some(log) = restored.as_mut() {
        log.flush()?;
    }
    audit.flush()?;
    Ok(())
}

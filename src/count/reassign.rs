//! Count only molecules discarded by the optional structural filter.
//! No tie-breaking by support, no new model, and no activation of a zero-count ID.
use super::{equally_fitting, fit_evidence, placement, ClusterMode, UniqueAssignmentOptions};
use crate::model::Transcript;

#[derive(Default, Debug)]
pub(crate) struct Choice {
    pub(crate) target: Option<usize>,
    pub(crate) status: &'static str,
    pub(crate) compatible: usize,
    pub(crate) best: usize,
    pub(crate) shift: Option<u64>,
    pub(crate) distance3: Option<u64>,
}

pub(crate) fn choose(
    read: &Transcript,
    ids: &[usize],
    models: &[Transcript],
    active: &[bool],
    offset: u32,
) -> Choice {
    let options = UniqueAssignmentOptions {
        junction_offset: offset,
        sw_score: -1,
        ..Default::default()
    };
    let mut result = Choice {
        status: "incompatible",
        ..Default::default()
    };
    if read.intron_intervals().next().is_none() || read.strand == crate::model::Strand::Unknown {
        result.status = "insufficient_evidence";
        return result;
    }
    // Inactive models are competitors: a better match to one vetoes the assignment.
    let placed: Vec<_> = ids
        .iter()
        .filter_map(|&i| {
            let n = placement(read, &models[i], offset, options.three_prime_reach).ok()?;
            Some((i, n))
        })
        .collect();
    result.compatible = placed.len();
    if placed.is_empty() {
        return result;
    }
    let fits = equally_fitting(read, &placed, models, options, ClusterMode::Clusterj);
    result.best = fits.len();
    let [fit] = fits.as_slice() else {
        result.status = "ambiguous";
        return result;
    };
    let j = fit.isoform;
    let overhang = placed
        .iter()
        .find(|(i, _)| *i == j)
        .expect("ranked an unplaced model")
        .1;
    let e = fit_evidence(read, j, &models[j], overhang, offset);
    result.shift = Some(e.splice.2);
    result.distance3 = Some(e.three_prime_distance);
    result.status = if !active[j] {
        "inactive"
    } else if e.splice.0 != 0 || e.splice.1 != 0 {
        "splice_conflict"
    } else if e.three_prime_distance > u64::from(options.three_prime_reach)
        || e.five_prime_overhang() > u64::from(super::DEFAULT_UNIQUE_ASSIGNMENT_JUNCTION_OFFSET)
    {
        "end_conflict"
    } else {
        result.target = Some(j);
        if e.splice.2 == 0 && overhang == 0 {
            "exact"
        } else {
            "nearby"
        }
    };
    result
}

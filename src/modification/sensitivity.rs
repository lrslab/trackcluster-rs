//! Sensitivity to tied isoforms and missing observations. A shared read may
//! belong to any of its best matches. Count it once for each possible model
//! here, and never add those overlapping counts to an expression total.

use std::collections::HashMap;

use super::ModSiteKey;
use crate::io::coverage::ReadCoverage;

#[derive(Default, Clone, Copy, Debug)]
pub(super) struct TiedCalls {
    pub candidate: u64,
    pub callable: u64,
    pub modified: u64,
}

/// Matched blocks are stored as endpoint events. Two binary searches recover
/// the exact coverage even for sites with no calls on the tied reads.
#[derive(Default)]
struct Model<'a> {
    starts: Vec<u32>,
    ends: Vec<u32>,
    sites: HashMap<&'a ModSiteKey, TiedCalls>,
}

#[derive(Default)]
pub(super) struct TiedReads<'a> {
    models: Vec<Model<'a>>,
    by_name: HashMap<&'a str, usize>,
    by_read: HashMap<&'a str, Vec<usize>>,
}

impl<'a> TiedReads<'a> {
    pub fn add(
        &mut self,
        id: &'a str,
        best: impl Iterator<Item = &'a str>,
        coverage: Option<&ReadCoverage>,
    ) {
        let mut indices = Vec::new();
        for name in best {
            let index = *self.by_name.entry(name).or_insert_with(|| {
                self.models.push(Model::default());
                self.models.len() - 1
            });
            indices.push(index);
            if let Some(read) = coverage {
                let model = &mut self.models[index];
                for block in &read.match_blocks {
                    model.starts.push(block.start.get());
                    model.ends.push(block.end.get());
                }
            }
        }
        self.by_read.insert(id, indices);
    }

    pub fn observe(&mut self, read: &str, site: &'a ModSiteKey, modified: Option<bool>) {
        if let Some(indices) = self.by_read.get(read) {
            for &index in indices {
                let counts = self.models[index].sites.entry(site).or_default();
                counts.candidate += 1;
                counts.callable += u64::from(modified.is_some());
                counts.modified += u64::from(modified == Some(true));
            }
        }
    }

    pub fn finish(&mut self) {
        self.by_read = HashMap::new();
        for model in &mut self.models {
            model.starts.sort_unstable();
            model.ends.sort_unstable();
        }
    }

    pub fn at(&self, isoform: &str, site: &ModSiteKey, callable: bool) -> (u64, TiedCalls) {
        let Some(&index) = self.by_name.get(isoform) else {
            return (0, TiedCalls::default());
        };
        let model = &self.models[index];
        let covering = model.starts.partition_point(|&s| s <= site.pos0)
            - model.ends.partition_point(|&e| e <= site.pos0);
        let mut counts = model.sites.get(site).copied().unwrap_or_default();
        if !callable {
            counts.callable = 0;
            counts.modified = 0;
        }
        (covering as u64, counts)
    }
}

/// Marginal extremes for one model, conditional on the catalog, calls and
/// retained alignments. Minimize by adding every possible negative and no
/// positive. Maximize by adding every possible positive and no negative.
/// Missing calls can take either value. These are not confidence limits.
pub(super) fn extremes(
    modified: u64,
    callable: u64,
    covering: u64,
    tied_modified: u64,
    tied_callable: u64,
    tied_covering: u64,
) -> (f64, f64) {
    debug_assert!(modified <= callable && callable <= covering && covering > 0);
    debug_assert!(tied_modified <= tied_callable && tied_callable <= tied_covering);
    let possible_negatives = (tied_covering - tied_modified) as f64;
    let possible_positives = (tied_covering - (tied_callable - tied_modified)) as f64;
    let low = modified as f64 / (covering as f64 + possible_negatives);
    let high = ((covering - (callable - modified)) as f64 + possible_positives)
        / (covering as f64 + possible_positives);
    (low, high)
}

#[cfg(test)]
mod tests {
    use super::extremes;

    #[test]
    fn missingness_or_selective_truncation_can_hide_equal_fractions() {
        // Both isoforms have 50/100 modified. Missing 20 calls on opposite
        // sides makes the retained fractions 50/80 and 30/80.
        assert_eq!(extremes(50, 80, 100, 0, 0, 0), (0.5, 0.7));
        assert_eq!(extremes(30, 80, 100, 0, 0, 0), (0.3, 0.5));
        // Only positive reads of one model and negative reads of the other
        // reach the junction. The 160 shared reads could come from either.
        assert_eq!(extremes(20, 20, 20, 80, 160, 160), (0.2, 1.0));
        assert_eq!(extremes(0, 20, 20, 80, 160, 160), (0.0, 0.8));
        assert_eq!(extremes(6, 10, 10, 0, 0, 0), (0.6, 0.6));
        assert_eq!(extremes(6, 10, 10, 0, 0, 10), (0.3, 0.8));
    }
}

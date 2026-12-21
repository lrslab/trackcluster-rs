//! Portable inference only. The fixed, shallow tree ensembles use the
//! full feature schema, strict less-than splits and float32 accumulation.
//! No training libraries, network access or external model paths at runtime.
use anyhow::{ensure, Context};
use serde::Deserialize;

use super::{Features, Profile};

pub(super) const VERSION: &str = "priority-v4";
const BASE_FEATURES: usize = 51;

/// Feature index, split value (or leaf margin), left child, right child.
#[derive(Deserialize)]
struct Node(i16, f32, usize, usize);

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct Forest {
    version: String,
    profile: String,
    features: Vec<String>,
    pub cutoff: f32,
    pub core_cutoff: f32,
    trees: Vec<Vec<Node>>,
}

impl Forest {
    pub(super) fn load(profile: Profile) -> anyhow::Result<Self> {
        let text = match profile {
            Profile::Incomplete => include_str!("incomplete.json"),
            Profile::Complete => include_str!("complete.json"),
        };
        let model: Self = serde_json::from_str(text).context("read embedded ranking model")?;
        model.validate(profile)?;
        Ok(model)
    }

    fn validate(&self, profile: Profile) -> anyhow::Result<()> {
        ensure!(
            self.version == "priority-v2"
                && self.profile == profile.name()
                && self.features == Features::NAMES[..BASE_FEATURES]
                && self.cutoff.is_finite()
                && self.core_cutoff.is_finite()
                && self.core_cutoff >= self.cutoff,
            "incompatible ranking model"
        );
        check_trees(&self.trees, self.features.len())
    }

    fn margin(&self, values: &[f32]) -> f32 {
        evaluate(&self.trees, values)
    }
}

fn check_trees(trees: &[Vec<Node>], nfeatures: usize) -> anyhow::Result<()> {
    ensure!(!trees.is_empty(), "missing ranking trees");
    for tree in trees {
        ensure!(!tree.is_empty(), "empty ranking tree");
        for (i, &Node(f, value, left, right)) in tree.iter().enumerate() {
            // Requiring forward edges both excludes cycles and bounds the
            // evaluation loop by the number of nodes in this tree.
            let leaf = f == -1 && left == 0 && right == 0;
            let split = (f as usize) < nfeatures
                && (i + 1..tree.len()).contains(&left)
                && (i + 1..tree.len()).contains(&right);
            ensure!(value.is_finite() && (leaf || split), "invalid ranking node");
        }
    }
    Ok(())
}

fn evaluate(trees: &[Vec<Node>], values: &[f32]) -> f32 {
    let mut score = 0.0;
    for tree in trees {
        let mut node = 0;
        loop {
            let Node(f, value, left, right) = tree[node];
            if f < 0 {
                score += value;
                break;
            }
            node = if values[f as usize] < value {
                left
            } else {
                right
            };
        }
    }
    score
}

/// Two objectives share the same input. The first determines ordering
/// within a review tier. The second protects the lower support tail.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Revision {
    version: String,
    profile: String,
    features: Vec<String>,
    head: Vec<Vec<Node>>,
    confirmation: Vec<Vec<Node>>,
    prior_weight: f32,
    confirmation_weight: f32,
    exact_weight: f32,
    review: f32,
    core: f32,
}

impl Revision {
    fn validate(&self, profile: Profile) -> anyhow::Result<()> {
        ensure!(
            self.version == "priority-v3"
                && self.profile == profile.name()
                && self.features == Features::NAMES[..60]
                && self.review.is_finite()
                && self.core.is_finite()
                && self.review <= self.core
                && [
                    self.prior_weight,
                    self.confirmation_weight,
                    self.exact_weight
                ]
                .iter()
                .all(|value| (0.0..=1.).contains(value)),
            "incompatible cross-platform model"
        );
        check_trees(&self.head, self.features.len())?;
        check_trees(&self.confirmation, self.features.len())
    }
}

/// Recalibrate the order for a comprehensive guide. This head never
/// decides whether a hypothesis survives a broad-review gate.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Transfer {
    version: String,
    profile: String,
    features: Vec<String>,
    weight: f32,
    trees: Vec<Vec<Node>>,
}

impl Transfer {
    fn validate(&self) -> anyhow::Result<()> {
        ensure!(
            self.version == VERSION
                && self.profile == Profile::Complete.name()
                && self.features == Features::NAMES
                && (0.0..=1.0).contains(&self.weight),
            "incompatible confirmation model"
        );
        check_trees(&self.trees, self.features.len())
    }
}

pub(super) struct Scorer {
    base: Forest,
    revision: Revision,
    transfer: Option<Transfer>,
}

pub(crate) struct Margins {
    pub prior: f32,
    pub joint: f32,
    pub confirmation: f32,
    pub exact_bonus: f32,
    pub rc3: f32,
    pub transfer: Option<f32>,
    pub priority: f32,
    pub retention: f32,
}

impl Scorer {
    pub fn load(profile: Profile) -> anyhow::Result<Self> {
        let base = Forest::load(profile)?;
        let raw = match profile {
            Profile::Complete => include_str!("complete-v3.json"),
            Profile::Incomplete => include_str!("incomplete-v3.json"),
        };
        let revision: Revision = serde_json::from_str(raw).context("read cross-platform model")?;
        revision.validate(profile)?;
        let transfer = match profile {
            Profile::Complete => {
                let raw = include_str!("complete-v4.json");
                let model: Transfer =
                    serde_json::from_str(raw).context("read confirmation model")?;
                model.validate()?;
                Some(model)
            }
            Profile::Incomplete => None,
        };
        Ok(Self {
            base,
            revision,
            transfer,
        })
    }

    pub fn thresholds(&self) -> (f32, f32) {
        (self.revision.review, self.revision.core)
    }

    pub fn predict(&self, features: &Features, weak_flanks: bool) -> anyhow::Result<Margins> {
        let v = features.values();
        ensure!(v.iter().all(|x| x.is_finite()), "nonfinite ranking feature");
        let prior = self.base.margin(&v);
        let r = &self.revision;
        let joint = evaluate(&r.head, &v);
        let confirmation = evaluate(&r.confirmation, &v);
        let penalty = u8::from(weak_flanks) as f32;
        // Fixed whole-read support steps avoid platform-specific libm rounding.
        let exact_bonus = (features.exact as u64).saturating_add(1).ilog2() as f32 * r.exact_weight;
        let rc3 = (1. - r.prior_weight) * joint + r.prior_weight * prior + exact_bonus - penalty;
        let (transfer, priority) = match &self.transfer {
            Some(m) => {
                let raw = evaluate(&m.trees, &v);
                (
                    Some(raw),
                    (1. - m.weight) * rc3 + m.weight * (raw - penalty),
                )
            }
            None => (None, rc3),
        };
        let retention =
            (1. - r.confirmation_weight) * prior + r.confirmation_weight * confirmation - penalty;
        ensure!(
            priority.is_finite() && retention.is_finite(),
            "nonfinite ranking margin"
        );
        Ok(Margins {
            prior,
            joint,
            confirmation,
            exact_bonus,
            rc3,
            transfer,
            priority,
            retention,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn schema_profiles_and_thresholds_are_checked() {
        for profile in [Profile::Incomplete, Profile::Complete] {
            let mut m = Forest::load(profile).unwrap();
            assert!(m.margin(&vec![0.; Features::NAMES.len()]).is_finite());
            let core = m.core_cutoff;
            m.core_cutoff = m.cutoff - 1.;
            assert!(m.validate(profile).is_err());
            m.core_cutoff = f32::NAN;
            assert!(m.validate(profile).is_err());
            m.core_cutoff = core;
            m.features.swap(0, 1);
            assert!(m.validate(profile).is_err());
        }
    }

    #[test]
    fn exact_steps_only_affect_the_priority_term() {
        let mut model = Scorer::load(Profile::Complete).unwrap();
        // Isolate the explicit contribution from the trees. The two raw
        // margins remain free to depend on support in production.
        model.base.trees = vec![vec![Node(-1, -1., 0, 0)]];
        model.revision.head = vec![vec![Node(-1, 3., 0, 0)]];
        model.revision.confirmation = vec![vec![Node(-1, 1., 0, 0)]];
        model.revision.prior_weight = 0.25;
        model.revision.confirmation_weight = 0.25;
        model.revision.exact_weight = 0.125;
        model.transfer.as_mut().unwrap().weight = 0.;
        for (exact, step) in [
            (0., 0.),
            (1., 1.),
            (2., 1.),
            (3., 2.),
            (6., 2.),
            (7., 3.),
            (14., 3.),
            (15., 4.),
            (1_023., 10.),
        ] {
            let x = Features {
                exact,
                ..Default::default()
            };
            let clean = model.predict(&x, false).unwrap();
            let weak = model.predict(&x, true).unwrap();
            assert_eq!(clean.exact_bonus, step * 0.125);
            assert_eq!(clean.priority, 2. + step * 0.125);
            assert_eq!(clean.retention, -0.5);
            assert_eq!(weak.priority, clean.priority - 1.);
            assert_eq!(weak.retention, clean.retention - 1.);
        }
        let x = Features {
            end25: f32::NAN,
            ..Default::default()
        };
        assert!(model.predict(&x, false).is_err());
    }

    #[test]
    fn transfer_head_is_profile_specific_and_cannot_change_retention() {
        let mut scorer = Scorer::load(Profile::Complete).unwrap();
        let input = Features::default();
        let score = scorer.predict(&input, false).unwrap();
        let raw = score.transfer.unwrap();
        assert_eq!(score.priority, 0.875 * score.rc3 + 0.125 * raw);
        let m = scorer.transfer.as_mut().unwrap();
        m.features.swap(60, 61);
        assert!(m.validate().is_err());
        m.features.swap(60, 61);
        m.weight = f32::NAN;
        assert!(m.validate().is_err());
        scorer.transfer = None;
        let before = scorer.predict(&input, false).unwrap();
        assert_eq!(before.priority, score.rc3);
        assert_eq!(before.retention, score.retention);
        let other = Scorer::load(Profile::Incomplete).unwrap();
        assert!(other.predict(&input, false).unwrap().transfer.is_none());
    }

    #[test]
    fn reject_incompatible_weights_and_inputs() {
        let profile = Profile::Complete;
        let mut scorer = Scorer::load(profile).unwrap();
        let m = &mut scorer.revision;
        m.features.swap(52, 53);
        assert!(m.validate(profile).is_err());
        m.features.swap(52, 53);
        assert!(m.validate(Profile::Incomplete).is_err());
        m.prior_weight = -1.;
        assert!(m.validate(profile).is_err());
        m.prior_weight = 0.;
        m.exact_weight = f32::NAN;
        assert!(m.validate(profile).is_err());
        m.exact_weight = 1.;
        m.core = m.review - 1.;
        assert!(m.validate(profile).is_err());
        m.core = m.review;
        m.confirmation.clear();
        assert!(m.validate(profile).is_err());
    }

    #[test]
    fn exact_split_goes_right_and_back_edges_are_rejected() {
        let p = Profile::Complete;
        let mut m = Forest::load(p).unwrap();
        m.trees = vec![vec![
            Node(0, 2.0, 1, 2),
            Node(-1, -0.2, 0, 0),
            Node(-1, 0.8, 0, 0),
        ]];
        m.validate(p).unwrap();
        assert_eq!(m.margin(&[1.99]), -0.2);
        assert_eq!(m.margin(&[2.0]), 0.8);
        m.trees[0][0].2 = 0;
        assert!(m.validate(p).is_err());
    }
}

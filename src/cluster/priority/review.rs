//! Review gates compare complete uncorrected paths with assigned support.
//! Local windows, nearby paths and end witnesses never count as exact reads.

use super::policy::{priority_score, Caution};
use super::{Features, Profile};

const HIGH_ASSIGNED: f32 = 3.;
const SHORT_GAP: f32 = 60.;
const NOVEL_BONUS: f32 = 0.375;

#[derive(Clone, Copy, Debug, Default)]
struct Indirect {
    absent: bool,
    omission: bool,
    bracketed: bool,
    excluded: bool,
}

impl Indirect {
    fn check(f: &Features, profile: Profile, retention: f32) -> Self {
        if f.exact > 0. {
            return Self::default();
        }
        let skipped = f.guide_skip > 0. || f.skip_internal > 0.;
        let omission = skipped || (f.missing_gap > 0. && f.missing_gap <= SHORT_GAP);
        let cut = f.at_donor > 0.
            || f.longer_both > 0.
            || (f.partial > 0. && (f.longer5 > 0. || f.longer3 > 0.));
        let unplaced = f.shifted_reads == 0. && (f.min_pair == 0. || f.min_junction == 0.);
        let conflict = f.missing_gap > 0. || cut || f.noncanonical > 0. || unplaced;
        let floor = match (profile, conflict) {
            (Profile::Complete, false) => -4.5,
            (Profile::Complete, true) => -4.,
            (Profile::Incomplete, false) => -2.,
            (Profile::Incomplete, true) => -1.,
        };
        // Independent paths displaced to opposite sides of the very same
        // coordinate can back a noisy correction, but never an omission.
        let bracketed = f.introns >= 2.
            && !skipped
            && !conflict
            && f.partial == 0.
            && f.next_donor == 0.
            && f.nearest_shift > 3.
            && f.min_junction >= 2.
            && f.min_pair >= 2.
            && f.shifted_paths >= 2.
            && f.bracketed > 0.
            && f.known_fraction >= 0.5
            && f.start_support > 0.
            && f.end_support > 0.;
        let excluded = omission || (f.support >= HIGH_ASSIGNED && retention < floor && !bracketed);
        Self {
            absent: true,
            omission,
            bracketed,
            excluded,
        }
    }
}

fn clear_path(f: &Features) -> bool {
    f.exact > 0.
        && f.noncanonical == 0.
        && f.nearest_shift > 3.
        && f.missing_gap == 0.
        && f.guide_skip == 0.
        && f.next_donor == 0.
        && f.shifted_peak <= f.exact
        && f.end25 >= 1.
        && f.both50 >= 1.
}

fn supported_ends(f: &Features) -> bool {
    f.n_novel > 0.
        && f.parent_ratio <= 1.
        && f.start_enrichment >= 0.8
        && f.end_enrichment >= 0.8
        && (f.poly_a_signal > 0. || f.guide_end_dist <= 50.)
        && (f.min_clean >= 1. || (f.end_support >= 2. && f.known_fraction >= 0.5))
}

fn sparse_guide(f: &Features) -> bool {
    f.min_clean >= 1.
        && f.skip_internal == 0.
        && f.min_usage >= 0.01
        && f.weakest_pair_usage >= 0.01
        && (f.exact >= 2. || (f.guide_start_dist >= 500. && f.guide_end_dist >= 500.))
}

fn replicated_novel(f: &Features) -> bool {
    f.n_novel > 0.
        && f.introns >= 2.
        && f.partial == 0.
        && f.exact >= 2.
        && f.min_clean >= 2.
        && f.distinct_pairs >= 2.
}

fn truncation(f: &Features) -> bool {
    f.partial > 0.
        && (f.longer_both > 0.
            || (f.longer5 > 0. && f.guide_start_dist > 50. && f.start_enrichment < 0.5)
            || (f.longer3 > 0. && f.guide_end_dist > 50. && f.poly_a_signal == 0.))
}

pub(super) struct Decision {
    pub review: bool,
    pub core: bool,
    deferred: bool,
    tail: bool,
    pub novel_bonus: f32,
    pub penalty: f32,
    indirect: Indirect,
    fragile: bool,
    sparse: bool,
}

impl Decision {
    pub fn evaluate(
        f: &Features,
        profile: Profile,
        caution: Caution,
        gaps: bool,
        retention: f32,
        thresholds: (f32, f32),
    ) -> Self {
        let (broad, strict) = thresholds;
        let hard = caution.deferred();
        let indirect = Indirect::check(f, profile, retention);
        let clear = clear_path(f);
        let anchored = clear && supported_ends(f);
        let protected = caution.supported_alternative || caution.replicated_ends;
        let novel = f.n_novel > 0.;
        // A rare junction alone is never grounds for excluding a call.
        let fragile = f.exact == 1.
            && novel
            && f.min_clean == 0.
            && f.novel_usage < 0.01
            && retention < strict
            && !anchored
            && !protected;
        let sparse = matches!(profile, Profile::Incomplete)
            && clear
            && !caution.unstable
            && sparse_guide(f)
            && retention >= broad - 1.5;
        let extension = !hard && (sparse || (anchored && retention >= broad - 0.5));
        let ordinary = retention >= broad || (indirect.bracketed && retention >= broad - 1.);
        let review = !gaps
            && !indirect.excluded
            && !fragile
            && (!hard || caution.supported_alternative)
            && (ordinary || extension);
        let deferred = hard || indirect.absent || fragile;
        let core = review && !deferred && retention >= strict;

        let boost = clear && replicated_novel(f);
        let down = f.exact > 0.
            && !protected
            && match profile {
                Profile::Complete => {
                    novel
                        && !anchored
                        && !caution.unstable
                        && (f.noncanonical > 0. || f.frac_clean < 0.2)
                }
                Profile::Incomplete => truncation(f),
            };
        Self {
            review,
            core,
            deferred,
            tail: review && !ordinary,
            novel_bonus: if boost { NOVEL_BONUS } else { 0. },
            penalty: if down { 1. } else { 0. },
            indirect,
            fragile,
            sparse,
        }
    }

    pub fn score(&self, margin: f32, gaps: bool) -> f64 {
        let value = priority_score(margin, self.core, self.review, self.deferred, gaps);
        // Tail exceptions must not displace regular or deferred review.
        if self.tail {
            1. + 0.25 * (value - 1.5)
        } else if self.review && self.deferred {
            1.125 + 0.75 * (value - 1.)
        } else {
            value
        }
    }

    pub fn labels(&self, caution: Caution) -> String {
        let mut text = caution.labels();
        let i = self.indirect;
        for (hit, label) in [
            (i.absent, "no_exact_chain"),
            (i.omission, "unobserved_omission"),
            (i.excluded && !i.omission, "assignment_conflict"),
            (i.bracketed, "bracketing_paths"),
            (self.fragile, "weak_singleton_junction"),
            (self.tail && self.sparse, "sparse_guide_review"),
            (self.tail && !self.sparse, "anchored_end_review"),
        ] {
            if hit {
                if !text.is_empty() {
                    text.push(',');
                }
                text.push_str(label);
            }
        }
        text
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn call(f: &Features, profile: Profile, rho: f32) -> Decision {
        Decision::evaluate(f, profile, Caution::default(), false, rho, (-5., -3.))
    }

    #[test]
    fn assigned_support_never_counts_as_an_exact_read() {
        let mut f = Features {
            support: 3.,
            ..Default::default()
        };
        for p in [Profile::Complete, Profile::Incomplete] {
            let d = call(&f, p, 15.);
            assert!(d.review && !d.core && d.deferred);
            assert_eq!(d.novel_bonus, 0.);
            assert!((1.125..1.5).contains(&d.score(90., false)));
            assert_eq!(d.labels(Caution::default()), "no_exact_chain");
        }
        assert!(!call(&f, Profile::Complete, -4.1).review);
        assert!(call(&f, Profile::Complete, -4.).review);
        assert!(!call(&f, Profile::Incomplete, -1.1).review);
        f.support = 2.5;
        assert!(call(&f, Profile::Incomplete, -4.).review);
        f.support = 80.;
        f.min_pair = 1.;
        f.min_junction = 1.;
        assert!(call(&f, Profile::Incomplete, -2.).review);
        assert!(call(&f, Profile::Complete, -4.5).review);
        f.missing_gap = 60.;
        assert!(!call(&f, Profile::Complete, 100.).review);
        f.missing_gap = 61.;
        assert!(call(&f, Profile::Complete, 100.).review);
        f.skip_internal = 1.;
        assert!(!call(&f, Profile::Complete, 100.).review);
        f.skip_internal = 0.;
        f.guide_skip = 1.;
        assert!(!call(&f, Profile::Incomplete, 100.).review);
    }

    #[test]
    fn opposite_neighbors_are_a_broad_exception_only() {
        let mut f = Features {
            support: 6.,
            introns: 4.,
            min_junction: 2.,
            min_pair: 2.,
            shifted_paths: 2.,
            shifted_reads: 4.,
            bracketed: 1.,
            known_fraction: 0.5,
            nearest_shift: 4.,
            start_support: 1.,
            end_support: 1.,
            ..Default::default()
        };
        for p in [Profile::Complete, Profile::Incomplete] {
            let d = call(&f, p, -6.);
            assert!(d.review && d.deferred && !d.core && !d.tail);
            assert!(!call(&f, p, -6.1).review);
            assert!(!call(&f, p, 9.).core);
            assert_eq!(
                d.labels(Caution::default()),
                "no_exact_chain,bracketing_paths"
            );
            f.bracketed = 0.;
            assert!(!call(&f, p, -5.).review);
            f.bracketed = 1.;
            f.missing_gap = 20.;
            assert!(!call(&f, p, 10.).review);
            f.missing_gap = 0.;
            f.noncanonical = 1.;
            assert!(!call(&f, p, -5.).review);
            f.noncanonical = 0.;
            f.guide_skip = 1.;
            assert!(!call(&f, p, 5.).review);
            f.guide_skip = 0.;
            let g = Decision::evaluate(&f, p, Caution::default(), true, 5., (-5., -3.));
            assert!(!g.review && g.score(9., true) < -1.);
        }
    }

    #[test]
    fn repeated_clean_novel_paths_need_distinct_ends_for_the_bonus() {
        let mut f = Features {
            n_novel: 1.,
            introns: 2.,
            exact: 2.,
            distinct_pairs: 2.,
            min_clean: 2.,
            frac_clean: 1.,
            both50: 1.,
            end25: 1.,
            nearest_shift: 4.,
            ..Default::default()
        };
        let test = |x: &Features| call(x, Profile::Complete, 0.).novel_bonus;
        assert_eq!(test(&f), 0.375);
        f.distinct_pairs = 1.;
        assert_eq!(test(&f), 0.);
        f.distinct_pairs = 2.;
        f.shifted_peak = 3.;
        assert_eq!(test(&f), 0.);
        f.shifted_peak = 2.;
        f.nearest_shift = 3.;
        assert_eq!(test(&f), 0.);
        f.nearest_shift = 10.;
        f.n_novel = 0.;
        assert_eq!(test(&f), 0.);
    }

    #[test]
    fn a_singleton_needs_a_second_warning_before_it_is_deferred() {
        let mut f = Features {
            exact: 1.,
            n_novel: 1.,
            introns: 2.,
            novel_usage: 0.009,
            nearest_shift: 31.,
            both50: 1.,
            end25: 1.,
            ..Default::default()
        };
        let test = |x: &Features| call(x, Profile::Complete, -4.);
        assert!(!test(&f).review && test(&f).fragile);
        assert!(call(&f, Profile::Complete, -3.).core);
        f.novel_usage = 0.01;
        assert!(test(&f).review);
        f.novel_usage = 0.001;
        f.min_clean = 1.;
        assert!(test(&f).review);
        f.min_clean = 0.;
        f.start_enrichment = 0.8;
        f.end_enrichment = 0.8;
        f.poly_a_signal = 1.;
        f.known_fraction = 0.5;
        f.end_support = 2.;
        assert!(test(&f).review);
        let d = call(&f, Profile::Complete, -5.5);
        assert!(d.review && d.tail && !d.core);
        assert!((1.0..1.125).contains(&d.score(10., false)));
        assert!(!call(&f, Profile::Complete, -5.51).review);
        f.guide_end_dist = 100.;
        f.poly_a_signal = 0.;
        assert!(!test(&f).review);
    }

    #[test]
    fn sparse_exception_and_directional_penalty_are_profile_specific() {
        let mut f = Features {
            exact: 2.,
            min_clean: 1.,
            nearest_shift: 31.,
            both50: 1.,
            end25: 1.,
            min_usage: 0.01,
            weakest_pair_usage: 0.01,
            ..Default::default()
        };
        assert!(!call(&f, Profile::Complete, -6.5).review);
        let broad = call(&f, Profile::Incomplete, -6.5);
        assert!(broad.review && broad.tail && !broad.core);
        assert_eq!(broad.labels(Caution::default()), "sparse_guide_review");
        f.skip_internal = 1.;
        assert!(!call(&f, Profile::Incomplete, -6.5).review);
        f.skip_internal = 0.;
        f.partial = 1.;
        f.longer5 = 10.;
        f.guide_start_dist = 51.;
        assert_eq!(call(&f, Profile::Incomplete, -2.).penalty, 1.);
        f.start_enrichment = 0.5;
        assert_eq!(call(&f, Profile::Incomplete, -2.).penalty, 0.);
        f.longer3 = 2.;
        f.guide_end_dist = 51.;
        assert_eq!(call(&f, Profile::Incomplete, -2.).penalty, 1.);
        f.poly_a_signal = 1.;
        assert_eq!(call(&f, Profile::Incomplete, -2.).penalty, 0.);
    }
}

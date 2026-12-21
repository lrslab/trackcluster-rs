//! Structural caution is a review decision, not a change to raw counts.
//! A competing parent must be a single observed molecule path. The strongest
//! observation is never assembled out of several alternative chains.
use super::{Features, Profile};

#[derive(Clone, Copy, Debug, Default)]
pub(super) struct Caution {
    pub fragment: bool,
    pub omission: bool,
    pub upstream: bool,
    pub unstable: bool,
    pub supported_alternative: bool,
    pub replicated_ends: bool,
    pub single_terminal_splice: bool,
}

impl Caution {
    pub fn from_features(v: &Features, profile: Profile) -> Self {
        let scale = v.exact.max(1.);
        let weak_ends = v.both50 < 2. || v.end25 < 3. || v.frac_end25 < 0.5;
        let end_marker = v.poly_a_signal > 0. || v.guide_end_dist <= 50.;
        let backed_end = end_marker && !weak_ends;
        let at_donor = v.at_donor >= 4. * scale;
        let cut_before_splice = at_donor || v.inside_exon >= 4. * scale;
        let contested = v.min_usage <= 2. / 3. || (at_donor && v.min_usage <= 0.8);
        // Known-only chains get a stronger check in annotation recovery.
        // In particular, a genuine alternative last exon can extend past
        // the competing donor. That observation alone is never a warning.
        let known_only = matches!(profile, Profile::Incomplete) && v.n_novel == 0.;
        let possible_fragment = cut_before_splice && !backed_end && (contested || known_only);
        // A shorter observed path can still end reproducibly without an
        // annotated 3-prime endpoint. Protect only a strict majority with
        // concentrated starts at a known 5-prime end and clean junctions.
        let anchored = possible_fragment
            && matches!(profile, Profile::Complete)
            && v.guide_start_dist <= 50.
            && v.start_enrichment >= 0.5
            && v.min_clean >= 2.
            && v.both50 >= 3.
            && v.frac_both50 > 0.5
            && v.end25 >= 3.
            && v.frac_end25 > 0.5;
        // A visible prefix with a dominant one-intron extension at the
        // observed end can be a recurrent truncation. A matching suffix
        // provides separate annotation evidence for a terminal structure.
        let single_terminal_splice =
            anchored && v.prefix > 0. && v.suffix == 0. && v.terminal3 as f32 >= 4. * scale;
        let replicated_ends = anchored && !single_terminal_splice;
        let fragment = possible_fragment && !replicated_ends;
        let omission =
            v.skip_internal >= 8. * scale && weak_ends && (v.min_usage <= 1. / 3. || known_only);
        let upstream = v.longer5 >= 8. * scale && v.start50 < 2. && v.guide_start_dist > 50.;
        // A true retained intron or alternative endpoint can be much rarer
        // than its fully spliced parent. Require evidence for every warning.
        // This permits a second look at the end of review, never in core.
        let supported_alternative = known_only
            && (fragment || omission)
            && !upstream
            && v.end25 > 0.
            && v.both50 > 0.
            && (!fragment || (v.partial > 0. && v.exact >= 2. && !contested))
            && (!omission || (v.guide_skip > 0. && v.min_usage > 1. / 3. && end_marker));
        Self {
            fragment,
            omission,
            upstream,
            supported_alternative,
            replicated_ends,
            single_terminal_splice,
            // Repeated noisy flanks affect the score. This rule cannot
            // exclude a candidate by itself or penalize a singleton.
            unstable: v.exact >= 3.
                && v.n_novel > 0.
                && v.min_clean == 0.
                && (v.noncanonical > 0. || v.min_usage <= 0.1 || v.nearest_shift <= 6.),
        }
    }

    pub fn deferred(self) -> bool {
        self.fragment || self.omission || self.upstream
    }

    pub fn labels(self) -> String {
        [
            (self.fragment, "competing_3prime_extension"),
            (self.omission, "competing_internal_splice"),
            (self.upstream, "competing_5prime_extension"),
            (self.unstable, "recurrent_weak_flanks"),
            (self.supported_alternative, "end_supported_alternative"),
            (self.replicated_ends, "replicated_ends"),
            (self.single_terminal_splice, "single_terminal_splice"),
        ]
        .into_iter()
        .filter_map(|(hit, label)| hit.then_some(label))
        .collect::<Vec<_>>()
        .join(",")
    }
}

pub(super) const REVIEW: f64 = 1.;
pub(super) const CORE: f64 = 2.;

/// Encode (tier, within-tier margin) as an order-preserving number. Use
/// f64 so adjacent f32 margins remain distinguishable after compression.
pub(super) fn priority_score(
    margin: f32,
    core: bool,
    review: bool,
    deferred: bool,
    gap: bool,
) -> f64 {
    let x = f64::from(margin);
    if gap {
        return -2. + x / (1. + x.max(0.));
    }
    let fraction = (1. + x / (1. + x.abs())) * 0.5;
    if core {
        CORE + fraction
    } else if review {
        let base = if deferred { REVIEW } else { REVIEW + 0.5 };
        base + 0.5 * fraction
    } else if deferred {
        -1. + fraction
    } else {
        fraction
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tier_priority_precedes_margin() {
        let mut last = f64::NEG_INFINITY;
        for (c, r, d, g) in [
            (false, false, false, true),
            (false, false, true, false),
            (false, false, false, false),
            (false, true, true, false),
            (false, true, false, false),
            (true, true, false, false),
        ] {
            for margin in [-200., -10., -0.5, 0., 0.5, 0.5_f32.next_up(), 10., 200.] {
                let score = priority_score(margin, c, r, d, g);
                assert!(score > last);
                assert_eq!(score >= CORE, c);
                assert_eq!(score >= REVIEW, r);
                last = score;
            }
        }
    }

    #[test]
    fn supported_alternatives_remain_below_ordinary_review() {
        let mut v = Features {
            exact: 2.,
            both50: 1.,
            end25: 1.,
            min_usage: 0.95,
            guide_end_dist: 80.,
            inside_exon: 8.,
            partial: 1.,
            ..Default::default()
        };
        let protected =
            |q: &Features| Caution::from_features(q, Profile::Incomplete).supported_alternative;
        assert!(protected(&v));
        assert!(!Caution::from_features(&v, Profile::Complete).supported_alternative);
        v.exact = 1.;
        assert!(!protected(&v));
        v.exact = 2.;
        v.min_usage = 0.5;
        assert!(!protected(&v));
        v.min_usage = 0.95;
        v.skip_internal = 16.;
        assert!(!protected(&v));
        v.guide_skip = 1.;
        assert!(!protected(&v));
        v.guide_end_dist = 50.;
        assert!(protected(&v));
        v.inside_exon = 0.;
        v.exact = 1.;
        assert!(protected(&v));
        v.both50 = 0.;
        assert!(!protected(&v));
        v.both50 = 1.;
        v.guide_start_dist = 51.;
        v.longer5 = 8.;
        assert!(!protected(&v));
        let end = priority_score(100., false, true, true, false);
        let regular = priority_score(-100., false, true, false, false);
        assert!((1.0..1.5).contains(&end) && end < regular && regular < 2.);
        assert!(priority_score(100., false, false, true, true) < -1.);
    }

    #[test]
    fn supported_ends_need_an_anchored_start_and_both_majorities() {
        let mut x = Features {
            exact: 5.,
            n_novel: 1.,
            at_donor: 24.,
            min_usage: 0.5,
            min_clean: 2.,
            guide_start_dist: 50.,
            guide_end_dist: 51.,
            start_enrichment: 0.5,
            end25: 3.,
            frac_end25: 0.6,
            both50: 3.,
            frac_both50: 0.6,
            ..Default::default()
        };
        let check = |v: &Features| Caution::from_features(v, Profile::Complete);
        assert!(!check(&x).deferred());
        assert_eq!(check(&x).labels(), "replicated_ends");
        x.prefix = 1.;
        x.n_novel = 0.;
        x.terminal3 = 19;
        assert!(check(&x).replicated_ends);
        x.terminal3 = 20;
        assert!(check(&x).deferred());
        assert_eq!(
            check(&x).labels(),
            "competing_3prime_extension,single_terminal_splice"
        );
        x.suffix = 1.;
        assert!(check(&x).replicated_ends);
        x.terminal3 = 0;
        x.prefix = 0.;
        x.suffix = 0.;
        let masked = Caution::from_features(&x, Profile::Incomplete);
        assert!(masked.fragment && !masked.replicated_ends);
        x.exact = 6.;
        x.frac_both50 = 0.5;
        x.frac_end25 = 0.5;
        assert!(check(&x).fragment);
        x.exact = 5.;
        x.frac_both50 = 0.6;
        assert!(check(&x).fragment);
        x.frac_end25 = 0.6;
        x.start_enrichment = 0.499;
        assert!(check(&x).fragment);
        x.start_enrichment = 0.5;
        x.guide_start_dist = 51.;
        assert!(check(&x).fragment);
        x.guide_start_dist = 50.;
        x.min_clean = 1.;
        assert!(check(&x).fragment);
        x.min_clean = 2.;
        x.end25 = 2.;
        assert!(check(&x).fragment);
        x.end25 = 3.;
        x.both50 = 2.;
        assert!(check(&x).fragment);
        x.both50 = 3.;
        x.poly_a_signal = 1.;
        assert_eq!(check(&x).labels(), "");
    }

    #[test]
    fn distinguish_ends_retention_and_truncation() {
        let mut x = Features {
            exact: 2.,
            inside_exon: 8.,
            min_usage: 0.8,
            guide_start_dist: 51.,
            guide_end_dist: 200.,
            ..Default::default()
        };
        let check = |v: &Features| Caution::from_features(v, Profile::Complete);
        assert!(!check(&x).deferred());
        assert!(Caution::from_features(&x, Profile::Incomplete).fragment);
        x.at_donor = 8.;
        assert!(check(&x).fragment);
        x.at_donor = 7.;
        x.min_usage = 0.5;
        assert!(check(&x).fragment);
        x.inside_exon = 0.;
        x.past_donor = 999.;
        assert!(!check(&x).deferred());
        x.skip_internal = 16.;
        assert!(!check(&x).omission);
        x.min_usage = 1. / 3.;
        assert!(check(&x).omission);
        x.longer5 = 16.;
        assert!(check(&x).upstream);
        x.start50 = 2.;
        assert!(!check(&x).upstream);
        x.exact = 3.;
        x.skip_internal = 24.;
        x.inside_exon = 12.;
        x.end25 = 3.;
        x.frac_end25 = 1.;
        x.both50 = 2.;
        x.poly_a_signal = 1.;
        assert!(!check(&x).deferred());
        x.n_novel = 1.;
        x.nearest_shift = 6.;
        assert!(check(&x).unstable);
        assert!(!check(&x).deferred());
        x.min_clean = 1.;
        assert!(!check(&x).unstable);
    }
}

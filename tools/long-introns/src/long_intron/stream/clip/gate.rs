//! Terminal extensions only. This branch cannot delete, shift or replace a
//! pre-existing junction, and never looks up a transcript when running alone.
use super::*;
use std::collections::BTreeSet;
type MotifKey = (String, bool, Gap);

#[derive(Default)]
pub(super) struct Gate {
    cache: BTreeMap<MotifKey, bool>,
}
impl Gate {
    fn canonical(&mut self, fa: &mut IndexedFasta, c: &str, neg: bool, j: Gap) -> Result<bool> {
        let key = (c.to_string(), neg, j);
        if let Some(v) = self.cache.get(&key) {
            return Ok(*v);
        }
        let motif = [
            fa.base(c, j.0)?,
            fa.base(c, j.0 + 1)?,
            fa.base(c, j.1 - 2)?,
            fa.base(c, j.1 - 1)?,
        ];
        let yes = motif == if neg { *b"CTAC" } else { *b"GTAG" };
        self.cache.insert(key, yes);
        Ok(yes)
    }
    #[allow(clippy::too_many_arguments)]
    pub(super) fn decide(
        &mut self,
        fa: &mut IndexedFasta,
        c: &str,
        neg: bool,
        old: &PathInfo,
        new: &PathInfo,
        limits: [u32; 3],
        db: &Catalog,
        guard: u32,
        d: &mut Call,
    ) -> Result<&'static str> {
        let [lower, upper, cut] = limits;
        if !new.aligned_exons || new.ops.iter().any(|&(_, v)| v == b'H') {
            return Ok("unusable_exon");
        }
        if new.hi <= old.lo || new.lo >= old.hi {
            return Ok("locus_or_strand");
        }
        d.removed = old
            .gaps
            .iter()
            .copied()
            .filter(|g| !new.gaps.contains(g))
            .collect();
        let added: Vec<_> = new
            .gaps
            .iter()
            .copied()
            .filter(|g| !old.gaps.contains(g))
            .collect();
        d.added = added
            .iter()
            .copied()
            .filter(|g| g.1 - g.0 > lower)
            .collect();
        if d.added.is_empty() {
            return Ok("no_new_long");
        }
        if !d.removed.is_empty() {
            return Ok("old_junction_change");
        }
        if new.lo > old.lo.saturating_add(8) || new.hi.saturating_add(8) < old.hi {
            return Ok("lost_core");
        }
        if d.added.iter().any(|g| g.1 - g.0 > upper) {
            return Ok("over_limit");
        }
        // In augment mode a known proposal that failed the guided gate cannot
        // bypass it through this route. With an empty catalog this is a no-op.
        if let Some(ix) = db.get(c, neg) {
            if d.added.iter().any(|j| ix.has(*j)) {
                return Ok("known_long");
            }
            if d.added.iter().any(|&j| ix.nearby(j, guard)) {
                return Ok("near_annotation");
            }
        }
        let gain = [
            i64::from(old.clips[0]) - i64::from(new.clips[0]),
            i64::from(old.clips[1]) - i64::from(new.clips[1]),
        ];
        d.gain = gain[0] + gain[1];
        if d.gain < 30 || gain.iter().any(|&g| g < -5) {
            return Ok("little_clip_gain");
        }
        let mut outside = [false, false];
        let mut anchored = [false, false];
        for &(l, r) in &added {
            let long = r - l > lower;
            if r <= old.lo.saturating_add(15) {
                if long {
                    outside[0] = true;
                    anchored[0] |= r.abs_diff(old.lo) <= 15;
                }
            } else if l.saturating_add(15) >= old.hi {
                if long {
                    outside[1] = true;
                    anchored[1] |= l.abs_diff(old.hi) <= 15;
                }
            } else {
                return Ok("new_internal");
            }
        }
        for i in 0..2 {
            if outside[i] && (!anchored[i] || old.clips[i] < cut || gain[i] < 30) {
                return Ok("not_clip_boundary");
            }
        }
        let (five, three) = if neg {
            (outside[1], outside[0])
        } else {
            (outside[0], outside[1])
        };
        d.edge = match (five, three) {
            (true, true) => "five,three",
            (true, false) => "five",
            (false, true) => "three",
            _ => return Ok("not_clip_boundary"),
        }
        .into();
        d.anchor = d.added.iter().map(|&g| new.anchor(g)).min().unwrap_or(0);
        if d.anchor < 12 {
            return Ok("weak_anchor");
        }
        for &j in &d.added {
            if !self.canonical(fa, c, neg, j)? {
                return Ok("noncanonical");
            }
        }
        Ok("proposed")
    }
}

#[derive(Clone, Default)]
pub(super) struct Votes {
    pub count: usize,
    first: Option<[u8; 16]>,
    pub diverse: bool,
}
impl Votes {
    fn add(&mut self, sig: [u8; 16]) {
        self.count += 1;
        if *self.first.get_or_insert(sig) != sig {
            self.diverse = true;
        }
    }
    fn reliable(&self, n: usize) -> bool {
        self.count >= n && self.diverse
    }
}
#[derive(Default)]
pub(super) struct Ballot {
    pub ids: Vec<usize>,
    pub signature: [u8; 16],
}
pub(super) struct Consensus {
    pub passed: Vec<bool>,
    pub before: Vec<Votes>,
    pub after: Vec<Votes>,
}
// Unique read IDs are checked on input. Reject a pile of identical sequences.
// If one read adds several long gaps, all need support *after* applying the
// other exclusions. Remove weakly connected proposals until stable.
pub(super) fn consensus(rows: &[Ballot], size: usize, minimum: usize) -> Consensus {
    let mut sites = vec![Votes::default(); size];
    let mut passed = vec![true; rows.len()];
    for r in rows {
        for &s in &r.ids {
            sites[s].add(r.signature);
        }
    }
    let before = sites.clone();
    let mut weak: BTreeSet<_> = sites
        .iter()
        .enumerate()
        .filter_map(|(i, v)| (!v.reliable(minimum)).then_some(i))
        .collect();
    while !weak.is_empty() {
        let mut affected = BTreeSet::new();
        for (ok, row) in passed.iter_mut().zip(rows) {
            if *ok && row.ids.iter().any(|i| weak.contains(i)) {
                *ok = false;
                affected.extend(row.ids.iter().copied());
            }
        }
        if affected.is_empty() {
            break;
        }
        for &i in &affected {
            sites[i] = Votes::default();
        }
        for (&ok, row) in passed.iter().zip(rows) {
            if ok {
                for &i in &row.ids {
                    if affected.contains(&i) {
                        sites[i].add(row.signature);
                    }
                }
            }
        }
        weak = affected
            .into_iter()
            .filter(|&i| sites[i].count > 0 && !sites[i].reliable(minimum))
            .collect();
    }
    Consensus {
        passed,
        before,
        after: sites,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn row(ids: &[usize], v: u8) -> Ballot {
        Ballot {
            ids: ids.to_vec(),
            signature: [v; 16],
        }
    }
    #[test]
    fn consensus_prunes_weak_shared_and_duplicate_sequences() {
        let x = [
            row(&[0], 1),
            row(&[0], 2),
            row(&[0, 1], 2),
            row(&[2], 3),
            row(&[2], 3),
            row(&[2], 3),
            row(&[3], 4),
            row(&[3], 5),
            row(&[3], 5),
        ];
        let c = consensus(&x, 4, 3);
        assert_eq!(
            c.passed,
            [false, false, false, false, false, false, true, true, true]
        );
        assert_eq!(c.before[0].count, 3);
        assert_eq!(c.after[0].count, 0);
        assert_eq!(c.after[3].count, 3);
    }
    #[test]
    fn guard_is_strand_and_both_end_specific() {
        let mut db = Catalog::default();
        let ix = &mut db.chrom.entry("test".into()).or_default()[0];
        ix.fixture((200, 300200), "test");
        assert!(ix.nearby((198, 300200), 2));
        assert!(ix.nearby((202, 300198), 2));
        assert!(!ix.nearby((198, 300200), 0));
        assert!(!ix.nearby((198, 300203), 2));
        assert!(!db.get("test", true).unwrap().nearby((200, 300200), 2));
    }
}

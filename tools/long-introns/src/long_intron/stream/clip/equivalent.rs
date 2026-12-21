//! A long alignment may use the wrong copy of a duplicated exon, even at high
//! MAPQ. Test one adjacent exon at a time. The entire proposed exon and both
//! outside splice boundaries stay fixed in sequence. No annotation is read.
use super::*;
type Flanks = (Option<u32>, Gap, Option<u32>);
type Key = (String, bool, Flanks);
const MIN_GAP: u32 = 20;
const CHUNK: u32 = 2_000_000;

#[derive(Default)]
pub(super) struct Copies {
    memo: BTreeMap<Key, Option<Gap>>,
}
impl Copies {
    fn other(
        &mut self,
        fa: &mut IndexedFasta,
        c: &str,
        neg: bool,
        context: Flanks,
        max: u32,
    ) -> Result<Option<Gap>> {
        let key = (c.to_owned(), neg, context);
        if let Some(slot) = self.memo.get(&key) {
            return Ok(*slot);
        }
        let ans = alternative(fa, c, neg, context, max)?;
        self.memo.insert(key, ans);
        Ok(ans)
    }
    pub(super) fn check(
        &mut self,
        fa: &mut IndexedFasta,
        c: &str,
        neg: bool,
        path: &PathInfo,
        added: &[Gap],
        max: u32,
    ) -> Result<Option<(Gap, Gap)>> {
        let gs = &path.gaps;
        for i in 0..=gs.len() {
            let prev = i.checked_sub(1).map(|k| gs[k]);
            let next = gs.get(i).copied();
            if !prev.is_some_and(|g| added.contains(&g))
                && !next.is_some_and(|g| added.contains(&g))
            {
                continue;
            }
            let l = prev.map(|g| g.0);
            let r = next.map(|g| g.1);
            let start = prev.map_or(path.lo, |g| g.1);
            let stop = next.map_or(path.hi, |g| g.0);
            ensure!(stop > start, "empty adjacent exon");
            // Terminal read ends vary. Cache a necessary short match so we
            // rarely scan a large interval once per distinct terminus.
            if stop - start > 24 && (l.is_none() || r.is_none()) {
                let part = if l.is_none() {
                    (stop - 24, stop)
                } else {
                    (start, start + 24)
                };
                if self.other(fa, c, neg, (l, part, r), max)?.is_none() {
                    continue;
                }
            }
            let exon = (start, stop);
            if let Some(alt) = self.other(fa, c, neg, (l, exon, r), max)? {
                return Ok(Some((exon, alt)));
            }
        }
        Ok(None)
    }
}
fn alternative(
    fa: &mut IndexedFasta,
    c: &str,
    neg: bool,
    ctx: Flanks,
    max: u32,
) -> Result<Option<Gap>> {
    let (l, (start, stop), r) = ctx;
    let length = stop - start;
    let left = if l.is_some() { 2 } else { 0 };
    let right = if r.is_some() { 2 } else { 0 };
    let chrom = u32::try_from(fa.length(c)?)?;
    let mut low = left;
    let Some(mut high) = chrom.checked_sub(length + right) else {
        return Ok(None);
    };
    let (donor, acceptor) = if neg { (b"CT", b"AC") } else { (b"GT", b"AG") };
    if let Some(x) = l {
        if start - x < 2 || [fa.base(c, x)?, fa.base(c, x + 1)?] != *donor {
            return Ok(None);
        }
        low = low.max(x.saturating_add(MIN_GAP));
        high = high.min(x.saturating_add(max));
    }
    if let Some(y) = r {
        if y - stop < 2 || [fa.base(c, y - 2)?, fa.base(c, y - 1)?] != *acceptor {
            return Ok(None);
        }
        low = low.max(y.saturating_sub(max).saturating_sub(length));
        let Some(last) = y.checked_sub(MIN_GAP).and_then(|n| n.checked_sub(length)) else {
            return Ok(None);
        };
        high = high.min(last);
    }
    if high < low {
        return Ok(None);
    }
    let body = fa.read_interval(c, start, stop)?;
    if !body.iter().all(|x| b"ACGT".contains(x)) {
        return Ok(None);
    }
    let mut query = Vec::with_capacity(body.len() + 4);
    if l.is_some() {
        query.extend_from_slice(acceptor);
    }
    query.extend_from_slice(&body);
    if r.is_some() {
        query.extend_from_slice(donor);
    }
    let word = std::str::from_utf8(&query)?;
    // Search before and after the present start separately, including
    // overlapping copies. Candidate coordinates are half-open.
    for (mut lo, hi) in [
        (low, high.saturating_add(1).min(start)),
        (low.max(start.saturating_add(1)), high.saturating_add(1)),
    ] {
        while lo < hi {
            let end = hi.min(lo.saturating_add(CHUNK));
            let seq = fa.read_interval(c, lo - left, end - 1 + length + right)?;
            if let Some(i) = std::str::from_utf8(&seq)?.find(word) {
                let alt = lo + i as u32;
                return Ok(Some((alt, alt + length)));
            }
            lo = end;
        }
    }
    Ok(None)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn exact_copy_is_ambiguous_but_one_different_base_is_not() {
        let dir = std::env::temp_dir().join(format!(
            "tc-rs-copy-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        fs::create_dir(&dir).unwrap();
        let path = dir.join("ref.fa");
        for neg in [false, true] {
            for mismatch in [false, true] {
                let mut genome = vec![b'T'; 900];
                let (donor, acceptor) = if neg { (b"CT", b"AC") } else { (b"GT", b"AG") };
                genome[100..102].copy_from_slice(donor);
                genome[618..620].copy_from_slice(acceptor);
                for at in [150, 400] {
                    genome[at - 2..at].copy_from_slice(acceptor);
                    genome[at..at + 30].copy_from_slice(b"TGTACGTCTAGCATGCCATTCGGTTACGTT");
                    genome[at + 30..at + 32].copy_from_slice(donor);
                }
                if mismatch {
                    genome[155] = b'A';
                }
                fs::write(
                    &path,
                    format!(">X\n{}\n", std::str::from_utf8(&genome).unwrap()),
                )
                .unwrap();
                fs::write(dir.join("ref.fa.fai"), "X\t900\t3\t900\t901\n").unwrap();
                let mut fa = IndexedFasta::open(&path).unwrap();
                let mut copies = Copies::default();
                let want = (!mismatch).then_some(((400, 430), (150, 180)));
                for cg in ["50=300N30=190N50=", "50=300N30="] {
                    let model = PathInfo::parse("51", cg).unwrap();
                    assert_eq!(
                        copies
                            .check(&mut fa, "X", neg, &model, &[(100, 400)], 600)
                            .unwrap(),
                        want
                    );
                }
                let model = PathInfo::parse("401", "30=190N50=").unwrap();
                assert_eq!(
                    copies
                        .check(&mut fa, "X", neg, &model, &[(430, 620)], 600)
                        .unwrap(),
                    want
                );
            }
        }
        fs::remove_dir_all(&dir).unwrap();
    }
}

//! All coordinates in this module are genomic, zero-based, half-open.
//! No expression, sample group, truth table or fold-specific hidden sites are used.
use anyhow::{ensure, Context, Result};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::io::{BufWriter, Write};
use std::path::Path;

use trackcluster_rs::model::Strand;
pub(super) type Gap = (u32, u32);
type Sites = BTreeMap<u32, Vec<Gap>>;
type Ops = Vec<(u32, u8)>;

pub(super) fn show(xs: impl IntoIterator<Item = Gap>) -> String {
    let x: Vec<_> = xs.into_iter().map(|(a, b)| format!("{a}-{b}")).collect();
    if x.is_empty() {
        ".".into()
    } else {
        x.join(",")
    }
}

#[derive(Default)]
pub(super) struct Index {
    known: HashSet<Gap>,
    long: BTreeMap<Gap, BTreeSet<String>>,
    left: Sites,
    right: Sites,
}

#[derive(Default)]
pub(super) struct Catalog {
    pub(super) chrom: HashMap<String, [Index; 2]>,
    pub(super) ends: BTreeMap<String, u32>,
    pub(super) sites: usize,
}

impl Catalog {
    pub(super) fn load(bed: &Path, guide: &Path, limit: u32, ceiling: u32) -> Result<Self> {
        let mut r = Self::default();
        let mut w = BufWriter::new(std::fs::File::create(guide)?);
        for tx in trackcluster_rs::io::bed::read_bed12(bed)? {
            let mut tx = tx?;
            let neg = match tx.strand {
                Strand::Plus => false,
                Strand::Minus => true,
                _ => anyhow::bail!("unstranded reference {}", tx.name),
            };
            let ix = &mut r.chrom.entry(tx.chrom.clone()).or_default()[usize::from(neg)];
            let end = r.ends.entry(tx.chrom.clone()).or_default();
            *end = (*end).max(tx.tx_end.get());
            for gap in tx.introns() {
                let j = (gap.start.get(), gap.end.get());
                ix.known.insert(j);
                if j.1 - j.0 <= limit || j.1 - j.0 > ceiling {
                    continue;
                }
                let gene=tx.metadata().gene_id().with_context(||format!("{} has a long intron but no gene ID. Supply a TC BED12+8 reference (gene in field 18)",tx.name))?;
                let genes = ix.long.entry(j).or_default();
                if genes.is_empty() {
                    ix.left.entry(j.0).or_default().push(j);
                    ix.right.entry(j.1).or_default().push(j);
                    r.sites += 1;
                }
                genes.insert(gene.to_string());
            }
            if tx.exons.len() > 1 {
                tx.extra_fields.clear();
                tx.thick_start = tx.tx_start;
                tx.thick_end = tx.tx_end;
                trackcluster_rs::io::bed::write_bed12_to_writer(&mut w, std::iter::once(&tx))?;
            }
        }
        w.flush()?;
        ensure!(!r.chrom.is_empty(), "empty reference");
        Ok(r)
    }
    pub(super) fn get(&self, c: &str, neg: bool) -> Option<&Index> {
        self.chrom.get(c).map(|v| &v[usize::from(neg)])
    }
}

#[derive(Debug)]
pub(super) struct PathInfo {
    pub(super) lo: u32,
    pub(super) hi: u32,
    pub(super) ops: Ops,
    pub(super) gaps: Vec<Gap>,
    pub(super) clips: [u32; 2],
    pub(super) aligned_exons: bool,
    pub(super) query: u32,
}

impl PathInfo {
    pub(super) fn parse(start: &str, cigar: &str) -> Result<Self> {
        let lo = start
            .parse::<u32>()?
            .checked_sub(1)
            .context("missing alignment position")?;
        let mut p = lo;
        let mut ops = Vec::new();
        let mut gaps = Vec::new();
        let (mut n, mut query) = (0u32, 0u32);
        let (mut anchor, mut valid) = (false, true);
        for b in cigar.bytes() {
            if b.is_ascii_digit() {
                n = n
                    .checked_mul(10)
                    .and_then(|x| x.checked_add((b - b'0') as u32))
                    .context("CIGAR overflow")?;
                continue;
            }
            ensure!(n > 0 && b"MIDNSHP=X".contains(&b), "bad CIGAR {cigar}");
            if b"M=XIS".contains(&b) {
                query = query.checked_add(n).context("query length overflow")?;
            }
            if b"M=X".contains(&b) {
                anchor = true;
            }
            if b"M=XND".contains(&b) {
                let end = p.checked_add(n).context("coordinate overflow")?;
                if b == b'N' {
                    valid &= anchor;
                    anchor = false;
                    gaps.push((p, end));
                }
                p = end;
            }
            ops.push((n, b));
            n = 0;
        }
        ensure!(n == 0 && !ops.is_empty(), "invalid CIGAR {cigar}");
        let clip = |op: Option<&(u32, u8)>| {
            if let Some(&(size, b'S')) = op {
                size
            } else {
                0
            }
        };
        let clips = [clip(ops.first()), clip(ops.last())];
        Ok(Self {
            lo,
            hi: p,
            ops,
            gaps,
            clips,
            aligned_exons: valid && anchor,
            query,
        })
    }
    fn flank<'a>(it: impl Iterator<Item = &'a (u32, u8)>) -> u32 {
        let (mut matches, mut left) = (0, 15);
        for &(n, op) in it {
            if b"NSHP".contains(&op) || left == 0 {
                break;
            }
            let take = n.min(left);
            if op == b'=' {
                matches += take;
            }
            left -= take;
        }
        matches
    }
    pub(super) fn anchor(&self, j: Gap) -> u32 {
        let Some(i) = self.gaps.iter().position(|&z| z == j) else {
            return 0;
        };
        let Some((k, _)) = self
            .ops
            .iter()
            .enumerate()
            .filter(|(_, o)| o.1 == b'N')
            .nth(i)
        else {
            return 0;
        };
        Self::flank(self.ops[..k].iter().rev()).min(Self::flank(self.ops[k + 1..].iter()))
    }
    pub(super) fn standard_cigar(&self) -> String {
        let mut s = String::new();
        let mut run = 0u64;
        for &(n, op) in &self.ops {
            if b"MX=".contains(&op) {
                run += u64::from(n);
                continue;
            }
            if run > 0 {
                s.push_str(&format!("{run}M"));
                run = 0;
            }
            s.push_str(&format!("{n}{}", op as char));
        }
        if run > 0 {
            s.push_str(&format!("{run}M"));
        }
        s
    }
}
#[derive(Default)]
pub(super) struct Hits {
    pub(super) left: BTreeSet<Gap>,
    pub(super) right: BTreeSet<Gap>,
    pub(super) internal: BTreeSet<Gap>,
}
impl Hits {
    pub(super) fn any(&self) -> bool {
        !self.left.is_empty() || !self.right.is_empty() || !self.internal.is_empty()
    }
    pub(super) fn all(&self) -> BTreeSet<Gap> {
        self.left
            .iter()
            .chain(&self.right)
            .chain(&self.internal)
            .copied()
            .collect()
    }
}
fn overlap(a: Gap, b: Gap) -> bool {
    a.0 < b.1 && b.0 < a.1
}
impl Index {
    pub(super) fn has(&self, j: Gap) -> bool {
        self.known.contains(&j)
    }
    pub(super) fn nearby(&self, j: Gap, pad: u32) -> bool {
        if pad == 0 {
            return false;
        }
        (j.0.saturating_sub(pad)..=j.0.saturating_add(pad)).any(|l| {
            (j.1.saturating_sub(pad)..=j.1.saturating_add(pad))
                .any(|r| self.known.contains(&(l, r)))
        })
    }
    pub(super) fn active(&self) -> bool {
        !self.long.is_empty()
    }
    pub(super) fn choose(&self, old: &PathInfo) -> Hits {
        let mut hits = Hits::default();
        let near = |sites: &Sites, x: u32, out: &mut BTreeSet<Gap>| {
            for (_, v) in sites.range(x.saturating_sub(15)..=x.saturating_add(15)) {
                out.extend(v.iter().filter(|j| !old.gaps.contains(j)).copied());
            }
        };
        if old.clips[0] >= 15 {
            near(&self.right, old.lo, &mut hits.left);
        }
        if old.clips[1] >= 15 {
            near(&self.left, old.hi, &mut hits.right);
        }
        for &(a, b) in &old.gaps {
            near(&self.left, a, &mut hits.internal);
            near(&self.right, b, &mut hits.internal);
        }
        // A fragmented intron need not retain either canonical boundary.
        if !old.gaps.is_empty() && old.hi - old.lo >= 24 {
            for (_, v) in self.left.range((old.lo + 12)..=(old.hi - 12)) {
                for &j in v {
                    if j.1 > old.hi - 12 || old.gaps.contains(&j) {
                        continue;
                    }
                    let matched = |k: &Gap| overlap(*k, j);
                    if old.gaps.iter().any(matched)
                        && !old
                            .gaps
                            .iter()
                            .filter(|k| matched(k))
                            .any(|k| self.known.contains(k))
                    {
                        hits.internal.insert(j);
                    }
                }
            }
        }
        hits
    }
}
#[derive(Default)]
pub(super) struct Call {
    pub(super) gene: String,
    pub(super) edge: String,
    pub(super) added: Vec<Gap>,
    pub(super) removed: Vec<Gap>,
    pub(super) anchor: u32,
    pub(super) gain: i64,
}
impl Index {
    pub(super) fn judge(
        &self,
        old: &PathInfo,
        new: &PathInfo,
        neg: bool,
        limit: u32,
        d: &mut Call,
    ) -> &'static str {
        if !new.aligned_exons || new.ops.iter().any(|&(_, b)| b == b'H') {
            return "unusable_exon";
        }
        let hits = self.choose(old);
        let is_new = |j: &&Gap| !old.gaps.contains(j);
        d.added = new
            .gaps
            .iter()
            .filter(is_new)
            .filter(|j| j.1 - j.0 > limit)
            .copied()
            .collect();
        if d.added.is_empty() {
            return "no_new_long";
        }
        let found = |s: &BTreeSet<Gap>| d.added.iter().any(|j| s.contains(j));
        let internal = found(&hits.internal);
        let (five, three) = if neg {
            (&hits.right, &hits.left)
        } else {
            (&hits.left, &hits.right)
        };
        let mut edge = Vec::new();
        if found(five) {
            edge.push("five");
        }
        if found(three) {
            edge.push("three");
        }
        if internal {
            edge.push("internal");
        }
        if edge.is_empty() {
            return "not_predicted_boundary";
        }
        d.edge = edge.join(",");
        let Some(mut genes) = self.long.get(&d.added[0]).cloned() else {
            return "other_long_junction";
        };
        for j in &d.added[1..] {
            let Some(g) = self.long.get(j) else {
                return "other_long_junction";
            };
            genes.retain(|gene| g.contains(gene));
        }
        if genes.len() != 1 {
            return "gene_ambiguity";
        }
        d.gene = genes.into_iter().next().expect("one gene");
        d.anchor = d.added.iter().map(|&j| new.anchor(j)).min().unwrap_or(0);
        d.gain =
            i64::from(old.clips.iter().sum::<u32>()) - i64::from(new.clips.iter().sum::<u32>());
        d.removed = old
            .gaps
            .iter()
            .filter(|j| !new.gaps.contains(j))
            .copied()
            .collect();
        if d.anchor < 12 {
            return "weak_anchor";
        }
        if d.gain < -5 {
            return "shorter_query_alignment";
        }
        if !internal && d.gain < 12 {
            return "little_terminal_gain";
        }
        if d.removed.iter().any(|k| self.known.contains(k)) {
            return "annotated_loss";
        }
        if d.removed
            .iter()
            .any(|&k| !d.added.iter().any(|&j| overlap(k, j)))
        {
            return "other_old_junction_loss";
        }
        if new.gaps.iter().filter(is_new).any(|&j| {
            j.1 - j.0 <= limit
                && j.0 >= old.lo
                && j.1 <= old.hi
                && !d.removed.iter().any(|&k| overlap(k, j))
        }) {
            return "new_unrelated_internal";
        }
        "replace"
    }
}

#[cfg(test)]
impl Index {
    pub(super) fn fixture(&mut self, j: Gap, g: &str) {
        self.known.insert(j);
        if j.1 - j.0 > 200000 {
            self.long.entry(j).or_default().insert(g.to_string());
            self.left.entry(j.0).or_default().push(j);
            self.right.entry(j.1).or_default().push(j);
        }
    }
}

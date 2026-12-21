//! Assignment-independent skipped exon counts. A single read must span both
//! consecutive introns to count as inclusion. A deletion or two one-sided reads
//! cannot substitute for a splice. All coordinates increase in reference order.
use super::{matches, writer, Assignment, Catalog, Chain, Gap, Locus, Scan};
use anyhow::Result;
use noodles_sam::alignment::record::cigar::op::{Kind, Op};
use std::{
    collections::{BTreeMap, HashMap},
    io::Write,
    path::Path,
};

#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd, Hash)]
enum Arm {
    Skip(Gap),
    Include(Gap, Gap),
}

impl Arm {
    fn in_chain(self, k: &Chain) -> bool {
        match self {
            Self::Skip(g) => k.1.binary_search(&g).is_ok(),
            Self::Include(a, b) => {
                k.1.binary_search(&a)
                    .is_ok_and(|i| k.1.get(i + 1) == Some(&b))
            }
        }
    }
}

fn paths(k: &Chain) -> impl Iterator<Item = Arm> + '_ {
    k.1.iter()
        .copied()
        .map(Arm::Skip)
        .chain(k.1.windows(2).map(|p| Arm::Include(p[0], p[1])))
}

#[derive(Default)]
pub(super) struct Strict(HashMap<Locus, HashMap<Arm, usize>>);
impl Strict {
    // CIGAR anchor length only. M and X do not guarantee base identity.
    pub(super) fn observe(&mut self, k: &Chain, ops: &[Op]) {
        let data = self.0.entry(k.0.clone()).or_default();
        let mut prev = None;
        let mut introns = k.1.iter().copied();
        let ok = |op: &Op| matches(op.kind()) && op.len() >= 12;
        for (i, op) in ops.iter().enumerate() {
            if op.kind() != Kind::Skip {
                continue;
            }
            let Some(g) = introns.next() else { break };
            if i > 0 && ok(&ops[i - 1]) && ops.get(i + 1).is_some_and(ok) {
                *data.entry(Arm::Skip(g)).or_default() += 1;
                if let Some(a) = prev {
                    *data.entry(Arm::Include(a, g)).or_default() += 1;
                }
                prev = Some(g);
            } else {
                // A weak intermediate junction may not join two distant anchors.
                prev = None;
            }
        }
    }
}

#[derive(Default, Clone, Copy)]
struct Counts {
    annotated: bool,
    raw: usize,
    strict: usize,
    native_match: usize,
    final_match: usize,
    unassigned: usize,
    model_total: usize,
}
impl Counts {
    fn other(self) -> usize {
        self.raw - self.final_match - self.unassigned
    }
}

// Keep direct molecular evidence separate from assignments of reads that end
// before the event. A slot can be absent in both native and filtered output.
pub(super) fn report(
    dir: &Path,
    known: &Catalog,
    scan: &Scan,
    keys: &[Chain],
    slots: &[Assignment],
) -> Result<()> {
    let mut data: BTreeMap<&Locus, HashMap<Arm, Counts>> = BTreeMap::new();
    for k in &known.known {
        let group = data.entry(&k.0).or_default();
        for a in paths(k) {
            group.entry(a).or_default().annotated = true;
        }
    }
    let mut totals = vec![0usize; keys.len()];
    for i in slots.iter().filter_map(|s| s.new) {
        totals[i] += 1;
    }
    for (k, n) in keys.iter().zip(totals) {
        if n == 0 {
            continue;
        }
        let group = data.entry(&k.0).or_default();
        for a in paths(k) {
            group.entry(a).or_default().model_total += n;
        }
    }
    for (k, e) in &scan.all {
        let group = data.entry(&k.0).or_default();
        let mut old = HashMap::<usize, usize>::new();
        let mut new = HashMap::<usize, usize>::new();
        let mut missing = 0;
        for &(_, _, _, slot) in &e.reads {
            if let Some(idx) = slot {
                let s = &slots[idx];
                *old.entry(s.old).or_default() += 1;
                if let Some(j) = s.new {
                    *new.entry(j).or_default() += 1;
                    continue;
                }
            }
            missing += 1;
        }
        for a in paths(k) {
            let hit = |m: &HashMap<usize, usize>| -> usize {
                m.iter()
                    .filter(|(j, _)| keys[**j].0 == k.0 && a.in_chain(&keys[**j]))
                    .map(|(_, n)| *n)
                    .sum()
            };
            let c = group.entry(a).or_default();
            c.raw += e.reads.len();
            c.native_match += hit(&old);
            c.final_match += hit(&new);
            c.unassigned += missing;
        }
    }
    let mut out = writer(dir, "cassette_events.tsv")?;
    writeln!(out,"chrom\tstrand\tskip_start\texon_start\texon_end\tskip_end\tincluded_paths\tannotated_skip\tannotated_include\tskip_raw\tinclude_raw\tskip_strict\tinclude_strict\tskip_native_match\tinclude_native_match\tskip_final_match\tinclude_final_match\tskip_unassigned\tinclude_unassigned\tskip_final_other\tinclude_final_other\tskip_model_total\tinclude_model_total")?;
    for (locus, mut group) in data {
        if let Some(strict) = scan.strict_events.0.get(locus) {
            for (a, &n) in strict {
                let c = group.entry(*a).or_default();
                anyhow::ensure!(n <= c.raw, "invalid cassette anchor count");
                c.strict = n;
            }
        }
        let mut rows = Vec::new();
        let mut multiplicity = HashMap::new();
        for (&arm, inc) in &group {
            let Arm::Include((l, x), (y, r)) = arm else {
                continue;
            };
            let s = group.get(&Arm::Skip((l, r))).copied().unwrap_or_default();
            // Report covered annotated internal exons, including genuine measured
            // zeros. For a previously unseen inclusion require an observed pair
            // plus a skipped junction either observed or visible in the reference.
            if s.raw + inc.raw == 0
                || (!inc.annotated && (inc.raw == 0 || (s.raw == 0 && !s.annotated)))
            {
                continue;
            }
            *multiplicity.entry((l, r)).or_insert(0usize) += 1;
            rows.push(((l, x, y, r), s, *inc));
        }
        rows.sort_unstable_by_key(|x| x.0);
        for ((l, x, y, r), s, i) in rows {
            writeln!(out,"{}\t{}\t{l}\t{x}\t{y}\t{r}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                locus.0,locus.1.as_char(),multiplicity[&(l,r)],u8::from(s.annotated),u8::from(i.annotated),
                s.raw,i.raw,s.strict,i.strict,s.native_match,i.native_match,s.final_match,i.final_match,
                s.unassigned,i.unassigned,s.other(),i.other(),s.model_total,i.model_total)?;
        }
    }
    out.flush()?;
    Ok(())
}

//! Optional structural audit. Only the annotation supplied to this run can excuse a
//! noncanonical intron. Raw-chain evidence is computed before taking any filter decision.
use crate::cli::refine_isoforms::{Args, LibraryType, Preset};
use crate::identity::{gene_id, novel_isoform_id};
use crate::io::{bed, fasta::IndexedFasta};
use crate::model::{Bed12Attrs, Interval, Strand, Transcript};
use anyhow::{ensure, Context, Result};
use noodles_sam::alignment::record::cigar::op::Kind;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

type Gap = (u32, u32);
type Locus = (String, Strand);
type Site = (Locus, Gap);
mod cassette;
mod chain_ends;
mod chain_review;
mod recurrence;
pub(crate) use chain_ends::end_manifests;
pub(crate) use recurrence::{recurrence_manifests, valid_sample_id, RECURRENCE_VERSION};
mod library_report;
pub(crate) use library_report::fragment_policy;
#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
struct Chain(Locus, Vec<Gap>);
impl Chain {
    fn from(t: &Transcript) -> Self {
        Self(
            (t.chrom.clone(), t.strand),
            t.intron_intervals()
                .map(|i| (i.start.get(), i.end.get()))
                .collect(),
        )
    }
    fn minus(&self) -> bool {
        self.0 .1 == Strand::Minus
    }
    fn text(&self) -> String {
        format!(
            "{}:{}:{}",
            self.0 .0,
            self.0 .1.as_char(),
            self.1
                .iter()
                .map(|(l, r)| format!("{l}-{r}"))
                .collect::<Vec<_>>()
                .join(",")
        )
    }
    fn ends(&self, t: &Transcript) -> (u32, u32) {
        if self.minus() {
            (t.tx_end.get(), t.tx_start.get())
        } else {
            (t.tx_start.get(), t.tx_end.get())
        }
    }
    fn donor(&self, g: Gap) -> u32 {
        if self.minus() {
            g.1
        } else {
            g.0
        }
    }
    fn candidate(&self, gene: &str, ends: (u32, u32)) -> Result<Transcript> {
        let (lo, hi) = if self.minus() { (ends.1, ends.0) } else { ends };
        let mut x = lo;
        let mut exons = Vec::with_capacity(self.1.len() + 1);
        for &(l, r) in &self.1 {
            ensure!(l > x && r > l, "invalid recovered intron");
            exons.push(Interval::new(x.into(), l.into())?);
            x = r;
        }
        ensure!(x < hi, "invalid recovered last exon");
        exons.push(Interval::new(x.into(), hi.into())?);
        let n = exons.len();
        let mut t = Transcript::new(
            self.0 .0.clone(),
            self.0 .1,
            lo.into(),
            hi.into(),
            "candidate".into(),
            exons,
            Bed12Attrs {
                score: 0,
                thick_start: 0.into(),
                thick_end: 0.into(),
                item_rgb: "0".into(),
                extra_fields: Vec::new(),
            },
        )?;
        t.metadata_mut().set_gene_id(gene);
        t.metadata_mut().set_transcript_type("isoform_novel");
        t.metadata_mut().set_exon_frames("-1,".repeat(n));
        t.name = novel_isoform_id(&t);
        Ok(t)
    }
}
#[derive(Default, Debug, Clone, Copy)]
struct Anchor {
    exact2: usize,
    exact5: usize,
    exact8: usize,
    close: usize,
}
#[derive(Default)]
struct Evidence {
    // Genomic coordinates of the 5' and 3' ends, 3' clip size, assignment table index.
    reads: Vec<(u32, u32, u32, Option<usize>)>,
    novel: BTreeMap<Gap, Anchor>,
    bad_motif: bool,
    tail_a: usize,
    deletions: BTreeMap<Gap, usize>,
}
#[derive(Default)]
struct Catalog {
    known: HashSet<Chain>,
    gaps: HashSet<Site>,
    at_donor: HashMap<(Locus, u32), Vec<Gap>>,
}
impl Catalog {
    fn add(&mut self, k: Chain) {
        for &g in &k.1 {
            if self.gaps.insert((k.0.clone(), g)) {
                self.at_donor
                    .entry((k.0.clone(), k.donor(g)))
                    .or_default()
                    .push(g);
            }
        }
        self.known.insert(k);
    }
}
#[derive(Default)]
struct Scan {
    all: HashMap<Chain, Evidence>,
    strict_events: cassette::Strict,
    // Only for the optional endpoint panel. Keyed by the original local slot.
    tail_slots: HashSet<usize>,
    // Local, native, primary MAPQ>=20 records only. No peer can supply a read.
    recurrence_slots: HashSet<usize>,
    // Additional endpoints for PCR-cDNA reporting only. Never used in a filter decision.
    report_only: HashMap<Chain, Vec<(u32, u32)>>,
    clips: HashMap<Chain, Evidence>,
    local_max: HashMap<Site, usize>,
    donor_depth: HashMap<(Locus, u32), usize>,
    acceptor_depth: HashMap<(Locus, u32), usize>,
    invalid: usize,
    primary: usize,
}
fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        _ => b'N',
    }
}
fn bases(f: &mut IndexedFasta, c: &str, x: u32, n: u32) -> Result<Vec<u8>> {
    (0..n)
        .map(|i| f.base(c, x.checked_add(i).context("base overflow")?))
        .collect()
}
fn context(f: &mut IndexedFasta, l: &Locus, g: Gap) -> Result<(bool, [u8; 16])> {
    let (a, b) = g;
    let mut flank = [b'N'; 16];
    if b - a < 4 {
        return Ok((false, flank));
    }
    let mut motif = bases(f, &l.0, a, 2)?;
    motif.extend(bases(f, &l.0, b - 2, 2)?);
    if l.1 == Strand::Minus {
        motif.reverse();
        motif.iter_mut().for_each(|b| *b = complement(*b));
    }
    let span = f.length(&l.0)?;
    for i in 0..8u32 {
        if a > i {
            flank[7 - i as usize] = f.base(&l.0, a - i - 1)?;
        }
        if u64::from(b) + u64::from(i) < span {
            flank[8 + i as usize] = f.base(&l.0, b + i)?;
        }
    }
    Ok((
        matches!(motif.as_slice(), b"GTAG" | b"GCAG" | b"ATAC"),
        flank,
    ))
}

fn matches(b: Kind) -> bool {
    matches!(
        b,
        Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch
    )
}
fn motif_ok(b: u8, q: u8) -> bool {
    b == q && matches!(q, b'A' | b'T' | b'C' | b'G')
}
// Count support for EACH novel junction among reads of the same exact chain.
// Different molecules are allowed to span different junctions cleanly.
fn add_anchor(a: &mut Anchor, seq: &[u8], y: usize, width: usize, rf: &[u8; 16]) {
    if width >= 2
        && y >= 2
        && y + 2 <= seq.len()
        && seq[y - 2..y + 2]
            .iter()
            .zip(&rf[6..10])
            .all(|(&a, &b)| motif_ok(a, b))
    {
        a.exact2 += 1;
    }
    if width < 5 || y < 5 || y + 5 > seq.len() {
        return;
    }
    let mut mm = 0;
    let mut center = true;
    for p in 0..5 {
        for (x, z) in [(y - 1 - p, 7 - p), (y + p, 8 + p)] {
            if !motif_ok(seq[x], rf[z]) {
                mm += 1;
                if p < 2 {
                    center = false;
                }
            }
        }
    }
    if center && mm <= 1 {
        a.close += 1;
    }
    if mm == 0 {
        a.exact5 += 1;
    }
    if width >= 8
        && y >= 8
        && y + 8 <= seq.len()
        && seq[y - 8..y + 8]
            .iter()
            .zip(rf)
            .all(|(&x, &q)| motif_ok(x, q))
    {
        a.exact8 += 1;
    }
}
fn oriented(f: &mut IndexedFasta, k: &Chain, x: u32, n: u32) -> Result<Vec<u8>> {
    if k.minus() {
        let mut z = bases(f, &k.0 .0, x.checked_sub(n).context("short flank")?, n)?;
        z.reverse();
        z.iter_mut().for_each(|b| *b = complement(*b));
        Ok(z)
    } else {
        bases(f, &k.0 .0, x, n)
    }
}
// A clipped exon must use a junction visible in this fold. Test a single
// contiguous 5 nt anchor, an exact 8-20 nt exon and at least 3 non-templated
// tail As. Ambiguous junctions are discarded. The matched chain stays separate
// from raw CIGAR counts.
fn clip_hit(
    f: &mut IndexedFasta,
    known: &Catalog,
    k: &Chain,
    three: u32,
    seq: &[u8],
    soft: u32,
) -> Result<Option<(Chain, u32)>> {
    if soft < 3 || seq.len() < 16 || soft as usize > seq.len() {
        return Ok(None);
    }
    let mut solutions = HashMap::new();
    for extend in -3i64..=20 {
        let sign = if k.minus() { -1i64 } else { 1 };
        let Ok(d) = u32::try_from(i64::from(three) - sign * extend) else {
            continue;
        };
        let Some(sites) = known.at_donor.get(&(k.0.clone(), d)) else {
            continue;
        };
        if if k.minus() {
            d >= k.1[0].0
        } else {
            d <= k.1.last().unwrap().1
        } {
            continue;
        }
        let end = (seq.len() - soft as usize) as i64 - extend;
        if end < 5 || end + 11 > seq.len() as i64 {
            continue;
        }
        let x = end as usize;
        let Ok(start) = u32::try_from(i64::from(d) - sign * 5) else {
            continue;
        };
        if k.minus() && u64::from(start) > f.length(&k.0 .0)? {
            continue;
        }
        let before = oriented(f, k, start, 5)?;
        if !seq[x - 5..x]
            .iter()
            .zip(&before)
            .all(|(&a, &b)| motif_ok(a, b))
        {
            continue;
        }
        for &gap in sites {
            let accept = if k.minus() { gap.0 } else { gap.1 };
            let n = (seq.len() - x - 3).min(20);
            let available = if k.minus() {
                u64::from(accept)
            } else {
                f.length(&k.0 .0)?.saturating_sub(u64::from(accept))
            };
            if available < 11 {
                continue;
            }
            let n = n.min(available as usize - 3);
            let after = oriented(f, k, accept, n as u32 + 3)?;
            for t in 8..=n {
                if !seq[x..x + t]
                    .iter()
                    .zip(&after)
                    .all(|(&a, &b)| motif_ok(a, b))
                {
                    break;
                }
                if &seq[x + t..x + t + 3] != b"AAA" || after[t] == b'A' {
                    continue;
                }
                // The aligned intron must improve upon contiguous genomic sequence.
                // Otherwise a simple unspliced extension explains this tail equally well.
                if gap.1 - gap.0 < t as u32 || oriented(f, k, d, t as u32)? == seq[x..x + t] {
                    continue;
                }
                let last = u32::try_from(i64::from(accept) + sign * t as i64)?;
                let mut new = k.clone();
                if k.minus() {
                    new.1.insert(0, gap)
                } else {
                    new.1.push(gap)
                }
                solutions.insert(new, last);
                break;
            }
        }
    }
    Ok(if solutions.len() == 1 {
        solutions.into_iter().next()
    } else {
        None
    })
}
struct Assignment {
    read: String,
    old: usize,
    new: Option<usize>,
    seen: bool,
    reassigned: bool,
}
fn gather(
    a: &Args,
    known: &Catalog,
    assignments: &mut [Assignment],
    models: &[Transcript],
) -> Result<Scan> {
    let mut scan = Scan::default();
    let mut library = crate::count::guided::SingleLibrary::default();
    let assigned: HashMap<String, usize> = assignments
        .iter()
        .enumerate()
        .map(|(i, v)| (v.read.clone(), i))
        .collect();
    ensure!(
        assigned.len() == assignments.len(),
        "nonunique assignments; provide unique primary assignments only"
    );
    let mut names = HashSet::new();
    let mut reader = noodles_bam::io::Reader::new(File::open(&a.bam)?);
    let header = reader.read_header()?;
    let mut fa = IndexedFasta::open(&a.genome)?;
    let mut cache: HashMap<Site, (bool, [u8; 16])> = HashMap::new();
    for (i, r) in reader.records().enumerate() {
        let r = r?;
        let flags = r.flags();
        if flags.is_unmapped() || flags.is_secondary() || flags.is_supplementary() {
            continue;
        }
        let t = match crate::io::bam::record_to_transcript(&r, &header, "none", i + 1) {
            Ok(t) => t,
            Err(e) if a.skip_invalid => {
                scan.invalid += 1;
                eprintln!("skipped record {}: {e}", i + 1);
                continue;
            }
            Err(e) => return Err(e.into()),
        };
        library.observe(&t.name)?;
        scan.primary += 1;
        let slot = assigned.get(&t.name).copied();
        if let Some(j) = slot {
            let v = &mut assignments[j];
            let m = &models[v.old];
            ensure!(!v.seen, "repeated primary: {}", t.name);
            ensure!(
                m.chrom == t.chrom
                    && m.strand == t.strand
                    && t.tx_start < m.tx_end
                    && m.tx_start < t.tx_end,
                "wrong assignment locus: {}",
                t.name
            );
            v.seen = true;
        } else {
            ensure!(
                names.insert(t.name.clone()),
                "repeated unassigned primary: {}",
                t.name
            );
        }
        if t.exons.len() < 2 {
            continue;
        }
        let k = Chain::from(&t);
        let (five, three) = k.ends(&t);
        if r.mapping_quality().map(u8::from).unwrap_or(0) < 10 {
            if a.library_type == Some(LibraryType::PcrCdna) {
                scan.report_only.entry(k).or_default().push((five, three));
            }
            continue;
        }
        let z = scan.all.entry(k.clone()).or_default();
        let ops = r.cigar().iter().collect::<std::io::Result<Vec<_>>>()?;
        if a.report_cassette_events && r.mapping_quality().map(u8::from).unwrap_or(0) >= 50 {
            scan.strict_events.observe(&k, &ops);
        }
        let clip = if k.minus() { ops.first() } else { ops.last() }
            .filter(|op| op.kind() == Kind::SoftClip)
            .map_or(0, |op| op.len() as u32);
        z.reads.push((five, three, clip, slot));
        if a.recurrence_id.is_some() && r.mapping_quality().map(u8::from).unwrap_or(0) >= 20 {
            if let Some(i) = slot {
                scan.recurrence_slots.insert(i);
            }
        }
        // Near the 3' splice boundary the clip can be tail or omitted exon.
        // Count an A-rich start to the clip in molecule orientation.
        let raw = r.sequence();
        if clip >= 4 && raw.len() >= clip as usize {
            let n = (clip as usize).min(6);
            let ac = (0..n)
                .filter(|&i| {
                    if k.minus() {
                        raw.get(clip as usize - 1 - i) == Some(b'T')
                    } else {
                        raw.get(raw.len() - clip as usize + i) == Some(b'A')
                    }
                })
                .count();
            z.tail_a += usize::from(ac >= 4);
            if (a.write_chain_ends || !a.confirm_chain_ends.is_empty())
                && ac >= 4
                && r.mapping_quality().map(u8::from).unwrap_or(0) >= 30
            {
                if let Some(i) = slot {
                    scan.tail_slots.insert(i);
                }
            }
        }
        let mut seq: Option<Vec<u8>> = None;
        let mut y = 0;
        let mut h = 0;
        let mut pos = t.tx_start.get();
        for (p, op) in ops.iter().enumerate() {
            if a.reject_deletion && op.kind() == Kind::Deletion && op.len() >= 20 {
                let gap = (pos, pos + op.len() as u32);
                let site = (k.0.clone(), gap);
                if !cache.contains_key(&site) {
                    cache.insert(site.clone(), context(&mut fa, &k.0, gap)?);
                }
                if cache[&site].0 {
                    *z.deletions.entry(gap).or_default() += 1;
                }
            }
            if op.kind().consumes_reference() {
                pos += op.len() as u32;
            }
            if op.kind().consumes_read() {
                y += op.len();
            }
            if op.kind() != Kind::Skip {
                continue;
            }
            let g = k.1[h];
            h += 1;
            let key = (k.0.clone(), g);
            *scan
                .donor_depth
                .entry((k.0.clone(), k.donor(g)))
                .or_default() += 1;
            if a.rescue {
                let acceptor = if k.minus() { g.0 } else { g.1 };
                *scan
                    .acceptor_depth
                    .entry((k.0.clone(), acceptor))
                    .or_default() += 1;
            }
            if known.gaps.contains(&key) {
                continue;
            }
            if !cache.contains_key(&key) {
                cache.insert(key.clone(), context(&mut fa, &k.0, g)?);
            }
            let (ok, rf) = &cache[&key];
            z.bad_motif |= !ok;
            let an = z.novel.entry(g).or_default();
            if !ok || p == 0 || p + 1 >= ops.len() {
                continue;
            }
            let (u, v) = (ops[p - 1], ops[p + 1]);
            if !matches(u.kind()) || !matches(v.kind()) {
                continue;
            }
            let s = seq.get_or_insert_with(|| r.sequence().iter().collect());
            add_anchor(an, s, y, u.len().min(v.len()), rf);
        }
        if a.terminal && clip >= 3 && slot.is_some() && z.novel.is_empty() {
            let mut s = seq.unwrap_or_else(|| r.sequence().iter().collect());
            if k.minus() {
                s.reverse();
                s.iter_mut().for_each(|b| *b = complement(*b));
            }
            if let Some((target, end)) = clip_hit(&mut fa, known, &k, three, &s, clip)? {
                scan.clips
                    .entry(target)
                    .or_default()
                    .reads
                    .push((five, end, clip, slot));
            }
        }
    }
    ensure!(
        assignments.iter().all(|x| x.seen),
        "one or more assigned molecules missing from BAM"
    );
    if a.min_local_percent > 0 {
        for (k, v) in &scan.all {
            for &g in &k.1 {
                let x = scan.local_max.entry((k.0.clone(), g)).or_default();
                *x = (*x).max(v.reads.len());
            }
        }
    }
    Ok(scan)
}
fn low_fraction(k: &Chain, n: usize, scan: &Scan, percent: u8) -> bool {
    percent > 0
        && k.1.iter().any(|&g| {
            scan.local_max
                .get(&(k.0.clone(), g))
                .is_some_and(|m| 100 * n < *m * usize::from(percent))
        })
}

fn median(mut v: Vec<u32>) -> u32 {
    v.sort_unstable();
    v[v.len() / 2]
}
fn support(v: &Evidence) -> (u32, u32, usize, usize) {
    let p = median(v.reads.iter().map(|r| r.0).collect());
    let q = median(v.reads.iter().map(|r| r.1).collect());
    (
        p,
        q,
        v.reads.iter().filter(|t| t.0.abs_diff(p) <= 10).count(),
        v.reads.iter().filter(|t| t.1.abs_diff(q) <= 5).count(),
    )
}
fn decision(k: &Chain, v: &Evidence, scan: &Scan, args: &Args) -> &'static str {
    assess(k, v, scan, args, false)
}
fn assess(k: &Chain, v: &Evidence, scan: &Scan, args: &Args, replicate: bool) -> &'static str {
    let n = v.reads.len();
    let strict = args.preset == Preset::Strict;
    let low = !replicate && n < if strict || v.novel.is_empty() { 5 } else { 3 };
    if low
        && (strict
            || !args.allow_low_depth
            || n == 0
            || v.tail_a * 2 < n
            || v.novel.values().any(|a| a.exact5 != n)
            || support(v).3 * 5 < n * 4)
    {
        return "depth";
    }
    if v.deletions.values().any(|&m| 5 * m >= 4 * n) {
        return "dominant_splice_like_deletion";
    }
    if !replicate && low_fraction(k, n, scan, args.min_local_percent) {
        return "low_local_fraction";
    }
    if v.bad_motif {
        return "motif";
    }
    let mut secondary = false;
    for a in v.novel.values() {
        let pass = if strict {
            a.exact8 >= 2 && a.exact8 * 20 >= n
        } else {
            (a.exact5 >= 1 && a.close * 20 >= n) || (a.close >= 3 && a.close * 3 >= n)
        };
        if !pass {
            // Weak sequence evidence alone is insufficient. An independent
            // splice on the same chain must have multiple clean 5-nt anchors.
            if strict
                || !args.multi_anchor
                || n < 10
                || v.tail_a * 4 < n
                || a.exact2 < 5
                || a.exact2 * 5 < n
                || !v
                    .novel
                    .values()
                    .any(|b| b.exact5 >= 2 && b.exact5 * 10 >= n)
            {
                return "anchor";
            }
            secondary = true;
        }
    }
    let (_, three, head, tail) = support(v);
    if secondary && (head * 5 < n * 3 || tail * 5 < n * 3) {
        return "anchor";
    }
    let near = (three.saturating_sub(8)..=three.saturating_add(8)).any(|x| {
        scan.donor_depth
            .get(&(k.0.clone(), x))
            .copied()
            .unwrap_or(0)
            >= 5
    });
    if near && v.tail_a * (if strict { 3 } else { 4 }) < n {
        return "clipped_at_donor";
    }
    if v.tail_a * 10 < n && v.reads.iter().filter(|r| r.2 >= 20).count() * 4 >= n * 3 {
        return "long_clip";
    }
    // A small displacement can borrow an abundant alternative junction.
    // Compare only chains identical at every other intron boundary.
    {
        let mut other = k.clone();
        for (i, &(l, r)) in k.1.iter().enumerate() {
            for d in 1..=15u32 {
                for alt in [
                    (l.saturating_sub(d), r),
                    (l.saturating_add(d), r),
                    (l, r.saturating_sub(d)),
                    (l, r.saturating_add(d)),
                ] {
                    other.1[i] = alt;
                    if scan.all.get(&other).is_some_and(|x| x.reads.len() > 10 * n) {
                        return "minor_shift";
                    }
                }
            }
            other.1[i] = (l, r);
        }
    }
    if secondary {
        "multi_anchor"
    } else if low {
        "low_depth"
    } else {
        "accepted"
    }
}
fn accepted(state: &str) -> bool {
    matches!(state, "accepted" | "multi_anchor" | "low_depth")
}
fn pair(k: &Chain, other: &Chain) -> Option<&'static str> {
    if k.0 != other.0 || k.1.is_empty() {
        return None;
    }
    if k.1.len() < other.1.len()
        && if k.minus() {
            other.1.starts_with(&k.1)
        } else {
            other.1.ends_with(&k.1)
        }
    {
        return Some("shorter");
    }
    if k.1.len() != other.1.len() {
        return None;
    }
    let mut changes = 0;
    for (&(a, b), &(x, y)) in k.1.iter().zip(&other.1) {
        for d in [a.abs_diff(x), b.abs_diff(y)] {
            if d > 15 {
                return None;
            }
            changes += usize::from(d > 0);
        }
    }
    (changes == 1).then_some("nearby")
}
#[derive(Clone)]
struct Proposal {
    model: Transcript,
    slots: Vec<usize>,
    why: &'static str,
}
struct Inputs<'a> {
    keys: &'a [Chain],
    models: &'a [Transcript],
    slots: &'a [Assignment],
    scan: &'a Scan,
}
fn proposal(k: &Chain, v: &Evidence, inp: &Inputs<'_>, terminal: bool) -> Result<Option<Proposal>> {
    let n = v.reads.len();
    if n < 5 {
        return Ok(None);
    }
    let (five, three, coherent, tail) = support(v);
    if terminal && (coherent * 2 < n || tail * 5 < 4 * n) {
        return Ok(None);
    }
    // Compare against every supported upstream acceptor, not just the
    // arbitrarily chosen longer model in the raw assignment.
    let at_acceptor = (five.saturating_sub(5)..=five.saturating_add(5)).any(|p| {
        let depth = inp
            .scan
            .acceptor_depth
            .get(&(k.0.clone(), p))
            .copied()
            .unwrap_or(0);
        depth >= 5 && depth * 10 >= n
    });
    let mut genes = HashSet::new();
    let mut slots = Vec::new();
    let mut which = None;
    for &(p, q, _, j) in &v.reads {
        let Some(j) = j else { continue };
        let old = inp.slots[j].old;
        let other = &inp.keys[old];
        let m = &inp.models[old];
        let why = if terminal {
            if q.abs_diff(three) > 5 || p.abs_diff(five) > 40 {
                continue;
            }
            "terminal"
        } else {
            let Some(rel) = pair(k, other) else { continue };
            let (_, end) = other.ends(m);
            if q.abs_diff(end) > 50 {
                continue;
            }
            if rel == "shorter" {
                let cut = if k.minus() {
                    other.1[k.1.len()].0
                } else {
                    other.1[other.1.len() - k.1.len() - 1].1
                };
                if at_acceptor
                    || coherent * 5 < 3 * n
                    || p.abs_diff(five) > 30
                    || five.abs_diff(cut) <= 5
                    || inp
                        .scan
                        .all
                        .get(other)
                        .is_some_and(|o| o.reads.len() * 2 >= n)
                {
                    continue;
                }
            }
            if rel == "nearby" && v.novel.values().any(|x| x.exact5 < 2) {
                continue;
            }
            if rel == "nearby"
                && inp
                    .scan
                    .all
                    .get(other)
                    .is_some_and(|o| o.reads.len() > 10 * n)
            {
                continue;
            }
            rel
        };
        if let Some(x) = which {
            if x != why {
                return Ok(None);
            }
        }
        which = Some(why);
        genes.insert(gene_id(m));
        slots.push(j);
    }
    if genes.len() != 1 || slots.len() < 5 || slots.len() * 2 < n {
        return Ok(None);
    }
    let gene = *genes.iter().next().unwrap();
    if gene == "none" {
        return Ok(None);
    }
    Ok(Some(Proposal {
        model: k.candidate(gene, (five, three))?,
        slots,
        why: which.unwrap(),
    }))
}
fn writer(dir: &Path, name: &str) -> Result<BufWriter<File>> {
    Ok(BufWriter::new(File::create(dir.join(name))?))
}
fn report(
    a: &mut impl Write,
    k: &Chain,
    v: &Evidence,
    old: usize,
    after: usize,
    state: &str,
) -> Result<()> {
    let n = v.reads.len();
    let (five, three, head, tail) = if n == 0 { (0, 0, 0, 0) } else { support(v) };
    let p2 = v.novel.values().map(|a| a.exact2).min().unwrap_or(n);
    let p5 = v.novel.values().map(|a| a.exact5).min().unwrap_or(n);
    let p8 = v.novel.values().map(|a| a.exact8).min().unwrap_or(n);
    let close = v.novel.values().map(|a| a.close).min().unwrap_or(n);
    writeln!(a,"{}\t{state}\t{old}\t{after}\t{n}\t{}\t{p5}\t{p8}\t{close}\t{five}\t{three}\t{head}\t{tail}\t{}\t{p2}",k.text(),v.novel.len(),v.tail_a)?;
    Ok(())
}
// Work from a snapshot. Read order and earlier reassignments cannot create candidates.
fn reassign_dropped(
    dir: &Path,
    offset: u32,
    models: &[Transcript],
    kept: &[bool],
    slots: &mut [Assignment],
    scan: &Scan,
    visible_ends: &HashMap<Chain, Vec<u32>>,
) -> Result<()> {
    let mut active = vec![false; models.len()];
    for s in slots.iter() {
        if let Some(i) = s.new {
            ensure!(kept[i], "inactive assignment before reassignment");
            active[i] = true;
        }
    }
    let mut by_gene: HashMap<&str, Vec<usize>> = HashMap::new();
    for (i, t) in models.iter().enumerate() {
        if kept[i] && t.intron_intervals().next().is_some() {
            by_gene.entry(gene_id(t)).or_default().push(i);
        }
    }
    // The same MAPQ >= 10 primary, spliced reads as in the evidence scan.
    // scan.clips contains inferred junctions and must never be used here.
    let mut raw = HashMap::new();
    for (k, evidence) in &scan.all {
        for &(five, three, _, slot) in &evidence.reads {
            if let Some(i) = slot {
                if slots[i].new.is_none() {
                    ensure!(
                        raw.insert(i, (k, five, three)).is_none(),
                        "ambiguous primary geometry"
                    );
                }
            }
        }
    }
    let mut log = writer(dir, "reassignment.tsv")?;
    writeln!(
        log,
        "read_id\told_id\tnew_id\tstatus\tcompatible\tbest\tshift_sum\tdistance3"
    )?;
    for (i, s) in slots.iter_mut().enumerate() {
        if s.new.is_some() {
            continue;
        }
        let gene = gene_id(&models[s.old]);
        let choice = if gene == "none" || gene.contains("||") {
            crate::count::reassign::Choice {
                status: "gene_ambiguous",
                ..Default::default()
            }
        } else if let Some(&(k, five, three)) = raw.get(&i) {
            let t = k.candidate(gene, (five, three))?;
            let ids = by_gene.get(gene).map(Vec::as_slice).unwrap_or_default();
            let mut c = crate::count::reassign::choose(&t, ids, models, &active, offset);
            // A truncated longer transcript can share a shorter annotation's chain.
            // Veto a competing model only if the visible chain also fits the 3' end.
            let reach = crate::count::UniqueAssignmentOptions::default().three_prime_reach;
            if c.target.is_some_and(|j| Chain::from(&models[j]) != *k)
                && visible_ends
                    .get(k)
                    .is_some_and(|ends| ends.iter().any(|&e| e.abs_diff(three) <= reach))
            {
                c.status = "visible_chain_conflict";
                c.target = None;
            }
            c
        } else {
            crate::count::reassign::Choice {
                status: "insufficient_evidence",
                ..Default::default()
            }
        };
        let mut name = "";
        if let Some(j) = choice.target {
            ensure!(
                kept[j] && active[j] && gene_id(&models[j]) == gene,
                "invalid reassignment"
            );
            s.new = Some(j);
            s.reassigned = true;
            name = &models[j].name;
        }
        let show = |x: Option<u64>| x.map_or_else(|| "NA".to_owned(), |k| k.to_string());
        writeln!(
            log,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            s.read,
            models[s.old].name,
            name,
            choice.status,
            choice.compatible,
            choice.best,
            show(choice.shift),
            show(choice.distance3)
        )?;
    }
    log.flush()?;
    Ok(())
}

fn publish(
    dir: &Path,
    models: &mut [Transcript],
    slots: Vec<Assignment>,
    kept: &[bool],
    reason: &[&str],
    scan: &Scan,
) -> Result<Vec<usize>> {
    let mut mapped = writer(dir, "read_to_isoform.tsv")?;
    let mut changes = writer(dir, "changes.tsv")?;
    writeln!(changes, "read_id\told_id\tnew_id\treason")?;
    let mut counts = vec![0; models.len()];
    let total = slots.len();
    let mut moved = 0;
    for s in slots {
        if let Some(j) = s.new {
            ensure!(kept[j], "assignment to removed model");
            counts[j] += 1;
            writeln!(mapped, "{}\t{}", s.read, models[j].name)?;
            if s.old != j {
                moved += 1;
                writeln!(
                    changes,
                    "{}\t{}\t{}\t{}",
                    s.read,
                    models[s.old].name,
                    models[j].name,
                    if s.reassigned {
                        "reassigned"
                    } else {
                        reason[j]
                    }
                )?;
            }
        } else {
            writeln!(
                changes,
                "{}\t{}\t\t{}",
                s.read, models[s.old].name, reason[s.old]
            )?;
        }
    }
    mapped.flush()?;
    changes.flush()?;
    let remaining = counts.iter().sum::<usize>();
    let report = serde_json::json!({"primary":scan.primary,"skipped_invalid":scan.invalid,"input":total,
      "retained":remaining,"changed":moved,"unassigned":total-remaining});
    std::fs::write(dir.join("audit.json"), serde_json::to_vec_pretty(&report)?)?;
    let mut csv = Vec::new();
    for (i, t) in models.iter_mut().enumerate() {
        if !kept[i] {
            continue;
        }
        t.metadata_mut().set_name2(format!("|{}", counts[i]));
        csv.push(crate::count::CountRecord {
            gene: gene_id(t).into(),
            isoform_id: t.name.clone(),
            count: counts[i] as f64,
        });
    }
    crate::count::write_counts_csv(dir.join("counts.csv"), &csv)?;
    bed::write_bed12(
        dir.join("models.bed"),
        models
            .iter()
            .enumerate()
            .filter_map(|(i, t)| kept[i].then_some(t)),
    )?;
    Ok(counts)
}

// First-pass evidence only. Never borrow read counts or model IDs from peers.
#[derive(Debug)]
struct Peer {
    pass: bool,
    low: bool,
    n: usize,
    five: u32,
    three: u32,
}
pub(crate) fn peer_manifests(a: &Args, own: &serde_json::Value) -> Result<Vec<String>> {
    use crate::flow::artifact_manifest::sha256_file;
    let mut seen = HashSet::new();
    seen.insert(own["bam"].clone());
    let mut manifests = Vec::new();
    for path in &a.replicate_evidence {
        ensure!(
            a.preset == Preset::Balanced,
            "replicate rescue requires balanced"
        );
        let file = path.join("run.json");
        let manifest: serde_json::Value = serde_json::from_reader(File::open(&file)?)?;
        let req = &manifest["request"];
        ensure!(
            req["bam"].is_string() && seen.insert(req["bam"].clone()),
            "duplicate library in replicate group"
        );
        ensure!(
            req.get("replicate_evidence").is_none()
                && req.get("recurrence").is_none()
                && req.get("confirm_chain_ends").is_none(),
            "peers must be first-pass outputs"
        );
        for key in [
            "binary",
            "library_type",
            "mode",
            "genome",
            "index",
            "reference",
            "preset",
            "rescue",
            "terminal",
            "reject_deletion",
            "min_local_percent",
            "skip_invalid",
            "multi_anchor",
            "allow_low_depth",
        ] {
            ensure!(req[key] == own[key], "incompatible peer {key}: {path:?}");
        }
        ensure!(
            manifest["files"]["decisions.tsv"] == sha256_file(&path.join("decisions.tsv"))?,
            "corrupt peer evidence: {path:?}"
        );
        manifests.push(sha256_file(&file)?);
    }
    manifests.sort();
    Ok(manifests)
}
fn peers(a: &Args) -> Result<HashMap<String, Vec<Peer>>> {
    use std::io::{BufRead, BufReader};
    let mut out: HashMap<String, Vec<Peer>> = HashMap::new();
    for path in &a.replicate_evidence {
        let mut seen = HashSet::new();
        let mut lines = BufReader::new(File::open(path.join("decisions.tsv"))?).lines();
        let header = lines.next().context("missing peer header")??;
        ensure!(header=="chain\tdecision\tinitial\tfinal\tevidence_reads\tnovel_junctions\tmin_exact5\tmin_exact8\tmin_close5\tmedian5\tmedian3\tcluster5\tcluster3\ttail_a\tmin_exact2","unsupported peer format");
        for line in lines {
            let line = line?;
            let x: Vec<_> = line.split('\t').collect();
            ensure!(x.len() == 15, "invalid peer decision");
            if !matches!(x[1], "accepted" | "depth" | "low_local_fraction") {
                continue;
            }
            let n = x[4].parse::<usize>()?;
            if n == 0 || x[2] == "0" || x[6].parse::<usize>()?.saturating_mul(10) < n {
                continue;
            }
            ensure!(seen.insert(x[0].to_owned()), "repeated chain in peer");
            out.entry(x[0].to_owned()).or_default().push(Peer {
                pass: x[1] == "accepted" && x[3] != "0",
                low: x[1] == "low_local_fraction",
                n,
                five: x[9].parse()?,
                three: x[10].parse()?,
            });
        }
    }
    Ok(out)
}
fn replication_rule(v: &Evidence, other: &[Peer], local_low: bool) -> Option<&'static str> {
    let n = v.reads.len();
    if n == 0 || other.is_empty() || v.novel.values().any(|x| x.exact5 * 10 < n) {
        return None;
    }
    let (five, three, _, _) = support(v);
    if other
        .iter()
        .any(|p| p.pass && p.three.abs_diff(three) <= 50)
    {
        return Some("replicate_accepted");
    }
    let concordant: Vec<_> = other
        .iter()
        .filter(|p| p.five.abs_diff(five) <= 25 && p.three.abs_diff(three) <= 25)
        .collect();
    // Allow additional 5' truncation only in a three-library group with a tighter 3' end.
    let stable_three = other
        .iter()
        .filter(|p| p.five.abs_diff(five) <= 50 && p.three.abs_diff(three) <= 10)
        .count()
        >= 2;
    if (concordant.len() >= 2 || stable_three) && (!local_low || !v.novel.is_empty()) {
        return Some("replicate_three");
    }
    if !v.novel.is_empty()
        && !local_low
        && concordant
            .iter()
            .any(|p| !p.low && n.saturating_add(p.n) >= 3)
    {
        return Some("replicate_pair");
    }
    None
}
#[allow(clippy::too_many_arguments)]
fn restore_replicates(
    a: &Args,
    dir: &Path,
    known: &Catalog,
    scan: &Scan,
    keys: &[Chain],
    slots: &mut [Assignment],
    kept: &mut [bool],
    states: &mut BTreeMap<Chain, &'static str>,
) -> Result<()> {
    let other = peers(a)?;
    let mut left = HashSet::new();
    let mut right = HashSet::new();
    for (loc, (x, y)) in &known.gaps {
        left.insert((loc, *x));
        right.insert((loc, *y));
    }
    // Only complete, non-reference chains assembled from visible splice sites.
    let mut eligible = HashSet::new();
    for (k, &why) in states.iter() {
        if k.1.len() < 2
            || !matches!(why, "depth" | "low_local_fraction")
            || !other.contains_key(&k.text())
        {
            continue;
        }
        if k.1
            .iter()
            .all(|&(x, y)| left.contains(&(&k.0, x)) && right.contains(&(&k.0, y)))
        {
            eligible.insert(k.clone());
        }
    }
    let mut starts = HashSet::new();
    for k in &eligible {
        starts.insert((k.0.clone(), k.1[0]));
    }
    for m in &known.known {
        for i in 0..m.1.len().saturating_sub(1) {
            if !starts.contains(&(m.0.clone(), m.1[i])) {
                continue;
            }
            for j in i + 2..=m.1.len() {
                if j - i < m.1.len() {
                    eligible.remove(&Chain(m.0.clone(), m.1[i..j].to_vec()));
                }
            }
        }
    }
    let mut log = writer(dir, "replicate.tsv")?;
    writeln!(log, "read_id\tchain\tprevious\treason")?;
    for (k, state) in states.iter_mut() {
        if !eligible.contains(k) {
            continue;
        }
        let v = &scan.all[k];
        // Retain motif, deletion, shift, anchor and clipping vetoes even for low-depth chains.
        if assess(k, v, scan, a, true) != "accepted" {
            continue;
        }
        let low = low_fraction(k, v.reads.len(), scan, a.min_local_percent);
        let key = k.text();
        let Some(why) = replication_rule(v, &other[&key], low) else {
            continue;
        };
        let old = *state;
        for &(_, _, _, idx) in &v.reads {
            let Some(i) = idx else { continue };
            let s = &mut slots[i];
            // Protect all existing assignments, including earlier optional reassignment.
            if s.new.is_some() || &keys[s.old] != k {
                continue;
            }
            s.new = Some(s.old);
            kept[s.old] = true;
            *state = why;
            writeln!(log, "{}\t{}\t{}\t{}", s.read, key, old, why)?;
        }
    }
    log.flush()?;
    Ok(())
}

pub(crate) fn filter(a: &Args, dir: &Path) -> Result<()> {
    let mut known = Catalog::default();
    let mut visible_ends = HashMap::<Chain, Vec<u32>>::new();
    for t in bed::read_bed12(&a.reference)? {
        let tx = t?;
        let chain = Chain::from(&tx);
        if a.reassign_dropped.is_some() && !chain.1.is_empty() {
            visible_ends
                .entry(chain.clone())
                .or_default()
                .push(chain.ends(&tx).1);
        }
        known.add(chain);
    }
    let mut models = bed::read_bed12(&a.models)?.collect::<std::result::Result<Vec<_>, _>>()?;
    crate::identity::validate_isoform_ids(&models)?;
    let names: HashMap<_, _> = models
        .iter()
        .enumerate()
        .map(|(i, t)| (t.name.as_str(), i))
        .collect();
    let mut slots = Vec::new();
    let mut initial = vec![0usize; models.len()];
    let pairs = crate::count::read_read_to_isoform_tsv(&a.assignments)?;
    let mut library = crate::count::guided::SingleLibrary::default();
    for (read, model) in pairs {
        library.observe(&read)?;
        let &old = names
            .get(model.as_str())
            .context("assigned model not present")?;
        initial[old] += 1;
        slots.push(Assignment {
            read,
            old,
            new: Some(old),
            seen: false,
            reassigned: false,
        });
    }
    drop(names);
    let scan = gather(a, &known, &mut slots, &models)?;
    let mut keys: Vec<_> = models.iter().map(Chain::from).collect();
    let mut old_counts = BTreeMap::<Chain, usize>::new();
    for (i, k) in keys.iter().enumerate() {
        if !k.1.is_empty() {
            *old_counts.entry(k.clone()).or_default() += initial[i];
        }
    }
    let mut states = BTreeMap::new();
    for k in old_counts.keys() {
        let why = if known.known.contains(k) {
            "reference"
        } else if let Some(e) = scan.all.get(k) {
            decision(k, e, &scan, a)
        } else {
            "no_exact_reads"
        };
        states.insert(k.clone(), why);
    }
    // Freeze witnesses before any sampling of alternative models, or use of peers.
    let recurrent = if a.recurrence_id.is_some() {
        let all = recurrence::collect(&known, &scan, a, &states, &models, &keys, &slots);
        if a.write_recurrence {
            recurrence::export(dir, &all)?;
        }
        all
    } else {
        BTreeMap::new()
    };
    let mut reason: Vec<_> = keys
        .iter()
        .map(|k| states.get(k).copied().unwrap_or("mono"))
        .collect();
    let mut kept: Vec<_> = reason
        .iter()
        .map(|&r| matches!(r, "mono" | "reference") || accepted(r))
        .collect();
    for s in &mut slots {
        if !kept[s.old] {
            s.new = None;
        }
    }
    let mut proposals = BTreeMap::new();
    let inp = Inputs {
        keys: &keys,
        models: &models,
        slots: &slots,
        scan: &scan,
    };
    if a.rescue {
        for (k, v) in &scan.all {
            if v.reads.len() < 5
                || known.known.contains(k)
                || old_counts.contains_key(k)
                || decision(k, v, &scan, a) != "accepted"
            {
                continue;
            }
            if let Some(p) = proposal(k, v, &inp, false)? {
                proposals.insert(k.clone(), p);
            }
        }
    }
    if a.terminal {
        for (k, v) in &scan.clips {
            if known.known.contains(k)
                || low_fraction(k, v.reads.len(), &scan, a.min_local_percent)
                || proposals.contains_key(k)
                || states.get(k).is_some_and(|state| accepted(state))
            {
                continue;
            }
            if let Some(p) = proposal(k, v, &inp, true)? {
                proposals.insert(k.clone(), p);
            }
        }
    }
    // Prefer a directly supported splice in the soft clip to the same molecule
    // reinterpreted as ending before it. Other ambiguous calls still fail closed.
    let terminal_reads: HashSet<_> = proposals
        .values()
        .filter(|p| p.why == "terminal")
        .flat_map(|p| p.slots.iter().copied())
        .collect();
    proposals
        .retain(|_, p| p.why != "shorter" || !p.slots.iter().any(|i| terminal_reads.contains(i)));
    let mut reservations = HashMap::new();
    for v in proposals.values() {
        for &j in &v.slots {
            *reservations.entry(j).or_insert(0usize) += 1;
        }
    }
    for (k, p) in proposals {
        if p.slots.iter().any(|j| reservations[j] > 1) {
            continue;
        }
        let target = if let Some(i) = models.iter().position(|t| t.name == p.model.name) {
            ensure!(keys[i] == k, "mismatched recovered ID");
            kept[i] = true;
            reason[i] = p.why;
            i
        } else {
            let i = models.len();
            models.push(p.model);
            kept.push(true);
            reason.push(p.why);
            keys.push(k.clone());
            i
        };
        for j in p.slots {
            slots[j].new = Some(target);
        }
        states.insert(k, p.why);
    }
    crate::identity::validate_isoform_ids(&models)?;
    if let Some(offset) = a.reassign_dropped {
        reassign_dropped(
            dir,
            offset,
            &models,
            &kept,
            &mut slots,
            &scan,
            &visible_ends,
        )?;
    }
    if !a.replicate_evidence.is_empty() {
        restore_replicates(
            a,
            dir,
            &known,
            &scan,
            &keys,
            &mut slots,
            &mut kept,
            &mut states,
        )?;
    }
    if let Some(minimum) = a.review_min_reads {
        chain_review::review(
            a,
            dir,
            minimum as usize,
            &known,
            &scan,
            &keys,
            &models,
            &mut slots,
            &mut kept,
            &mut states,
        )?;
    }
    if a.write_chain_ends {
        chain_ends::export(dir, &scan, &models, &keys, &slots, &states)?;
    }
    if !a.confirm_chain_ends.is_empty() {
        chain_ends::confirm(
            a,
            dir,
            &known,
            &scan,
            &models,
            &keys,
            &mut slots,
            &mut kept,
            &mut states,
        )?;
    }
    if !a.recurrence_peer.is_empty() {
        recurrence::restore(
            a,
            dir,
            &recurrent,
            &mut states,
            &models,
            &mut slots,
            &mut kept,
        )?;
    }
    if a.report_cassette_events {
        cassette::report(dir, &known, &scan, &keys, &slots)?;
    }
    let counts = publish(dir, &mut models, slots, &kept, &reason, &scan)?;
    if let Some(lib) = a.library_type {
        library_report::write_report(lib, dir, &models, &keys, &counts, &known, &scan, &states)?;
    }
    let mut final_counts = HashMap::<&Chain, usize>::new();
    for (k, n) in keys.iter().zip(counts) {
        *final_counts.entry(k).or_default() += n;
    }
    let mut audit = writer(dir, "decisions.tsv")?;
    writeln!(audit,"chain\tdecision\tinitial\tfinal\tevidence_reads\tnovel_junctions\tmin_exact5\tmin_exact8\tmin_close5\tmedian5\tmedian3\tcluster5\tcluster3\ttail_a\tmin_exact2")?;
    let zero = Evidence::default();
    for (k, state) in states {
        let source = if state == "terminal" {
            &scan.clips
        } else {
            &scan.all
        };
        report(
            &mut audit,
            &k,
            source.get(&k).unwrap_or(&zero),
            old_counts.get(&k).copied().unwrap_or(0),
            final_counts[&k],
            state,
        )?;
    }
    audit.flush()?;
    Ok(())
}

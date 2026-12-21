//! Annotation-free terminal extensions. When both routes run, apply guided
//! decisions first and send only the remaining candidates to this route.
use super::super::{seed::Screen, ClipMode};
use super::*;
use trackcluster_rs::io::fasta::IndexedFasta;
mod equivalent;
mod gate;
mod hard;
type Gzip = GzEncoder<BufWriter<File>>;
fn zip(path: &Path) -> Result<Gzip> {
    Ok(GzEncoder::new(
        BufWriter::new(File::create(path)?),
        Compression::fast(),
    ))
}
#[derive(serde::Serialize, Default)]
struct Summary {
    soft_above_cut: u64,
    hard_seen: u64,
    hard_restored: u64,
    hard_edited: u64,
    missing_sequence: u64,
    seed_rejected: u64,
    remapped: u64,
    fallback_from_annotation: u64,
    proposed: u64,
    accepted: u64,
    reasons: BTreeMap<String, u64>,
}
pub(super) struct Stage {
    fasta: IndexedFasta,
    screen: Option<Screen>,
    candidates: BufWriter<File>,
    held: BufWriter<File>,
    pending: BufWriter<File>,
    wanted: hard::Wanted,
    hard_report: Gzip,
    summary: Summary,
}
impl Stage {
    pub(super) fn start(a: &Args, dir: &Path) -> Result<Option<Self>> {
        if a.clip_mode == ClipMode::Off {
            return Ok(None);
        }
        let fasta = IndexedFasta::open(a.clip_fasta.as_deref().context("missing clip FASTA")?)?;
        let file = |n: &str| File::create(dir.join(n)).map(BufWriter::new);
        let mut hard_report = zip(&dir.join("hard_clips.tsv.gz"))?;
        writeln!(hard_report, "read\tleft_hard\tright_hard\tstatus")?;
        Ok(Some(Self {
            fasta,
            screen: a.clip_seed.then(Screen::default),
            candidates: file("soft.fa")?,
            held: file("soft.sam")?,
            pending: file("hard.sam")?,
            wanted: hard::Wanted::default(),
            hard_report,
            summary: Summary::default(),
        }))
    }
    pub(super) fn check_contig(&self, c: &str, h: &BTreeMap<String, u32>) -> Result<()> {
        let n = h
            .get(c)
            .with_context(|| format!("missing contig {c} in BAM header"))?;
        ensure!(
            self.fasta.length(c)? == u64::from(*n),
            "inconsistent FASTA versus BAM length for {c}"
        );
        Ok(())
    }
    pub(super) fn maybe(
        &mut self,
        a: &Args,
        line: &str,
        p: &PathInfo,
        reason: &str,
    ) -> Result<bool> {
        if p.ops.iter().any(|op| op.1 == b'H') {
            self.summary.hard_seen += 1;
            let f: Vec<_> = line.split('\t').collect();
            ensure!(f.len() >= 11, "short hard-clipped record");
            let [l, r] = hard::ends(p);
            let left: u64 = p
                .ops
                .iter()
                .take_while(|v| matches!(v.1, b'H' | b'S'))
                .map(|x| u64::from(x.0))
                .sum();
            let right: u64 = p
                .ops
                .iter()
                .rev()
                .take_while(|v| matches!(v.1, b'H' | b'S'))
                .map(|x| u64::from(x.0))
                .sum();
            let status = if left.max(right) < u64::from(a.clip_min) {
                "below_cut"
            } else if a.clip_fastq.is_none() {
                "needs_full_sequence"
            } else if hard::unsafe_tags(&f) {
                "protected_tags"
            } else if f[9] == "*" {
                "missing_fragment"
            } else {
                self.wanted.insert(f[0].to_owned(), hard::Match::Missing);
                writeln!(self.pending, "{line}")?;
                return Ok(true);
            };
            writeln!(self.hard_report, "{}\t{l}\t{r}\t{status}", f[0])?;
            return Ok(false);
        }
        if p.clips[0].max(p.clips[1]) < a.clip_min {
            return Ok(false);
        }
        self.summary.soft_above_cut += 1;
        self.offer(a, p, line, reason, None)
    }
    fn offer(
        &mut self,
        a: &Args,
        p: &PathInfo,
        line: &str,
        reason: &str,
        fallback: Option<&str>,
    ) -> Result<bool> {
        let mut f = line.split('\t');
        let name = f.next().context("name")?;
        let neg = f.next().context("flag")?.parse::<u16>()? & 16 != 0;
        let c = f.next().context("contig")?;
        let seq = f.nth(6).context("sequence")?;
        if seq == "*" || !seq.bytes().all(|b| b"ACMGRSVTWYHKDBN".contains(&b)) {
            self.summary.missing_sequence += 1;
            return Ok(false);
        }
        ensure!(
            seq.len() == p.query as usize,
            "clip sequence length mismatch for {name}"
        );
        if let Some(s) = &mut self.screen {
            if !s.passes(
                &mut self.fasta,
                c,
                [p.lo, p.hi],
                p.clips,
                seq.as_bytes(),
                [a.old_max_intron, a.max_intron, a.clip_min],
            )? {
                self.summary.seed_rejected += 1;
                return Ok(false);
            }
        }
        self.summary.remapped += 1;
        self.summary.fallback_from_annotation += u64::from(reason != ".");
        writeln!(self.candidates, ">{}~{name}", a.sample)?;
        if neg {
            writeln!(self.candidates, "{}", reverse(seq)?)?;
        } else {
            writeln!(self.candidates, "{seq}")?;
        }
        writeln!(
            self.held,
            "{reason}\t{}\t{line}",
            u8::from(fallback.is_some())
        )?;
        if let Some(original) = fallback {
            writeln!(self.held, "{original}")?;
        }
        Ok(true)
    }
    fn hard_clips(&mut self, a: &Args, dir: &Path, out: &mut impl Write) -> Result<()> {
        self.pending.flush()?;
        if let Some(file) = a.clip_fastq.as_deref() {
            hard::lookup(file, &mut self.wanted)?;
        }
        for l in BufReader::new(File::open(dir.join("hard.sam"))?).lines() {
            let l = l?;
            let f: Vec<_> = l.split('\t').collect();
            let p = PathInfo::parse(f[3], f[5])?;
            let [left, right] = hard::ends(&p);
            let entry = self
                .wanted
                .remove(f[0])
                .context("unexpected hard clip ID")?;
            let code = match hard::recover(&f, &p, entry)? {
                Ok(restored) => {
                    let mut fields = restored.split('\t');
                    let start = fields.nth(3).context("restored POS")?;
                    let old = PathInfo::parse(start, fields.nth(1).context("restored CIGAR")?)?;
                    self.summary.hard_restored += 1;
                    if self.offer(a, &old, &restored, ".", Some(&l))? {
                        "verified_for_mapping"
                    } else {
                        "not_selected"
                    }
                }
                Err(code) => code,
            };
            if code != "verified_for_mapping" {
                writeln!(out, "{l}")?;
            }
            writeln!(self.hard_report, "{}\t{left}\t{right}\t{code}", f[0])?;
        }
        ensure!(self.wanted.is_empty(), "pending hard clips");
        Ok(())
    }
}

#[derive(Default)]
struct Decision {
    fields: Call,
    chrom: String,
    neg: bool,
    hard: bool,
    mm: bool,
    original: String,
    after: String,
    report: String,
    details: String,
    name: String,
}
impl Decision {
    fn emit(
        self,
        verdict: &str,
        out: &mut impl Write,
        audit: &mut impl Write,
        detail: &mut impl Write,
        stats: &mut Stats,
        summary: &mut Summary,
    ) -> Result<()> {
        let apply = verdict == "replace";
        if apply {
            ensure!(
                stats.edits.insert(self.name.clone()),
                "duplicate replacement"
            );
            stats.replaced += 1;
            stats.replaced_mm += u64::from(self.mm);
            summary.accepted += 1;
            summary.hard_edited += u64::from(self.hard);
            for &gap in &self.fields.added {
                *stats
                    .sites
                    .entry((self.chrom.clone(), self.neg, gap, ".".into()))
                    .or_default() += 1;
            }
        }
        writeln!(out, "{}", if apply { &self.after } else { &self.original })?;
        let (prefix, new_start) = self
            .report
            .rsplit_once('\t')
            .context("internal report format")?;
        let final_reason = if apply {
            "replace".to_string()
        } else {
            format!("clip_{verdict}")
        };
        writeln!(audit, "{prefix}\t{final_reason}\t{new_start}")?;
        writeln!(detail, "{}\t{verdict}", self.details)?;
        *summary.reasons.entry(verdict.into()).or_default() += 1;
        *stats.reasons.entry(final_reason).or_default() += 1;
        Ok(())
    }
}
struct Panel {
    gate: gate::Gate,
    rows: Vec<gate::Ballot>,
    sites: BTreeMap<(String, bool, Gap), usize>,
    pending: Vec<Decision>,
}
impl Panel {
    fn add(&mut self, mut d: Decision, sequence: &str, save: &mut impl Write) -> Result<()> {
        let mut row = gate::Ballot {
            signature: id(sequence),
            ..Default::default()
        };
        for &gap in &d.fields.added {
            let n = self.sites.len();
            let k = self.sites.entry((d.chrom.clone(), d.neg, gap)).or_insert(n);
            row.ids.push(*k);
        }
        writeln!(save, "{}\n{}", d.original, d.after)?;
        d.original = String::new();
        d.after = String::new();
        self.rows.push(row);
        self.pending.push(d);
        Ok(())
    }
    #[allow(clippy::too_many_arguments)]
    fn publish(
        self,
        a: &Args,
        dir: &Path,
        out: &mut impl Write,
        audit: &mut impl Write,
        detail: &mut impl Write,
        stats: &mut Stats,
        summary: &mut Summary,
    ) -> Result<()> {
        let c = gate::consensus(&self.rows, self.sites.len(), a.clip_support);
        let mut tab = BufWriter::new(File::create(dir.join("clip_junctions.tsv"))?);
        writeln!(
            tab,
            "chrom\tstrand\tleft\tright\tproposals\tdiverse_sequences\taccepted"
        )?;
        for ((chrom, neg, (l, r)), i) in self.sites {
            let q = &c.before[i];
            writeln!(
                tab,
                "{chrom}\t{}\t{l}\t{r}\t{}\t{}\t{}",
                if neg { "-" } else { "+" },
                q.count,
                u8::from(q.diverse),
                c.after[i].count
            )?;
        }
        tab.flush()?;
        let mut saved = BufReader::new(File::open(dir.join("potential.sam"))?).lines();
        for (mut d, yes) in self.pending.into_iter().zip(c.passed) {
            d.original = saved.next().context("missing original")??;
            d.after = saved.next().context("missing proposed")??;
            d.emit(
                if yes { "replace" } else { "low_consensus" },
                out,
                audit,
                detail,
                stats,
                summary,
            )?;
        }
        ensure!(saved.next().is_none(), "unconsumed proposals");
        Ok(())
    }
}

impl Stage {
    #[allow(clippy::too_many_arguments)]
    pub(super) fn finish(
        mut self,
        a: &Args,
        db: &Catalog,
        dir: &Path,
        header: &BTreeMap<String, u32>,
        out: &mut impl Write,
        audit: &mut impl Write,
        stats: &mut Stats,
    ) -> Result<()> {
        self.hard_clips(a, dir, out)?;
        self.candidates.flush()?;
        self.held.flush()?;
        self.hard_report.finish()?.flush()?;
        let total = self.summary.remapped;
        eprintln!(
            "{total} unguided remaps including {} retries",
            self.summary.fallback_from_annotation
        );
        stats.candidates += total - self.summary.fallback_from_annotation;
        let mut copies = equivalent::Copies::default();
        let mut panel = Panel {
            gate: gate::Gate::default(),
            rows: vec![],
            sites: BTreeMap::new(),
            pending: vec![],
        };
        let mut save = BufWriter::new(File::create(dir.join("potential.sam"))?);
        let mut detail = zip(&dir.join("clip_reads.tsv.gz"))?;
        writeln!(detail,"read\tsource\tprior_rejection\tleft_soft\tright_soft\tleft_gain\tright_gain\tnew_long\tanchor\texon\tother_copy\tverdict")?;
        let log = File::create(dir.join("clip_minimap2.log"))?;
        if total > 0 {
            let mut cmd = Command::new(&a.minimap2);
            match a.library_type {
                Library::Drna => cmd.args(["-ax", "splice", "-uf", "-k14"]),
                Library::Pacbio => cmd.args(["-ax", "splice:hq", "-uf"]),
                Library::PcrCdna => cmd.args(["-ax", "splice", "-uf"]),
            };
            // No --junc-bed on this route, including augment fallback.
            cmd.args(["--secondary=no", "--eqx", "--MD", "-K", "40M", "-G"])
                .arg(a.max_intron.to_string())
                .arg("-t")
                .arg(a.threads.to_string())
                .arg(&a.genome)
                .arg(dir.join("soft.fa"));
            let mut process = Job::start(cmd.stdout(Stdio::piped()).stderr(Stdio::from(log)))?;
            let mut orig = BufReader::new(File::open(dir.join("soft.sam"))?).lines();
            let mut remap = BTreeMap::new();
            let mut count = 0u64;
            for line in BufReader::new(process.0.stdout.take().context("minimap2 stdout")?).lines()
            {
                let line = line?;
                if line.starts_with('@') {
                    if line.starts_with("@SQ\t") {
                        sq(&line, &mut remap)?;
                    }
                    continue;
                }
                let v: Vec<_> = line.split('\t').collect();
                ensure!(v.len() >= 11, "incomplete minimap2 SAM");
                let flag = v[1].parse::<u16>()?;
                if flag & 2304 != 0 {
                    continue;
                }
                count += 1;
                let record = orig.next().context("extra minimap2 primary")??;
                let mut parts = record.splitn(3, '\t');
                let prior = parts.next().context("missing fallback reason")?;
                let hard = parts.next().context("missing source")? == "1";
                let original = parts.next().context("missing original SAM")?;
                let u: Vec<_> = original.split('\t').collect();
                ensure!(
                    u.len() >= 11 && v[0] == format!("{}~{}", a.sample, u[0]),
                    "minimap2 read or order mismatch"
                );
                let c = u[2];
                ensure!(
                    header.contains_key(c) && header.get(c) == remap.get(c),
                    "mapper contig missing or different length: {c}"
                );
                let before = PathInfo::parse(u[3], u[5])?;
                let neg = u[1].parse::<u16>()? & 16 != 0;
                let mut d = Decision {
                    chrom: c.into(),
                    neg,
                    hard,
                    mm: has_mod(original),
                    name: u[0].into(),
                    original: if hard {
                        orig.next().context("missing original hard-clipped SAM")??
                    } else {
                        original.into()
                    },
                    ..Default::default()
                };
                let mut new_chain = String::from(".");
                let mut ambiguity = String::from(".\t.");
                let mut change = String::from(".\t.");
                let mq = v[4].parse::<u8>()?;
                let start = v[3].parse::<u32>()?.saturating_sub(1);
                let reason = if flag & 4 != 0 || mq == 255 || mq < a.min_mapq.max(30) {
                    "unmapped_or_mapq"
                } else if v[2] != c || (flag & 16 != 0) != neg {
                    "locus_or_strand"
                } else if v[5].contains('H') {
                    "unusable_exon"
                } else {
                    ensure!(v[9] == u[9], "remapping changed the sequence of {}", u[0]);
                    let new = PathInfo::parse(v[3], v[5])?;
                    ensure!(before.query == new.query, "query length changed");
                    new_chain = show(new.gaps.iter().copied());
                    change = format!(
                        "{}\t{}",
                        i64::from(before.clips[0]) - i64::from(new.clips[0]),
                        i64::from(before.clips[1]) - i64::from(new.clips[1])
                    );
                    let decision = panel.gate.decide(
                        &mut self.fasta,
                        c,
                        neg,
                        &before,
                        &new,
                        [a.old_max_intron, a.max_intron, a.clip_min],
                        db,
                        a.clip_near,
                        &mut d.fields,
                    )?;
                    if decision == "proposed" {
                        if let Some(((l, r), (x, y))) = copies.check(
                            &mut self.fasta,
                            c,
                            neg,
                            &new,
                            &d.fields.added,
                            a.max_intron,
                        )? {
                            ambiguity = format!("{l}-{r}\t{x}-{y}");
                            "equivalent_exon"
                        } else {
                            d.after = replacement(&u, &v, &new.standard_cigar());
                            decision
                        }
                    } else {
                        decision
                    }
                };
                let strand = if neg { "-" } else { "+" };
                let gaps = show(d.fields.added.iter().copied());
                let edge = if d.fields.edge.is_empty() {
                    "."
                } else {
                    &d.fields.edge
                };
                d.report=format!("{}\t{c}\t{strand}\t{}\t{}\t{}\t{}\t{}\t.\t{new_chain}\t{gaps}\t{}\t.\t{edge}\t{}\t{}\t{}\t{start}",
                    u[0],before.lo,before.hi,u[4],v[4],show(before.gaps.iter().copied()),show(d.fields.removed.iter().copied()),
                    d.fields.anchor,d.fields.gain,u8::from(d.mm));
                d.details = format!(
                    "{}\t{}\t{prior}\t{}\t{}\t{change}\t{gaps}\t{}\t{ambiguity}",
                    u[0],
                    if hard { "hard_fastq" } else { "soft" },
                    before.clips[0],
                    before.clips[1],
                    d.fields.anchor
                );
                if reason == "proposed" {
                    panel.add(d, u[9], &mut save)?;
                    self.summary.proposed += 1;
                } else {
                    d.emit(reason, out, audit, &mut detail, stats, &mut self.summary)?;
                }
            }
            process.check("unguided minimap2 on soft-clipped reads")?;
            ensure!(
                count == total && orig.next().is_none(),
                "missing clip candidates"
            );
            for (c, n) in remap {
                ensure!(
                    u64::from(n) == self.fasta.length(&c)?,
                    "mapper index and FASTA disagree: {c}"
                );
            }
        }
        save.flush()?;
        drop(save);
        panel.publish(a, dir, out, audit, &mut detail, stats, &mut self.summary)?;
        detail.finish()?.flush()?;
        ensure!(
            self.summary.reasons.values().sum::<u64>() == total,
            "missing clip decisions"
        );
        fs::write(
            dir.join("clip_summary.json"),
            serde_json::to_vec_pretty(&self.summary)?,
        )?;
        drop(self.held);
        drop(self.pending);
        drop(self.candidates);
        for f in ["soft.fa", "soft.sam", "hard.sam", "potential.sam"] {
            fs::remove_file(dir.join(f))?;
        }
        Ok(())
    }
}

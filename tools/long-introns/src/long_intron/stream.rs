//! Read each eligible alignment once. Withhold candidates until they have a
//! decision, then sort the union, index it, and convert that BAM with bam2bigg.
use super::splice::{show, Call, Catalog, Gap, PathInfo};
use super::{Args, Library};
use anyhow::{bail, ensure, Context, Result};
use flate2::{write::GzEncoder, Compression};
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, HashSet};
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;
use std::process::{Child, Command, Stdio};
use trackcluster_rs::io::bam::{write_bam_to_bed_writer, BamToBiggOptions, InvalidRecordPolicy};

mod clip;

struct Job(Child);
impl Job {
    fn start(cmd: &mut Command) -> Result<Self> {
        Ok(Self(
            cmd.spawn().with_context(|| format!("launch {cmd:?}"))?,
        ))
    }
    fn check(&mut self, name: &str) -> Result<()> {
        let status = self.0.wait()?;
        ensure!(status.success(), "{name} failed ({status})");
        Ok(())
    }
}
impl Drop for Job {
    fn drop(&mut self) {
        if !matches!(self.0.try_wait(), Ok(Some(_))) {
            let _ = self.0.kill();
            let _ = self.0.wait();
        }
    }
}

#[derive(Debug, Default, serde::Serialize)]
struct Stats {
    eligible: u64,
    candidates: u64,
    replaced: u64,
    skipped_mapq255: u64,
    invalid_cigar: u64,
    hard_clipped: u64,
    no_sequence: u64,
    original_mm: u64,
    replaced_mm: u64,
    #[serde(skip)]
    mm_digest: [u8; 32],
    #[serde(skip)]
    name_digest: [u8; 16],
    reasons: BTreeMap<String, u64>,
    #[serde(skip)]
    sites: BTreeMap<(String, bool, Gap, String), u64>,
    #[serde(skip)]
    edits: HashSet<String>,
}
fn id(name: &str) -> [u8; 16] {
    let mut h = [0; 16];
    h.copy_from_slice(&Sha256::digest(name.as_bytes())[..16]);
    h
}
fn has_mod(line: &str) -> bool {
    line.contains("\tMM:Z:") || line.contains("\tMm:Z:")
}

// The digest binds each molecule's tags to its ID, orientation, base calls and quality.
// Per-record SHA-256 digests are combined independently of coordinate-sort order.
// Eligible read names are required to be unique. No raw sequences are logged.
fn add_molecule(line: &str, total: &mut [u8; 32]) {
    let mut h = Sha256::new();
    for (i, field) in line.trim_end_matches('\n').split('\t').enumerate() {
        if matches!(i, 0 | 1 | 9 | 10)
            || (i >= 11
                && matches!(
                    field.get(..3),
                    Some("MM:" | "Mm:" | "ML:" | "Ml:" | "MN:" | "RG:" | "mv:" | "pt:")
                ))
            || (i >= 11 && field.starts_with("ts:i:"))
        {
            h.update(field.as_bytes());
            h.update([0]);
        }
    }
    for (k, v) in total.iter_mut().zip(h.finalize()) {
        *k ^= v;
    }
}
fn verify_modbam(a: &Args, bam: &Path, stats: &Stats) -> Result<()> {
    if stats.original_mm == 0 {
        return Ok(());
    }
    let mut r = Job::start(
        Command::new(&a.samtools)
            .args(["view", "-@"])
            .arg(a.threads.min(3).to_string())
            .arg(bam)
            .stdout(Stdio::piped()),
    )?;
    let mut count = 0;
    let mut check = [0; 32];
    let mut buf =
        BufReader::with_capacity(1 << 20, r.0.stdout.take().context("merged BAM stdout")?);
    let mut line = String::new();
    loop {
        line.clear();
        if buf.read_line(&mut line)? == 0 {
            break;
        }
        if has_mod(&line) {
            count += 1;
            add_molecule(&line, &mut check);
        }
    }
    r.check("samtools view of modified reads")?;
    ensure!(
        count == stats.original_mm && check == stats.mm_digest,
        "modified molecules changed: ID, flag, SEQ, QUAL, MM, ML, MN or read metadata"
    );
    Ok(())
}
fn reverse(seq: &str) -> Result<String> {
    const FROM: &[u8] = b"ACMGRSVTWYHKDBN";
    const TO: &[u8] = b"TGKCYSBAWRDMHVN";
    seq.bytes()
        .rev()
        .map(|b| {
            let i = FROM
                .iter()
                .position(|&v| v == b)
                .context("unsupported nucleotide in read")?;
            Ok(TO[i] as char)
        })
        .collect()
}
fn sq(line: &str, header: &mut BTreeMap<String, u32>) -> Result<()> {
    let mut name = None;
    let mut size = None;
    for s in line.trim_end().split('\t') {
        if let Some(n) = s.strip_prefix("SN:") {
            name = Some(n)
        }
        if let Some(n) = s.strip_prefix("LN:") {
            size = Some(n.parse::<u32>()?)
        }
    }
    let name = name.context("@SQ SN missing")?;
    ensure!(
        header
            .insert(name.to_owned(), size.context("@SQ LN missing")?)
            .is_none(),
        "repeated contig {name} (use a single-part index)"
    );
    Ok(())
}
fn check_ref(db: &Catalog, h: &BTreeMap<String, u32>) -> Result<()> {
    let mut overlap = 0;
    for (c, e) in &db.ends {
        if let Some(n) = h.get(c) {
            ensure!(e <= n, "reference coordinates exceed chromosome {c}");
            overlap += 1;
        }
    }
    ensure!(
        overlap > 0,
        "annotation and BAM have no common contig. Match the reference build and naming"
    );
    Ok(())
}

fn select(
    a: &Args,
    dir: &Path,
    db: &Catalog,
    out: &mut impl Write,
    stats: &mut Stats,
    clips: &mut Option<clip::Stage>,
) -> Result<BTreeMap<String, u32>> {
    let mut input = Job::start(
        Command::new(&a.samtools)
            .args(["view", "--no-PG", "-h", "-F", "2308", "-q"])
            .arg(a.min_mapq.to_string())
            .arg("-@")
            .arg(a.threads.min(3).to_string())
            .arg(&a.bam)
            .stdout(Stdio::piped()),
    )?;
    let mut buf =
        BufReader::with_capacity(1 << 20, input.0.stdout.take().context("samtools stdout")?);
    let mut rejects = BufWriter::new(File::create(dir.join("invalid.tsv"))?);
    writeln!(rejects, "read\tcontig\tpos_1based\tcigar\treason")?;
    let mut held = BufWriter::new(File::create(dir.join("held.sam"))?);
    let mut fa = BufWriter::new(File::create(dir.join("candidates.fa"))?);
    let mut hdr = BTreeMap::new();
    let mut line = String::new();
    let mut names = HashSet::new();
    let mut seen_contigs: HashSet<String> = HashSet::new();
    loop {
        line.clear();
        if buf.read_line(&mut line)? == 0 {
            break;
        }
        if line.starts_with('@') {
            if line.starts_with("@SQ\t") {
                sq(&line, &mut hdr)?;
            }
            out.write_all(line.as_bytes())?;
            continue;
        }
        let mut it = line.split('\t');
        let name = it.next().context("read ID")?;
        let f = it.next().context("flag")?.parse::<u16>()?;
        let c = it.next().context("contig")?;
        let start = it.next().context("start")?;
        let mq = it.next().context("MAPQ")?.parse::<u8>()?;
        let cg = it.next().context("CIGAR")?;
        if mq == 255 && a.min_mapq > 0 {
            stats.skipped_mapq255 += 1;
            continue;
        }
        ensure!(
            f & 1 == 0 && f & 2308 == 0 && mq >= a.min_mapq,
            "expected single-molecule primary alignments"
        );
        let hash = id(name);
        ensure!(
            !name.is_empty() && name != "*" && names.insert(hash),
            "missing or repeated primary read ID {name:?}"
        );
        let p = PathInfo::parse(start, cg).with_context(|| format!("CIGAR for {name}"))?;
        if !p.aligned_exons {
            ensure!(!a.fail_on_invalid, "invalid exon block for {name}: {cg}");
            stats.invalid_cigar += 1;
            writeln!(rejects, "{name}\t{c}\t{start}\t{cg}\tmissing_aligned_exon")?;
            continue;
        }
        for (u, b) in stats.name_digest.iter_mut().zip(hash) {
            *u ^= b;
        }
        stats.eligible += 1;
        if let Some(stage) = clips.as_ref() {
            // Sequence dictionaries may contain unused decoys or scaffolds.
            // Every contig with eligible records must exist at the same length.
            if !seen_contigs.contains(c) {
                stage.check_contig(c, &hdr)?;
                seen_contigs.insert(c.to_owned());
            }
        }
        if has_mod(&line) {
            stats.original_mm += 1;
            add_molecule(&line, &mut stats.mm_digest);
        }
        let negative = f & 16 != 0;
        let target = db.get(c, negative).filter(|ix| ix.active());
        if cg.contains('H') {
            if clips.is_some() || target.is_some() {
                stats.hard_clipped += 1;
            }
        } else if let Some(ix) = target {
            if (cg.contains('S') || cg.contains('N')) && ix.choose(&p).any() {
                let seq = it.nth(3).context("SEQ")?.trim_end();
                if seq == "*" {
                    stats.no_sequence += 1;
                } else if seq
                    .as_bytes()
                    .iter()
                    .all(|b| b"ACMGRSVTWYHKDBN".contains(b))
                {
                    ensure!(
                        seq.len() == p.query as usize,
                        "SEQ/CIGAR mismatch for {name}"
                    );
                    stats.candidates += 1;
                    writeln!(fa, ">{}~{name}", a.sample)?;
                    if negative {
                        writeln!(fa, "{}", reverse(seq)?)?;
                    } else {
                        writeln!(fa, "{seq}")?;
                    }
                    held.write_all(line.as_bytes())?;
                    continue;
                } else {
                    stats.no_sequence += 1;
                }
            }
        }
        if let Some(stage) = clips.as_mut() {
            if stage.maybe(a, line.trim_end_matches('\n'), &p, ".")? {
                continue;
            }
        }
        out.write_all(line.as_bytes())?;
    }
    input.check("samtools view")?;
    if a.reference.is_some() {
        check_ref(db, &hdr)?;
    }
    held.flush()?;
    rejects.flush()?;
    fa.flush()?;
    if clips.is_some() {
        eprintln!(
            "{} eligible, {} annotation-based candidates",
            stats.eligible, stats.candidates
        );
    } else {
        eprintln!(
            "{} eligible, {} candidates",
            stats.eligible, stats.candidates
        );
    }
    Ok(hdr)
}

// Preserve the original read, quality and molecule metadata. Never preserve old
// reference-coordinate tags after a change. Dorado ts:i is not minimap2 ts:A.
pub(super) fn replacement(old: &[&str], new: &[&str], cg: &str) -> String {
    let mut fields = vec![
        old[0], old[1], old[2], new[3], new[4], cg, "*", "0", "0", old[9], old[10],
    ];
    let keep_ts = old[11..].iter().any(|s| s.starts_with("ts:i:"));
    for &tag in &old[11..] {
        let code = tag.split(':').next().unwrap_or("");
        if matches!(
            code,
            "NM" | "MD"
                | "AS"
                | "SA"
                | "MC"
                | "MQ"
                | "CG"
                | "cs"
                | "cg"
                | "tp"
                | "cm"
                | "s1"
                | "s2"
                | "de"
                | "dv"
                | "ms"
                | "nn"
                | "rl"
                | "XS"
                | "XA"
                | "X0"
                | "X1"
                | "NH"
                | "HI"
                | "IH"
                | "XG"
                | "XO"
                | "XM"
                | "UQ"
                | "BQ"
                | "UP"
                | "CC"
                | "CP"
                | "jM"
                | "jI"
                | "ts"
                | "zd"
        ) && !tag.starts_with("ts:i:")
        {
            continue;
        }
        fields.push(tag);
    }
    for &tag in &new[11..] {
        let code = tag.split(':').next().unwrap_or("");
        if matches!(
            code,
            "NM" | "MD"
                | "AS"
                | "ms"
                | "nn"
                | "tp"
                | "cm"
                | "s1"
                | "s2"
                | "de"
                | "dv"
                | "rl"
                | "zd"
        ) || (code == "ts" && !keep_ts)
        {
            fields.push(tag);
        }
    }
    fields.join("\t")
}

#[allow(clippy::too_many_arguments)]
fn evaluate(
    a: &Args,
    db: &Catalog,
    old: &[&str],
    new: &[&str],
    out: &mut impl Write,
    audit: &mut impl Write,
    stats: &mut Stats,
    clips: &mut Option<clip::Stage>,
) -> Result<()> {
    ensure!(
        old.len() >= 11 && new.len() >= 11 && new[0] == format!("{}~{}", a.sample, old[0]),
        "mapper read ID or order mismatch"
    );
    let neg = old[1].parse::<u16>()? & 16 != 0;
    let flag = new[1].parse::<u16>()?;
    let strand = if neg { "-" } else { "+" };
    let ix = db.get(old[2], neg).context("unindexed candidate")?;
    let p = PathInfo::parse(old[3], old[5])?;
    let mut d = Call::default();
    let mut after = String::from(".");
    let mut cg = String::new();
    let mq = new[4].parse::<u8>()?;
    let verdict = if flag & 4 != 0 || mq == 255 || mq < a.min_mapq.max(30) {
        "unmapped_or_mapq"
    } else if new[2] != old[2] || (flag & 16 != 0) != neg {
        "locus_or_strand"
    } else if new[5].contains('H') {
        "unusable_exon"
    } else {
        ensure!(
            old[9] == new[9],
            "sequence changed for candidate {}",
            old[0]
        );
        let remapped = PathInfo::parse(new[3], new[5])?;
        ensure!(p.query == remapped.query, "query length changed");
        after = show(remapped.gaps.iter().copied());
        cg = remapped.standard_cigar();
        if remapped.hi <= p.lo || remapped.lo >= p.hi {
            "locus_or_strand"
        } else {
            ix.judge(&p, &remapped, neg, a.old_max_intron, &mut d)
        }
    };
    if verdict != "replace" {
        if let Some(stage) = clips.as_mut() {
            if stage.maybe(a, &old.join("\t"), &p, verdict)? {
                return Ok(());
            }
        }
    }
    *stats.reasons.entry(verdict.into()).or_default() += 1;
    let mm = old[11..]
        .iter()
        .any(|t| t.starts_with("MM:Z:") || t.starts_with("Mm:Z:"));
    if verdict == "replace" {
        for j in &d.added {
            *stats
                .sites
                .entry((old[2].into(), neg, *j, d.gene.clone()))
                .or_default() += 1;
        }
        ensure!(stats.edits.insert(old[0].into()), "duplicate edit");
        stats.replaced += 1;
        stats.replaced_mm += u64::from(mm);
        writeln!(out, "{}", replacement(old, new, &cg))?;
    } else {
        writeln!(out, "{}", old.join("\t"))?;
    }
    writeln!(
        audit,
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
        old[0],
        old[2],
        strand,
        p.lo,
        p.hi,
        old[4],
        new[4],
        show(p.gaps.iter().copied()),
        show(ix.choose(&p).all()),
        after,
        show(d.added),
        show(d.removed),
        d.gene,
        d.edge,
        d.anchor,
        d.gain,
        u8::from(mm),
        verdict,
        new[3].parse::<u32>()?.saturating_sub(1)
    )?;
    Ok(())
}
fn align(
    a: &Args,
    dir: &Path,
    db: &Catalog,
    header: &BTreeMap<String, u32>,
    out: &mut impl Write,
    stats: &mut Stats,
    clips: &mut Option<clip::Stage>,
) -> Result<()> {
    let mut audit = GzEncoder::new(
        BufWriter::new(File::create(dir.join("decisions.tsv.gz"))?),
        Compression::fast(),
    );
    writeln!(audit,"read\tchrom\tstrand\told_start\told_end\told_mapq\tmapq\toriginal\tcandidate\tnew_chain\tadded\tremoved\tgene\tedge\tanchor\tgain\tMM\tverdict\tnew_start")?;
    let log = File::create(dir.join("minimap2.log"))?;
    if stats.candidates > 0 {
        let mut cmd = Command::new(&a.minimap2);
        match a.library_type {
            Library::Drna => cmd.args(["-ax", "splice", "-uf", "-k14"]),
            Library::PcrCdna => cmd.args(["-ax", "splice", "-uf"]),
            Library::Pacbio => cmd.args(["-ax", "splice:hq", "-uf"]),
        };
        cmd.args(["--secondary=no", "--eqx", "--MD", "-K", "40M", "-G"])
            .arg(a.max_intron.to_string())
            .arg("-t")
            .arg(a.threads.to_string());
        if !a.no_guide {
            cmd.arg("--junc-bed").arg(dir.join("hints.bed"));
        }
        cmd.arg(&a.genome).arg(dir.join("candidates.fa"));
        let mut run = Job::start(cmd.stdout(Stdio::piped()).stderr(Stdio::from(log)))?;
        let mut q = BufReader::new(File::open(dir.join("held.sam"))?).lines();
        let mut remap = BTreeMap::new();
        let mut count = 0;
        for line in BufReader::new(run.0.stdout.take().context("minimap2 stdout")?).lines() {
            let line = line?;
            if line.starts_with('@') {
                if line.starts_with("@SQ\t") {
                    sq(&line, &mut remap)?;
                }
                continue;
            }
            let v: Vec<_> = line.split('\t').collect();
            if v.get(1).context("mapper flag")?.parse::<u16>()? & 2304 != 0 {
                continue;
            }
            let original = q.next().context("too many primary records from mapper")??;
            let f: Vec<_> = original.split('\t').collect();
            let c = *f.get(2).context("missing candidate contig")?;
            ensure!(
                header.contains_key(c) && header.get(c) == remap.get(c),
                "mapper contig missing or different length for {c}"
            );
            evaluate(a, db, &f, &v, out, &mut audit, stats, clips)?;
            count += 1;
        }
        run.check(
            "minimap2 (verify reference, strand convention, single-part index and available RAM)",
        )?;
        ensure!(
            q.next().is_none() && count == stats.candidates,
            "mapper dropped candidates"
        );
        for (c, n) in &remap {
            if let Some(m) = header.get(c) {
                ensure!(m == n, "mapper chromosome {c} has inconsistent length");
            }
        }
    }
    if let Some(stage) = clips.take() {
        stage.finish(a, db, dir, header, out, &mut audit, stats)?;
    }
    audit.finish()?.flush()?;
    Ok(())
}
fn export(a: &Args, dir: &Path, stats: &Stats) -> Result<()> {
    let bam = dir.join("merged.bam");
    ensure!(
        Command::new(&a.samtools)
            .arg("quickcheck")
            .arg(&bam)
            .status()?
            .success(),
        "merged BAM failed quickcheck"
    );
    ensure!(
        Command::new(&a.samtools)
            .arg("index")
            .arg("-@")
            .arg(a.threads.min(3).to_string())
            .arg(&bam)
            .status()?
            .success(),
        "cannot index merged BAM"
    );
    let bed = dir.join("reads.bed");
    let mut writer = BufWriter::new(File::create(&bed)?);
    let options = BamToBiggOptions {
        group: a.sample.clone(),
        min_mapq: a.min_mapq,
        invalid_record_policy: InvalidRecordPolicy::Fail,
        ..Default::default()
    };
    let summary = write_bam_to_bed_writer(&bam, &options, &mut writer)?;
    writer.flush()?;
    ensure!(
        summary.converted_records as u64 == stats.eligible
            && summary.total_records as u64 == stats.eligible,
        "failed to conserve input read count"
    );
    let mut edits = BufWriter::new(File::create(dir.join("replacements.bed"))?);
    let mut missing = stats.edits.clone();
    let mut names = [0u8; 16];
    for ln in BufReader::new(File::open(&bed)?).lines() {
        let ln = ln?;
        let key = ln.split('\t').nth(3).context("read column")?;
        for (u, b) in names.iter_mut().zip(id(key)) {
            *u ^= b;
        }
        if missing.remove(key) {
            writeln!(edits, "{ln}")?;
        }
    }
    ensure!(
        names == stats.name_digest,
        "input and final BED have different read IDs"
    );
    verify_modbam(a, &bam, stats)?;
    ensure!(missing.is_empty(), "missing corrected read in TC BED");
    edits.flush()?;
    let mut w = BufWriter::new(File::create(dir.join("junctions.tsv"))?);
    writeln!(w, "chrom\tstrand\tleft\tright\tgene\tn")?;
    for ((chrom, neg, (left, right), gene), n) in &stats.sites {
        writeln!(
            w,
            "{chrom}\t{}\t{left}\t{right}\t{gene}\t{n}",
            if *neg { "-" } else { "+" }
        )?;
    }
    w.flush()?;
    Ok(())
}

pub(super) fn generate(a: &Args, dir: &Path) -> Result<()> {
    let db = if let Some(path) = a.reference.as_deref() {
        Catalog::load(path, &dir.join("hints.bed"), a.old_max_intron, a.max_intron)?
    } else {
        File::create(dir.join("hints.bed"))?;
        Catalog::default()
    };
    let mut clips = clip::Stage::start(a, dir)?;
    let mut stats = Stats::default();
    let mut sort = Job::start(
        Command::new(&a.samtools)
            .args([
                "sort", "--no-PG", "-O", "BAM", "-m", "256M", "-l", "3", "-@",
            ])
            .arg(a.threads.min(3).to_string())
            .arg("-T")
            .arg(dir.join("sort"))
            .arg("-o")
            .arg(dir.join("merged.bam"))
            .arg("-")
            .stdin(Stdio::piped()),
    )?;
    {
        let mut writer =
            BufWriter::with_capacity(1 << 20, sort.0.stdin.take().context("samtools sort stdin")?);
        let hdr = select(a, dir, &db, &mut writer, &mut stats, &mut clips)?;
        if stats.eligible == 0 {
            bail!("no eligible primary records");
        }
        align(a, dir, &db, &hdr, &mut writer, &mut stats, &mut clips)?;
        writer.flush()?;
    }
    sort.check("samtools sort")?;
    for f in ["candidates.fa", "held.sam", "hints.bed"] {
        fs::remove_file(dir.join(f))?;
    }
    ensure!(
        stats.candidates == stats.reasons.values().sum::<u64>()
            && stats.edits.len() as u64 == stats.replaced,
        "incomplete decision table"
    );
    export(a, dir, &stats)?;
    let mut report = serde_json::to_value(&stats)?;
    report["read_ids_checked"] = stats.eligible.into();
    report["mod_records_verified"] = stats.original_mm.into();
    report["annotated_long_sites"] = db.sites.into();
    report["unchanged"] = (stats.eligible - stats.replaced).into();
    report["sample"] = a.sample.clone().into();
    report["edited_junctions"] = stats.sites.len().into();
    fs::write(
        dir.join("summary.json"),
        serde_json::to_vec_pretty(&report)?,
    )?;
    Ok(())
}

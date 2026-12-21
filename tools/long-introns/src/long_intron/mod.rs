//! Optional pre-clustering step. No implicit changes to bam2bigg, flow or filter-isoforms.
mod seed;
mod splice;
mod stream;
#[cfg(test)]
mod tests;

use crate::verified_dir::sha256_file;
use anyhow::{ensure, Context, Result};
use serde_json::json;
use std::{
    fs,
    path::{Path, PathBuf},
    process::Command,
};

#[derive(Clone, Copy, Debug, clap::ValueEnum)]
pub enum Library {
    Drna,
    PcrCdna,
    Pacbio,
}

#[derive(Clone, Copy, Debug, clap::ValueEnum, PartialEq, Eq)]
pub enum ClipMode {
    /// Only the original annotated repair engine.
    Off,
    /// Use CIGAR + genome alone. Omit --reference.
    Only,
    /// Preserve accepted annotated repairs. Test remaining reads without junction hints.
    Augment,
}

#[derive(clap::Args, Debug)]
pub struct Args {
    /// Single-end, transcript-oriented alignments. The reader excludes unmapped, secondary and supplementary records.
    #[arg(short = 'b', long)]
    bam: PathBuf,
    /// Visible TC BED12+8 only. Gene ID in column 18. Do not use held-out annotation.
    #[arg(short = 'r', long)]
    reference: Option<PathBuf>,
    /// Optional terminal overhang discovery, never enabled by default.
    #[arg(long, value_enum, default_value_t=ClipMode::Off)]
    clip_mode: ClipMode,
    /// Indexed uncompressed reference FASTA matching -g. Required with clip mode if -g is an MMI.
    #[arg(long)]
    clip_fasta: Option<PathBuf>,
    /// Minimum overhang length on either side (>=40 nt).
    #[arg(long, default_value_t = 100)]
    clip_min: u32,
    /// Minimum distinct primary read IDs per new long junction within one sample (>=2).
    #[arg(long, default_value_t = 3)]
    clip_support: usize,
    /// In augment mode, report a new gap within this many bp at both annotated ends without editing.
    /// 0 keeps only the exact-annotation guard. Does not change mapping or TC clustering tolerance.
    #[arg(long, default_value_t = 2)]
    clip_near: u32,
    /// Screen the clipped sequence against the distant genomic flank before mapping.
    #[arg(long)]
    clip_seed: bool,
    /// Original full-length single-read FASTQ (plain or gzip) for verified hard clips.
    #[arg(long)]
    clip_fastq: Option<PathBuf>,
    /// Matching whole-genome FASTA or single-part minimap2 index. Match preset and contig names.
    #[arg(short = 'g', long)]
    genome: PathBuf,
    /// Output directory. Exact previous results can be verified and reused.
    #[arg(short = 'o', long)]
    out_dir: PathBuf,
    /// Sample name for BED group and unique read provenance.
    #[arg(long)]
    sample: String,
    /// Use the correct splice preset. Input must already be in transcript orientation.
    #[arg(long,value_enum,default_value_t=Library::Drna)]
    library_type: Library,
    /// Select introns strictly longer than this (bp).
    #[arg(long, default_value_t = 200000)]
    old_max_intron: u32,
    /// Maximum newly permitted gap (bp).
    #[arg(long, default_value_t = 1000000)]
    max_intron: u32,
    /// Input MAPQ threshold (0 keeps MAPQ 255 like bam2bigg). Replacement MAPQ is always at least 30.
    #[arg(long, default_value_t = 30)]
    min_mapq: u8,
    /// Abort on unaligned exon blocks. The default audits these in invalid.tsv and skips them like bam2bigg.
    #[arg(long)]
    fail_on_invalid: bool,
    /// Disable hints on the annotated route. The clip route never receives hints.
    #[arg(long)]
    no_guide: bool,
    /// Alignment threads. Up to three additional sort threads are used.
    #[arg(short = 't', long, default_value_t = 4)]
    threads: usize,
    #[arg(long, default_value = "minimap2")]
    minimap2: PathBuf,
    #[arg(long, default_value = "samtools")]
    samtools: PathBuf,
}
fn executable(path: &Path) -> Result<PathBuf> {
    if path.components().count() == 1 {
        for dir in std::env::split_paths(&std::env::var_os("PATH").unwrap_or_default()) {
            let p = dir.join(path);
            if p.is_file() {
                return Ok(p.canonicalize()?);
            }
        }
    }
    path.canonicalize()
        .with_context(|| format!("locate executable {path:?}"))
}
fn version(tool: &Path) -> Result<String> {
    let out = Command::new(tool)
        .arg("--version")
        .output()
        .with_context(|| format!("run {tool:?} --version"))?;
    ensure!(out.status.success(), "cannot determine version of {tool:?}");
    Ok(String::from_utf8_lossy(&out.stdout)
        .lines()
        .next()
        .context("missing version")?
        .to_owned())
}

pub fn run(mut a: Args) -> Result<()> {
    ensure!(
        a.threads > 0
            && a.threads <= 1024
            && a.old_max_intron > 0
            && a.old_max_intron < a.max_intron
            && a.max_intron <= i32::MAX as u32
            && a.min_mapq < 255,
        "invalid intron limits, MAPQ, or thread count"
    );
    ensure!(
        !a.sample.is_empty()
            && a.sample.len() <= 200
            && !matches!(a.sample.as_str(), "." | "..")
            && a.sample
                .bytes()
                .all(|b| b.is_ascii_alphanumeric() || b"._-".contains(&b)),
        "invalid sample name"
    );
    a.samtools = executable(&a.samtools)?;
    a.minimap2 = executable(&a.minimap2)?;
    a.bam = fs::canonicalize(&a.bam)?;
    if a.clip_mode == ClipMode::Only {
        ensure!(
            a.reference.is_none(),
            "--clip-mode only requires omitting --reference"
        );
        a.no_guide = true;
    } else {
        a.reference =
            Some(fs::canonicalize(a.reference.as_ref().context(
                "--reference is required unless --clip-mode only",
            )?)?);
    }
    if a.clip_mode == ClipMode::Off {
        ensure!(
            a.clip_fasta.is_none()
                && a.clip_fastq.is_none()
                && !a.clip_seed
                && a.clip_min == 100
                && a.clip_support == 3
                && a.clip_near == 2,
            "enable --clip-mode only or augment to use clipping options"
        );
    } else {
        ensure!(
            a.clip_min >= 40 && a.clip_support >= 2,
            "clip-min must be >=40 and clip-support >=2"
        );
        ensure!(
            a.clip_near <= 30 && (a.clip_mode == ClipMode::Augment || a.clip_near == 2),
            "--clip-near is for augment mode only, range 0..30"
        );
        let path = std::path::absolute(a.clip_fasta.as_deref().unwrap_or(&a.genome))?;
        trackcluster_rs::io::fasta::IndexedFasta::open(&path).context(
            "clip mode needs an uncompressed FASTA and its .fai, use --clip-fasta with an MMI",
        )?;
        a.clip_fasta = Some(path);
    }
    a.genome = fs::canonicalize(&a.genome)?;
    for f in [&a.bam, &a.genome]
        .into_iter()
        .chain(a.reference.iter())
        .chain(a.clip_fasta.iter())
        .chain(a.clip_fastq.iter())
    {
        ensure!(
            f.is_file() && f.metadata()?.len() > 0,
            "missing or empty input {f:?}"
        );
    }
    let mut request = json!({
        "schema":"tc_long_intron_v1","tool":{"name":env!("CARGO_PKG_NAME"),"version":env!("CARGO_PKG_VERSION")},"binary":sha256_file(&std::env::current_exe()?)?,
        "samtools":[version(&a.samtools)?,sha256_file(&a.samtools)?],
        "minimap2":[version(&a.minimap2)?,sha256_file(&a.minimap2)?],
        "bam":sha256_file(&a.bam)?,"genome":sha256_file(&a.genome)?,"reference":a.reference.as_ref().map(|p|sha256_file(p)).transpose()?,
        "sample":a.sample,"old_max_intron":a.old_max_intron,"max_intron":a.max_intron,
        "min_mapq":a.min_mapq,"fail_on_invalid":a.fail_on_invalid,"guide":!a.no_guide,"library":format!("{:?}",a.library_type),"threads":a.threads,
    });
    let mut files = vec![
        "merged.bam",
        "merged.bam.bai",
        "reads.bed",
        "replacements.bed",
        "decisions.tsv.gz",
        "summary.json",
        "junctions.tsv",
        "invalid.tsv",
        "minimap2.log",
    ];
    if let Some(fa) = a.clip_fasta.as_ref() {
        let mut index = fa.as_os_str().to_owned();
        index.push(".fai");
        request["clip"] = json!({"mode":format!("{:?}",a.clip_mode).to_lowercase(),
            "min":a.clip_min,"support":a.clip_support,"near":if a.clip_mode==ClipMode::Augment{a.clip_near}else{0},"seed":a.clip_seed,
            "fasta":sha256_file(fa)?,"fai":sha256_file(Path::new(&index))?,
            "fastq":a.clip_fastq.as_ref().map(|p|sha256_file(p)).transpose()?});
        files.extend([
            "clip_summary.json",
            "clip_junctions.tsv",
            "clip_reads.tsv.gz",
            "hard_clips.tsv.gz",
            "clip_minimap2.log",
        ]);
    }
    super::verified_dir::publish(&a.out_dir, &request, &files, |dir| {
        stream::generate(&a, dir)
    })?;
    eprintln!("{}", fs::read_to_string(a.out_dir.join("summary.json"))?);
    Ok(())
}

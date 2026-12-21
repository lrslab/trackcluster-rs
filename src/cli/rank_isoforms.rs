use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use anyhow::{ensure, Context};

use crate::cluster::priority::{self, Features, Profile};
use crate::flow::artifact_manifest::atomic_write_with;
use crate::io::{bed, fasta};

#[derive(clap::Args, Debug)]
pub struct Args {
    /// Unfiltered single-library catalog BED12 or bigGenePred
    #[arg(long)]
    isoform: PathBuf,

    /// Corresponding native gene,isoform_id,count CSV from flow
    #[arg(long)]
    counts: PathBuf,

    /// Same visible reference BED used for discovery
    #[arg(long)]
    reference: PathBuf,

    /// Original transcript-oriented single-library genomic BAM (MAPQ 30-254)
    #[arg(long)]
    bam: PathBuf,

    /// Uncompressed genomic FASTA with adjacent .fai index
    #[arg(long)]
    genome: PathBuf,

    /// Choose the review objective before inspecting validation evidence
    #[arg(long, value_enum)]
    profile: Profile,

    /// Full ranked TSV, one row per candidate novel spliced chain. Higher scores rank first
    #[arg(long, short)]
    out: PathBuf,

    /// Optional representative BED for chains in the review tier
    #[arg(long)]
    review_bed: Option<PathBuf>,

    /// Optional smaller shortlist calibrated against confirmation in both assays
    #[arg(long)]
    core_bed: Option<PathBuf>,

    /// Write the first K chains instead of the tier to --review-bed. Never truncates the TSV
    #[arg(long, requires = "review_bed", value_parser = crate::config::parse_minimum_support)]
    top_k: Option<usize>,

    /// Add previously unreported chains with coherent whole-read support and write their BED
    #[arg(long)]
    rescue_bed: Option<PathBuf>,

    /// Append the complete numeric feature vector to the ranked TSV
    #[arg(long)]
    features: bool,
}

pub fn run(args: Args) -> anyhow::Result<()> {
    let mut outputs: Vec<(&str, &Path)> = vec![("ranked TSV", &args.out)];
    if let Some(path) = &args.review_bed {
        outputs.push(("review BED", path));
    }
    if let Some(path) = &args.core_bed {
        outputs.push(("core BED", path));
    }
    if let Some(path) = &args.rescue_bed {
        outputs.push(("recovery BED", path));
    }
    super::ensure_distinct_inputs_and_outputs(
        &[
            ("catalog", &args.isoform),
            ("counts", &args.counts),
            ("reference", &args.reference),
            ("BAM", &args.bam),
            ("FASTA", &args.genome),
            ("FASTA index", &fasta::fai_path(&args.genome)),
        ],
        &outputs,
    )?;
    for (_, path) in outputs {
        ensure!(!path.is_dir(), "expected an output file, got {path:?}");
    }
    let mut models = bed::read_bed12(&args.isoform)?
        .collect::<Result<Vec<_>, _>>()
        .context("parse catalog BED")?;
    ensure!(!models.is_empty(), "catalog BED contains no models");
    let weights = priority::counts(&args.counts, &models)?;
    let mut fa = fasta::IndexedFasta::open(&args.genome)?;
    let ranking = priority::rank(
        &mut models,
        &weights,
        &args.reference,
        &args.bam,
        &mut fa,
        args.profile,
        args.rescue_bed.is_some(),
    )?;
    let total = ranking.rows.len();
    let review = ranking.rows.iter().filter(|r| r.review).count();
    let selected = args.top_k.unwrap_or(review).min(total);
    let version = ranking.version;
    let profile = args.profile.name();
    let cutoff = ranking.cutoff;
    let core_cutoff = ranking.core_cutoff;
    let core = ranking.rows.partition_point(|r| r.score >= core_cutoff);
    atomic_write_with(&args.out, |f| {
        let mut w = csv::WriterBuilder::new().delimiter(b'\t').from_writer(f);
        let mut header = vec![
            "rank",
            "model",
            "profile",
            "score",
            "cutoff",
            "review",
            "chain",
            "representative_id",
            "native_support",
            "exact_chain_reads",
            "end_reads",
            "novel_introns",
            "any_pass_filter",
            "representative_flags",
            "isoform_ids_json",
            "origin",
            "model_margin",
            "splice_like_gaps",
            "core_cutoff",
            "core",
            "rc2_margin",
            "joint_margin",
            "confirmation_margin",
            "exact_bonus",
            "retention_margin",
            "review_threshold",
            "core_threshold",
            "caution",
            "terminal3",
            "rc3_margin",
            "transfer_margin",
            "novel_bonus",
            "evidence_penalty",
        ];
        if args.features {
            header.extend_from_slice(Features::NAMES);
        }
        w.write_record(header)?;
        for (i, r) in ranking.rows.iter().enumerate() {
            let ids: Vec<_> = r.group.indices.iter().map(|&j| &models[j].name).collect();
            let mut values = vec![
                (i + 1).to_string(),
                version.to_owned(),
                profile.to_owned(),
                r.score.to_string(),
                cutoff.to_string(),
                u8::from(r.review).to_string(),
                r.group.signature(),
                ids[0].clone(),
                r.group.support.to_string(),
                r.features.exact.to_string(),
                r.features.end25.to_string(),
                r.features.n_novel.to_string(),
                u8::from(r.group.passed).to_string(),
                r.flags.join(","),
                serde_json::to_string(&ids)?,
                if r.group.recovered() {
                    "recovered"
                } else {
                    "native"
                }
                .to_owned(),
                r.margins.priority.to_string(),
                r.gaps
                    .iter()
                    .map(|g| format!("{}-{}:{}/{}", g.start, g.end, g.exact, g.nearby))
                    .collect::<Vec<_>>()
                    .join(","),
                core_cutoff.to_string(),
                u8::from(i < core).to_string(),
                r.margins.prior.to_string(),
                r.margins.joint.to_string(),
                r.margins.confirmation.to_string(),
                r.margins.exact_bonus.to_string(),
                r.margins.retention.to_string(),
                ranking.review_threshold.to_string(),
                ranking.core_threshold.to_string(),
                r.caution.clone(),
                r.features.terminal3.to_string(),
                r.margins.rc3.to_string(),
                r.margins
                    .transfer
                    .map(|x| x.to_string())
                    .unwrap_or_default(),
                r.novel_bonus.to_string(),
                r.evidence_penalty.to_string(),
            ];
            if args.features {
                values.extend(r.features.values().iter().map(f32::to_string));
            }
            w.write_record(values)?;
        }
        w.flush()?;
        Ok(())
    })?;
    let write_prefix = |path: &Path, count: usize| {
        atomic_write_with(path, |f| {
            let mut w = BufWriter::new(f);
            let reps = ranking
                .rows
                .iter()
                .take(count)
                .map(|r| &models[r.group.indices[0]]);
            bed::write_bed12_to_writer(&mut w, reps)?;
            w.flush()?;
            Ok(())
        })
    };
    if let Some(path) = &args.review_bed {
        write_prefix(path, selected)?;
    }
    if let Some(path) = &args.core_bed {
        write_prefix(path, core)?;
    }
    if let Some(path) = &args.rescue_bed {
        atomic_write_with(path, |f| {
            let mut w = BufWriter::new(f);
            let extra = ranking
                .rows
                .iter()
                .filter(|r| r.group.recovered())
                .map(|r| &models[r.group.indices[0]]);
            bed::write_bed12_to_writer(&mut w, extra)?;
            w.flush()?;
            Ok(())
        })?;
    }
    eprintln!("rank-isoforms: model={version} profile={profile} chains={total} core={core} review={review} cutoff={cutoff} (relative priority only)");
    Ok(())
}

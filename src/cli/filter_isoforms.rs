use std::io::{BufWriter, Write};
use std::path::PathBuf;

use anyhow::{ensure, Context};

use crate::cluster::evidence::{evaluate, Thresholds};
use crate::flow::artifact_manifest::atomic_write_with;
use crate::io::{bed, fasta};

#[derive(clap::Args, Debug)]
pub struct Args {
    /// Input catalog BED12 or bigGenePred from a single library
    #[arg(long)]
    isoform: PathBuf,

    /// Reference BED used for discovery
    #[arg(long)]
    reference: PathBuf,

    /// Original single-library, transcript-oriented genomic BAM with read sequences
    #[arg(long)]
    bam: PathBuf,

    /// Uncompressed genomic FASTA with adjacent .fai index
    #[arg(long)]
    genome: PathBuf,

    /// Selected BED. Unspliced models and annotated chains pass through unchanged
    #[arg(long, short)]
    out: PathBuf,

    /// TSV containing all model IDs, evidence and reasons for exclusion
    #[arg(long)]
    report: PathBuf,

    /// Minimum mapping quality for primary alignments (unknown MAPQ never counts)
    #[arg(long, default_value_t = 30, value_parser = clap::value_parser!(u8).range(0..=254))]
    min_mapq: u8,

    /// Minimum raw reads with the complete ordered intron chain
    #[arg(long, default_value_t = 5, value_parser = crate::config::parse_minimum_support)]
    min_chain_reads: usize,

    /// Minimum exact-chain reads ending within 25 nt of the reported 3' end
    #[arg(long, default_value_t = 3, value_parser = crate::config::parse_minimum_support)]
    min_end_reads: usize,

    /// Minimum exact-chain reads matching four exonic bases on both sides of each novel intron
    #[arg(long, default_value_t = 2, value_parser = crate::config::parse_minimum_support)]
    min_flank_reads: usize,

    /// Minimum fraction of exact-chain reads with matching flanks for each novel intron
    #[arg(long, default_value_t = 0.2, value_parser = crate::config::parse_unit_fraction)]
    min_flank_fraction: f64,
}

pub fn run(args: Args) -> anyhow::Result<()> {
    super::ensure_distinct_inputs_and_outputs(
        &[
            ("catalog", &args.isoform),
            ("reference", &args.reference),
            ("BAM", &args.bam),
            ("FASTA", &args.genome),
            ("FASTA index", &fasta::fai_path(&args.genome)),
        ],
        &[
            ("selected BED", &args.out),
            ("decision report", &args.report),
        ],
    )?;
    for target in [&args.out, &args.report] {
        ensure!(!target.is_dir(), "expected an output file, got {target:?}");
    }
    let models = bed::read_bed12(&args.isoform)?
        .collect::<Result<Vec<_>, _>>()
        .context("parse catalog BED")?;
    ensure!(!models.is_empty(), "catalog BED contains no models");
    let mut genome = fasta::IndexedFasta::open(&args.genome)?;
    let decisions = evaluate(
        &models,
        &args.reference,
        &args.bam,
        &mut genome,
        args.min_mapq,
        Thresholds {
            min_chain: args.min_chain_reads,
            min_end: args.min_end_reads,
            min_clean: args.min_flank_reads,
            min_fraction: args.min_flank_fraction,
        },
    )?;
    let kept = models
        .iter()
        .zip(&decisions)
        .filter_map(|(tx, d)| d.reasons.is_empty().then_some(tx));
    atomic_write_with(&args.report, |f| {
        let mut w = csv::WriterBuilder::new().delimiter(b'\t').from_writer(f);
        w.write_record([
            "isoform_id",
            "class",
            "retained",
            "exact_chain_reads",
            "end_reads",
            "novel_introns",
            "min_clean_reads",
            "reasons",
            "suspect_deletions_0based",
        ])?;
        let show = |v: Option<usize>| v.map_or_else(|| "NA".into(), |n| n.to_string());
        for (tx, d) in models.iter().zip(&decisions) {
            w.write_record([
                tx.name.as_str(),
                d.class,
                if d.reasons.is_empty() { "1" } else { "0" },
                &show(d.chain_reads),
                &show(d.end_reads),
                &d.novel_introns.to_string(),
                &show(d.min_clean),
                &d.reasons.join(","),
                &d.suspect_gaps
                    .iter()
                    .map(|site| format!("{}-{}:{}", site.start, site.end, site.exact))
                    .collect::<Vec<_>>()
                    .join(","),
            ])?;
        }
        w.flush()?;
        Ok(())
    })?;
    let n = kept.clone().count();
    atomic_write_with(&args.out, |f| {
        let mut w = BufWriter::new(f);
        bed::write_bed12_to_writer(&mut w, kept)?;
        w.flush()?;
        Ok(())
    })?;
    eprintln!(
        "filter-isoforms: models={} kept={n} excluded={} (no reassignment)",
        models.len(),
        models.len() - n
    );
    Ok(())
}

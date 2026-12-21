use crate::count::guided::{novel, refine, Decision, Refinement};
use crate::flow::artifact_manifest::{sha256_file, ToolIdentity};
use crate::model::Transcript;
use std::io::{BufWriter, Write};
use std::num::NonZeroUsize;
use std::path::{Path, PathBuf};

#[derive(clap::Args, Debug)]
pub struct Args {
    /// Original BED12 alignments. Each initially assigned molecule must occur once.
    #[arg(long)]
    pub reads: PathBuf,
    /// Native guided catalog (<prefix>_isoform.bed) with stable TrackCluster IDs.
    #[arg(long)]
    pub models: PathBuf,
    /// Original unique mappings (<prefix>_read_to_isoform.unique.tsv).
    #[arg(long)]
    pub assignments: PathBuf,
    /// New directory for the retained catalog, counts and evidence.
    /// Derived counts only. Keep native flow assignments and evidence for modification and poly(A) analysis.
    #[arg(short = 'o', long)]
    pub out_dir: PathBuf,
    /// Distinct initially assigned raw molecules with the entire exact intron chain.
    #[arg(long, default_value = "2")]
    pub min_support: NonZeroUsize,
    /// Maximum TES difference for labeling a possible 5' fragment.
    #[arg(long,default_value_t=crate::cluster::clusterj::DEFAULT_SAME_JUNCTION_THREE_PRIME_END_OFFSET)]
    pub fragment_end_window: u32,
    /// Junction tolerance used by the guided unique scorer for displaced reads.
    #[arg(long,default_value_t=crate::count::DEFAULT_UNIQUE_ASSIGNMENT_JUNCTION_OFFSET)]
    pub junction_offset: u32,
}

const FILES: &[&str] = &[
    "models.bed",
    "models.gtf",
    "counts.csv",
    "read_to_isoform.tsv",
    "evidence.tsv",
    "displaced.tsv",
    "shared_assignments.tsv",
];

fn writer(dir: &Path, name: &str) -> anyhow::Result<BufWriter<std::fs::File>> {
    Ok(BufWriter::new(std::fs::File::create(dir.join(name))?))
}

fn write(dir: &Path, models: Vec<Transcript>, result: Refinement) -> anyhow::Result<()> {
    let mut mappings = writer(dir, "read_to_isoform.tsv")?;
    let mut changes = writer(dir, "displaced.tsv")?;
    writeln!(changes, "read_id\told_id\tnew_id\tdecision")?;
    let mut ordered: Vec<_> = result.assignments.into_iter().collect();
    ordered.sort_unstable_by(|a, b| a.0.cmp(&b.0));
    for (read, a) in ordered {
        let old = &models[a.original].name;
        match a.decision {
            Decision::Kept => writeln!(mappings, "{read}\t{old}")?,
            Decision::Reassigned(i) => {
                let new = &models[i].name;
                writeln!(mappings, "{read}\t{new}")?;
                writeln!(changes, "{read}\t{old}\t{new}\treassigned")?;
            }
            Decision::Tied => writeln!(changes, "{read}\t{old}\t\ttied_best")?,
            Decision::NoCandidate => {
                writeln!(changes, "{read}\t{old}\t\tno_compatible_expressed_model")?
            }
        }
    }
    mappings.flush()?;
    changes.flush()?;
    let mut shared = writer(dir, "shared_assignments.tsv")?;
    writeln!(
        shared,
        "read_id\tmodel_id\toriginal_targets\tbaseline_weight\tfinal_weight"
    )?;
    for (read, a) in result.shared {
        let n = a.targets.len();
        let weight = 1.0 / n as f64;
        for i in a.targets {
            let kept = if result.evidence[i].retained {
                weight
            } else {
                0.0
            };
            writeln!(shared, "{read}\t{}\t{n}\t{weight}\t{kept}", models[i].name)?;
        }
    }
    shared.flush()?;
    let mut audit = writer(dir, "evidence.tsv")?;
    writeln!(audit,"model_id\tgene\tchrom\tstrand\texons\tclass\toriginal_count\tassigned_exact_chain\tretained\tpossible_5prime_fragment_parents\tbest_fragment_parent\tfinal_count\toriginal_unique\tfinal_unique\tinput_shared_weight")?;
    for (m, e) in models.iter().zip(&result.evidence) {
        let class = if !novel(m) {
            "reference"
        } else if m.exons.len() == 1 {
            "novel_single_exon"
        } else if e.retained {
            "supported_novel_chain"
        } else {
            "low_chain_support"
        };
        let parent = e.fragment_parent.map_or("", |i| models[i].name.as_str());
        let exact = if m.exons.len() == 1 {
            "NA".to_owned()
        } else {
            e.exact.to_string()
        };
        writeln!(
            audit,
            "{}\t{}\t{}\t{}\t{}\t{class}\t{}\t{exact}\t{}\t{}\t{parent}\t{}\t{}\t{}\t{}",
            m.name,
            m.metadata().gene_id().unwrap_or("none"),
            m.chrom,
            m.strand.as_char(),
            m.exons.len(),
            e.original_count(),
            e.retained,
            e.possible_parents,
            e.final_amount(),
            e.original,
            e.final_count,
            e.shared_weight
        )?;
    }
    audit.flush()?;
    let mut kept = Vec::new();
    let mut counts = Vec::new();
    for (mut m, e) in models.into_iter().zip(result.evidence) {
        if !e.retained {
            continue;
        }
        counts.push(crate::count::CountRecord {
            gene: m.metadata().gene_id().unwrap_or("none").to_owned(),
            isoform_id: m.name.clone(),
            count: e.final_amount(),
        });
        m.metadata_mut().set_name2(format!("|{}", e.final_amount()));
        kept.push(m);
    }
    crate::count::write_counts_csv(dir.join("counts.csv"), &counts)?;
    crate::io::bed::write_bed12(dir.join("models.bed"), kept.iter())?;
    crate::io::interchange::write_gtf(&dir.join("models.gtf"), &kept)
}

pub fn run(args: Args) -> anyhow::Result<()> {
    let request = serde_json::json!({
        "tool":ToolIdentity::current(), "mode":"guided_exact_chain_v1",
        "binary":sha256_file(&std::env::current_exe()?)?, "scope":"single_library","derived_counts":true,
        "reads_sha256":sha256_file(&args.reads)?, "models_sha256":sha256_file(&args.models)?,
        "assignments_sha256":sha256_file(&args.assignments)?, "min_support":args.min_support.get(),
        "fragment_end_window":args.fragment_end_window, "junction_offset":args.junction_offset
    });
    super::verified_dir::publish(&args.out_dir, &request, FILES, |dir| {
        let models = crate::io::bed::read_bed12(&args.models)?.collect::<Result<Vec<_>, _>>()?;
        let pairs = crate::count::read_read_to_isoform_tsv(&args.assignments)?;
        let result = refine(
            &models,
            &args.reads,
            pairs,
            args.min_support.get(),
            args.fragment_end_window,
            args.junction_offset,
        )?;
        write(dir, models, result)
    })
}

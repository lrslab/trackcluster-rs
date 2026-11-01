//! The single-gene entry point shares all scientific arguments with flow.

use std::collections::{BTreeMap, HashSet};
use std::path::PathBuf;

use anyhow::Context;
use clap::{ArgMatches, FromArgMatches};

#[derive(clap::Args, Debug)]
#[group(id = "flow_gene_args")]
pub struct Args {
    // Capture sources before the flattened flow parser consumes its matches.
    #[command(flatten)]
    pub sources: DiscoverySources,
    #[command(flatten)]
    pub flow: super::flow::Args,
    /// Override the analysis label; does not look up a gene in an annotation.
    #[arg(long)]
    pub gene_label: Option<String>,
    /// Completed selection.json that binds supplied selected-read snapshots.
    #[arg(long, conflicts_with = "count_only")]
    pub selection_provenance: Option<PathBuf>,
}

// Capture clap value origins during normal parsing, including library callers.
// Count-only must not mistake parser defaults for explicit discovery overrides.
#[derive(Debug, Default)]
pub struct DiscoverySources {
    explicit: HashSet<String>,
}

impl clap::Args for DiscoverySources {
    fn augment_args(command: clap::Command) -> clap::Command {
        command
    }
    fn augment_args_for_update(command: clap::Command) -> clap::Command {
        command
    }
}
impl FromArgMatches for DiscoverySources {
    fn from_arg_matches(matches: &ArgMatches) -> Result<Self, clap::Error> {
        let mut result = Self::default();
        result.update_from_arg_matches(matches)?;
        Ok(result)
    }
    fn update_from_arg_matches(&mut self, matches: &ArgMatches) -> Result<(), clap::Error> {
        for id in DISCOVERY_IDS {
            if matches.value_source(id) == Some(clap::parser::ValueSource::CommandLine) {
                self.explicit.insert((*id).to_owned());
            }
        }
        Ok(())
    }
}

const DISCOVERY_IDS: &[&str] = &[
    "cluster_mode",
    "sw_score",
    "batch_size",
    "batch_rounds",
    "name2_mode",
    "platform_preset",
    "junction_correction_offset",
    "junction_correction_min_support",
    "sl_partial_5prime_offset",
    "sl_same_junction_5prime_offset",
    "sl_5prime_cluster_offset",
    "sl_5prime_min_support",
    "same_junction_3prime_offset",
    "three_prime_cluster_offset",
    "three_prime_min_support",
    "overlap_cutoff1",
    "overlap_cutoff2",
    "overlap_intron_weight",
    "prepare_fraction_read",
    "prepare_fraction_ref",
    "invalid_read_policy",
    "max_reads_per_gene",
    "downsample_seed",
];

fn discovery_arguments(args: &super::flow::Args) -> BTreeMap<String, String> {
    let mut values = BTreeMap::new();
    macro_rules! required {
        ($($field:ident),* $(,)?) => { $(
            values.insert(stringify!($field).to_owned(), args.$field.to_string());
        )* };
    }
    macro_rules! optional {
        ($($field:ident),* $(,)?) => { $(
            if let Some(value) = args.$field { values.insert(stringify!($field).to_owned(), value.to_string()); }
        )* };
    }
    required!(
        cluster_mode,
        sw_score,
        batch_size,
        batch_rounds,
        name2_mode,
        platform_preset,
        overlap_cutoff1,
        overlap_cutoff2,
        overlap_intron_weight,
        prepare_fraction_read,
        prepare_fraction_ref,
        invalid_read_policy,
        max_reads_per_gene,
        downsample_seed
    );
    optional!(
        junction_correction_offset,
        junction_correction_min_support,
        sl_partial_5prime_offset,
        sl_same_junction_5prime_offset,
        sl_5prime_cluster_offset,
        sl_5prime_min_support,
        same_junction_3prime_offset,
        three_prime_cluster_offset,
        three_prime_min_support
    );
    values
}

fn restore_discovery(
    args: &mut super::flow::Args,
    values: &BTreeMap<String, String>,
) -> anyhow::Result<()> {
    macro_rules! required {
        ($($field:ident),* $(,)?) => { $(
            args.$field = values.get(stringify!($field))
                .with_context(|| format!("selection is missing discovery option {}", stringify!($field)))?
                .parse().map_err(|e| anyhow::anyhow!("invalid saved {}: {e}", stringify!($field)))?;
        )* };
    }
    macro_rules! optional {
        ($($field:ident),* $(,)?) => { $(
            args.$field = values.get(stringify!($field)).map(|v| v.parse()
                .map_err(|e| anyhow::anyhow!("invalid saved {}: {e}", stringify!($field)))).transpose()?;
        )* };
    }
    required!(
        cluster_mode,
        sw_score,
        batch_size,
        batch_rounds,
        name2_mode,
        platform_preset,
        overlap_cutoff1,
        overlap_cutoff2,
        overlap_intron_weight,
        prepare_fraction_read,
        prepare_fraction_ref,
        invalid_read_policy,
        max_reads_per_gene,
        downsample_seed
    );
    optional!(
        junction_correction_offset,
        junction_correction_min_support,
        sl_partial_5prime_offset,
        sl_same_junction_5prime_offset,
        sl_5prime_cluster_offset,
        sl_5prime_min_support,
        same_junction_3prime_offset,
        three_prime_cluster_offset,
        three_prime_min_support
    );
    Ok(())
}

pub fn run(mut args: Args) -> anyhow::Result<()> {
    crate::flow::path_key::SafePathComponent::parse("output prefix", &args.flow.prefix)?;
    if !args.flow.downsample_genes.is_empty() || args.flow.emit_pooled_reads {
        anyhow::bail!("flow-gene: --downsample-gene and --emit-pooled-reads are not supported; use --max-reads-per-gene and selected-read snapshots");
    }
    let mut discovery_arguments = discovery_arguments(&args.flow);
    if args.flow.count_only {
        if args.selection_provenance.is_some() {
            anyhow::bail!("flow-gene: --selection-provenance cannot be used with --count-only");
        }
        let saved = crate::flow::single_gene::load_selection(
            &crate::flow::single_gene::selection_path(&args.flow.output_root, &args.flow.prefix),
        )?;
        for id in &args.sources.explicit {
            if discovery_arguments.get(id) != saved.discovery_arguments.get(id) {
                anyhow::bail!("flow-gene: explicit discovery option {id} differs from the saved run; rerun without --count-only");
            }
        }
        restore_discovery(&mut args.flow, &saved.discovery_arguments)?;
        discovery_arguments = saved.discovery_arguments;
        if args.gene_label.is_none() {
            args.gene_label = Some(saved.gene);
        }
    }
    eprintln!(
        "flow-gene: clustering threads requested={} effective=1 (one chromosome/strand partition)",
        args.flow.threads
    );
    super::flow::run_with_single_gene(
        args.flow,
        Some(crate::flow::single_gene::SingleGeneOptions {
            gene_label: args.gene_label,
            selection_provenance: args.selection_provenance,
            discovery_arguments,
        }),
    )
}

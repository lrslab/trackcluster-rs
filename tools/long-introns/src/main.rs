//! Optional out-of-process realignment before native TrackCluster discovery.
mod long_intron;
mod verified_dir;

use clap::Parser;

#[derive(Parser)]
#[command(
    version,
    about = "Repair selected long introns with samtools and minimap2 before native discovery"
)]
struct Cli {
    #[command(flatten)]
    args: long_intron::Args,
}

fn main() -> anyhow::Result<()> {
    long_intron::run(Cli::parse().args)
}

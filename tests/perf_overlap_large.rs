use std::time::Instant;

use trackcluster_rs::cluster::{cluster_overlap, clusterj::Name2Mode};
#[path = "../benches/support/mod.rs"]
mod support;
use support::make_cluster_overlap_inputs;

fn env_parse<T: std::str::FromStr>(key: &str, default: T) -> T {
    std::env::var(key)
        .ok()
        .and_then(|value| value.parse::<T>().ok())
        .unwrap_or(default)
}

fn env_batch_sizes() -> Vec<usize> {
    std::env::var("TRACKCLUSTER_RS_PERF_BATCHES")
        .ok()
        .map(|value| {
            value
                .split(',')
                .filter_map(|part| part.trim().parse::<usize>().ok())
                .collect::<Vec<_>>()
        })
        .filter(|values| !values.is_empty())
        .unwrap_or_else(|| vec![0, 500, 100_000])
}

#[test]
#[ignore]
fn overlap_cluster_120k_speed_probe() {
    let refs_len = env_parse("TRACKCLUSTER_RS_PERF_REFS", 500usize);
    let reads_len = env_parse("TRACKCLUSTER_RS_PERF_READS", 120_000usize);
    let locus_span = env_parse("TRACKCLUSTER_RS_PERF_LOCUS_SPAN", 500_000u32);
    let seed = env_parse("TRACKCLUSTER_RS_PERF_SEED", 17u64);
    let batch_sizes = env_batch_sizes();

    assert!(
        reads_len > 100_000,
        "speed probe should exercise more than 100k simulated reads"
    );

    let (refs, reads) = make_cluster_overlap_inputs(seed, refs_len, reads_len, 10_000, locus_span);

    for batch_size in batch_sizes {
        let started = Instant::now();
        let result = cluster_overlap::cluster_with_options(
            &reads,
            Some(&refs),
            1,
            cluster_overlap::ClusterOptions {
                batch_size,
                name2_mode: Name2Mode::Coverage,
                ..cluster_overlap::ClusterOptions::default()
            },
        );
        let elapsed = started.elapsed();

        eprintln!(
            "overlap_speed_probe\trefs={refs_len}\treads={reads_len}\tlocus_span={locus_span}\tbatch_size={batch_size}\telapsed_s={:.6}\tisoforms={}\tmappings={}\tunused={}",
            elapsed.as_secs_f64(),
            result.isoforms.len(),
            result.read_to_isoform.len(),
            result.unused.len()
        );

        assert!(!result.isoforms.is_empty());
    }
}

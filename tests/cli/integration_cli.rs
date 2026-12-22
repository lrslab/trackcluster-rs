use std::process::Command;

const TRACKCLUSTER: &str = env!("CARGO_BIN_EXE_trackcluster");
const BATCH: &str = env!("CARGO_BIN_EXE_clusterj_batch");

#[track_caller]
fn stdout(binary: &str, args: &[&str]) -> String {
    let output = Command::new(binary).args(args).output().unwrap();
    assert!(
        output.status.success(),
        "{binary} {args:?}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).unwrap()
}

#[test]
fn help_and_version_snapshots_are_stable() {
    assert_eq!(
        stdout(TRACKCLUSTER, &["--help"]),
        include_str!("../golden/cli/trackcluster-help.txt")
    );
    assert_eq!(
        stdout(TRACKCLUSTER, &["--version"]),
        include_str!("../golden/cli/trackcluster-version.txt")
    );
    assert_eq!(
        stdout(BATCH, &["--version"]),
        include_str!("../golden/cli/clusterj-batch-version.txt")
    );
}

#[test]
fn clusterj_batch_help_has_versioned_command_metadata() {
    let stdout = stdout(BATCH, &["--help"]);
    assert!(stdout.starts_with("Batch runner for per-gene TrackCluster junction clustering\n"));
    assert!(stdout.contains("Usage: clusterj_batch"));
    assert!(stdout.contains("-V, --version"));
}

#[test]
fn high_expression_gene_cap_defaults_are_consistent() {
    let expected_default = format!(
        "[default: {}]",
        trackcluster_rs::flow::config::DEFAULT_MAX_READS_PER_GENE
    );
    let gene_cap = "--max-reads-per-gene <MAX_READS_PER_GENE>";
    let clusterj = stdout(TRACKCLUSTER, &["clusterj", "--help"]);
    assert!(clusterj.contains("--heartbeat-seconds"), "{clusterj}");
    for (help, flag) in [
        (stdout(TRACKCLUSTER, &["flow", "--help"]), gene_cap),
        (stdout(BATCH, &["--help"]), gene_cap),
        (clusterj, "--max-reads-per-locus <MAX_READS_PER_LOCUS>"),
    ] {
        assert!(help.contains(flag), "{help}");
        assert!(help.contains(&expected_default), "{help}");
    }
}

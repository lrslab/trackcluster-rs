use std::process::Command;

fn assert_trackcluster_rejects(args: &[&str], expected: &str) {
    let output = Command::new(env!("CARGO_BIN_EXE_trackcluster"))
        .args(args)
        .output()
        .expect("run trackcluster");
    assert!(
        !output.status.success(),
        "unexpected success for arguments {args:?}"
    );
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains(expected),
        "stderr did not contain {expected:?} for arguments {args:?}:\n{stderr}"
    );
}

fn with_inputs(command: &str) -> [&str; 5] {
    [
        command,
        "--reads",
        "reads.bed",
        "--reference",
        "reference.bed",
    ]
}

const OUTPUT: [&str; 4] = ["--output-root", "out", "--prefix", "sample"];

#[test]
fn cluster_rejects_nonfinite_out_of_range_and_zero_values() {
    let base = with_inputs("cluster");
    for (option, value, expected) in [
        ("--threads", "0", "worker threads must be at least 1"),
        ("--cutoff1", "NaN", "must be finite"),
        ("--cutoff1", "inf", "must be finite"),
        ("--cutoff2", "1.01", "must be within [0, 1]"),
        ("--intron-weight", "-0.1", "must be nonnegative"),
        ("--intron-weight", "inf", "must be finite"),
        ("--sl-partial-5prime-offset", "-1", "nonnegative integer"),
    ] {
        let mut args = base.to_vec();
        args.extend([option, value]);
        assert_trackcluster_rejects(&args, expected);
    }
}

#[test]
fn flow_and_preparedir_reject_invalid_fractions() {
    for (command, option, value, expected) in [
        (
            "flow",
            "--prepare-fraction-read",
            "-0.01",
            "must be within [0, 1]",
        ),
        ("preparedir", "--fraction-ref", "NaN", "must be finite"),
    ] {
        let mut args = with_inputs(command).to_vec();
        args.extend(OUTPUT);
        args.extend([option, value]);
        assert_trackcluster_rejects(&args, expected);
    }
}

#[test]
fn flow_modification_tuning_options_require_a_modification_manifest() {
    for extra in [
        &["--mod-min-callable", "2"][..],
        &["--mod-min-read-join-rate", "0.8"],
        &["--mod-allow-low-join"],
    ] {
        let mut args = with_inputs("flow").to_vec();
        args.extend(OUTPUT);
        args.extend_from_slice(extra);
        assert_trackcluster_rejects(&args, "--mod-manifest");
    }
}

#[test]
fn clusterj_rejects_zero_support_and_negative_offsets() {
    let base = with_inputs("clusterj");
    for (option, value, expected) in [
        (
            "--junction-correction-min-support",
            "0",
            "minimum support must be at least 1",
        ),
        (
            "--sl-5prime-min-support",
            "0",
            "minimum support must be at least 1",
        ),
        (
            "--3prime-min-support",
            "0",
            "minimum support must be at least 1",
        ),
        (
            "--junction-correction-offset",
            "-1",
            "base-pair offset must be a nonnegative integer",
        ),
    ] {
        let mut args = base.to_vec();
        args.extend([option, value]);
        assert_trackcluster_rejects(&args, expected);
    }
}

#[test]
fn description_rejects_invalid_fusion_fraction() {
    assert_trackcluster_rejects(
        &[
            "desc",
            "--isoform",
            "isoform.bed",
            "--reference",
            "reference.bed",
            "--fusion-fraction-read",
            "2",
        ],
        "must be within [0, 1]",
    );
}

#[test]
fn batch_binary_rejects_zero_threads_before_io() {
    let output = Command::new(env!("CARGO_BIN_EXE_clusterj_batch"))
        .args([
            "--input-root",
            "input",
            "--output-root",
            "output",
            "--threads",
            "0",
        ])
        .output()
        .expect("run clusterj-batch");
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("worker threads must be at least 1"));
}

fn assert_count_only_rejects(option: &str) {
    let mut args = vec![
        "flow",
        "--count-only",
        option,
        "--reference",
        "reference.bed",
    ];
    args.extend(OUTPUT);
    assert_trackcluster_rejects(&args, "cannot be used with --count-only");
}

#[test]
fn count_only_rejects_irrelevant_strict_gene_error_flag() {
    assert_count_only_rejects("--strict-gene-errors");
}

#[test]
fn count_only_rejects_force_instead_of_ignoring_it() {
    assert_count_only_rejects("--force");
}

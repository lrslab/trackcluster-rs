mod common;

use std::fs;

use common::{
    assert_success, clustering_options, example, lines, repo_path, run_trackcluster, trackcluster,
    TestDir,
};

#[test]
fn count_output_root_mode_matches_golden_output() {
    let reads = example("reads.bed");
    let reference = example("ref.bed");
    let golden_csv = repo_path("tests/golden/count/isoform_count.csv");

    let out_dir = TestDir::new("count_output_root");
    let prefix = "sample";

    let output = run_trackcluster(&[
        "flow",
        "-s",
        reads.to_str().unwrap(),
        "-r",
        reference.to_str().unwrap(),
        "-o",
        out_dir.to_str().unwrap(),
        "--prefix",
        prefix,
    ]);
    assert_success(&output, "flow before output-root count");

    let output = run_trackcluster(&[
        "count",
        "-r",
        reference.to_str().unwrap(),
        "-o",
        out_dir.to_str().unwrap(),
        "--prefix",
        prefix,
    ]);
    assert_success(&output, "output-root count");

    let count_csv = out_dir.join(format!("{prefix}_isoform_count.csv"));
    assert_eq!(lines(&count_csv), lines(&golden_csv));

    assert!(out_dir
        .join(format!("{prefix}_read_to_isoform.unique.tsv"))
        .exists());
}

#[test]
fn legacy_count_matches_golden_output() {
    let reads = example("reads.bed");
    let reference = example("ref.bed");
    let isoform = repo_path("tests/golden/clusterj/isoform.bed");
    let golden_csv = repo_path("tests/golden/count/isoform_count.csv");

    let out_dir = TestDir::new("count");
    let out_csv = out_dir.join("isoform_count.csv");

    let output = run_trackcluster(&[
        "count",
        "-s",
        reads.to_str().unwrap(),
        "-r",
        reference.to_str().unwrap(),
        "-i",
        isoform.to_str().unwrap(),
        "--unique-assignment-junction-offset",
        "8",
        "--out",
        out_csv.to_str().unwrap(),
    ]);
    assert_success(&output, "legacy count");

    let produced = fs::read_to_string(&out_csv).expect("read produced csv");
    let golden = fs::read_to_string(golden_csv).expect("read golden csv");
    assert_eq!(produced, golden);
    let provenance = fs::read_to_string(out_csv.with_extension("provenance.tsv"))
        .expect("read unique-assignment provenance");
    assert!(provenance.contains("unique_assignment_junction_offset\t8\n"));
}

#[test]
fn legacy_count_rejects_an_output_that_aliases_an_input() {
    let root = TestDir::new("count_output_alias");
    let reads = root.join("reads.bed");
    let reference = root.join("reference.bed");
    let isoform = root.join("isoform.bed");
    fs::copy(example("reads.bed"), &reads).unwrap();
    fs::copy(example("ref.bed"), &reference).unwrap();
    fs::copy(repo_path("tests/golden/clusterj/isoform.bed"), &isoform).unwrap();
    let original = fs::read(&isoform).unwrap();

    let output = trackcluster()
        .args(["count", "--reads"])
        .arg(&reads)
        .arg("--reference")
        .arg(&reference)
        .arg("--isoform")
        .arg(&isoform)
        .arg("--out")
        .arg(&isoform)
        .output()
        .unwrap();
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("refer to the same file"));
    assert_eq!(fs::read(&isoform).unwrap(), original);
}

#[test]
fn count_fractional_mode_preserves_split_counts() {
    let reads = example("reads.bed");
    let reference = example("ref.bed");
    let isoform = repo_path("tests/golden/clusterj/isoform.bed");

    let out_dir = TestDir::new("count_fractional");
    let out_csv = out_dir.join("isoform_count.csv");
    fs::write(out_csv.with_extension("provenance.tsv"), "stale\n")
        .expect("write stale unique-assignment provenance");

    let output = run_trackcluster(&[
        "count",
        "-s",
        reads.to_str().unwrap(),
        "-r",
        reference.to_str().unwrap(),
        "-i",
        isoform.to_str().unwrap(),
        "--assignment-mode",
        "fractional",
        "--out",
        out_csv.to_str().unwrap(),
    ]);
    assert_success(&output, "fractional count");

    let produced = fs::read_to_string(out_csv).expect("read produced csv");
    assert_eq!(
        produced,
        "gene,isoform_id,count\nGENEA,ref_a,0.5\nGENEA,ref_b,0.5\n"
    );
    assert!(!out_dir.join("isoform_count.provenance.tsv").exists());
}

#[test]
fn standalone_count_takes_the_options_the_isoforms_were_clustered_with() {
    for option in clustering_options() {
        let dir = TestDir::new("count_clustering_option");
        fs::write(dir.join("ref.bed"), &option.reference).unwrap();
        fs::write(dir.join("reads.bed"), &option.reads).unwrap();
        let run = |args: &[&str]| {
            let output = trackcluster()
                .current_dir(&*dir)
                .args(args)
                .args(["--reads", "reads.bed", "--reference", "ref.bed"])
                .output()
                .unwrap();
            assert_success(&output, &format!("{args:?}"));
        };
        let given = [option.name, option.value];
        run(&[&["clusterj", "--out", "isoform.bed"][..], &given].concat());

        let count = |out: &str, given: &[&str]| -> Vec<String> {
            run(&[&["count", "--isoform", "isoform.bed", "--out", out], given].concat());
            lines(&dir.join(out))
                .iter()
                .skip(1)
                .map(|line| line.rsplit(',').next().unwrap().to_owned())
                .collect()
        };
        assert_eq!(count("without.csv", &[]), option.counts_without);
        assert_eq!(count("with.csv", &given), option.counts_with);
        let provenance = lines(&dir.join("with.provenance.tsv"));
        assert!(
            provenance.iter().any(|row| row == option.provenance),
            "{provenance:?}"
        );
    }
}

#[test]
fn count_refuses_clustering_options_it_would_ignore() {
    let modes = [
        (
            "--output-root out --prefix s --reference r",
            "cannot be used with",
        ),
        (
            "--assign-against-catalog --reads s --isoform i --out o",
            "cannot be used with",
        ),
        (
            "--assignment-mode fractional --reads s --reference r --isoform i --out o",
            "require --assignment-mode unique",
        ),
    ];
    for option in clustering_options() {
        for (mode, reason) in modes {
            let output = trackcluster()
                .arg("count")
                .args(mode.split(' '))
                .args([option.name, option.value])
                .output()
                .unwrap();
            assert!(!output.status.success(), "{mode:?} {}", option.name);
            let stderr = String::from_utf8_lossy(&output.stderr);
            assert!(
                stderr.contains(option.name) && stderr.contains(reason),
                "{stderr}"
            );
        }
    }
}

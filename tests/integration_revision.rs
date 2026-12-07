//! Regressions for the five executable-code review findings.
mod common;

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use common::{assert_success, TestDir};

fn example(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("examples")
        .join(name)
}

fn tree(root: &Path) -> BTreeMap<PathBuf, Vec<u8>> {
    fn visit(root: &Path, dir: &Path, files: &mut BTreeMap<PathBuf, Vec<u8>>) {
        for entry in fs::read_dir(dir).unwrap() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                visit(root, &path, files);
            } else {
                files.insert(
                    path.strip_prefix(root).unwrap().to_owned(),
                    fs::read(path).unwrap(),
                );
            }
        }
    }
    let mut files = BTreeMap::new();
    visit(root, root, &mut files);
    files
}

fn rejected(output: &Output, message: &str) {
    assert!(!output.status.success(), "unexpected success");
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains(message), "expected {message:?}: {stderr}");
}

fn flow(input: &Path, out: &Path, mode: &str) -> Command {
    flow_with_mod_manifest(input, out, mode, &input.join("mods.tsv"))
}

fn flow_with_mod_manifest(input: &Path, out: &Path, mode: &str, mods: &Path) -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_trackcluster"));
    command
        .arg(mode)
        .arg("--reference")
        .arg(input.join("ref.bed"))
        .arg("--manifest")
        .arg(input.join("samples.tsv"))
        .arg("--mod-manifest")
        .arg(mods)
        .arg("--polya-manifest")
        .arg(input.join("tails.tsv"))
        .arg("--output-root")
        .arg(out)
        .args([
            "--prefix",
            "gene",
            "--max-reads-per-gene",
            "0",
            "--heartbeat-seconds",
            "0",
            "--mod-analysis-threshold",
            "a1=0.5",
        ]);
    command
}

fn inputs() -> TestDir {
    let input = TestDir::new("revision-inputs");
    for (source, destination) in [
        ("ref.bed", "ref.bed"),
        ("reads.bed", "reads.bed"),
        ("single_gene.observations.tsv", "observations.tsv"),
        ("single_gene.assay.json", "assay.json"),
        ("polya.nanopolish.tsv", "polya.tsv"),
    ] {
        fs::copy(example(source), input.join(destination)).unwrap();
    }
    fs::write(
        input.join("samples.tsv"),
        "sample\treads\tgroup\nS1\treads.bed\tcontrol\n",
    )
    .unwrap();
    fs::write(input.join("mods.tsv"), "sample\tassay_id\tobservations\tassay_metadata\tcoverage_bam\nS1\ta1\tobservations.tsv\tassay.json\tNA\n").unwrap();
    fs::write(
        input.join("tails.tsv"),
        "sample\tgroup\tnanopolish\nS1\tcontrol\tpolya.tsv\n",
    )
    .unwrap();
    input
}

fn count(input: &Path, out: &Path, assignment: &str) -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_trackcluster"));
    command
        .args(["count", "--reference"])
        .arg(input.join("ref.bed"))
        .arg("--output-root")
        .arg(out)
        .args(["--prefix", "gene", "--assignment-mode", assignment]);
    command
}

fn summary(out: &Path, destination: &Path) -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_trackcluster"));
    command
        .args(["mod-site-summary", "--sites"])
        .arg(out.join("gene.isoform_mod_sites.tsv"))
        .arg("--out")
        .arg(destination);
    command
}

fn assert_optional_results_invalid(out: &Path, destination: &Path) {
    assert!(!out.join("gene.mod.current.json").exists());
    assert!(out.join("gene.mod.generations").is_dir());
    for suffix in ["isoform_polya.tsv", "read_polya.tsv", "polya_qc.tsv"] {
        assert!(
            !out.join(format!("gene.{suffix}")).exists(),
            "stale {suffix}"
        );
    }
    rejected(&summary(out, destination).output().unwrap(), "stale");
    rejected(
        &Command::new(env!("CARGO_BIN_EXE_trackcluster"))
            .args(["mod-contrast", "--design"])
            .arg(out.join("gene.isoform_mod_design.tsv"))
            .arg("--contrasts")
            .arg(destination.with_extension("unused.tsv"))
            .arg("--out")
            .arg(destination)
            .output()
            .unwrap(),
        "stale",
    );
}

#[test]
fn recount_invalidates_optional_results_for_cli_and_shared_api() {
    use trackcluster_rs::flow::{config::*, full::*};
    for mode in ["flow", "flow-gene"] {
        for recount in ["fractional", "unique", "api"] {
            let input = inputs();
            let out = TestDir::new("revision-recount");
            assert_success(
                &flow(&input, &out, mode).output().unwrap(),
                "initial optional outputs",
            );
            assert!(out.join("gene.isoform_polya.tsv").is_file());
            let before = fs::read(out.join("gene_isoform_count.csv")).unwrap();
            let history = tree(&out.join("gene.mod.generations"));
            if recount == "api" {
                run_full_flow(FullFlowOptions {
                    cluster_mode: ClusterMode::Clusterj,
                    reads: None,
                    manifest: None,
                    reference: input.join("ref.bed"),
                    output_root: out.to_path_buf(),
                    prefix: "gene".to_owned(),
                    prepare: PrepareConfig::default(),
                    clustering: ClusteringConfig::default(),
                    counting: CountingConfig::default(),
                    runtime: RuntimeConfig {
                        heartbeat_seconds: 0,
                        ..RuntimeConfig::default()
                    },
                    downsample: DownsampleConfig {
                        max_reads_per_gene: 0,
                        ..DownsampleConfig::default()
                    },
                    emit_pooled_reads: false,
                    count_only: true,
                    novel_genes: None,
                })
                .unwrap();
            } else {
                assert_success(&count(&input, &out, recount).output().unwrap(), "recount");
            }
            if recount == "fractional" {
                assert_ne!(
                    before,
                    fs::read(out.join("gene_isoform_count.csv")).unwrap()
                );
            }
            assert_optional_results_invalid(&out, &input.join("summary"));
            assert_eq!(tree(&out.join("gene.mod.generations")), history);
        }
    }
}

#[test]
fn failed_recount_preflight_preserves_the_previous_generation() {
    let input = inputs();
    let out = TestDir::new("revision-recount-preflight");
    assert_success(
        &flow(&input, &out, "flow").output().unwrap(),
        "initial flow",
    );
    let artifact = out.join("GENEA/GENEA_simple_coveragej.bed");
    let contents = fs::read(&artifact).unwrap();
    fs::remove_file(&artifact).unwrap();
    let before = tree(&out);
    rejected(
        &count(&input, &out, "unique").output().unwrap(),
        "count-only preflight",
    );
    assert_eq!(tree(&out), before);
    fs::write(artifact, contents).unwrap();
    assert_success(
        &summary(&out, &input.join("valid-summary"))
            .output()
            .unwrap(),
        "preserved generation",
    );
}

#[test]
fn changing_unique_assignment_tolerance_invalidates_dependents_even_on_late_failure() {
    for late_failure in [false, true] {
        let input = inputs();
        // The read starts 2 bp before `nearer_start` begins. Within the default
        // tolerance that is the same start, and the read goes to the isoform with the
        // nearer ends. At tolerance 0 the read runs past `nearer_start`, which leaves
        // `longer_start`.
        fs::write(input.join("ref.bed"), concat!(
            "chr1\t100\t400\tlonger_start\t0\t+\t0\t0\t0\t2\t100,100,\t0,200,\tnone\tnone\tnone\tnone\tisoform_anno\tGENEA\n",
            "chr1\t110\t400\tnearer_start\t0\t+\t0\t0\t0\t2\t90,100,\t0,190,\tnone\tnone\tnone\tnone\tisoform_anno\tGENEA\n",
        )).unwrap();
        fs::write(
            input.join("reads.bed"),
            "chr1\t108\t400\tread_trunc\t0\t+\t0\t0\t0\t2\t92,100,\t0,192,\n",
        )
        .unwrap();
        let out = TestDir::new("revision-unique-tolerance");
        assert_success(
            &flow(&input, &out, "flow").output().unwrap(),
            "initial unique assignment",
        );
        let before = fs::read(out.join("gene_read_to_isoform.unique.tsv")).unwrap();
        assert_eq!(before, b"S1::read_trunc\tnearer_start\n");
        if late_failure {
            fs::remove_file(out.join("gene_desc.txt")).unwrap();
            fs::create_dir(out.join("gene_desc.txt")).unwrap();
        }
        let result = count(&input, &out, "unique")
            .args(["--unique-assignment-junction-offset", "0"])
            .output()
            .unwrap();
        if late_failure {
            rejected(&result, "publish derived output");
        } else {
            assert_success(&result, "changed unique assignment tolerance");
        }
        assert_eq!(
            fs::read(out.join("gene_read_to_isoform.unique.tsv")).unwrap(),
            b"S1::read_trunc\tlonger_start\n"
        );
        assert_optional_results_invalid(&out, &input.join("summary"));
    }
}

#[cfg(unix)]
#[test]
fn modification_fasta_index_and_aliases_are_protected_before_mutation() {
    use std::os::unix::fs::symlink;
    for mode in ["flow", "flow-gene"] {
        for alias in ["fasta_index", "symlink", "hardlink"] {
            let input = inputs();
            let out = input.join("output");
            assert_success(
                &flow(&input, &out, mode).output().unwrap(),
                "initial alias protection flow",
            );
            let mut command = flow(&input, &out, mode);
            if alias == "fasta_index" {
                fs::write(input.join("genome.fa"), ">chr1\nA\n").unwrap();
                fs::write(out.join("protected.fai"), "chr1\t1\t6\t1\t2\n").unwrap();
                symlink(out.join("protected.fai"), input.join("genome.fa.fai")).unwrap();
                command
                    .arg("--mod-reference-fasta")
                    .arg(input.join("genome.fa"));
            } else {
                fs::copy(input.join("observations.tsv"), out.join("protected.tsv")).unwrap();
                let external = input.join("observations-alias.tsv");
                if alias == "symlink" {
                    symlink(&out, input.join("output-alias")).unwrap();
                } else {
                    fs::hard_link(out.join("protected.tsv"), &external).unwrap();
                }
                let path = if alias == "symlink" {
                    "output-alias/protected.tsv"
                } else {
                    "observations-alias.tsv"
                };
                fs::write(input.join("mods.tsv"), format!("sample\tassay_id\tobservations\tassay_metadata\tcoverage_bam\nS1\ta1\t{path}\tassay.json\tNA\n")).unwrap();
            }
            let before = tree(&out);
            rejected(&command.output().unwrap(), "pipeline-owned output_root");
            assert_eq!(tree(&out), before, "{mode}/{alias}");
        }
    }
}

#[test]
fn managed_readers_bind_current_catalog_and_mapping_without_using_the_producer_cwd() {
    let input = inputs();
    let out = input.join("output");
    // Produce relative artifact paths, then read from a different working directory.
    assert_success(
        &flow(&input, Path::new("output"), "flow")
            .current_dir(input.path())
            .output()
            .unwrap(),
        "relative output flow",
    );
    let elsewhere = TestDir::new("revision-reader-cwd");
    assert_success(
        &summary(&out, &elsewhere.join("valid"))
            .current_dir(elsewhere.path())
            .output()
            .unwrap(),
        "current output from another cwd",
    );
    for artifact in ["gene_isoform.bed", "gene_read_to_isoform.unique.tsv"] {
        let path = out.join(artifact);
        let original = fs::read(&path).unwrap();
        let mut changed = original.clone();
        changed.extend_from_slice(b"\n");
        fs::write(&path, changed).unwrap();
        rejected(
            &summary(&out, &elsewhere.join("invalid")).output().unwrap(),
            "failed hash validation",
        );
        fs::write(&path, original).unwrap();
    }
}

#[test]
fn full_and_single_gene_flows_protect_all_nested_modification_inputs() {
    for mode in ["flow", "flow-gene"] {
        let input = inputs();
        let out = input.join("output");
        assert_success(
            &flow(&input, &out, mode).output().unwrap(),
            "initial managed flow",
        );
        for role in [
            "observations",
            "assay_metadata",
            "coverage_bam",
            "manifest",
            "fasta",
            "contrasts",
        ] {
            let protected = out.join("external-input");
            fs::copy(
                input.join(if role == "assay_metadata" {
                    "assay.json"
                } else {
                    "observations.tsv"
                }),
                &protected,
            )
            .unwrap();
            let mut fields = ["observations.tsv", "assay.json", "NA"];
            if let Some(index) = ["observations", "assay_metadata", "coverage_bam"]
                .iter()
                .position(|value| *value == role)
            {
                fields[index] = "output/external-input";
            }
            fs::write(input.join("mods.tsv"), format!("sample\tassay_id\tobservations\tassay_metadata\tcoverage_bam\nS1\ta1\t{}\t{}\t{}\n", fields[0], fields[1], fields[2])).unwrap();
            let mut cmd = flow(&input, &out, mode);
            if role == "manifest" {
                fs::write(&protected, "sample\tassay_id\tobservations\tassay_metadata\tcoverage_bam\nS1\ta1\t../observations.tsv\t../assay.json\tNA\n").unwrap();
                cmd = flow_with_mod_manifest(&input, &out, mode, &protected);
            }
            if role == "fasta" || role == "contrasts" {
                cmd.arg(if role == "fasta" {
                    "--mod-reference-fasta"
                } else {
                    "--mod-contrasts"
                })
                .arg(&protected);
                if role == "fasta" {
                    fs::write(out.join("external-input.fai"), "index").unwrap();
                }
            }
            let before = tree(&out);
            rejected(&cmd.output().unwrap(), "pipeline-owned output_root");
            assert_eq!(tree(&out), before, "{mode}/{role}");
        }
    }
}

#[test]
fn flow_rejects_an_observation_that_is_also_the_future_catalog_before_writing() {
    let input = inputs();
    let out = input.join("output");
    fs::create_dir(&out).unwrap();
    let observation = out.join("gene_isoform.bed");
    fs::copy(input.join("observations.tsv"), &observation).unwrap();
    fs::write(input.join("mods.tsv"), "sample\tassay_id\tobservations\tassay_metadata\tcoverage_bam\nS1\ta1\toutput/gene_isoform.bed\tassay.json\tNA\n").unwrap();
    let before = tree(&out);
    rejected(
        &flow(&input, &out, "flow").output().unwrap(),
        "pipeline-owned output_root",
    );
    assert_eq!(tree(&out), before);
}

#[test]
fn case_collisions_and_wrong_identity_preserve_a_previous_flow() {
    let input = inputs();
    let out = input.join("output");
    assert_success(
        &flow(&input, &out, "flow").output().unwrap(),
        "initial flow",
    );
    let before = tree(&out);
    let original = fs::read_to_string(input.join("ref.bed")).unwrap();
    // Assign both reference isoforms to different case spellings of the same key. A
    // gene only gets a folder when a read is assigned to it, and the example read ends
    // closest to `ref_a`, so add a read on the upstream intron that only `ref_b` has.
    let mut reads = fs::read_to_string(input.join("reads.bed")).unwrap();
    reads.push_str("chr1\t80\t110\tread_upstream\t1\t+\t0\t0\t0\t2\t10,10,\t0,20,\tnone\tnone\tnone\t-1,-1,\tnanopore_read\tnone\tgroup1\tnone\n");
    fs::write(input.join("reads.bed"), reads).unwrap();
    let mut lines = original.lines();
    fs::write(
        input.join("ref.bed"),
        format!(
            "{}\n{}\n",
            lines.next().unwrap(),
            lines.next().unwrap().replace("GENEA", "genea")
        ),
    )
    .unwrap();
    rejected(
        &flow(&input, &out, "flow").output().unwrap(),
        "path-key collision",
    );
    assert_eq!(tree(&out), before);

    // Only run the actual alias case when this temporary volume ignores case.
    if out.join("genea/.trackcluster_gene_id").exists() {
        fs::write(input.join("ref.bed"), original.replace("GENEA", "genea")).unwrap();
        for mode in ["flow", "flow-gene"] {
            rejected(
                &flow(&input, &out, mode).output().unwrap(),
                "identity mismatch",
            );
            assert_eq!(tree(&out), before);
        }
    }
}

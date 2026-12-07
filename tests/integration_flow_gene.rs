mod common;

use std::collections::BTreeMap;
use std::fs;
use std::io::Write;
use std::path::Path;
use std::process::{Command, Output};

use common::{assert_success, TestDir};
use serde_json::Value;

fn bed(chrom: &str, start: u32, end: u32, name: &str, strand: &str) -> String {
    format!(
        "{chrom}\t{start}\t{end}\t{name}\t0\t{strand}\t0\t0\t0\t1\t{},\t0,\n",
        end - start
    )
}

fn fixture() -> TestDir {
    let input = TestDir::new("flow_gene_input");
    fs::write(input.join("ref.bed"), bed("chr1", 100, 200, "ref", "+")).unwrap();
    fs::write(input.join("reads.bed"), bed("chr1", 110, 190, "r1", "+")).unwrap();
    input
}

fn command(input: &Path, out: &Path) -> Command {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_trackcluster"));
    cmd.args(["flow-gene", "--reference"])
        .arg(input.join("ref.bed"))
        .arg("--output-root")
        .arg(out)
        .args(["--prefix", "gene", "--heartbeat-seconds", "0"]);
    cmd
}

fn run_reads(input: &Path, out: &Path, extra: &[&str]) -> Output {
    command(input, out)
        .arg("--reads")
        .arg(input.join("reads.bed"))
        .args(["--max-reads-per-gene", "0"])
        .args(extra)
        .output()
        .unwrap()
}

fn json(path: impl AsRef<Path>) -> Value {
    serde_json::from_slice(&fs::read(path).unwrap()).unwrap()
}

fn table(path: impl AsRef<Path>) -> Vec<BTreeMap<String, String>> {
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(path)
        .unwrap();
    let header = reader.headers().unwrap().clone();
    reader
        .records()
        .map(|row| {
            header
                .iter()
                .zip(row.unwrap().iter())
                .map(|(key, value)| (key.to_owned(), value.to_owned()))
                .collect()
        })
        .collect()
}

fn prepared_reads(out: &Path) -> Vec<trackcluster_rs::model::Transcript> {
    let gene = json(out.join("gene_selection.json"))["gene"]
        .as_str()
        .unwrap()
        .to_owned();
    trackcluster_rs::io::bed::read_bed12(out.join(&gene).join(format!("{gene}_nano.bed")))
        .unwrap()
        .collect::<Result<Vec<_>, _>>()
        .unwrap()
}

fn assert_failure(output: &Output, message: &str) {
    assert!(!output.status.success(), "unexpected success");
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains(message), "expected {message:?}: {stderr}");
}

#[test]
fn normalized_multitranscript_reference_matches_full_flow_in_both_modes() {
    let input = TestDir::new("flow_gene_normalized");
    let reference = fs::read_to_string("tests/fixtures/ref.bed").unwrap();
    fs::write(
        input.join("ref.bed"),
        reference.replace("\tGENEA\t", "\tnone\t"),
    )
    .unwrap();
    fs::copy("tests/fixtures/reads.bed", input.join("reads.bed")).unwrap();
    for mode in ["clusterj", "cluster"] {
        let full = TestDir::new("flow_gene_full_comparison");
        let output = Command::new(env!("CARGO_BIN_EXE_trackcluster"))
            .args([
                "flow",
                "--reference",
                "tests/fixtures/ref.bed",
                "--reads",
                "tests/fixtures/reads.bed",
                "--prefix",
                "gene",
                "--max-reads-per-gene",
                "0",
                "--cluster-mode",
                mode,
                "--output-root",
            ])
            .arg(full.path())
            .output()
            .unwrap();
        assert_success(&output, "full comparison");
        for threads in ["1", "8"] {
            let out = TestDir::new("flow_gene_normalized_output");
            assert_success(
                &run_reads(
                    &input,
                    &out,
                    &[
                        "--gene-label",
                        "GENEA",
                        "--cluster-mode",
                        mode,
                        "--threads",
                        threads,
                    ],
                ),
                "flow-gene normalized",
            );
            for suffix in [
                "_isoform.bed",
                "_read_to_isoform.tsv",
                "_read_to_isoform.unique.tsv",
                "_isoform_count.csv",
                "_desc.txt",
                "_class4.txt",
                "_fusion.txt",
                "_class12.txt",
            ] {
                assert_eq!(
                    fs::read(out.join(format!("gene{suffix}"))).unwrap(),
                    fs::read(full.join(format!("gene{suffix}"))).unwrap(),
                    "{mode} {suffix}"
                );
            }
            let selection = json(out.join("gene_selection.json"));
            assert_eq!(selection["gene_label_source"], "explicit_override");
            assert_eq!(selection["effective_clustering_threads"], 1);
            assert_eq!(
                selection["requested_threads"],
                threads.parse::<u64>().unwrap()
            );
            assert_eq!(selection["reference_mapping"].as_array().unwrap().len(), 2);
            assert!(!out.join("gene_dedup.bed").exists());
            assert!(!out.join("gene_novel.bed").exists());
        }
    }
}

#[test]
fn two_pass_selection_keeps_global_winners_and_first_equal_alignment() {
    let input = fixture();
    fs::write(
        input.join("reads.bed"),
        [
            bed("chr1", 120, 140, "loser", "+"),
            bed("chr2", 100, 180, "loser", "+"),
            bed("chr1", 120, 140, "first", "+"),
            bed("chr2", 100, 120, "first", "+"),
            bed("chr2", 100, 120, "outside_first", "+"),
            bed("chr1", 120, 140, "outside_first", "+"),
            bed("chr1", 90, 210, "extension", "+"),
            bed("chr1", 110, 190, "unknown", "."),
            bed("chr1", 200, 250, "touching", "+"),
            "malformed\n".to_owned(),
        ]
        .concat(),
    )
    .unwrap();
    let out = TestDir::new("flow_gene_global_dedup");
    assert_success(&run_reads(&input, &out, &[]), "two-pass global dedup");
    assert_eq!(
        json(out.join("gene_selection.json"))["gene_label_source"],
        "generated_locus"
    );
    let records = prepared_reads(&out);
    assert_eq!(
        records.iter().map(|r| r.name.as_str()).collect::<Vec<_>>(),
        ["extension", "first"]
    );
    assert_eq!(
        (records[0].tx_start.get(), records[0].tx_end.get()),
        (90, 210)
    );
    let stats = &table(out.join("gene_selection.tsv"))[0];
    assert_eq!(stats["source_alignment_rows"], "10");
    assert_eq!(stats["rejected_alignment_rows"], "1");
    assert_eq!(stats["candidate_molecules"], "4");
    assert_eq!(stats["dedup_rejected_molecules"], "2");
    assert_eq!(stats["outside_five_prime_molecules"], "1");
    assert_eq!(stats["max_three_prime_extension"], "10");
    assert_eq!(
        fs::read_to_string(out.join("gene_rejected_reads.tsv"))
            .unwrap()
            .lines()
            .count(),
        2
    );
    let strict = TestDir::new("flow_gene_invalid_fail");
    assert_failure(
        &run_reads(&input, &strict, &["--invalid-read-policy", "fail"]),
        "expected at least 12 columns",
    );
    assert!(!strict.join("gene_selection.json").exists());
}

#[test]
fn zero_reads_has_diagnostics_but_no_completion_and_minus_orientation_is_biological() {
    let input = fixture();
    fs::write(input.join("ref.bed"), bed("chr1", 100, 200, "ref", "-")).unwrap();
    let zero = TestDir::new("flow_gene_zero");
    assert_failure(&run_reads(&input, &zero, &[]), "no selected reads");
    assert_eq!(
        json(zero.join("gene_selection.json"))["status"],
        "no_selected_reads"
    );
    assert!(zero.join("gene_selection.tsv").exists());
    assert!(!zero.join("gene_isoform.bed").exists());
    fs::write(input.join("reads.bed"), bed("chr1", 90, 205, "minus", "-")).unwrap();
    let out = TestDir::new("flow_gene_minus");
    assert_success(&run_reads(&input, &out, &[]), "minus selection");
    let stats = &table(out.join("gene_selection.tsv"))[0];
    assert_eq!(stats["max_five_prime_extension"], "5");
    assert_eq!(stats["max_three_prime_extension"], "10");
}

#[test]
fn reference_validation_and_label_override_do_not_hide_structural_errors() {
    let input = fixture();
    for (reference, expected) in [
        (String::new(), "at least one"),
        (bed("chr1", 100, 200, "ref", "."), "reference strand"),
        (
            [
                bed("chr1", 100, 200, "ref", "+"),
                bed("chr2", 100, 200, "other", "+"),
            ]
            .concat(),
            "same chromosome",
        ),
        (
            [
                bed("chr1", 100, 200, "ref", "+"),
                bed("chr1", 100, 200, "ref", "+"),
            ]
            .concat(),
            "unique",
        ),
        (
            [
                bed("chr1", 100, 200, "ref", "+"),
                bed("chr1", 100, 200, "other", "-"),
            ]
            .concat(),
            "same chromosome",
        ),
    ] {
        fs::write(input.join("ref.bed"), reference).unwrap();
        let out = TestDir::new("flow_gene_bad_reference");
        assert_failure(
            &run_reads(&input, &out, &["--gene-label", "gene"]),
            expected,
        );
        assert!(!out.join("gene_selection.json").exists());
    }
    let reference = fs::read_to_string("tests/fixtures/ref.bed")
        .unwrap()
        .replace("GENEA", "A||B");
    fs::write(input.join("ref.bed"), reference).unwrap();
    fs::copy("tests/fixtures/reads.bed", input.join("reads.bed")).unwrap();
    let out = TestDir::new("flow_gene_conflict");
    assert_failure(
        &run_reads(&input, &out, &[]),
        "conflicting reference gene IDs",
    );
    assert_failure(
        &run_reads(&input, &out, &["--gene-label", "A||B"]),
        "single non-missing",
    );
    assert_success(
        &run_reads(&input, &out, &["--gene-label", "aliases"]),
        "explicit label override",
    );
}

#[test]
fn count_only_replays_discovery_defaults_and_assignment_does_not_recluster() {
    let input = fixture();
    let out = TestDir::new("flow_gene_count_only");
    assert_success(
        &run_reads(
            &input,
            &out,
            &["--platform-preset", "rna004", "--gene-label", "fixed"],
        ),
        "initial discovery",
    );
    let before = fs::read(out.join("fixed/run.json")).unwrap();
    let counts = fs::read(out.join("gene_isoform_count.csv")).unwrap();
    fs::write(input.join("reads.bed"), "invalid changed source\n").unwrap();
    assert_success(
        &command(&input, &out).arg("--count-only").output().unwrap(),
        "count-only without source scanning",
    );
    assert_eq!(
        counts,
        fs::read(out.join("gene_isoform_count.csv")).unwrap()
    );
    assert_eq!(before, fs::read(out.join("fixed/run.json")).unwrap());
    assert_failure(
        &command(&input, &out)
            .args(["--count-only", "--platform-preset", "generic"])
            .output()
            .unwrap(),
        "explicit discovery option",
    );
    for flag in ["--force", "--strict-gene-errors"] {
        assert_failure(
            &command(&input, &out)
                .args(["--count-only", flag])
                .output()
                .unwrap(),
            "cannot be used",
        );
    }
    fs::write(input.join("reads.bed"), bed("chr1", 110, 190, "r1", "+")).unwrap();
    assert_success(
        &run_reads(
            &input,
            &out,
            &[
                "--platform-preset",
                "rna004",
                "--gene-label",
                "fixed",
                "--unique-assignment-junction-offset",
                "7",
                "--unique-assignment-3prime-offset",
                "20",
            ],
        ),
        "assignment-only rerun",
    );
    assert_eq!(before, fs::read(out.join("fixed/run.json")).unwrap());
    // Discovery records the default offsets. The run counts with the ones it was given.
    let provenance = fs::read_to_string(out.join("gene_unique_assignment.provenance.tsv")).unwrap();
    for row in [
        "unique_assignment_junction_offset\t7\n",
        "unique_assignment_three_prime_offset\t20\n",
    ] {
        assert!(provenance.contains(row), "missing {row:?} in {provenance}");
    }
    fs::write(
        out.join("fixed/fixed_nano.bed"),
        bed("chr1", 110, 190, "tampered", "+"),
    )
    .unwrap();
    assert_failure(
        &command(&input, &out).arg("--count-only").output().unwrap(),
        "prepared inputs changed",
    );
}

#[test]
fn snapshots_preserve_sample_identity_and_reject_unsafe_reuse() {
    let input = fixture();
    fs::write(
        input.join("reads.bed"),
        bed("chr1", 110, 190, "raw::id", "+"),
    )
    .unwrap();
    fs::write(input.join("empty.bed"), "").unwrap();
    fs::write(
        input.join("samples.tsv"),
        "sample\treads\tgroup\nS1\treads.bed\tcontrol\nS0\tempty.bed\tzero\n",
    )
    .unwrap();
    let first = TestDir::new("flow_gene_snapshot_first");
    assert_success(
        &command(&input, &first)
            .arg("--manifest")
            .arg(input.join("samples.tsv"))
            .args(["--max-reads-per-gene", "0"])
            .output()
            .unwrap(),
        "initial manifest discovery",
    );
    assert_eq!(
        fs::metadata(first.join("gene_selected_reads/000002-S0.bed"))
            .unwrap()
            .len(),
        0
    );
    assert!(
        fs::read_to_string(first.join("gene_selected_reads/000001-S1.bed"))
            .unwrap()
            .contains("\traw::id\t")
    );
    let snapshot = |out: &Path| {
        let mut cmd = command(&input, out);
        cmd.arg("--manifest")
            .arg(first.join("gene_selected_samples.tsv"))
            .arg("--selection-provenance")
            .arg(first.join("gene_selection.json"))
            .args(["--max-reads-per-gene", "0"]);
        cmd
    };
    let second = TestDir::new("flow_gene_snapshot_second");
    assert_success(
        &snapshot(&second)
            .args(["--prepare-fraction-ref", "0.5"])
            .output()
            .unwrap(),
        "stronger snapshot selection",
    );
    assert_eq!(
        fs::read(first.join("gene_isoform_count.csv")).unwrap(),
        fs::read(second.join("gene_isoform_count.csv")).unwrap()
    );
    let mapping = fs::read_to_string(second.join("gene_read_to_isoform.unique.tsv")).unwrap();
    assert!(mapping.contains("S1::raw::id\t"));
    assert!(!mapping.contains("S1::S1::"));
    let invalid = TestDir::new("flow_gene_snapshot_invalid");
    assert_failure(
        &snapshot(&invalid)
            .args(["--prepare-fraction-ref", "0"])
            .output()
            .unwrap(),
        "incompatible",
    );
    // Same outer bounds, different individual reference spans are unsafe too.
    fs::write(
        input.join("ref.bed"),
        [
            bed("chr1", 100, 200, "ref", "+"),
            bed("chr1", 120, 140, "short", "+"),
        ]
        .concat(),
    )
    .unwrap();
    assert_failure(&snapshot(&invalid).output().unwrap(), "incompatible");
    fs::write(input.join("ref.bed"), bed("chr1", 100, 200, "ref", "+")).unwrap();
    assert_failure(
        &snapshot(&first.join("nested")).output().unwrap(),
        "outside the previous output tree",
    );
    // Copying the provenance file must not change which output tree it owns.
    fs::copy(
        first.join("gene_selection.json"),
        input.join("copied_selection.json"),
    )
    .unwrap();
    assert_failure(
        &command(&input, &first.join("nested_copy"))
            .arg("--manifest")
            .arg(first.join("gene_selected_samples.tsv"))
            .arg("--selection-provenance")
            .arg(input.join("copied_selection.json"))
            .args(["--max-reads-per-gene", "0"])
            .output()
            .unwrap(),
        "outside the previous output tree",
    );
    fs::write(
        first.join("gene_selected_reads/000002-S0.bed"),
        bed("chr1", 110, 190, "new", "+"),
    )
    .unwrap();
    assert_failure(
        &snapshot(&invalid).output().unwrap(),
        "snapshot reads differ",
    );
    fs::write(first.join("gene_selected_reads/000002-S0.bed"), "").unwrap();
    let manifest = fs::read_to_string(first.join("gene_selected_samples.tsv")).unwrap();
    fs::write(
        first.join("gene_selected_samples.tsv"),
        manifest.replace("control", "changed"),
    )
    .unwrap();
    assert_failure(
        &snapshot(&invalid).output().unwrap(),
        "samples/groups differ",
    );
}

#[test]
fn snapshot_reads_mode_and_single_gene_output_ownership_are_checked() {
    let input = fixture();
    let first = TestDir::new("flow_gene_reads_snapshot");
    assert_success(&run_reads(&input, &first, &[]), "first reads snapshot");
    let name = json(first.join("gene_selection.json"))["gene"]
        .as_str()
        .unwrap()
        .to_owned();
    let nano = first.join(&name).join(format!("{name}_nano.bed"));
    let second = TestDir::new("flow_gene_reads_snapshot_reuse");
    assert_success(
        &command(&input, &second)
            .arg("--reads")
            .arg(&nano)
            .arg("--selection-provenance")
            .arg(first.join("gene_selection.json"))
            .args(["--max-reads-per-gene", "0"])
            .output()
            .unwrap(),
        "reads snapshot",
    );
    assert_failure(
        &command(&input, &first)
            .arg("--reads")
            .arg(&nano)
            .output()
            .unwrap(),
        "beneath pipeline-owned",
    );
    for flag in ["--emit-pooled-reads", "--downsample-gene"] {
        let mut cmd = command(&input, &second);
        cmd.arg("--reads").arg(input.join("reads.bed")).arg(flag);
        if flag == "--downsample-gene" {
            cmd.arg("foo");
        }
        assert_failure(&cmd.output().unwrap(), "not supported");
    }
}

#[test]
fn large_input_bucketed_full_flow_matches_single_gene_without_sampling() {
    let input = fixture();
    let mut file = fs::OpenOptions::new()
        .append(true)
        .open(input.join("reads.bed"))
        .unwrap();
    let comment = format!("#{}\n", "x".repeat(1022));
    let mut writer = std::io::BufWriter::new(&mut file);
    for _ in 0..65_537 {
        writer.write_all(comment.as_bytes()).unwrap();
    }
    writer.flush().unwrap();
    let full = TestDir::new("flow_gene_bucketed_full");
    let single = TestDir::new("flow_gene_bucketed_single");
    // Label the plain reference so the whole-flow fallback has the same gene identity.
    let ref_text = bed("chr1", 100, 200, "ref", "+");
    fs::write(
        input.join("ref.bed"),
        format!(
            "{}\tnone\tnone\tnone\tnone\tisoform_anno\tG\n",
            ref_text.trim_end()
        ),
    )
    .unwrap();
    assert_success(&run_reads(&input, &single, &[]), "large single-gene input");
    let output = Command::new(env!("CARGO_BIN_EXE_trackcluster"))
        .args(["flow", "--reads"])
        .arg(input.join("reads.bed"))
        .arg("--reference")
        .arg(input.join("ref.bed"))
        .arg("--output-root")
        .arg(full.path())
        .args(["--prefix", "gene", "--max-reads-per-gene", "0"])
        .output()
        .unwrap();
    assert_success(&output, "bucketed full comparison");
    for suffix in [
        "_isoform.bed",
        "_read_to_isoform.unique.tsv",
        "_isoform_count.csv",
    ] {
        assert_eq!(
            fs::read(full.join(format!("gene{suffix}"))).unwrap(),
            fs::read(single.join(format!("gene{suffix}"))).unwrap(),
            "{suffix}"
        );
    }
}

fn observation(sample: &str, read: &str, pos: u32, probability: f64) -> String {
    format!("a1\t{sample}\t{sample}::{read}\tchr1\t{pos}\t+\tA+a\t{probability}\texplicit_probability\tNA\tNA\tNA\n")
}

fn write_observations(path: &Path, body: &str) {
    fs::write(
        path,
        format!(
            "{}\n{body}",
            trackcluster_rs::io::mod_calls::OBSERVATION_COLUMNS.join("\t")
        ),
    )
    .unwrap();
}

fn modification_fixture() -> TestDir {
    use trackcluster_rs::modification::{AssayMetadata, ImplicitSkipPolicy, ProvenanceStatus};
    let input = fixture();
    fs::write(input.join("empty.bed"), "").unwrap();
    fs::write(
        input.join("samples.tsv"),
        "sample\treads\tgroup\nS1\treads.bed\tcontrol\nS0\tempty.bed\ttreated\n",
    )
    .unwrap();
    write_observations(
        &input.join("S1.tsv"),
        &[
            observation("S1", "outside", 500, 0.7),
            observation("S1", "r1", 125, 0.9),
            observation("S1", "unknown_in_scope", 125, 0.1),
            observation("S1", "r1", 125, 0.9),
        ]
        .concat(),
    );
    write_observations(
        &input.join("S0.tsv"),
        &observation("S0", "unassigned", 125, 0.4),
    );
    trackcluster_rs::io::mod_calls::write_assay_metadata_to_writer(
        fs::File::create(input.join("assay.json")).unwrap(),
        &AssayMetadata {
            schema_version: 1,
            assay_id: "a1".to_owned(),
            caller: "test".to_owned(),
            caller_version: "1".to_owned(),
            model_id: "test".to_owned(),
            chemistry: "RNA004".to_owned(),
            candidate_rule: "all-context-A".to_owned(),
            source_emission_threshold: None,
            source_site_filter: "none".to_owned(),
            candidate_observations_complete: true,
            provenance_status: ProvenanceStatus::UserDeclared,
            dorado_provenance: None,
            implicit_skip_policy: ImplicitSkipPolicy::NotApplicable,
            coordinate_source: "synthetic_genomic".to_owned(),
            read_id_mapping: "sample_prefixed".to_owned(),
            source_files: Vec::new(),
        },
    )
    .unwrap();
    fs::write(
        input.join("mods.tsv"),
        concat!(
            "sample\tassay_id\tobservations\tassay_metadata\tcoverage_bam\n",
            "S1\ta1\tS1.tsv\tassay.json\tNA\nS0\ta1\tS0.tsv\tassay.json\tNA\n"
        ),
    )
    .unwrap();
    input
}

fn mod_command(input: &Path, out: &Path) -> Command {
    let mut cmd = command(input, out);
    cmd.arg("--manifest")
        .arg(input.join("samples.tsv"))
        .arg("--mod-manifest")
        .arg(input.join("mods.tsv"))
        .args(["--mod-analysis-threshold", "a1=0.5"]);
    cmd
}

#[test]
fn modifications_keep_site_denominators_and_zero_samples_and_publish_one_generation() {
    let input = modification_fixture();
    let out = TestDir::new("flow_gene_mods");
    assert_success(
        &mod_command(&input, &out)
            .args(["--max-reads-per-gene", "0"])
            .output()
            .unwrap(),
        "single gene modifications",
    );
    let join = table(out.join("gene.mod_join_qc.tsv"));
    let s1 = join.iter().find(|r| r["sample"] == "S1").unwrap();
    let s0 = join.iter().find(|r| r["sample"] == "S0").unwrap();
    assert_eq!(s1["input_rows"], "3");
    assert_eq!(s1["valid_rows"], "2");
    assert_eq!(s1["duplicate_exact"], "1");
    assert_eq!(s1["unknown_read"], "1");
    assert_eq!(s1["read_join_rate"], "1");
    assert_eq!(s0["read_join_rate"], "NA");
    assert_eq!(s0["join_status"], "no_assigned_reads");
    let site_qc = table(out.join("gene.mod_site_join_qc.tsv"));
    let s1_site = site_qc.iter().find(|r| r["sample"] == "S1").unwrap();
    assert_eq!(s1_site["input_rows"], "2");
    assert_eq!(s1_site["observation_join_rate"], "0.5");
    assert!(site_qc.iter().all(|r| r["pos0"] == "125"));
    let sites = table(out.join("gene.isoform_mod_sites.tsv"));
    let zero = sites.iter().find(|r| r["sample"] == "S0").unwrap();
    assert_eq!(zero["n_assigned"], "0");
    assert_eq!(zero["mod_fraction"], "NA");
    let filter = table(out.join("gene.mod_region_filter.tsv"));
    let s1_filter = filter.iter().find(|r| r["sample"] == "S1").unwrap();
    assert_eq!(s1_filter["source_rows"], "4");
    assert_eq!(s1_filter["in_scope_rows"], "3");
    assert_eq!(s1_filter["out_of_scope_rows"], "1");
    let pointer = json(out.join("gene.mod.current.json"));
    let generation = out
        .join("gene.mod.generations")
        .join(pointer["generation"].as_str().unwrap());
    let manifest = json(generation.join("manifest.json"));
    assert_eq!(
        manifest["options"]["input_scope"]["input_scope"],
        "selected_read_span_union_v1"
    );
    assert_eq!(
        manifest["options"]["input_scope"]["intervals"][0]["start"],
        110
    );
    assert_eq!(
        manifest["options"]["input_scope"]["intervals"][0]["end"],
        190
    );
    assert!(manifest["inputs"]
        .as_array()
        .unwrap()
        .iter()
        .any(|v| v["role"] == "single_gene_selection"));
    assert!(manifest["outputs"]
        .as_array()
        .unwrap()
        .iter()
        .any(|v| v["role"] == "mod_region_filter"));
    assert_eq!(
        fs::read(generation.join("mod_region_filter.tsv")).unwrap(),
        fs::read(out.join("gene.mod_region_filter.tsv")).unwrap()
    );
    let summary = || {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_trackcluster"));
        cmd.args(["mod-site-summary", "--sites"])
            .arg(out.join("gene.isoform_mod_sites.tsv"))
            .arg("--out")
            .arg(input.join("summary"));
        cmd
    };
    assert_success(
        &summary().output().unwrap(),
        "consume complete scoped generation",
    );
    fs::write(out.join("gene.mod_region_filter.tsv"), "tampered\n").unwrap();
    assert_failure(&summary().output().unwrap(), "filter audit failed hash");
    assert_success(
        &mod_command(&input, &out)
            .arg("--count-only")
            .output()
            .unwrap(),
        "count-only scoped generation",
    );
    assert_success(&summary().output().unwrap(), "consume rebuilt generation");
    let selection_before = fs::read(out.join("gene_selection.json")).unwrap();
    fs::write(out.join("gene_selection.json"), "tampered\n").unwrap();
    assert_failure(&summary().output().unwrap(), "selection input failed hash");
    fs::write(out.join("gene_selection.json"), selection_before).unwrap();
    write_observations(&input.join("S1.tsv"), &observation("S1", "r1", 500, 0.8));
    assert_failure(
        &mod_command(&input, &out)
            .arg("--count-only")
            .output()
            .unwrap(),
        "outside selected-read scope",
    );
    assert!(!out.join("gene.mod.current.json").exists());
    assert_failure(&summary().output().unwrap(), "no valid current pointer");
}

#[test]
fn positive_assignments_without_observations_still_fail_join_and_conflicts_are_rejected() {
    let input = modification_fixture();
    let out = TestDir::new("flow_gene_mod_bad");
    write_observations(&input.join("S1.tsv"), "");
    assert_failure(
        &mod_command(&input, &out).output().unwrap(),
        "read join rate",
    );
    assert!(!out.join("gene.mod.current.json").exists());
    write_observations(
        &input.join("S1.tsv"),
        &[
            observation("S1", "r1", 125, 0.9),
            observation("S1", "r1", 125, 0.1),
        ]
        .concat(),
    );
    assert_failure(
        &mod_command(&input, &out).output().unwrap(),
        "conflicts with duplicate",
    );
    write_observations(
        &input.join("S1.tsv"),
        &observation("wrong_sample", "outside", 500, 0.9),
    );
    assert_failure(
        &mod_command(&input, &out).output().unwrap(),
        "sample/assay does not match",
    );
    write_observations(
        &input.join("S1.tsv"),
        &observation("S1", "outside", 500, 1.9),
    );
    assert_failure(&mod_command(&input, &out).output().unwrap(), "probability");
}

fn coverage_bam(path: &Path, names: &[&str]) {
    coverage_bam_with_record_edit(path, names, |_, _| {});
}

fn coverage_bam_with_record_edit(
    path: &Path,
    names: &[&str],
    mut edit: impl FnMut(&str, &mut noodles_sam::alignment::RecordBuf),
) {
    use noodles_bam as bam;
    use noodles_sam as sam;
    use sam::alignment::io::Write;
    use sam::alignment::record::cigar::{op::Kind, Op};
    use sam::alignment::record_buf::{Cigar, Sequence};
    use sam::header::record::value::{map::ReferenceSequence, Map};
    let header = sam::Header::builder()
        .add_reference_sequence(
            "chr1",
            Map::<ReferenceSequence>::new(std::num::NonZero::new(1000).unwrap()),
        )
        .add_reference_sequence(
            "chr2",
            Map::<ReferenceSequence>::new(std::num::NonZero::new(1000).unwrap()),
        )
        .build();
    let mut writer = bam::io::Writer::new(fs::File::create(path).unwrap());
    writer.write_header(&header).unwrap();
    for name in names {
        let mut record = sam::alignment::RecordBuf::builder()
            .set_name(*name)
            .set_flags(sam::alignment::record::Flags::empty())
            .set_reference_sequence_id(0)
            .set_alignment_start("111".parse().unwrap())
            .set_cigar([Op::new(Kind::Match, 80)].into_iter().collect::<Cigar>())
            .set_sequence(Sequence::from(vec![b'A'; 80]))
            .build();
        edit(name, &mut record);
        *record.sequence_mut() = Sequence::from(vec![b'A'; record.cigar().read_length()]);
        writer.write_alignment_record(&header, &record).unwrap();
    }
    writer.try_finish().unwrap();
}

#[test]
fn coverage_includes_assigned_reads_without_calls_and_retains_existing_validations() {
    let input = modification_fixture();
    fs::write(
        input.join("reads.bed"),
        [
            bed("chr1", 110, 190, "r1", "+"),
            bed("chr1", 110, 190, "r2", "+"),
        ]
        .concat(),
    )
    .unwrap();
    fs::write(
        input.join("mods.tsv"),
        concat!(
            "sample\tassay_id\tobservations\tassay_metadata\tcoverage_bam\n",
            "S1\ta1\tS1.tsv\tassay.json\tcoverage.bam\nS0\ta1\tS0.tsv\tassay.json\tNA\n"
        ),
    )
    .unwrap();
    // Irrelevant duplicate names must not cause full-genome read-ID retention.
    coverage_bam(
        &input.join("coverage.bam"),
        &["r1", "r2", "irrelevant", "irrelevant"],
    );
    let out = TestDir::new("flow_gene_coverage");
    assert_success(
        &mod_command(&input, &out)
            .args(["--mod-min-read-join-rate", "0.5"])
            .output()
            .unwrap(),
        "coverage includes no-call assigned reads",
    );
    let sites = table(out.join("gene.isoform_mod_sites.tsv"));
    let s1 = sites.iter().find(|r| r["sample"] == "S1").unwrap();
    assert_eq!(s1["n_assigned"], "2");
    assert_eq!(s1["n_covering"], "2");
    assert_eq!(s1["n_candidate"], "1");
    assert_eq!(s1["n_not_candidate"], "1");
    assert_eq!(s1["candidate_rate"], "0.5");
    let stats = table(out.join("gene.mod_region_filter.tsv"));
    let s1 = stats.iter().find(|r| r["sample"] == "S1").unwrap();
    assert_eq!(s1["coverage_total_records"], "4");
    assert_eq!(s1["coverage_retained_reads"], "2");
    coverage_bam(&input.join("coverage.bam"), &["r1"]);
    assert_failure(
        &mod_command(&input, &out)
            .args(["--count-only", "--mod-min-read-join-rate", "0.5"])
            .output()
            .unwrap(),
        "missing 1 uniquely assigned reads",
    );
    coverage_bam(&input.join("coverage.bam"), &["r1", "r2", "r1"]);
    assert_failure(
        &mod_command(&input, &out)
            .args(["--count-only", "--mod-min-read-join-rate", "0.5"])
            .output()
            .unwrap(),
        "duplicate primary",
    );
}

#[test]
fn coverage_mismatches_cannot_be_hidden_by_other_covering_reads() {
    use noodles_sam::alignment::record::cigar::{op::Kind, Op};
    use noodles_sam::alignment::record::Flags;
    let input = modification_fixture();
    fs::write(
        input.join("reads.bed"),
        bed("chr1", 110, 190, "r1", "+") + &bed("chr1", 110, 190, "r2", "+"),
    )
    .unwrap();
    fs::write(
        input.join("mods.tsv"),
        concat!(
            "sample\tassay_id\tobservations\tassay_metadata\tcoverage_bam\n",
            "S1\ta1\tS1.tsv\tassay.json\tcoverage.bam\nS0\ta1\tS0.tsv\tassay.json\tNA\n"
        ),
    )
    .unwrap();
    let out = TestDir::new("flow_gene_coverage_mismatch");
    let run = || {
        mod_command(&input, &out)
            .args([
                "--mod-min-read-join-rate",
                "0.5",
                "--max-reads-per-gene",
                "0",
            ])
            .output()
            .unwrap()
    };
    for (case, target) in [
        ("strand", "r1"),
        ("chromosome", "r1"),
        ("position", "r1"),
        ("deletion", "r1"),
        ("splice", "r1"),
        ("strand", "r2"),
        ("chromosome", "r2"),
    ] {
        coverage_bam(&input.join("coverage.bam"), &["r1", "r2"]);
        assert_success(&run(), "valid coverage before mismatch");
        assert!(out.join("gene.mod.current.json").exists());
        coverage_bam_with_record_edit(
            &input.join("coverage.bam"),
            &["r1", "r2"],
            |name, record| {
                if name != target {
                    return;
                }
                match case {
                    "strand" => *record.flags_mut() = Flags::REVERSE_COMPLEMENTED,
                    "chromosome" => *record.reference_sequence_id_mut() = Some(1),
                    "position" => *record.alignment_start_mut() = Some("131".parse().unwrap()),
                    "deletion" | "splice" => {
                        *record.cigar_mut() = [
                            Op::new(Kind::Match, 15),
                            Op::new(
                                if case == "deletion" {
                                    Kind::Deletion
                                } else {
                                    Kind::Skip
                                },
                                5,
                            ),
                            Op::new(Kind::Match, 60),
                        ]
                        .into_iter()
                        .collect();
                    }
                    _ => unreachable!(),
                }
            },
        );
        // r2 covers the site but has no call: aggregate candidate/coverage counts
        // alone cannot detect a mismatched r1 alignment. No-call r2 still needs
        // chromosome and strand validation against its assigned isoform.
        let error = if target == "r1" {
            "outside its primary BAM match blocks"
        } else {
            "coverage alignment for read \"S1::r2\""
        };
        assert_failure(
            &mod_command(&input, &out)
                .args(["--count-only", "--mod-min-read-join-rate", "0.5"])
                .output()
                .unwrap(),
            error,
        );
        assert!(
            !out.join("gene.mod.current.json").exists(),
            "{case}: {target}"
        );
    }
}

#[test]
fn full_flow_and_standalone_reject_masked_coverage_mismatches_in_both_profiles() {
    use noodles_sam::alignment::record::cigar::{op::Kind, Op};
    use noodles_sam::alignment::record::Flags;
    let input = modification_fixture();
    let names = (0..21).map(|i| format!("r{i}")).collect::<Vec<_>>();
    let names = names.iter().map(String::as_str).collect::<Vec<_>>();
    fs::write(
        input.join("reads.bed"),
        names
            .iter()
            .map(|name| bed("chr1", 110, 190, name, "+"))
            .collect::<String>(),
    )
    .unwrap();
    fs::write(
        input.join("ref.bed"),
        format!(
            "{}\tnone\tnone\tnone\tnone\tisoform_anno\tGENE\n",
            bed("chr1", 100, 200, "ref", "+").trim_end()
        ),
    )
    .unwrap();
    fs::write(input.join("samples.tsv"), "sample\treads\nS1\treads.bed\n").unwrap();
    fs::write(input.join("mods.tsv"), "sample\tassay_id\tobservations\tassay_metadata\tcoverage_bam\nS1\ta1\tS1.tsv\tassay.json\tcoverage.bam\n").unwrap();
    fs::write(
        input.join("mapping.tsv"),
        names
            .iter()
            .map(|name| format!("S1::{name}\tref\n"))
            .collect::<String>(),
    )
    .unwrap();
    write_observations(
        &input.join("S1.tsv"),
        &(0..20)
            .map(|i| observation("S1", &format!("r{i}"), 125, if i == 0 { 0.9 } else { 0.1 }))
            .collect::<String>(),
    );
    fs::write(
        input.join("genome.fa"),
        format!(">chr1\n{}\n", "A".repeat(1000)),
    )
    .unwrap();
    fs::write(input.join("genome.fa.fai"), "chr1\t1000\t6\t1000\t1001\n").unwrap();

    for mode in ["flow", "mod-aggregate"] {
        for profile in ["exploratory", "strict"] {
            let out = TestDir::new("coverage_masked_general");
            let run = || {
                let mut cmd = Command::new(env!("CARGO_BIN_EXE_trackcluster"));
                cmd.arg(mode)
                    .arg("--manifest")
                    .arg(input.join("samples.tsv"))
                    .arg("--mod-manifest")
                    .arg(input.join("mods.tsv"));
                if mode == "flow" {
                    cmd.arg("--reference")
                        .arg(input.join("ref.bed"))
                        .arg("--output-root")
                        .arg(out.path())
                        .args([
                            "--prefix",
                            "gene",
                            "--max-reads-per-gene",
                            "0",
                            "--heartbeat-seconds",
                            "0",
                            "--mod-analysis-threshold",
                            "a1=0.5",
                            "--mod-eligibility-profile",
                            profile,
                        ])
                        .arg("--mod-reference-fasta")
                        .arg(input.join("genome.fa"));
                } else {
                    cmd.arg("--isoforms")
                        .arg(input.join("ref.bed"))
                        .arg("--read-to-isoform")
                        .arg(input.join("mapping.tsv"))
                        .arg("--out")
                        .arg(out.join("gene"))
                        .args([
                            "--analysis-threshold",
                            "a1=0.5",
                            "--eligibility-profile",
                            profile,
                        ])
                        .arg("--reference-fasta")
                        .arg(input.join("genome.fa"));
                }
                cmd.output().unwrap()
            };
            coverage_bam(&input.join("coverage.bam"), &names);
            assert_success(&run(), "valid 21-read coverage");
            let sites = table(out.join("gene.isoform_mod_sites.tsv"));
            assert_eq!(sites[0]["n_covering"], "21");
            assert_eq!(sites[0]["n_candidate"], "20");
            assert_eq!(sites[0]["n_modified"], "1");
            assert_eq!(sites[0]["eligibility"], "eligible");
            for mismatch in ["deletion", "splice", "outside", "chromosome", "strand"] {
                coverage_bam_with_record_edit(
                    &input.join("coverage.bam"),
                    &names,
                    |name, record| {
                        if name != "r0" {
                            return;
                        }
                        match mismatch {
                            "deletion" | "splice" => {
                                *record.cigar_mut() = [
                                    Op::new(Kind::Match, 15),
                                    Op::new(
                                        if mismatch == "deletion" {
                                            Kind::Deletion
                                        } else {
                                            Kind::Skip
                                        },
                                        5,
                                    ),
                                    Op::new(Kind::Match, 60),
                                ]
                                .into_iter()
                                .collect()
                            }
                            "outside" => {
                                *record.alignment_start_mut() = Some("131".parse().unwrap())
                            }
                            "chromosome" => *record.reference_sequence_id_mut() = Some(1),
                            "strand" => *record.flags_mut() = Flags::REVERSE_COMPLEMENTED,
                            _ => unreachable!(),
                        }
                    },
                );
                rejected_coverage(&run(), mode, profile, mismatch);
            }
        }
    }
}

fn rejected_coverage(output: &Output, mode: &str, profile: &str, mismatch: &str) {
    assert!(
        !output.status.success(),
        "{mode}/{profile}/{mismatch} accepted an invalid call"
    );
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("outside its primary BAM match blocks"),
        "{mode}/{profile}/{mismatch}: {stderr}"
    );
}

#[test]
fn scope_uses_all_selected_spans_before_sampling_and_preserves_gaps() {
    let input = modification_fixture();
    fs::write(input.join("ref.bed"), bed("chr1", 100, 500, "ref", "+")).unwrap();
    fs::write(
        input.join("reads.bed"),
        [
            bed("chr1", 90, 150, "r1", "+"),
            bed("chr1", 450, 510, "r2", "+"),
        ]
        .concat(),
    )
    .unwrap();
    write_observations(
        &input.join("S1.tsv"),
        &[
            observation("S1", "r1", 125, 0.9),
            observation("S1", "r2", 475, 0.8),
            observation("S1", "unassigned_gap", 300, 0.7),
        ]
        .concat(),
    );
    let out = TestDir::new("flow_gene_scope_downsample");
    assert_success(
        &mod_command(&input, &out)
            .args(["--max-reads-per-gene", "1"])
            .output()
            .unwrap(),
        "scope before downsampling",
    );
    let current = json(out.join("gene.mod.current.json"));
    let manifest = json(
        out.join("gene.mod.generations")
            .join(current["generation"].as_str().unwrap())
            .join("manifest.json"),
    );
    let spans = manifest["options"]["input_scope"]["intervals"]
        .as_array()
        .unwrap();
    assert_eq!(spans.len(), 2);
    assert_eq!(
        (
            spans[0]["start"].as_u64().unwrap(),
            spans[0]["end"].as_u64().unwrap()
        ),
        (90, 150)
    );
    assert_eq!(
        (
            spans[1]["start"].as_u64().unwrap(),
            spans[1]["end"].as_u64().unwrap()
        ),
        (450, 510)
    );
    let stats = table(out.join("gene.mod_region_filter.tsv"));
    let s1 = stats.iter().find(|r| r["sample"] == "S1").unwrap();
    assert_eq!(s1["in_scope_rows"], "2");
    assert_eq!(s1["out_of_scope_rows"], "1");
    let join = table(out.join("gene.mod_join_qc.tsv"));
    assert_eq!(
        join.iter().find(|r| r["sample"] == "S1").unwrap()["assigned_reads"],
        "1"
    );
}

#[test]
fn polya_and_modification_cleanup_use_shared_flow_stages() {
    let input = fixture();
    fs::write(input.join("tails.tsv"), concat!(
        "readname\tcontig\tposition\tleader_start\tadapter_start\tpolya_start\ttranscript_start\tread_rate\tpolya_length\tqc_tag\n",
        "r1\tchr1\t110\t0\t0\t0\t0\t1\t42.5\tPASS\n"
    )).unwrap();
    let out = TestDir::new("flow_gene_polya");
    assert_success(
        &command(&input, &out)
            .arg("--reads")
            .arg(input.join("reads.bed"))
            .arg("--polya-nanopolish")
            .arg(input.join("tails.tsv"))
            .output()
            .unwrap(),
        "flow-gene poly(A)",
    );
    assert!(out.join("gene.isoform_polya.tsv").exists());
    fs::write(out.join("gene.mod_region_filter.tsv"), "old\n").unwrap();
    assert_success(&run_reads(&input, &out, &[]), "remove optional stages");
    assert!(!out.join("gene.isoform_polya.tsv").exists());
    assert!(!out.join("gene.mod_region_filter.tsv").exists());
}

#[test]
fn a_failed_selection_publish_cannot_be_reused_by_count_only() {
    let input = fixture();
    let out = TestDir::new("flow_gene_failed_publish");
    assert_success(&run_reads(&input, &out, &[]), "initial selection");
    fs::remove_file(out.join("gene_selection.tsv")).unwrap();
    fs::create_dir(out.join("gene_selection.tsv")).unwrap();
    assert!(!run_reads(&input, &out, &[]).status.success());
    assert_eq!(
        json(out.join("gene_selection.json"))["status"],
        "publishing"
    );
    assert_failure(
        &command(&input, &out).arg("--count-only").output().unwrap(),
        "incomplete or incompatible",
    );
}

#[test]
fn strict_modification_and_contrasts_match_full_flow_on_an_isolated_gene() {
    let input = modification_fixture();
    fs::write(
        input.join("ref.bed"),
        format!(
            "{}\tnone\tnone\tnone\tnone\tisoform_anno\tG\n",
            bed("chr1", 100, 200, "ref", "+").trim_end()
        ),
    )
    .unwrap();
    fs::write(input.join("empty.bed"), bed("chr1", 110, 190, "r0", "+")).unwrap();
    write_observations(&input.join("S0.tsv"), &observation("S0", "r0", 125, 0.1));
    coverage_bam(&input.join("S1.bam"), &["r1"]);
    coverage_bam(&input.join("S0.bam"), &["r0"]);
    fs::write(
        input.join("mods.tsv"),
        concat!(
            "sample\tassay_id\tobservations\tassay_metadata\tcoverage_bam\n",
            "S1\ta1\tS1.tsv\tassay.json\tS1.bam\nS0\ta1\tS0.tsv\tassay.json\tS0.bam\n"
        ),
    )
    .unwrap();
    fs::write(
        input.join("genome.fa"),
        format!(">chr1\n{}\n", "A".repeat(1000)),
    )
    .unwrap();
    fs::write(input.join("genome.fa.fai"), "chr1\t1000\t6\t1000\t1001\n").unwrap();
    fs::write(input.join("contrasts.tsv"), concat!(
        "contrast_type\tassay_id\tgene\tsite_id\tmod_code\tisoform_a\tisoform_b\tgroup_a\tgroup_b\n",
        "condition_effect\ta1\tG\tchr1:125:+\tA+a\tref\tNA\tcontrol\ttreated\n"
    )).unwrap();
    let single = TestDir::new("flow_gene_strict_single");
    let full = TestDir::new("flow_gene_strict_full");
    for (mode, out) in [("flow-gene", single.path()), ("flow", full.path())] {
        let output = Command::new(env!("CARGO_BIN_EXE_trackcluster"))
            .arg(mode)
            .arg("--reference")
            .arg(input.join("ref.bed"))
            .arg("--manifest")
            .arg(input.join("samples.tsv"))
            .arg("--output-root")
            .arg(out)
            .args([
                "--prefix",
                "gene",
                "--max-reads-per-gene",
                "0",
                "--mod-eligibility-profile",
                "strict",
                "--mod-min-covering",
                "1",
                "--mod-min-callable",
                "1",
            ])
            .arg("--mod-reference-fasta")
            .arg(input.join("genome.fa"))
            .arg("--mod-manifest")
            .arg(input.join("mods.tsv"))
            .args(["--mod-analysis-threshold", "a1=0.5"])
            .arg("--mod-contrasts")
            .arg(input.join("contrasts.tsv"))
            .output()
            .unwrap();
        assert_success(&output, mode);
    }
    for suffix in [
        "_isoform_count.csv",
        ".isoform_mod_sites.tsv",
        ".isoform_mod_design.tsv",
        ".isoform_mod_contrasts.tsv",
    ] {
        assert_eq!(
            fs::read(single.join(format!("gene{suffix}"))).unwrap(),
            fs::read(full.join(format!("gene{suffix}"))).unwrap(),
            "{suffix}"
        );
    }
    let effects = table(single.join("gene.isoform_mod_contrasts.tsv"));
    assert_eq!(effects.len(), 1);
    assert_eq!(effects[0]["p_value"], "NA");
    assert_eq!(effects[0]["q_value"], "NA");
    let sites = table(single.join("gene.isoform_mod_sites.tsv"));
    assert!(sites.iter().all(|row| row["eligibility_reason"] == "ok"));
    // Same prefix, ordinary flow must clean the single-gene-only flat audit.
    fs::write(
        full.join("gene.mod_region_filter.tsv"),
        "old single-gene audit",
    )
    .unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_trackcluster"))
        .args(["flow", "--count-only"])
        .arg("--reference")
        .arg(input.join("ref.bed"))
        .arg("--manifest")
        .arg(input.join("samples.tsv"))
        .arg("--output-root")
        .arg(full.path())
        .args(["--prefix", "gene"])
        .output()
        .unwrap();
    assert_success(&output, "ordinary flow cleanup");
    assert!(!full.join("gene.mod_region_filter.tsv").exists());
}

#[test]
fn count_only_rejects_discovery_replaced_by_another_mode() {
    let input = fixture();
    fs::write(
        input.join("ref.bed"),
        format!(
            "{}\tnone\tnone\tnone\tnone\tisoform_anno\tref\n",
            bed("chr1", 100, 200, "ref", "+").trim_end()
        ),
    )
    .unwrap();
    let out = TestDir::new("flow_gene_replaced_discovery");
    assert_success(
        &run_reads(
            &input,
            &out,
            &["--gene-label", "ref", "--platform-preset", "rna004"],
        ),
        "original discovery",
    );
    assert_success(
        &command(&input, &out)
            .args(["--count-only", "--prepare-fraction-ref", ".050"])
            .output()
            .unwrap(),
        "equivalent explicit numeric value",
    );
    let output = Command::new(env!("CARGO_BIN_EXE_trackcluster"))
        .args(["flow", "--reference"])
        .arg(input.join("ref.bed"))
        .arg("--reads")
        .arg(input.join("reads.bed"))
        .arg("--output-root")
        .arg(out.path())
        .args(["--prefix", "gene", "--max-reads-per-gene", "0"])
        .output()
        .unwrap();
    assert_success(&output, "different discovery in same root");
    assert_failure(
        &command(&input, &out).arg("--count-only").output().unwrap(),
        "discovery completion differs",
    );
}

#[test]
fn snapshot_manifests_preserve_special_sample_ids_and_groups() {
    let input = fixture();
    fs::write(
        input.join("samples.tsv"),
        concat!(
            "reads\tsample\tgroup\n",
            "reads.bed\tS/\"one\"\tcontrol \"A\"\n",
            "reads.bed\tS\"two\"\ttreated \"B\"\n",
            "reads.bed\t#three\t#treated\n"
        ),
    )
    .unwrap();
    let first = TestDir::new("flow_gene_manifest_text");
    assert_success(
        &command(&input, &first)
            .arg("--manifest")
            .arg(input.join("samples.tsv"))
            .args(["--max-reads-per-gene", "0"])
            .output()
            .unwrap(),
        "manifest sample names",
    );
    let original =
        trackcluster_rs::io::manifest::read_manifest_tsv(&input.join("samples.tsv")).unwrap();
    let snapshot =
        trackcluster_rs::io::manifest::read_manifest_tsv(&first.join("gene_selected_samples.tsv"))
            .unwrap();
    assert_eq!(original.len(), snapshot.len());
    for (source, saved) in original.iter().zip(&snapshot) {
        assert_eq!(source.sample, saved.sample);
        assert_eq!(source.group, saved.group);
        assert!(saved.reads.is_file());
        assert!(fs::canonicalize(&saved.reads)
            .unwrap()
            .starts_with(fs::canonicalize(first.join("gene_selected_reads")).unwrap()));
    }
    let second = TestDir::new("flow_gene_manifest_text_reuse");
    assert_success(
        &command(&input, &second)
            .arg("--manifest")
            .arg(first.join("gene_selected_samples.tsv"))
            .arg("--selection-provenance")
            .arg(first.join("gene_selection.json"))
            .args(["--max-reads-per-gene", "0"])
            .output()
            .unwrap(),
        "quoted manifest reuse",
    );
    assert_eq!(
        fs::read(first.join("gene.isoform_counts.matrix.tsv")).unwrap(),
        fs::read(second.join("gene.isoform_counts.matrix.tsv")).unwrap()
    );
}

#[test]
fn nested_modification_inputs_are_protected_before_output_invalidation() {
    let input = modification_fixture();
    let out = TestDir::new("flow_gene_mod_input_ownership");
    assert_success(
        &mod_command(&input, &out).output().unwrap(),
        "initial modification generation",
    );
    let current = fs::read(out.join("gene.mod.current.json")).unwrap();
    let selection = fs::read(out.join("gene_selection.tsv")).unwrap();
    fs::write(input.join("mods.tsv"), format!(
        "sample\tassay_id\tobservations\tassay_metadata\tcoverage_bam\nS1\ta1\t{}\tassay.json\tNA\nS0\ta1\tS0.tsv\tassay.json\tNA\n",
        out.join("gene_selection.tsv").display()
    )).unwrap();
    assert_failure(
        &mod_command(&input, &out).output().unwrap(),
        "pipeline-owned output_root",
    );
    assert_eq!(
        fs::read(out.join("gene.mod.current.json")).unwrap(),
        current
    );
    assert_eq!(fs::read(out.join("gene_selection.tsv")).unwrap(), selection);
}

#[test]
fn a_read_matching_two_identical_genes_has_full_weight_in_one_gene() {
    let input = fixture();
    let annotated = |name: &str, gene: &str| {
        format!(
            "{}\tnone\tnone\tnone\tnone\tisoform_anno\t{gene}\n",
            bed("chr1", 100, 200, name, "+").trim_end()
        )
    };
    fs::write(input.join("ref.bed"), annotated("refA", "A")).unwrap();
    fs::write(
        input.join("full-ref.bed"),
        annotated("refA", "A") + &annotated("refB", "B"),
    )
    .unwrap();
    let single = TestDir::new("flow_gene_shared_local");
    let full = TestDir::new("flow_gene_shared_full");
    assert_success(&run_reads(&input, &single, &[]), "single-gene shared read");
    assert_success(
        &Command::new(env!("CARGO_BIN_EXE_trackcluster"))
            .args(["flow", "--reference"])
            .arg(input.join("full-ref.bed"))
            .arg("--reads")
            .arg(input.join("reads.bed"))
            .arg("--output-root")
            .arg(full.path())
            .args(["--prefix", "gene", "--max-reads-per-gene", "0"])
            .output()
            .unwrap(),
        "full-reference shared read",
    );
    let counts = |out: &Path| {
        csv::Reader::from_path(out.join("gene_isoform_count.csv"))
            .unwrap()
            .records()
            .map(|row| row.unwrap()[2].parse::<f64>().unwrap())
            .collect::<Vec<_>>()
    };
    // The full-reference flow gives the molecule to one gene (the smaller ID when the
    // annotations are identical), so it agrees with the single-gene run for gene A.
    assert_eq!(counts(&single), [1.0]);
    assert_eq!(counts(&full), [1.0]);
}

#[test]
fn sampled_zero_assignment_samples_and_multiple_assays_keep_unscaled_evidence() {
    let input = modification_fixture();
    fs::write(input.join("empty.bed"), bed("chr1", 110, 190, "r1", "+")).unwrap();
    write_observations(&input.join("S0.tsv"), &observation("S0", "r1", 125, 0.8));
    for sample in ["S1", "S0"] {
        write_observations(
            &input.join(format!("{sample}-a2.tsv")),
            &observation(sample, "r1", 125, 0.9).replace("a1\t", "a2\t"),
        );
    }
    let mut metadata = json(input.join("assay.json"));
    metadata["assay_id"] = "a2".into();
    fs::write(
        input.join("assay-a2.json"),
        serde_json::to_vec(&metadata).unwrap(),
    )
    .unwrap();
    let mut manifest = fs::OpenOptions::new()
        .append(true)
        .open(input.join("mods.tsv"))
        .unwrap();
    writeln!(
        manifest,
        "S1\ta2\tS1-a2.tsv\tassay-a2.json\tNA\nS0\ta2\tS0-a2.tsv\tassay-a2.json\tNA"
    )
    .unwrap();
    let out = TestDir::new("flow_gene_sampled_zero");
    assert_success(
        &mod_command(&input, &out)
            .args([
                "--max-reads-per-gene",
                "1",
                "--mod-analysis-threshold",
                "a2=0.5",
            ])
            .output()
            .unwrap(),
        "multiple assays after sampling",
    );
    assert!(table(out.join("gene_selection.tsv"))
        .iter()
        .all(|row| row["selected_molecules"] == "1"));
    let join = table(out.join("gene.mod_join_qc.tsv"));
    assert_eq!(join.len(), 4);
    assert_eq!(join.iter().filter(|row| row["join_status"] == "no_assigned_reads" && row["read_join_rate"] == "NA").count(), 2);
    let sites = table(out.join("gene.isoform_mod_sites.tsv"));
    assert_eq!(sites.len(), 4);
    for row in sites {
        if row["n_assigned"] == "0" {
            assert_eq!(row["mod_fraction"], "NA");
        } else {
            assert_eq!(row["n_assigned"], "1");
            assert_eq!(row["n_callable"], "1");
            assert_eq!(row["n_modified"], "1");
        }
    }
}

#[test]
fn large_modification_sources_retain_only_scoped_records_and_work_across_directories() {
    let input = modification_fixture();
    let count = 20_000;
    let mut observations = fs::OpenOptions::new()
        .append(true)
        .open(input.join("S1.tsv"))
        .unwrap();
    for i in 0..count {
        observations
            .write_all(observation("S1", &format!("irrelevant{i}"), 500, 0.2).as_bytes())
            .unwrap();
    }
    let names = (0..count)
        .map(|i| format!("irrelevant{i}"))
        .collect::<Vec<_>>();
    let mut names = names.iter().map(String::as_str).collect::<Vec<_>>();
    names.push("r1");
    coverage_bam(&input.join("coverage.bam"), &names);
    fs::write(
        input.join("mods.tsv"),
        concat!(
            "sample\tassay_id\tobservations\tassay_metadata\tcoverage_bam\n",
            "S1\ta1\tS1.tsv\tassay.json\tcoverage.bam\nS0\ta1\tS0.tsv\tassay.json\tNA\n"
        ),
    )
    .unwrap();
    let work = TestDir::new("flow_gene_relative_workspace");
    // Relative output paths must not bind later consumers to the original working directory.
    assert_success(
        &mod_command(&input, Path::new("out"))
            .current_dir(&work)
            .output()
            .unwrap(),
        "large scoped sources",
    );
    let filter = table(work.join("out/gene.mod_region_filter.tsv"));
    let s1 = filter.iter().find(|row| row["sample"] == "S1").unwrap();
    assert_eq!(s1["source_rows"], (count + 4).to_string());
    assert_eq!(s1["valid_rows"], "2");
    assert_eq!(s1["coverage_total_records"], (count + 1).to_string());
    assert_eq!(s1["coverage_retained_reads"], "1");
    assert_success(
        &Command::new(env!("CARGO_BIN_EXE_trackcluster"))
            .args(["mod-site-summary", "--sites"])
            .arg(work.join("out/gene.isoform_mod_sites.tsv"))
            .arg("--out")
            .arg(input.join("summary"))
            .current_dir(&input)
            .output()
            .unwrap(),
        "consume relative-path generation from another directory",
    );
}

#[test]
fn case_distinct_samples_have_separate_valid_snapshots() {
    let input = fixture();
    fs::write(input.join("other.bed"), bed("chr1", 110, 190, "other", "+")).unwrap();
    fs::write(
        input.join("samples.tsv"),
        "sample\treads\nS1\treads.bed\ns1\tother.bed\n",
    )
    .unwrap();
    let first = TestDir::new("flow_gene_case_distinct");
    assert_success(
        &command(&input, &first)
            .arg("--manifest")
            .arg(input.join("samples.tsv"))
            .args(["--max-reads-per-gene", "0"])
            .output()
            .unwrap(),
        "case-distinct samples",
    );
    let samples =
        trackcluster_rs::io::manifest::read_manifest_tsv(&first.join("gene_selected_samples.tsv"))
            .unwrap();
    assert_eq!(samples.len(), 2);
    assert_ne!(
        samples[0].reads.to_string_lossy().to_lowercase(),
        samples[1].reads.to_string_lossy().to_lowercase()
    );
    assert_ne!(
        fs::canonicalize(&samples[0].reads).unwrap(),
        fs::canonicalize(&samples[1].reads).unwrap()
    );
    assert!(fs::read_to_string(&samples[0].reads)
        .unwrap()
        .contains("\tr1\t"));
    assert!(fs::read_to_string(&samples[1].reads)
        .unwrap()
        .contains("\tother\t"));
    let second = TestDir::new("flow_gene_case_distinct_reuse");
    assert_success(
        &command(&input, &second)
            .arg("--manifest")
            .arg(first.join("gene_selected_samples.tsv"))
            .arg("--selection-provenance")
            .arg(first.join("gene_selection.json"))
            .args(["--max-reads-per-gene", "0"])
            .output()
            .unwrap(),
        "case-distinct snapshot reuse",
    );
    assert_eq!(
        fs::read(first.join("gene.isoform_counts.matrix.tsv")).unwrap(),
        fs::read(second.join("gene.isoform_counts.matrix.tsv")).unwrap()
    );
}

#[test]
fn leading_whitespace_prefix_preserves_reusable_snapshot_paths() {
    let input = fixture();
    fs::write(input.join("samples.tsv"), "sample\treads\nS1\treads.bed\n").unwrap();
    let first = TestDir::new("flow_gene_whitespace_prefix");
    assert_success(
        &Command::new(env!("CARGO_BIN_EXE_trackcluster"))
            .args(["flow-gene", "--reference"])
            .arg(input.join("ref.bed"))
            .arg("--manifest")
            .arg(input.join("samples.tsv"))
            .arg("--output-root")
            .arg(first.path())
            .args(["--prefix", " gene", "--max-reads-per-gene", "0"])
            .output()
            .unwrap(),
        "leading whitespace prefix",
    );
    let snapshots =
        trackcluster_rs::io::manifest::read_manifest_tsv(&first.join(" gene_selected_samples.tsv"))
            .unwrap();
    assert_eq!(snapshots.len(), 1);
    assert_eq!(snapshots[0].sample, "S1");
    assert!(snapshots[0].reads.is_file());
    let second = TestDir::new("flow_gene_whitespace_prefix_reuse");
    assert_success(
        &command(&input, &second)
            .arg("--manifest")
            .arg(first.join(" gene_selected_samples.tsv"))
            .arg("--selection-provenance")
            .arg(first.join(" gene_selection.json"))
            .args(["--max-reads-per-gene", "0"])
            .output()
            .unwrap(),
        "leading whitespace snapshot reuse",
    );
    assert_eq!(
        fs::read(first.join(" gene.isoform_counts.matrix.tsv")).unwrap(),
        fs::read(second.join("gene.isoform_counts.matrix.tsv")).unwrap()
    );
}

#[cfg(unix)]
#[test]
fn changed_source_between_passes_never_publishes_selection() {
    let input = fixture();
    let out = TestDir::new("flow_gene_changed_source");
    let reads = input.join("changing.bed");
    assert_success(
        &Command::new("mkfifo").arg(&reads).output().unwrap(),
        "create controlled first-pass input",
    );
    // Opening the writer synchronizes with the first scan. Replace the path before
    // closing it: the first reader sees the old stream, the second opens the new BED.
    let writer = std::thread::spawn(move || {
        let mut stream = fs::OpenOptions::new().write(true).open(&reads).unwrap();
        stream
            .write_all(bed("chr1", 110, 190, "old", "+").as_bytes())
            .unwrap();
        stream.flush().unwrap();
        let replacement = reads.with_extension("replacement.bed");
        fs::write(&replacement, bed("chr1", 110, 190, "new", "+")).unwrap();
        fs::rename(replacement, reads).unwrap();
    });
    let result = command(&input, &out)
        .arg("--reads")
        .arg(input.join("changing.bed"))
        .output()
        .unwrap();
    assert_failure(&result, "reads changed between selection passes");
    writer.join().unwrap();
    assert!(!out.join("gene_selection.json").exists());
    assert!(!out.join("gene_gene.txt").exists());
    assert!(!fs::read_dir(&out).unwrap().any(|entry| entry
        .unwrap()
        .file_name()
        .to_string_lossy()
        .starts_with(".flow-gene-stage-")));
}

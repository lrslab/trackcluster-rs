mod common;

use std::collections::BTreeSet;
use std::fs;
use std::io::Write;
use std::path::Path;
use std::process::{Command, Output};

use common::{assert_success, TestDir};
use trackcluster_rs::io::bed::read_bed12;
use trackcluster_rs::model::Transcript;

fn bed(name: &str, chrom: &str, strand: &str, exons: &[(u32, u32)], gene: Option<&str>) -> String {
    let start = exons[0].0;
    let end = exons.last().unwrap().1;
    let sizes = exons
        .iter()
        .map(|(s, e)| format!("{},", e - s))
        .collect::<String>();
    let starts = exons
        .iter()
        .map(|(s, _)| format!("{},", s - start))
        .collect::<String>();
    let frames = "-1,".repeat(exons.len());
    let kind = if gene.is_some() {
        "isoform_anno"
    } else {
        "nanopore_read"
    };
    format!("{chrom}\t{start}\t{end}\t{name}\t0\t{strand}\t0\t0\t0\t{}\t{sizes}\t{starts}\tnone\tnone\tnone\t{frames}\t{kind}\t{}\tnone\tnone\n", exons.len(), gene.unwrap_or("none"))
}

fn reads(prefix: &str, count: usize, chrom: &str, strand: &str, exons: &[(u32, u32)]) -> String {
    (0..count)
        .map(|i| bed(&format!("{prefix}{i}"), chrom, strand, exons, None))
        .collect()
}

fn inputs(novel_reads: usize, known: bool) -> TestDir {
    let input = TestDir::new("novel-input");
    fs::write(
        input.join("ref.bed"),
        bed("ref", "chr1", "+", &[(100, 130), (170, 200)], Some("KNOWN")),
    )
    .unwrap();
    let mut data = reads(
        "novel",
        novel_reads,
        "chr1",
        "+",
        &[(1000, 1030), (1070, 1100)],
    );
    if known {
        data.push_str(&reads("known", 1, "chr1", "+", &[(100, 130), (170, 200)]));
    }
    fs::write(input.join("reads.bed"), data).unwrap();
    input
}

fn flow(input: &Path, out: &Path) -> Command {
    flow_with_prefix(input, out, "sample")
}

fn flow_with_prefix(input: &Path, out: &Path, prefix: &str) -> Command {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_trackcluster"));
    cmd.args(["flow", "--reference"])
        .arg(input.join("ref.bed"))
        .arg("--reads")
        .arg(input.join("reads.bed"))
        .arg("--output-root")
        .arg(out)
        .args(["--prefix", prefix, "--heartbeat-seconds", "0"]);
    cmd
}

fn recount(input: &Path, out: &Path, mode: &str) -> Command {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_trackcluster"));
    cmd.args(["flow", "--count-only", "--reference"])
        .arg(input.join("ref.bed"))
        .arg("--output-root")
        .arg(out)
        .args([
            "--prefix",
            "sample",
            "--cluster-mode",
            mode,
            "--heartbeat-seconds",
            "0",
        ]);
    cmd
}

fn catalog(path: impl AsRef<Path>) -> Vec<Transcript> {
    read_bed12(path).unwrap().collect::<Result<_, _>>().unwrap()
}

fn count_sum(out: &Path) -> f64 {
    csv::Reader::from_path(out.join("sample_isoform_count.csv"))
        .unwrap()
        .records()
        .map(|r| r.unwrap()[2].parse::<f64>().unwrap())
        .sum()
}

fn lines(path: impl AsRef<Path>) -> Vec<String> {
    fs::read_to_string(path)
        .unwrap()
        .lines()
        .map(str::to_owned)
        .collect()
}

fn rejected(output: Output, text: &str) {
    assert!(!output.status.success(), "unexpected success");
    assert!(
        String::from_utf8_lossy(&output.stderr).contains(text),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
}

#[test]
fn discovery_is_opt_in_and_joins_the_catalog_counts_and_recounts() {
    let input = inputs(20, true);
    let out = TestDir::new("novel-mixed");
    assert_success(&flow(&input, &out).output().unwrap(), "default flow");
    assert_eq!(count_sum(&out), 1.0);
    assert_eq!(catalog(out.join("sample_novel.bed")).len(), 20);
    assert!(!out.join("sample_novel_discovery.json").exists());

    assert_success(
        &flow(&input, &out)
            .arg("--find-novel-genes")
            .output()
            .unwrap(),
        "novel flow",
    );
    assert_eq!(count_sum(&out), 21.0);
    assert_eq!(
        lines(out.join("sample_gene.txt")),
        ["KNOWN", "NOVEL_chr1_1000_1100_f"]
    );
    let novel = catalog(out.join("sample_isoform_novel.bed"));
    assert_eq!(novel.len(), 1);
    assert_eq!(novel[0].exons.len(), 2);
    assert!(novel[0].name.starts_with("tc_novel_v1:"));
    assert_eq!(
        novel[0].metadata().gene_id(),
        Some("NOVEL_chr1_1000_1100_f")
    );
    assert_ne!(novel[0].metadata().transcript_type(), Some("region_mark"));
    assert_eq!(catalog(out.join("sample_novel.bed")).len(), 20);
    let before = fs::read(out.join("sample_isoform_count.csv")).unwrap();
    assert_success(
        &recount(&input, &out, "clusterj").output().unwrap(),
        "novel recount",
    );
    assert_eq!(
        before,
        fs::read(out.join("sample_isoform_count.csv")).unwrap()
    );
    let repeat = flow(&input, &out)
        .arg("--find-novel-genes")
        .output()
        .unwrap();
    assert_success(&repeat, "novel resume");
    assert!(String::from_utf8_lossy(&repeat.stderr).contains("processed=0, skipped=2"));
}

#[test]
fn all_novel_input_works_with_both_algorithms_and_retains_read_structure() {
    for mode in ["clusterj", "cluster"] {
        let input = inputs(20, false);
        let out = TestDir::new("novel-only");
        rejected(flow(&input, &out).output().unwrap(), "no genes found");
        assert_success(
            &flow(&input, &out)
                .args(["--find-novel-genes", "--cluster-mode", mode])
                .output()
                .unwrap(),
            mode,
        );
        assert_eq!(count_sum(&out), 20.0);
        let isoforms = catalog(out.join("sample_isoform.bed"));
        assert_eq!(isoforms.len(), 1);
        assert_eq!(isoforms[0].exons.len(), 2);
        assert_eq!(isoforms[0].exons[0].end.get(), 1030);
        assert_eq!(isoforms[0].exons[1].start.get(), 1070);
        assert!(catalog(out.join("sample_unused.bed")).is_empty());
        assert_success(
            &recount(&input, &out, mode).output().unwrap(),
            "all novel recount",
        );
        assert_eq!(count_sum(&out), 20.0);
    }
}

#[test]
fn zero_eligible_loci_produce_empty_results_and_auditable_unused_reads() {
    for count in [0, 4] {
        let input = inputs(count, false);
        let out = TestDir::new("novel-empty");
        assert_success(
            &flow(&input, &out)
                .arg("--find-novel-genes")
                .output()
                .unwrap(),
            "no eligible loci",
        );
        assert!(catalog(out.join("sample_isoform.bed")).is_empty());
        assert_eq!(count_sum(&out), 0.0);
        assert_eq!(catalog(out.join("sample_unused.bed")).len(), count);
        assert_success(
            &recount(&input, &out, "clusterj").output().unwrap(),
            "empty recount",
        );
        assert_eq!(catalog(out.join("sample_unused.bed")).len(), count);
    }
}

#[test]
fn support_counts_molecules_after_deduplication_and_can_be_overridden() {
    let input = inputs(0, false);
    let repeated = bed("same", "chr1", "+", &[(1000, 1100)], None).repeat(20);
    fs::write(input.join("reads.bed"), repeated).unwrap();
    let out = TestDir::new("novel-dedup");
    assert_success(
        &flow(&input, &out)
            .arg("--find-novel-genes")
            .output()
            .unwrap(),
        "dedup support",
    );
    assert_eq!(count_sum(&out), 0.0);
    assert_eq!(catalog(out.join("sample_novel_unused.bed")).len(), 1);
    assert_success(
        &flow(&input, &out)
            .args(["--find-novel-genes", "--novel-gene-min-reads", "1"])
            .output()
            .unwrap(),
        "lower support",
    );
    assert_eq!(count_sum(&out), 1.0);
    assert_eq!(catalog(out.join("sample_isoform.bed")).len(), 1);
}

#[test]
fn merging_respects_chromosome_strand_bookends_and_input_order() {
    let input = inputs(0, false);
    let mut data = reads("left", 3, "chr1", "+", &[(1000, 1050)]);
    data += &reads("right", 2, "chr1", "+", &[(1050, 1100)]);
    data += &reads("opposite", 5, "chr1", "-", &[(1000, 1100)]);
    data += &reads("other", 5, "chr2", "+", &[(1000, 1100)]);
    data += &reads("unknown", 5, "chr3", ".", &[(1000, 1100)]);
    data += &reads("low", 4, "chr4", "+", &[(1000, 1100)]);
    let a = TestDir::new("novel-order-a");
    let b = TestDir::new("novel-order-b");
    fs::write(input.join("reads.bed"), &data).unwrap();
    assert_success(
        &flow(&input, &a).arg("--find-novel-genes").output().unwrap(),
        "forward order",
    );
    fs::write(
        input.join("reads.bed"),
        data.lines().rev().collect::<Vec<_>>().join("\n") + "\n",
    )
    .unwrap();
    assert_success(
        &flow(&input, &b)
            .args(["--find-novel-genes", "--threads", "3"])
            .output()
            .unwrap(),
        "reverse order",
    );
    assert_eq!(
        lines(a.join("sample_gene.txt")),
        [
            "NOVEL_chr1_1000_1100_f",
            "NOVEL_chr1_1000_1100_r",
            "NOVEL_chr2_1000_1100_f"
        ]
    );
    for suffix in [
        "_gene.txt",
        "_novel_loci.tsv",
        "_isoform.bed",
        "_isoform_count.csv",
    ] {
        assert_eq!(
            fs::read(a.join(format!("sample{suffix}"))).unwrap(),
            fs::read(b.join(format!("sample{suffix}"))).unwrap(),
            "{suffix}"
        );
    }
    assert_eq!(count_sum(&a), 15.0);
    assert_eq!(catalog(a.join("sample_unused.bed")).len(), 9);
}

#[test]
fn supported_discovered_isoforms_exclude_regions_without_excluding_the_opposite_strand() {
    for support in [4, 5] {
        let input = inputs(0, false);
        let mut data = reads("extended", support, "chr1", "+", &[(100, 130), (170, 500)]);
        data += &reads("inside", 5, "chr1", "+", &[(300, 450)]);
        data += &reads("opposite", 5, "chr1", "-", &[(300, 450)]);
        fs::write(input.join("reads.bed"), data).unwrap();
        let out = TestDir::new("novel-subtract");
        assert_success(
            &flow(&input, &out)
                .args(["--find-novel-genes", "--name2-mode", "none"])
                .output()
                .unwrap(),
            "supported subtraction",
        );
        let genes = lines(out.join("sample_gene.txt"));
        assert!(genes.contains(&"NOVEL_chr1_300_450_r".to_owned()));
        assert_eq!(
            genes.contains(&"NOVEL_chr1_300_450_f".to_owned()),
            support < 5
        );
        let audit = fs::read_to_string(out.join("sample_novel_loci.tsv")).unwrap();
        assert_eq!(audit.contains("supported_isoform_overlap"), support >= 5);
        assert_eq!(
            catalog(out.join("sample_novel_unused.bed")).len(),
            if support == 5 { 5 } else { 0 }
        );
    }
}

#[test]
fn raising_threshold_or_disabling_discovery_never_reuses_old_novel_folders() {
    let input = inputs(5, true);
    let out = TestDir::new("novel-stale");
    assert_success(
        &flow(&input, &out)
            .arg("--find-novel-genes")
            .output()
            .unwrap(),
        "initial novel",
    );
    assert_eq!(count_sum(&out), 6.0);
    assert_success(
        &flow(&input, &out)
            .args(["--find-novel-genes", "--novel-gene-min-reads", "6"])
            .output()
            .unwrap(),
        "higher threshold",
    );
    assert_eq!(count_sum(&out), 1.0);
    assert!(catalog(out.join("sample_isoform_novel.bed")).is_empty());
    assert_eq!(catalog(out.join("sample_unused.bed")).len(), 5);
    assert_success(
        &recount(&input, &out, "clusterj").output().unwrap(),
        "higher threshold recount",
    );
    assert_eq!(count_sum(&out), 1.0);
    assert_success(&flow(&input, &out).output().unwrap(), "disable novel");
    for suffix in [
        "_novel_discovery.json",
        "_novel_regions.bed",
        "_novel_loci.tsv",
        "_novel_unused.bed",
        "_isoform_novel.bed",
    ] {
        assert!(
            !out.join(format!("sample{suffix}")).exists(),
            "stale {suffix}"
        );
    }
    assert_eq!(lines(out.join("sample_gene.txt")), ["KNOWN"]);
}

#[test]
fn recount_rejects_missing_or_tampered_novel_selection_before_replacing_results() {
    for suffix in [
        "_novel_discovery.json",
        "_novel_regions.bed",
        "_novel_unused.bed",
        "_novel.bed",
    ] {
        let input = inputs(5, true);
        let out = TestDir::new("novel-tamper");
        assert_success(
            &flow(&input, &out)
                .arg("--find-novel-genes")
                .output()
                .unwrap(),
            "initial novel",
        );
        let before = fs::read(out.join("sample_isoform.bed")).unwrap();
        let target = out.join(format!("sample{suffix}"));
        if suffix.ends_with("json") {
            fs::remove_file(target).unwrap();
        } else {
            let mut data = fs::read(&target).unwrap();
            data.push(b'\n');
            fs::write(target, data).unwrap();
        }
        rejected(
            recount(&input, &out, "clusterj").output().unwrap(),
            "novel-gene selection",
        );
        assert_eq!(before, fs::read(out.join("sample_isoform.bed")).unwrap());
    }
}

#[test]
fn recount_binds_both_known_and_novel_gene_runs_to_the_prefix() {
    for replaced in ["known0", "novel0"] {
        let input = inputs(5, true);
        let out = TestDir::new("prefix-gene-runs");
        assert_success(
            &flow(&input, &out)
                .arg("--find-novel-genes")
                .output()
                .unwrap(),
            "initial discovery",
        );
        let counts = fs::read(out.join("sample_isoform_count.csv")).unwrap();
        let mapping = fs::read(out.join("sample_read_to_isoform.tsv")).unwrap();
        let reads = input.join("reads.bed");
        fs::write(
            &reads,
            fs::read_to_string(&reads)
                .unwrap()
                .replace(replaced, "other_read"),
        )
        .unwrap();
        assert_success(
            &flow_with_prefix(&input, &out, "other")
                .arg("--find-novel-genes")
                .output()
                .unwrap(),
            "second prefix",
        );
        rejected(
            recount(&input, &out, "clusterj").output().unwrap(),
            "no longer matches",
        );
        assert_eq!(
            fs::read(out.join("sample_isoform_count.csv")).unwrap(),
            counts
        );
        assert_eq!(
            fs::read(out.join("sample_read_to_isoform.tsv")).unwrap(),
            mapping
        );
    }
}

#[test]
fn recount_checks_novel_ids_against_retained_region_marks() {
    let input = inputs(5, true);
    let out = TestDir::new("retained-region-ids");
    assert_success(
        &flow(&input, &out)
            .arg("--find-novel-genes")
            .output()
            .unwrap(),
        "discovery",
    );
    let path = out.join("sample_novel_discovery.json");
    let original: serde_json::Value = serde_json::from_slice(&fs::read(&path).unwrap()).unwrap();
    let catalog = fs::read(out.join("sample_isoform_novel.bed")).unwrap();
    for change in [serde_json::json!([]), serde_json::json!(["KNOWN"])] {
        let mut selection = original.clone();
        selection["novel_genes"] = change;
        fs::write(&path, serde_json::to_vec(&selection).unwrap()).unwrap();
        rejected(
            recount(&input, &out, "clusterj").output().unwrap(),
            "differs from retained regions",
        );
        assert_eq!(
            fs::read(out.join("sample_isoform_novel.bed")).unwrap(),
            catalog
        );
    }
    let mut legacy = original;
    legacy["schema_version"] = 1.into();
    legacy.as_object_mut().unwrap().remove("gene_runs");
    fs::write(&path, serde_json::to_vec(&legacy).unwrap()).unwrap();
    rejected(
        recount(&input, &out, "clusterj").output().unwrap(),
        "rerun flow without --count-only",
    );
}

#[test]
fn novel_ids_cannot_overwrite_annotations_even_without_known_gene_reads() {
    let input = inputs(5, false);
    fs::write(
        input.join("ref.bed"),
        bed(
            "conflict",
            "chr1",
            "+",
            &[(2000, 2100)],
            Some("NOVEL_chr1_1000_1100_f"),
        ),
    )
    .unwrap();
    let out = TestDir::new("novel-collision");
    let sentinel = out.join("NOVEL_chr1_1000_1100_f");
    fs::create_dir(&sentinel).unwrap();
    fs::write(sentinel.join("keep.txt"), "keep").unwrap();
    rejected(
        flow(&input, &out)
            .arg("--find-novel-genes")
            .output()
            .unwrap(),
        "collides with reference",
    );
    assert_eq!(
        fs::read_to_string(sentinel.join("keep.txt")).unwrap(),
        "keep"
    );
}

#[test]
fn invalid_or_inapplicable_discovery_options_fail_before_output_creation() {
    let input = inputs(5, false);
    for options in [
        vec!["--novel-gene-min-reads", "1"],
        vec!["--find-novel-genes", "--novel-gene-min-reads", "0"],
        vec!["--find-novel-genes", "--count-only"],
    ] {
        let out = input.join("must-not-exist");
        assert!(!flow(&input, &out)
            .args(options)
            .output()
            .unwrap()
            .status
            .success());
        assert!(!out.exists());
    }
    let out = input.join("must-not-exist");
    rejected(
        Command::new(env!("CARGO_BIN_EXE_trackcluster"))
            .args(["flow-gene", "--reference"])
            .arg(input.join("ref.bed"))
            .arg("--reads")
            .arg(input.join("reads.bed"))
            .arg("--output-root")
            .arg(&out)
            .args(["--prefix", "sample", "--find-novel-genes"])
            .output()
            .unwrap(),
        "whole-input flow",
    );
    assert!(!out.exists());
}

#[test]
fn pooled_samples_keep_distinct_molecules_and_include_novel_counts_per_sample() {
    let input = inputs(3, false);
    fs::write(
        input.join("samples.tsv"),
        "sample\tgroup\treads\nS1\ta\treads.bed\nS2\tb\treads.bed\n",
    )
    .unwrap();
    let out = TestDir::new("novel-pooled");
    let output = Command::new(env!("CARGO_BIN_EXE_trackcluster"))
        .args(["flow", "--reference"])
        .arg(input.join("ref.bed"))
        .arg("--manifest")
        .arg(input.join("samples.tsv"))
        .arg("--output-root")
        .arg(out.path())
        .args([
            "--prefix",
            "sample",
            "--find-novel-genes",
            "--heartbeat-seconds",
            "0",
        ])
        .output()
        .unwrap();
    assert_success(&output, "pooled novel discovery");
    assert_eq!(count_sum(&out), 6.0);
    let mapping = trackcluster_rs::count::read_read_to_isoform_tsv(
        out.join("sample_read_to_isoform.unique.tsv"),
    )
    .unwrap();
    assert_eq!(
        mapping
            .iter()
            .map(|(r, _)| r)
            .collect::<BTreeSet<_>>()
            .len(),
        6
    );
    let matrix = fs::read_to_string(out.join("sample.isoform_counts.matrix.tsv")).unwrap();
    assert!(
        matrix.lines().last().unwrap().ends_with("\t3\t3"),
        "{matrix}"
    );
}

#[test]
fn sampling_and_fractional_recount_include_novel_genes() {
    let input = inputs(20, false);
    let out = TestDir::new("novel-sampled");
    assert_success(
        &flow(&input, &out)
            .args(["--find-novel-genes", "--max-reads-per-gene", "10"])
            .output()
            .unwrap(),
        "sampled novel discovery",
    );
    assert_eq!(count_sum(&out), 20.0);
    let output = recount(&input, &out, "clusterj")
        .args(["--assignment-mode", "fractional"])
        .output()
        .unwrap();
    assert_success(&output, "fractional novel recount");
    assert_eq!(count_sum(&out), 20.0);
    assert!(!out.join("sample_read_to_isoform.unique.tsv").exists());
}

#[test]
fn region_mark_never_rescues_junctions_without_enough_read_evidence() {
    let input = inputs(5, false);
    let out = TestDir::new("novel-junction-evidence");
    assert_success(
        &flow(&input, &out)
            .args([
                "--find-novel-genes",
                "--junction-correction-min-support",
                "6",
            ])
            .output()
            .unwrap(),
        "insufficient junction evidence",
    );
    assert_eq!(count_sum(&out), 0.0);
    assert!(catalog(out.join("sample_isoform.bed")).is_empty());
    assert_eq!(catalog(out.join("sample_unused.bed")).len(), 5);
    assert_eq!(catalog(out.join("sample_novel_regions.bed")).len(), 1);
}

#[test]
fn bucketed_preparation_matches_in_memory_novel_discovery() {
    let input = inputs(5, true);
    let a = TestDir::new("novel-in-memory");
    let b = TestDir::new("novel-bucketed");
    assert_success(
        &flow(&input, &a).arg("--find-novel-genes").output().unwrap(),
        "in-memory discovery",
    );
    // Cross the preparation size threshold without creating artificial molecules.
    let mut file = fs::OpenOptions::new()
        .append(true)
        .open(input.join("reads.bed"))
        .unwrap();
    let comment = format!("#{}\n", "x".repeat(8190));
    for _ in 0..8193 {
        file.write_all(comment.as_bytes()).unwrap();
    }
    drop(file);
    let mut cmd = flow(&input, &b);
    cmd.arg("--find-novel-genes");
    #[cfg(unix)]
    {
        // Exercise all 256 buckets under a low descriptor limit in the CLI child.
        let mut limited = Command::new("sh");
        limited
            .args(["-c", r#"ulimit -n 64 && exec "$@""#, "sh"])
            .arg(cmd.get_program())
            .args(cmd.get_args());
        cmd = limited;
    }
    assert_success(&cmd.output().unwrap(), "bucketed discovery");
    for suffix in [
        "_gene.txt",
        "_novel_loci.tsv",
        "_isoform.bed",
        "_isoform_count.csv",
        "_read_to_isoform.unique.tsv",
    ] {
        assert_eq!(
            fs::read(a.join(format!("sample{suffix}"))).unwrap(),
            fs::read(b.join(format!("sample{suffix}"))).unwrap(),
            "{suffix}"
        );
    }
}

#[test]
fn bounded_writer_cache_preserves_interleaved_reads_across_many_novel_genes() {
    let input = inputs(0, false);
    let mut data = String::new();
    for read in 0..5 {
        for locus in 0..130 {
            let start = 1000 + locus * 200;
            data += &bed(
                &format!("r{locus}_{read}"),
                "chr1",
                "+",
                &[(start, start + 100)],
                None,
            );
        }
    }
    fs::write(input.join("reads.bed"), data).unwrap();
    let out = TestDir::new("novel-writers");
    assert_success(
        &flow(&input, &out)
            .args(["--find-novel-genes", "--threads", "4"])
            .output()
            .unwrap(),
        "writer eviction",
    );
    assert_eq!(catalog(out.join("sample_isoform_novel.bed")).len(), 130);
    assert_eq!(count_sum(&out), 650.0);
}

#[test]
fn case_distinct_chromosomes_cannot_alias_generated_gene_directories() {
    let input = inputs(5, false);
    let mut file = fs::OpenOptions::new()
        .append(true)
        .open(input.join("reads.bed"))
        .unwrap();
    file.write_all(reads("case", 5, "CHR1", "+", &[(1000, 1100)]).as_bytes())
        .unwrap();
    drop(file);
    let out = TestDir::new("novel-case");
    rejected(
        flow(&input, &out)
            .arg("--find-novel-genes")
            .output()
            .unwrap(),
        "path-key collision",
    );
}

#[test]
fn novel_assignments_feed_modification_and_polya_outputs_and_invalidate_on_recount() {
    let input = inputs(20, false);
    fs::write(
        input.join("samples.tsv"),
        "sample\tgroup\treads\nS1\tcontrol\treads.bed\n",
    )
    .unwrap();
    fs::copy(
        Path::new(env!("CARGO_MANIFEST_DIR")).join("examples/single_gene.assay.json"),
        input.join("assay.json"),
    )
    .unwrap();
    let mut observations = String::from("assay_id\tsample\tread_id\tchrom\tpos0\tstrand\tmod_code\tprobability\tobservation_state\tcontext\tsource_transcript_id\tsource_pos0\n");
    let mut polya = String::from("readname\tcontig\tposition\tleader_start\tadapter_start\tpolya_start\ttranscript_start\tread_rate\tpolya_length\tqc_tag\n");
    for i in 0..20 {
        observations += &format!(
            "a1\tS1\tS1::novel{i}\tchr1\t1010\t+\tA+a\t0.9\texplicit_probability\tNA\tNA\tNA\n"
        );
        polya += &format!("novel{i}\tchr1\t1000\t0\t1\t2\t3\t100.0\t80.25\tPASS\n");
    }
    fs::write(input.join("observations.tsv"), observations).unwrap();
    fs::write(input.join("tails.tsv"), polya).unwrap();
    fs::write(input.join("mods.tsv"), "sample\tassay_id\tobservations\tassay_metadata\tcoverage_bam\nS1\ta1\tobservations.tsv\tassay.json\tNA\n").unwrap();
    fs::write(
        input.join("polya.tsv"),
        "sample\tnanopolish\nS1\ttails.tsv\n",
    )
    .unwrap();
    let out = TestDir::new("novel-assays");
    let output = Command::new(env!("CARGO_BIN_EXE_trackcluster"))
        .args(["flow", "--reference"])
        .arg(input.join("ref.bed"))
        .arg("--manifest")
        .arg(input.join("samples.tsv"))
        .arg("--mod-manifest")
        .arg(input.join("mods.tsv"))
        .args(["--mod-analysis-threshold", "a1=0.5"])
        .arg("--polya-manifest")
        .arg(input.join("polya.tsv"))
        .arg("--output-root")
        .arg(out.path())
        .args([
            "--prefix",
            "sample",
            "--find-novel-genes",
            "--heartbeat-seconds",
            "0",
        ])
        .output()
        .unwrap();
    assert_success(&output, "novel optional assays");
    for suffix in [".isoform_mod_sites.tsv", ".isoform_polya.tsv"] {
        let mut table = csv::ReaderBuilder::new()
            .delimiter(b'\t')
            .from_path(out.join(format!("sample{suffix}")))
            .unwrap();
        let headers = table.headers().unwrap().clone();
        let gene_idx = headers.iter().position(|h| h == "gene").unwrap();
        let rows = table.records().collect::<Result<Vec<_>, _>>().unwrap();
        assert!(!rows.is_empty(), "{suffix}");
        assert!(rows
            .iter()
            .all(|r| &r[gene_idx] == "NOVEL_chr1_1000_1100_f"));
    }
    assert!(out.join("sample.mod.current.json").is_file());
    assert_success(
        &recount(&input, &out, "clusterj").output().unwrap(),
        "novel optional recount",
    );
    assert!(!out.join("sample.mod.current.json").exists());
    assert!(!out.join("sample.isoform_polya.tsv").exists());
    assert_eq!(count_sum(&out), 20.0);
}

#[test]
fn incomplete_known_discovery_cannot_produce_novel_calls() {
    let input = inputs(5, true);
    let mut refs = fs::read_to_string(input.join("ref.bed")).unwrap();
    refs += &bed("ref2", "chr2", "+", &[(100, 200)], Some("KNOWN2"));
    fs::write(input.join("ref.bed"), refs).unwrap();
    let mut data = fs::read_to_string(input.join("reads.bed")).unwrap();
    data += &reads("known2_", 1, "chr2", "+", &[(100, 200)]);
    fs::write(input.join("reads.bed"), data).unwrap();
    let out = TestDir::new("novel-known-failure");
    fs::create_dir_all(out.join("KNOWN/KNOWN_simple_coveragej.bed")).unwrap();
    fs::write(out.join("sample_isoform.bed"), "previous catalog\n").unwrap();
    rejected(
        flow(&input, &out)
            .arg("--find-novel-genes")
            .output()
            .unwrap(),
        "novel-gene discovery",
    );
    assert_eq!(
        fs::read_to_string(out.join("sample_isoform.bed")).unwrap(),
        "previous catalog\n"
    );
    assert!(!out.join("sample_novel_discovery.json").exists());
    assert!(out.join("clusterj_batch_errors.txt").exists());
}

#[test]
fn region_read_selection_fractions_preserve_excluded_molecules() {
    let input = inputs(0, false);
    fs::write(
        input.join("reads.bed"),
        reads("left", 3, "chr1", "+", &[(1000, 1050)])
            + &reads("right", 2, "chr1", "+", &[(1050, 1100)]),
    )
    .unwrap();
    let out = TestDir::new("novel-selection-fractions");
    assert_success(
        &flow(&input, &out)
            .args(["--find-novel-genes", "--prepare-fraction-ref", "1"])
            .output()
            .unwrap(),
        "region selection fractions",
    );
    assert!(fs::read_to_string(out.join("sample_novel_loci.tsv"))
        .unwrap()
        .contains("no_selected_reads"));
    assert_eq!(catalog(out.join("sample_unused.bed")).len(), 5);
    assert_eq!(count_sum(&out), 0.0);
}

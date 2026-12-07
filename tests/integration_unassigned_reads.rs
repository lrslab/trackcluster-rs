//! A clustered read never disappears between clustering and unique counting.
//!
//! Junction clustering merges any read whose splice chain is a 5' suffix of a longer
//! isoform. Unique counting then checked the read against that isoform's introns with
//! no tolerance, so a read end a base or two inside an intron lost its only isoform
//! and was dropped without a trace. Such reads are now counted, and a read that truly
//! fits no isoform is listed with a reason.
//!
//! The tolerated overhang does not choose the isoform. A read is counted with the
//! isoform whose splice sites it carries; an isoform that merely has no intron at the
//! read's end is preferred only among isoforms whose splice sites fit the read equally.

mod common;

use std::collections::BTreeSet;
use std::fs;
use std::path::Path;
use std::process::{Command, Output};

use common::{assert_success, TestDir};

const REFERENCE_EXONS: &[(u32, u32)] = &[(100, 200), (300, 400), (500, 600)];
/// Starts 2 bases inside the first intron: an alignment-end artifact.
const SHORT_OVERHANG: &[(u32, u32)] = &[(298, 400), (500, 600)];
/// Starts 60 bases inside the first intron: not a truncation of the reference.
const DEEP_START: &[(u32, u32)] = &[(240, 400), (500, 600)];

fn bed(name: &str, exons: &[(u32, u32)], gene: Option<&str>) -> String {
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
    format!(
        "chr1\t{start}\t{end}\t{name}\t0\t+\t0\t0\t0\t{}\t{sizes}\t{starts}\tnone\tnone\tnone\t{frames}\t{kind}\t{}\tnone\tnone\n",
        exons.len(),
        gene.unwrap_or("none")
    )
}

fn reads(prefix: &str, count: usize, exons: &[(u32, u32)]) -> String {
    (0..count)
        .map(|index| bed(&format!("{prefix}{index}"), exons, None))
        .collect()
}

fn write_reference(input: &Path) {
    fs::write(input.join("ref.bed"), bed("R1", REFERENCE_EXONS, Some("G"))).unwrap();
}

fn flow(input: &Path, out: &Path, extra: &[&str]) -> Output {
    let output = Command::new(env!("CARGO_BIN_EXE_trackcluster"))
        .args(["flow", "--prefix", "s", "--threads", "1"])
        .args(["--heartbeat-seconds", "0"])
        .arg("--reference")
        .arg(input.join("ref.bed"))
        .arg("--output-root")
        .arg(out)
        .args(extra)
        .output()
        .unwrap();
    assert_success(&output, &format!("flow {extra:?}"));
    output
}

fn flow_reads(input: &Path, out: &Path, extra: &[&str]) -> Output {
    let reads = input.join("reads.bed");
    let mut args = vec!["--reads", reads.to_str().unwrap()];
    args.extend_from_slice(extra);
    flow(input, out, &args)
}

fn lines(path: &Path) -> Vec<String> {
    fs::read_to_string(path)
        .unwrap_or_else(|error| panic!("read {path:?}: {error}"))
        .lines()
        .map(str::to_owned)
        .collect()
}

fn first_column(path: &Path) -> BTreeSet<String> {
    lines(path)
        .iter()
        .map(|line| line.split('\t').next().unwrap().to_owned())
        .collect()
}

#[test]
fn short_overhangs_are_counted_and_deep_intronic_starts_are_reported() {
    let input = TestDir::new("unassigned-input");
    write_reference(&input);
    fs::write(
        input.join("reads.bed"),
        // Four reads starting deep in the intron are too few to be a start of their
        // own (`tests/integration_alternative_starts.rs` has the case with enough).
        reads("full", 3, REFERENCE_EXONS)
            + &reads("bleed", 4, SHORT_OVERHANG)
            + &reads("deep", 4, DEEP_START),
    )
    .unwrap();
    let out = TestDir::new("unassigned-out");
    let output = flow_reads(&input, &out, &[]);

    // Clustering keeps one isoform. The 4 short-overhang reads used to vanish here.
    assert_eq!(
        lines(&out.join("s_isoform_count.csv")),
        ["gene,isoform_id,count", "G,R1,7"]
    );

    let report = lines(&out.join("s_unassigned_reads.tsv"));
    assert_eq!(report[0], "read_id\tgene\treason");
    let mut expected = (0..4)
        .map(|index| format!("deep{index}\tG\tstarts_in_intron"))
        .collect::<Vec<_>>();
    expected.sort();
    assert_eq!(&report[1..], expected);

    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("unique assignment: assigned=7 unassigned=4"),
        "{stderr}"
    );
    assert!(
        stderr.contains(
            "4 clustered read(s) fit no isoform and were not counted (starts_in_intron=4)"
        ),
        "{stderr}"
    );

    // Every clustered read is either assigned or listed, and none is in both.
    let clustered = first_column(&out.join("s_read_to_isoform.tsv"));
    let assigned = first_column(&out.join("s_read_to_isoform.unique.tsv"));
    let unassigned = report[1..]
        .iter()
        .map(|line| line.split('\t').next().unwrap().to_owned())
        .collect::<BTreeSet<_>>();
    assert_eq!(clustered.len(), 11);
    assert_eq!(assigned.len(), 7);
    assert!(assigned.is_disjoint(&unassigned));
    assert_eq!(
        assigned
            .union(&unassigned)
            .cloned()
            .collect::<BTreeSet<_>>(),
        clustered
    );
    assert!(lines(&out.join("s_unused.bed")).is_empty());

    let provenance = fs::read_to_string(out.join("s_unique_assignment.provenance.tsv")).unwrap();
    for row in [
        "read_end_intron_overhang\ttolerated_within_junction_offset\n",
        "fit_ranking\tsplice_evidence,splice_site_distance,intron_overhang,three_prime_end,five_prime_overhang\n",
        "read_without_introns_past_three_prime_end\ttolerated_within_same_junction_three_prime_offset\n",
        "same_junction_three_prime_offset\t50\n",
        "unshown_retention\tallowed_when_not_reached_or_no_fitting_isoform_splices_the_intron\n",
        "reads_fitting_no_isoform\treported_not_counted\n",
    ] {
        assert!(provenance.contains(row), "missing {row:?} in {provenance}");
    }
}

/// One BED record. On the minus strand the exons are mirrored about position 1000 and
/// put on `chr2`, so both strands hold the same transcript.
fn stranded(name: &str, minus: bool, exons: &[(u32, u32)], gene: Option<&str>) -> String {
    let mut exons = exons.to_vec();
    if minus {
        exons = exons.iter().map(|&(s, e)| (1000 - e, 1000 - s)).collect();
        exons.sort_unstable();
    }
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
    let (chrom, strand) = if minus { ("chr2", '-') } else { ("chr1", '+') };
    let kind = if gene.is_some() {
        "isoform_anno"
    } else {
        "nanopore_read"
    };
    format!(
        "{chrom}\t{start}\t{end}\t{name}\t0\t{strand}\t0\t0\t0\t{}\t{sizes}\t{starts}\tnone\tnone\tnone\t{frames}\t{kind}\t{}\tnone\tnone\n",
        exons.len(),
        gene.unwrap_or("none")
    )
}

#[test]
fn a_read_end_one_base_inside_an_intron_does_not_choose_the_isoform() {
    // `frag` is an annotated fragment that starts inside the first intron of `main` and
    // whose acceptor lies 12 bases from `main`'s.
    let frag: &[(u32, u32)] = &[(290, 400), (512, 600)];
    // These reads carry `main`'s splice site exactly and start one base inside its
    // first intron, where aligners often leave the last base of a truncated read.
    let one_base: &[(u32, u32)] = &[(299, 400), (500, 600)];
    // These carry `frag`'s own splice site.
    let own_site: &[(u32, u32)] = &[(299, 400), (512, 600)];

    let input = TestDir::new("unassigned-one-base-input");
    let mut reference = String::new();
    let mut reads = String::new();
    for (minus, tag) in [(false, "P"), (true, "M")] {
        let gene = format!("G{tag}");
        reference += &stranded(&format!("main{tag}"), minus, REFERENCE_EXONS, Some(&gene));
        reference += &stranded(&format!("frag{tag}"), minus, frag, Some(&gene));
        for index in 0..3 {
            reads += &stranded(&format!("full{tag}{index}"), minus, REFERENCE_EXONS, None);
        }
        for index in 0..6 {
            reads += &stranded(&format!("one_base{tag}{index}"), minus, one_base, None);
        }
        for index in 0..2 {
            reads += &stranded(&format!("own_site{tag}{index}"), minus, own_site, None);
        }
    }
    fs::write(input.join("ref.bed"), reference).unwrap();
    fs::write(input.join("reads.bed"), reads).unwrap();
    let out = TestDir::new("unassigned-one-base-out");
    flow_reads(&input, &out, &[]);

    // The six reads used to be counted with `frag` on both strands, because it has no
    // intron where they start.
    assert_eq!(
        lines(&out.join("s_isoform_count.csv")),
        [
            "gene,isoform_id,count",
            "GM,fragM,2",
            "GM,mainM,9",
            "GP,fragP,2",
            "GP,mainP,9",
        ]
    );
    for line in lines(&out.join("s_read_to_isoform.unique.tsv")) {
        let (read, isoform) = line.split_once('\t').unwrap();
        let expected = if read.starts_with("own_site") {
            "frag"
        } else {
            "main"
        };
        assert!(isoform.starts_with(expected), "{read} -> {isoform}");
    }
    // Their splice sites tell the two isoforms apart, so none of them is a shared read.
    assert_eq!(
        lines(&out.join("s_shared_reads.tsv")),
        ["read_id\tgene\tisoform_id\tisoforms_fit"]
    );
    assert_eq!(
        lines(&out.join("s_unassigned_reads.tsv")),
        ["read_id\tgene\treason"]
    );
}

#[test]
fn exact_junction_matching_reports_short_overhangs_too() {
    let input = TestDir::new("unassigned-strict-input");
    write_reference(&input);
    fs::write(
        input.join("reads.bed"),
        reads("full", 3, REFERENCE_EXONS) + &reads("bleed", 2, SHORT_OVERHANG),
    )
    .unwrap();
    let out = TestDir::new("unassigned-strict-out");
    flow_reads(&input, &out, &["--unique-assignment-junction-offset", "0"]);
    assert_eq!(
        lines(&out.join("s_isoform_count.csv")),
        ["gene,isoform_id,count", "G,R1,3"]
    );
    assert_eq!(
        lines(&out.join("s_unassigned_reads.tsv")),
        [
            "read_id\tgene\treason",
            "bleed0\tG\tstarts_in_intron",
            "bleed1\tG\tstarts_in_intron",
        ]
    );
}

#[test]
fn the_report_follows_the_assignment_mode_and_survives_a_recount() {
    let input = TestDir::new("unassigned-modes-input");
    write_reference(&input);
    fs::write(
        input.join("reads.bed"),
        reads("full", 3, REFERENCE_EXONS) + &reads("deep", 2, DEEP_START),
    )
    .unwrap();
    let out = TestDir::new("unassigned-modes-out");
    let report = out.join("s_unassigned_reads.tsv");
    flow_reads(&input, &out, &[]);
    let expected = [
        "read_id\tgene\treason",
        "deep0\tG\tstarts_in_intron",
        "deep1\tG\tstarts_in_intron",
    ];
    assert_eq!(lines(&report), expected);

    // A recount from the per-gene results writes the same report again.
    fs::remove_file(&report).unwrap();
    flow(&input, &out, &["--count-only"]);
    assert_eq!(lines(&report), expected);

    // Fractional counting assigns nothing uniquely, so it has no such report. It
    // counts every clustered read for the isoform it was clustered with.
    flow(
        &input,
        &out,
        &["--count-only", "--assignment-mode", "fractional"],
    );
    assert!(!report.exists());
    assert!(!out.join("s_read_to_isoform.unique.tsv").exists());
    assert_eq!(
        lines(&out.join("s_isoform_count.csv")),
        ["gene,isoform_id,count", "G,R1,5"]
    );
}

#[test]
fn the_report_is_header_only_when_every_clustered_read_fits() {
    let input = TestDir::new("unassigned-none-input");
    write_reference(&input);
    fs::write(
        input.join("reads.bed"),
        reads("full", 3, REFERENCE_EXONS) + &reads("bleed", 2, SHORT_OVERHANG),
    )
    .unwrap();
    let out = TestDir::new("unassigned-none-out");
    let output = flow_reads(&input, &out, &[]);
    assert_eq!(
        lines(&out.join("s_unassigned_reads.tsv")),
        ["read_id\tgene\treason"]
    );
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("assigned=5 unassigned=0"), "{stderr}");
    assert!(!stderr.contains("fit no isoform"), "{stderr}");
}

#[test]
fn manifest_runs_report_sample_tagged_read_ids() {
    let input = TestDir::new("unassigned-manifest-input");
    write_reference(&input);
    for sample in ["S1", "S2"] {
        fs::write(
            input.join(format!("{sample}.bed")),
            reads("full", 3, REFERENCE_EXONS) + &reads("deep", 1, DEEP_START),
        )
        .unwrap();
    }
    fs::write(
        input.join("samples.tsv"),
        "sample\treads\nS1\tS1.bed\nS2\tS2.bed\n",
    )
    .unwrap();
    let out = TestDir::new("unassigned-manifest-out");
    let manifest = input.join("samples.tsv");
    flow(&input, &out, &["--manifest", manifest.to_str().unwrap()]);
    assert_eq!(
        lines(&out.join("s_unassigned_reads.tsv")),
        [
            "read_id\tgene\treason",
            "S1::deep0\tG\tstarts_in_intron",
            "S2::deep0\tG\tstarts_in_intron",
        ]
    );
    assert_eq!(
        lines(&out.join("s_isoform_count.csv")),
        ["gene,isoform_id,count", "G,R1,6"]
    );
}

fn run(args: &[&str]) -> Output {
    let output = Command::new(env!("CARGO_BIN_EXE_trackcluster"))
        .args(args)
        .output()
        .unwrap();
    assert_success(&output, &format!("{args:?}"));
    output
}

#[test]
fn standalone_count_commands_say_how_many_reads_fit_no_isoform() {
    let input = TestDir::new("unassigned-standalone-input");
    write_reference(&input);
    let path = |name: &str| input.join(name).to_str().unwrap().to_owned();
    fs::write(
        input.join("reads.bed"),
        reads("full", 2, REFERENCE_EXONS) + &reads("deep", 1, DEEP_START),
    )
    .unwrap();
    fs::write(
        input.join("mapping.tsv"),
        "full0\tR1\nfull1\tR1\ndeep0\tR1\n",
    )
    .unwrap();

    let output = run(&[
        "count",
        "--reads",
        &path("reads.bed"),
        "--reference",
        &path("ref.bed"),
        "--isoform",
        &path("ref.bed"),
        "--read-to-isoform",
        &path("mapping.tsv"),
        "--out",
        &path("count.csv"),
    ]);
    let note = "1 clustered read(s) fit no isoform and were not counted (starts_in_intron=1)";
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains(&format!("count: {note}")), "{stderr}");
    assert_eq!(
        lines(&input.join("count.csv")),
        ["gene,isoform_id,count", "G,R1,2"]
    );

    fs::write(input.join("samples.tsv"), "sample\treads\nS1\treads.bed\n").unwrap();
    fs::write(
        input.join("tagged.tsv"),
        "S1::full0\tR1\nS1::full1\tR1\nS1::deep0\tR1\n",
    )
    .unwrap();
    let output = run(&[
        "count-multi",
        "--manifest",
        &path("samples.tsv"),
        "--reference",
        &path("ref.bed"),
        "--isoform",
        &path("ref.bed"),
        "--read-to-isoform",
        &path("tagged.tsv"),
        "--out",
        &path("multi"),
    ]);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains(&format!("count-multi: {note}")), "{stderr}");
    assert_eq!(
        lines(&input.join("multi.isoform_count.csv")),
        ["gene,isoform_id,count", "G,R1,2"]
    );
}

//! A read lying in the annotated exons of a gene belongs to that gene, however long
//! the gene is.
//!
//! Gene matching used to compare genomic spans only, and asked a read to cover 5% of a
//! transcript span. A 3' fragment in the last exon of a 40 kb gene covers 2%, so it was
//! left unmatched, never counted, and reported by `--find-novel-genes` as a new gene.

mod common;

use std::fs;
use std::path::Path;
use std::process::Command;

use common::{assert_success, TestDir};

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

fn write_inputs(label: &str, reference: &str, reads: &str) -> TestDir {
    let input = TestDir::new(label);
    fs::write(input.join("ref.bed"), reference).unwrap();
    fs::write(input.join("reads.bed"), reads).unwrap();
    input
}

fn run(subcommand: &str, input: &Path, out: &Path, extra: &[&str]) {
    let output = Command::new(env!("CARGO_BIN_EXE_trackcluster"))
        .args([subcommand, "--prefix", "s", "--threads", "1"])
        .args(["--heartbeat-seconds", "0"])
        .arg("--reads")
        .arg(input.join("reads.bed"))
        .arg("--reference")
        .arg(input.join("ref.bed"))
        .arg("--output-root")
        .arg(out)
        .args(extra)
        .output()
        .unwrap();
    assert_success(&output, &format!("{subcommand} {extra:?}"));
}

fn lines(path: &Path) -> Vec<String> {
    fs::read_to_string(path)
        .unwrap_or_else(|error| panic!("read {path:?}: {error}"))
        .lines()
        .filter(|line| !line.trim().is_empty())
        .map(str::to_owned)
        .collect()
}

fn column(path: &Path, index: usize) -> Vec<String> {
    lines(path)
        .iter()
        .map(|line| line.split('\t').nth(index).unwrap().to_owned())
        .collect()
}

/// Gene and count of every count row, without the isoform ID.
fn gene_counts(out: &Path) -> Vec<(String, String)> {
    lines(&out.join("s_isoform_count.csv"))
        .iter()
        .skip(1)
        .map(|line| {
            let fields: Vec<&str> = line.split(',').collect();
            (fields[0].to_owned(), fields[2].to_owned())
        })
        .collect()
}

/// Status of every candidate locus in the novel-gene audit table.
fn locus_statuses(out: &Path) -> Vec<(String, String)> {
    lines(&out.join("s_novel_loci.tsv"))
        .iter()
        .skip(1)
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            (fields[0].to_owned(), fields[7].to_owned())
        })
        .collect()
}

const LONG_GENE: &[(u32, u32)] = &[(1_000, 2_000), (40_000, 41_000)];
/// 798 bp inside the last exon: 2% of the 40 kb gene span.
const LAST_EXON_FRAGMENT: &[(u32, u32)] = &[(40_110, 40_908)];

fn long_gene_with_fragments() -> TestDir {
    write_inputs(
        "long-gene-fragments",
        &bed("R", LONG_GENE, Some("G1")),
        &(reads("full", 8, LONG_GENE) + &reads("frag", 8, LAST_EXON_FRAGMENT)),
    )
}

#[test]
fn short_reads_in_the_last_exon_of_a_long_gene_are_counted() {
    let input = long_gene_with_fragments();
    let out = TestDir::new("long-gene-fragments-out");
    run("flow", &input, &out, &[]);

    assert_eq!(
        lines(&out.join("s_isoform_count.csv")),
        ["gene,isoform_id,count", "G1,R,16"]
    );
    assert_eq!(column(&out.join("G1/G1_nano.bed"), 3).len(), 16);
    assert_eq!(lines(&out.join("s_novel.bed")), Vec::<String>::new());
    assert_eq!(
        column(&out.join("s_read_to_isoform.unique.tsv"), 0).len(),
        16
    );
}

#[test]
fn no_gene_is_called_inside_an_annotated_exon() {
    let input = long_gene_with_fragments();
    let out = TestDir::new("long-gene-novel-out");
    run("flow", &input, &out, &["--find-novel-genes"]);

    assert_eq!(lines(&out.join("s_gene.txt")), ["G1"]);
    assert_eq!(locus_statuses(&out), Vec::<(String, String)>::new());
    assert_eq!(
        lines(&out.join("s_isoform_count.csv")),
        ["gene,isoform_id,count", "G1,R,16"]
    );
}

#[test]
fn the_single_gene_flow_selects_the_same_short_reads() {
    let input = long_gene_with_fragments();
    let out = TestDir::new("long-gene-flow-gene-out");
    run("flow-gene", &input, &out, &["--max-reads-per-gene", "0"]);

    assert_eq!(
        lines(&out.join("s_isoform_count.csv")),
        ["gene,isoform_id,count", "G1,R,16"]
    );
    let selection = fs::read_to_string(out.join("s_selection.json")).unwrap();
    assert!(
        selection
            .contains("\"selection_policy\": \"global_longest_first_span_or_exon_overlap_v2\""),
        "{selection}"
    );
}

#[test]
fn intronic_reads_of_a_long_gene_are_left_for_novel_gene_discovery() {
    // Reads inside the intron share no exonic base with the gene. They stay
    // unmatched, so a nested gene can still be discovered.
    let input = write_inputs(
        "long-gene-intronic",
        &bed("R", LONG_GENE, Some("G1")),
        &(reads("full", 8, LONG_GENE)
            + &reads("frag", 8, LAST_EXON_FRAGMENT)
            + &reads("intronic", 6, &[(20_000, 20_800)])),
    );
    let out = TestDir::new("long-gene-intronic-out");
    run("flow", &input, &out, &[]);
    assert_eq!(
        lines(&out.join("s_isoform_count.csv")),
        ["gene,isoform_id,count", "G1,R,16"]
    );
    assert_eq!(column(&out.join("s_novel.bed"), 3).len(), 6);

    let discovered = TestDir::new("long-gene-intronic-novel-out");
    run("flow", &input, &discovered, &["--find-novel-genes"]);
    assert_eq!(
        gene_counts(&discovered),
        [
            ("G1".to_owned(), "16".to_owned()),
            ("NOVEL_chr1_20000_20800_f".to_owned(), "6".to_owned())
        ]
    );
}

#[test]
fn reads_in_a_supported_extension_of_a_long_gene_are_not_a_new_gene() {
    // Six reads extend the last exon 3 kb past the annotated end, which makes a
    // supported isoform. Six more lie in that extension only: they share no
    // annotated base with the gene, so they are unmatched, but their region is
    // inside an exon of the supported isoform.
    let input = write_inputs(
        "long-gene-extension",
        &bed("R", LONG_GENE, Some("G1")),
        &(reads("extended", 6, &[(1_000, 2_000), (40_000, 44_000)])
            + &reads("tail", 6, &[(42_500, 43_300)])),
    );
    let out = TestDir::new("long-gene-extension-out");
    run("flow", &input, &out, &["--find-novel-genes"]);

    assert_eq!(lines(&out.join("s_gene.txt")), ["G1"]);
    assert_eq!(
        locus_statuses(&out),
        [(
            "NOVEL_chr1_42500_43300_f".to_owned(),
            "supported_isoform_overlap".to_owned()
        )]
    );
    // The six reads are listed as unused rather than counted for a false gene.
    assert_eq!(column(&out.join("s_novel_unused.bed"), 3).len(), 6);
    assert_eq!(
        gene_counts(&out),
        [
            ("G1".to_owned(), "0".to_owned()),
            ("G1".to_owned(), "6".to_owned())
        ]
    );
}

#[test]
fn an_unsupported_extension_does_not_hide_a_locus() {
    // With four extending reads the isoform is below the support threshold, so the
    // downstream locus is still reported.
    let input = write_inputs(
        "long-gene-weak-extension",
        &bed("R", LONG_GENE, Some("G1")),
        &(reads("extended", 4, &[(1_000, 2_000), (40_000, 44_000)])
            + &reads("tail", 6, &[(42_500, 43_300)])),
    );
    let out = TestDir::new("long-gene-weak-extension-out");
    run("flow", &input, &out, &["--find-novel-genes"]);
    assert_eq!(
        lines(&out.join("s_gene.txt")),
        ["G1", "NOVEL_chr1_42500_43300_f"]
    );
}

fn host_with_gene_nested_in_its_last_exon() -> TestDir {
    // `frag` reads lie in the host's last exon and overlap 400 bp of the nested gene.
    // By span they cover 4% of the host and 40% of the nested gene.
    write_inputs(
        "nested-in-exon",
        &(bed("H1", &[(1_000, 2_000), (40_000, 45_000)], Some("HOST"))
            + &bed("N1", &[(42_000, 43_000)], Some("NESTED"))),
        &(reads("host", 6, &[(1_000, 2_000), (40_000, 45_000)])
            + &reads("nested", 5, &[(42_000, 43_000)])
            + &reads("frag", 4, &[(40_500, 42_400)])),
    )
}

#[test]
fn a_host_fragment_is_not_given_to_a_gene_nested_in_the_host_exon() {
    let input = host_with_gene_nested_in_its_last_exon();
    let out = TestDir::new("nested-in-exon-out");
    run("flow", &input, &out, &[]);

    // The fragments used to reach only the nested gene, as a novel isoform of it.
    assert_eq!(
        lines(&out.join("s_isoform_count.csv")),
        ["gene,isoform_id,count", "HOST,H1,10", "NESTED,N1,5"]
    );
    assert_eq!(column(&out.join("s_isoform.bed"), 3), ["H1", "N1"]);
    // Lying in the host exon does not make the nested transcript a fusion.
    assert_eq!(
        lines(&out.join("s_fusion.txt"))
            .iter()
            .filter(|line| !line.starts_with('#') && !line.starts_with("isoform_id"))
            .count(),
        0
    );
}

#[test]
fn addgene_labels_a_read_lying_in_an_exon() {
    let input = host_with_gene_nested_in_its_last_exon();
    let annotated = input.join("annotated.bed");
    let output = Command::new(env!("CARGO_BIN_EXE_trackcluster"))
        .arg("addgene")
        .arg("--reads")
        .arg(input.join("reads.bed"))
        .arg("--reference")
        .arg(input.join("ref.bed"))
        .arg("--out")
        .arg(&annotated)
        .output()
        .unwrap();
    assert_success(&output, "addgene");

    let gene_of = |read: &str| {
        lines(&annotated)
            .iter()
            .map(|line| line.split('\t').map(str::to_owned).collect::<Vec<_>>())
            .find(|fields| fields[3] == read)
            .map(|fields| fields[17].clone())
            .unwrap()
    };
    assert_eq!(gene_of("frag0"), "HOST||NESTED");
    assert_eq!(gene_of("nested0"), "HOST||NESTED");
    assert_eq!(gene_of("host0"), "HOST||NESTED");
}

#[test]
fn the_span_fractions_still_decide_reads_outside_annotated_exons() {
    // `outside` reads start in the last 100 bp of the gene and run 700 bp past it.
    // An eighth of each read is annotated, so only the span fractions can match it.
    let input = write_inputs(
        "long-gene-overhang",
        &bed("R", LONG_GENE, Some("G1")),
        &(reads("full", 8, LONG_GENE) + &reads("outside", 6, &[(40_900, 41_700)])),
    );
    let strict = TestDir::new("long-gene-overhang-default");
    run("flow", &input, &strict, &[]);
    assert_eq!(column(&strict.join("G1/G1_nano.bed"), 3).len(), 8);
    assert_eq!(column(&strict.join("s_novel.bed"), 3).len(), 6);

    let lenient = TestDir::new("long-gene-overhang-zero");
    run("flow", &input, &lenient, &["--prepare-fraction-ref", "0"]);
    assert_eq!(column(&lenient.join("G1/G1_nano.bed"), 3).len(), 14);
    assert_eq!(lines(&lenient.join("s_novel.bed")), Vec::<String>::new());
}

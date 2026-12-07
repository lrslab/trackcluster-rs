//! A read whose span overlaps several same-strand genes belongs to one of them.
//!
//! Preparation used to copy such a read into every overlapping gene folder. Each gene
//! then clustered and counted it on its own, which halved the count of the true
//! isoform and reported the read's structure as a novel isoform of the neighbour.

mod common;

use std::collections::BTreeSet;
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

fn run_flow(input: &Path, out: &Path, extra: &[&str]) {
    let output = Command::new(env!("CARGO_BIN_EXE_trackcluster"))
        .args(["flow", "--prefix", "s", "--threads", "1"])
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
    assert_success(&output, &format!("flow {extra:?}"));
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

/// Every molecule is in one gene folder, has one row in the unique mapping, and is
/// absent from the unused reads.
fn assert_each_molecule_counted_once(out: &Path, genes: &[&str], molecules: usize) {
    let mut prepared = Vec::new();
    for gene in genes {
        prepared.extend(column(&out.join(gene).join(format!("{gene}_nano.bed")), 3));
    }
    assert_eq!(prepared.len(), molecules, "prepared reads: {prepared:?}");
    assert_eq!(
        prepared.iter().collect::<BTreeSet<_>>().len(),
        molecules,
        "a read was prepared into two gene folders"
    );

    let assigned = column(&out.join("s_read_to_isoform.unique.tsv"), 0);
    assert_eq!(assigned.len(), molecules, "unique mapping rows");
    assert_eq!(assigned.iter().collect::<BTreeSet<_>>().len(), molecules);
    assert_eq!(lines(&out.join("s_unused.bed")), Vec::<String>::new());
}

fn overlapping_genes() -> TestDir {
    // GA ends inside the first exon of GB, so every read of either gene spans both.
    write_inputs(
        "gene-choice-overlap",
        &(bed("A1", &[(100, 200), (300, 400), (500, 600)], Some("GA"))
            + &bed("B1", &[(450, 700), (800, 900)], Some("GB"))),
        &(reads("a", 10, &[(100, 200), (300, 400), (500, 600)])
            + &reads("b", 4, &[(450, 700), (800, 900)])),
    )
}

#[test]
fn overlapping_genes_each_keep_their_own_reads() {
    let input = overlapping_genes();
    for mode in ["unique", "fractional"] {
        let out = TestDir::new("gene-choice-overlap-out");
        run_flow(&input, &out, &["--assignment-mode", mode]);
        assert_eq!(
            lines(&out.join("s_isoform_count.csv")),
            ["gene,isoform_id,count", "GA,A1,10", "GB,B1,4"],
            "assignment mode {mode}"
        );
        // No copy of a neighbour's structure is reported as a novel isoform.
        assert_eq!(column(&out.join("s_isoform.bed"), 3), ["A1", "B1"]);
    }

    let out = TestDir::new("gene-choice-overlap-unique");
    run_flow(&input, &out, &[]);
    assert_each_molecule_counted_once(&out, &["GA", "GB"], 14);
}

#[test]
fn spliced_host_reads_are_not_shared_with_a_gene_nested_in_the_intron() {
    let input = write_inputs(
        "gene-choice-nested",
        &(bed("H1", &[(100, 200), (1000, 1100)], Some("HOST"))
            + &bed("N1", &[(500, 600)], Some("NESTED"))),
        &(reads("host", 10, &[(100, 200), (1000, 1100)]) + &reads("nested", 6, &[(510, 590)])),
    );
    let out = TestDir::new("gene-choice-nested-out");
    run_flow(&input, &out, &[]);
    assert_eq!(
        lines(&out.join("s_isoform_count.csv")),
        ["gene,isoform_id,count", "HOST,H1,10", "NESTED,N1,6"]
    );
    assert_eq!(column(&out.join("s_isoform.bed"), 3), ["H1", "N1"]);
    assert_each_molecule_counted_once(&out, &["HOST", "NESTED"], 16);
}

#[test]
fn per_gene_cap_applies_when_reads_span_several_genes() {
    // The cap used to abort after clustering because the same molecule sat in two
    // independently sampled genes.
    let input = overlapping_genes();
    let out = TestDir::new("gene-choice-cap-out");
    run_flow(&input, &out, &["--max-reads-per-gene", "5"]);
    // GA keeps 5 of 10 identical reads and is scaled back by 2; GB is under the cap.
    assert_eq!(
        lines(&out.join("s_isoform_count.csv")),
        ["gene,isoform_id,count", "GA,A1,10", "GB,B1,4"]
    );
    assert_eq!(
        column(&out.join("s_read_to_isoform.unique.tsv"), 0).len(),
        9
    );
}

#[test]
fn a_fragment_in_a_shared_exon_goes_to_the_gene_it_overlaps_most() {
    // `fragment` lies in the last exon of GA and only half of it reaches GB.
    let input = write_inputs(
        "gene-choice-fragment",
        &(bed("A1", &[(100, 200), (300, 400)], Some("GA"))
            + &bed("B1", &[(350, 450), (550, 650)], Some("GB"))),
        &(bed("a_full", &[(100, 200), (300, 400)], None)
            + &bed("b_full", &[(350, 450), (550, 650)], None)
            + &bed("fragment", &[(310, 400)], None)),
    );
    let out = TestDir::new("gene-choice-fragment-out");
    run_flow(&input, &out, &[]);
    assert_eq!(
        lines(&out.join("s_read_to_isoform.unique.tsv")),
        ["a_full\tA1", "fragment\tA1", "b_full\tB1"]
    );
    assert_eq!(
        lines(&out.join("s_isoform_count.csv")),
        ["gene,isoform_id,count", "GA,A1,2", "GB,B1,1"]
    );
    assert_each_molecule_counted_once(&out, &["GA", "GB"], 3);
}

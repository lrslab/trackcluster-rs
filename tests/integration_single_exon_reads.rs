//! Reads without introns in junction-mode clustering.
//!
//! The rule follows trackclusterTU: a read is a fragment of a longer track when it
//! stops anywhere inside it and runs past its 3' end by no more than a small
//! tolerance. It is stated in transcript orientation, and a read joins an isoform only
//! as that isoform's own fragment, so neither strand nor input order changes the result.

mod common;

use std::fs;
use std::path::Path;
use std::process::Command;

use common::{assert_success, TestDir};

fn bed(chrom: &str, strand: &str, name: &str, exons: &[(u32, u32)], gene: Option<&str>) -> String {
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
        "{chrom}\t{start}\t{end}\t{name}\t0\t{strand}\t0\t0\t0\t{}\t{sizes}\t{starts}\tnone\tnone\tnone\t{frames}\t{kind}\t{}\tnone\tnone\n",
        exons.len(),
        gene.unwrap_or("none")
    )
}

fn lines(path: &Path) -> Vec<String> {
    fs::read_to_string(path)
        .unwrap_or_else(|error| panic!("read {path:?}: {error}"))
        .lines()
        .filter(|line| !line.trim().is_empty())
        .map(str::to_owned)
        .collect()
}

/// Span and read count of every read-derived isoform on `chrom`.
fn novel_isoforms(out: &Path, chrom: &str) -> Vec<(u32, u32, usize)> {
    let mapping = lines(&out.with_extension("read_to_isoform.tsv"));
    lines(out)
        .iter()
        .map(|line| line.split('\t').map(str::to_owned).collect::<Vec<_>>())
        .filter(|fields| fields[0] == chrom && fields[16] != "isoform_anno")
        .map(|fields| {
            let members = mapping
                .iter()
                .filter(|row| row.split('\t').nth(1) == Some(fields[3].as_str()))
                .count();
            (
                fields[1].parse().unwrap(),
                fields[2].parse().unwrap(),
                members,
            )
        })
        .collect()
}

#[test]
fn truncated_reads_collapse_into_one_isoform_on_both_strands() {
    // Unspliced reads that share a 3' end and differ at the 5' end by 10 bp steps. The
    // minus-strand locus is the mirror image of the plus-strand one.
    let input = TestDir::new("single-exon-strands");
    let mut reference = bed("chr1", "+", "refP", &[(900, 950), (1900, 2100)], Some("P"));
    reference += &bed("chr2", "-", "refM", &[(900, 1100), (2050, 2100)], Some("M"));
    let mut reads = String::new();
    for step in 0..=50 {
        reads += &bed(
            "chr1",
            "+",
            &format!("p{step:02}"),
            &[(1000 + step * 10, 2000)],
            None,
        );
        reads += &bed(
            "chr2",
            "-",
            &format!("m{step:02}"),
            &[(1000, 2000 - step * 10)],
            None,
        );
    }
    fs::write(input.join("ref.bed"), reference).unwrap();
    fs::write(input.join("reads.bed"), reads).unwrap();

    let out = input.join("iso.bed");
    let output = Command::new(env!("CARGO_BIN_EXE_trackcluster"))
        .args(["clusterj", "--reads"])
        .arg(input.join("reads.bed"))
        .arg("--reference")
        .arg(input.join("ref.bed"))
        .arg("--out")
        .arg(&out)
        .output()
        .unwrap();
    assert_success(&output, "clusterj");

    // The plus strand used to keep the shortest read, 1500-2000. All 51 reads now
    // join the longest one; the ends are voted by the six reads within 5% of its
    // span (5' ends 1000-1050 on the plus strand), whose median 5' end is the third
    // from the outside.
    assert_eq!(novel_isoforms(&out, "chr1"), [(1020, 2000, 51)]);
    assert_eq!(novel_isoforms(&out, "chr2"), [(1000, 1980, 51)]);
}

#[test]
fn a_read_with_the_same_three_prime_end_is_merged_and_a_different_end_is_kept() {
    let input = TestDir::new("single-exon-ends");
    fs::write(
        input.join("ref.bed"),
        bed("chr1", "+", "ref", &[(900, 950), (1900, 2100)], Some("G")),
    )
    .unwrap();
    fs::write(
        input.join("reads.bed"),
        bed("chr1", "+", "long", &[(1000, 2000)], None)
            // Identical 3' end: this pair used to stay two isoforms.
            + &bed("chr1", "+", "same_end", &[(1100, 2000)], None)
            // 6 bp past the 3' end: the same end within the tolerance.
            + &bed("chr1", "+", "just_past", &[(1200, 2006)], None)
            // 40 bp past it: still the same end, as for the spliced reads of an isoform.
            + &bed("chr1", "+", "within_reach", &[(1250, 2040)], None)
            // 60 bp past it: a different 3' end.
            + &bed("chr1", "+", "longer_end", &[(1300, 2060)], None),
    )
    .unwrap();

    let out = input.join("iso.bed");
    let output = Command::new(env!("CARGO_BIN_EXE_trackcluster"))
        .args(["clusterj", "--reads"])
        .arg(input.join("reads.bed"))
        .arg("--reference")
        .arg(input.join("ref.bed"))
        .arg("--out")
        .arg(&out)
        .output()
        .unwrap();
    assert_success(&output, "clusterj");
    assert_eq!(
        novel_isoforms(&out, "chr1"),
        [(1000, 2000, 4), (1300, 2060, 1)]
    );
}

#[test]
fn fragments_ending_just_past_an_annotated_end_belong_to_the_spliced_isoform() {
    // Read ends scatter around a poly(A) site, so half of the last-exon fragments of
    // a well-annotated gene end a few bases past the annotated end. Each used to
    // become a single-exon isoform of its own.
    let input = TestDir::new("single-exon-flow");
    fs::write(
        input.join("ref.bed"),
        bed("chr1", "+", "R", &[(100, 200), (300, 1100)], Some("G")),
    )
    .unwrap();
    let mut reads = String::new();
    for index in 0..6 {
        reads += &bed(
            "chr1",
            "+",
            &format!("spliced{index}"),
            &[(150 + 5 * index, 200), (300, 1100)],
            None,
        );
    }
    for index in 0..5 {
        reads += &bed(
            "chr1",
            "+",
            &format!("tail{index}"),
            &[(500 + 20 * index, 1101 + index)],
            None,
        );
    }
    fs::write(input.join("reads.bed"), reads).unwrap();

    let out = TestDir::new("single-exon-flow-out");
    let output = Command::new(env!("CARGO_BIN_EXE_trackcluster"))
        .args(["flow", "--prefix", "s", "--threads", "1"])
        .args(["--heartbeat-seconds", "0"])
        .arg("--reads")
        .arg(input.join("reads.bed"))
        .arg("--reference")
        .arg(input.join("ref.bed"))
        .arg("--output-root")
        .arg(&*out)
        .output()
        .unwrap();
    assert_success(&output, "flow");

    assert_eq!(
        lines(&out.join("s_isoform_count.csv")),
        ["gene,isoform_id,count", "G,R,11"]
    );
    assert_eq!(lines(&out.join("s_isoform.bed")).len(), 1);
    assert_eq!(lines(&out.join("s_unused.bed")), Vec::<String>::new());
}

#[test]
fn one_read_that_starts_before_an_annotated_isoform_does_not_take_its_reads() {
    // An annotated isoform without introns and thirty reads of it, which start 10 to
    // 14 bases inside it. One more read starts 30 bases before the annotated start,
    // further than a fragment may, so it stands alone. The thirty reads lie in it too,
    // and their vote used to put its ends on theirs: a second isoform inside the
    // annotated one, which was then counted with all 31 reads and the annotated
    // isoform with none. The chr2 locus is the mirror image of the chr1 locus about
    // 4000.
    let input = TestDir::new("single-exon-outlier");
    let mirrored = |(start, end): (u32, u32)| (4000 - end, 4000 - start);
    let mut reference = bed("chr1", "+", "refP", &[(1000, 2000)], Some("P"));
    reference += &bed("chr2", "-", "refM", &[mirrored((1000, 2000))], Some("M"));
    let mut reads = String::new();
    let mut spans: Vec<(String, (u32, u32))> = (0..30u32)
        .map(|index| {
            (
                format!("r{index:02}"),
                (1010 + index % 3 * 2, 2000 - index % 4),
            )
        })
        .collect();
    spans.push(("early".to_owned(), (970, 2000)));
    for (name, span) in &spans {
        reads += &bed("chr1", "+", &format!("p_{name}"), &[*span], None);
        reads += &bed("chr2", "-", &format!("m_{name}"), &[mirrored(*span)], None);
    }
    fs::write(input.join("ref.bed"), reference).unwrap();
    fs::write(input.join("reads.bed"), reads).unwrap();

    let out = TestDir::new("single-exon-outlier-out");
    let output = Command::new(env!("CARGO_BIN_EXE_trackcluster"))
        .args(["flow", "--prefix", "s", "--threads", "1"])
        .args(["--heartbeat-seconds", "0"])
        .arg("--reads")
        .arg(input.join("reads.bed"))
        .arg("--reference")
        .arg(input.join("ref.bed"))
        .arg("--output-root")
        .arg(&*out)
        .output()
        .unwrap();
    assert_success(&output, "flow");

    let counts = lines(&out.join("s_isoform_count.csv"));
    for (gene, annotated) in [("P", "refP"), ("M", "refM")] {
        let rows: Vec<&String> = counts
            .iter()
            .filter(|row| row.starts_with(&format!("{gene},")))
            .collect();
        assert!(
            rows.contains(&&format!("{gene},{annotated},30")),
            "{gene}: {rows:?}"
        );
        // The early read is an isoform of its own, and the only read counted there.
        assert_eq!(rows.len(), 2, "{gene}: {rows:?}");
        assert!(
            rows.iter().any(|row| row.ends_with(",1")),
            "{gene}: {rows:?}"
        );
    }
    // It keeps the span of its one read on either strand.
    let mut spans_of_novel: Vec<(String, u32, u32)> = lines(&out.join("s_isoform.bed"))
        .iter()
        .map(|line| line.split('\t').map(str::to_owned).collect::<Vec<_>>())
        .filter(|fields| fields[16] != "isoform_anno")
        .map(|fields| {
            (
                fields[0].clone(),
                fields[1].parse().unwrap(),
                fields[2].parse().unwrap(),
            )
        })
        .collect();
    spans_of_novel.sort();
    assert_eq!(
        spans_of_novel,
        [
            ("chr1".to_owned(), 970, 2000),
            ("chr2".to_owned(), 2000, 3030)
        ]
    );
}

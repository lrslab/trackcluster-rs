//! Blocks that abut are one exon in junction-mode clustering and in `desc`.
//!
//! A BED record can give one exon as two blocks with no gap between them: a converter
//! that starts a block at every insertion in the read writes reads that way, and an
//! annotation can write an exon that way too. Nothing is spliced out where such blocks
//! meet. Unique counting and overlap-mode clustering already read them as one exon.
//!
//! Junction-mode clustering took the meeting point for a splice junction with an empty
//! intron. Reads written that way made an isoform of their own, which in a spliced gene
//! was counted with the reads that lie in the same exon in place of the annotated
//! isoform. An annotated isoform written that way shared its junctions with no read, so
//! it was counted with nothing and a copy made from its reads was counted instead; and
//! its meeting point stood as a supported splice site, to which nearby rare sites of
//! reads were corrected.
//!
//! Every read and reference isoform is now clustered with such blocks joined. A
//! reference isoform is still written out with the blocks the annotation gives it.
//!
//! `desc` took the meeting point for a splice boundary too. An annotated isoform
//! written that way was `new_junction` against itself in `_class4.txt`, an isoform with
//! an exon across the meeting point retained an intron of no length, and `_desc.txt`
//! numbered blocks, not exons. It now compares isoforms and references with such blocks
//! joined.

mod common;

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;
use std::process::Command;

use common::{assert_success, TestDir};

/// How an exon that the tests cut in two is written.
#[derive(Clone, Copy)]
enum Writing {
    OneBlock,
    Abutting,
}

/// The blocks of one exon: the whole exon, or two blocks that meet at `cut`.
fn exon(start: u32, end: u32, cut: u32, writing: Writing) -> Vec<(u32, u32)> {
    match writing {
        Writing::OneBlock => vec![(start, end)],
        Writing::Abutting => vec![(start, cut), (cut, end)],
    }
}

/// Every exon as one block, or as two blocks that meet in its middle.
fn each_exon(exons: &[(u32, u32)], writing: Writing) -> Vec<(u32, u32)> {
    exons
        .iter()
        .flat_map(|&(start, end)| exon(start, end, start + (end - start) / 2, writing))
        .collect()
}

/// A bigGenePred row on chr1.
fn bed_row(name: &str, strand: char, blocks: &[(u32, u32)], kind: &str, gene: &str) -> String {
    let start = blocks[0].0;
    let end = blocks[blocks.len() - 1].1;
    let sizes: String = blocks.iter().map(|(s, e)| format!("{},", e - s)).collect();
    let starts: String = blocks
        .iter()
        .map(|(s, _)| format!("{},", s - start))
        .collect();
    format!(
        "chr1\t{start}\t{end}\t{name}\t0\t{strand}\t0\t0\t0\t{}\t{sizes}\t{starts}\tnone\tnone\tnone\t{}\t{kind}\t{gene}\tnone\tnone\n",
        blocks.len(),
        "-1,".repeat(blocks.len()),
    )
}

/// An annotated isoform of `gene`, or a read.
fn row(name: &str, strand: char, blocks: &[(u32, u32)], gene: Option<&str>) -> String {
    match gene {
        Some(gene) => bed_row(name, strand, blocks, "isoform_anno", gene),
        None => bed_row(name, strand, blocks, "nanopore_read", "none"),
    }
}

/// Run `flow` on the two inputs and return the directory of its outputs.
fn flow(label: &str, reads: &str, reference: &str) -> TestDir {
    let work = TestDir::new(label);
    fs::write(work.join("reads.bed"), reads).unwrap();
    fs::write(work.join("ref.bed"), reference).unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_trackcluster"))
        .args(["flow", "--prefix", "s", "--threads", "1"])
        .args(["--heartbeat-seconds", "0"])
        .arg("--reads")
        .arg(work.join("reads.bed"))
        .arg("--reference")
        .arg(work.join("ref.bed"))
        .arg("--output-root")
        .arg(work.join("out"))
        .output()
        .unwrap();
    assert_success(&output, label);
    work
}

/// Run `desc` on the two inputs and return the directory of its outputs.
fn desc(label: &str, isoforms: &str, reference: &str) -> TestDir {
    let work = TestDir::new(label);
    fs::write(work.join("isoform.bed"), isoforms).unwrap();
    fs::write(work.join("ref.bed"), reference).unwrap();
    fs::create_dir(work.join("out")).unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_trackcluster"))
        .args(["desc", "--isoform"])
        .arg(work.join("isoform.bed"))
        .arg("--reference")
        .arg(work.join("ref.bed"))
        .arg("--out")
        .arg(work.join("out").join("s"))
        .output()
        .unwrap();
    assert_success(&output, label);
    work
}

fn text(work: &Path, file: &str) -> String {
    let path = work.join("out").join(file);
    fs::read_to_string(&path).unwrap_or_else(|error| panic!("read {path:?}: {error}"))
}

/// The count of every isoform in the catalog.
fn counts(work: &Path) -> BTreeMap<String, String> {
    text(work, "s_isoform_count.csv")
        .lines()
        .skip(1)
        .map(|line| {
            let fields: Vec<&str> = line.split(',').collect();
            (fields[1].to_owned(), fields[2].to_owned())
        })
        .collect()
}

/// The blocks of every isoform in the catalog, as genomic intervals.
fn catalog(work: &Path) -> BTreeMap<String, Vec<(u32, u32)>> {
    text(work, "s_isoform.bed")
        .lines()
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            let numbers = |field: &str| -> Vec<u32> {
                field
                    .trim_end_matches(',')
                    .split(',')
                    .map(|value| value.parse().unwrap())
                    .collect()
            };
            let start: u32 = fields[1].parse().unwrap();
            let blocks = numbers(fields[11])
                .iter()
                .zip(numbers(fields[10]))
                .map(|(offset, size)| (start + offset, start + offset + size))
                .collect();
            (fields[3].to_owned(), blocks)
        })
        .collect()
}

/// The class of every isoform in `_class4.txt` or `_class12.txt`.
fn classes(work: &Path, file: &str) -> BTreeMap<String, String> {
    text(work, file)
        .lines()
        .skip(2)
        .map(|line| {
            let (isoform_id, class) = line.split_once('\t').unwrap();
            (isoform_id.to_owned(), class.to_owned())
        })
        .collect()
}

/// The four files `desc` writes.
const DESCRIPTION_FILES: [&str; 4] = [
    "s_desc.txt",
    "s_class4.txt",
    "s_class12.txt",
    "s_fusion.txt",
];

fn names(work: &Path, file: &str) -> Vec<String> {
    let mut names: Vec<String> = text(work, file)
        .lines()
        .map(|line| line.split('\t').nth(3).unwrap().to_owned())
        .collect();
    names.sort();
    names
}

fn count_of<'a>(counts: &'a BTreeMap<String, String>, isoform: &str) -> &'a str {
    counts
        .get(isoform)
        .unwrap_or_else(|| panic!("{isoform} is not in the catalog: {counts:?}"))
}

/// Five genes: one without introns and one with two on each strand, and a fifth whose
/// reads also skip an exon.
fn five_gene_reference() -> String {
    row("T1", '+', &[(1_000, 3_000)], Some("GA"))
        + &row(
            "T2",
            '+',
            &[(10_000, 10_500), (11_000, 11_500), (12_000, 13_000)],
            Some("GB"),
        )
        + &row("T3", '-', &[(21_000, 23_000)], Some("GC"))
        + &row(
            "T4",
            '-',
            &[(30_000, 31_000), (31_500, 32_000), (32_500, 33_000)],
            Some("GD"),
        )
        + &row(
            "T5",
            '+',
            &[(40_000, 40_500), (41_000, 41_500), (42_000, 43_000)],
            Some("GE"),
        )
}

/// Reads of the five genes. `writing` says how the reads named `*_cut*` are written;
/// every other read is the same in both writings.
fn reads_of_five_genes(writing: Writing) -> String {
    let mut rows = String::new();
    // GA and GC: reads without introns. A third of them are cut in the middle.
    for i in 0..12u32 {
        let (five, three) = (i % 3, i % 2);
        rows += &row(
            &format!("ga{i}"),
            '+',
            &[(1_000 + five, 3_000 - three)],
            None,
        );
        rows += &row(
            &format!("gc{i}"),
            '-',
            &[(21_000 + three, 23_000 - five)],
            None,
        );
    }
    for i in 0..6u32 {
        let (five, three) = (i % 3, i % 2);
        rows += &row(
            &format!("ga_cut{i}"),
            '+',
            &exon(1_000 + five, 3_000 - three, 2_000, writing),
            None,
        );
        rows += &row(
            &format!("gc_cut{i}"),
            '-',
            &exon(21_000 + three, 23_000 - five, 22_000, writing),
            None,
        );
    }
    // GB, GD and GE: full-length reads.
    for i in 0..12u32 {
        rows += &row(
            &format!("gb{i}"),
            '+',
            &[
                (10_000 + i % 3, 10_500),
                (11_000, 11_500),
                (12_000, 13_000 - i % 2),
            ],
            None,
        );
        rows += &row(
            &format!("gd{i}"),
            '-',
            &[
                (30_000 + i % 2, 31_000),
                (31_500, 32_000),
                (32_500, 33_000 - i % 3),
            ],
            None,
        );
        rows += &row(
            &format!("ge{i}"),
            '+',
            &[
                (40_000 + i % 3, 40_500),
                (41_000, 41_500),
                (42_000, 43_000 - i % 2),
            ],
            None,
        );
    }
    // GB and GD: reads that lie in the last exon. Half of them are cut in the middle.
    for i in 0..6u32 {
        rows += &row(&format!("gb_last{i}"), '+', &[(12_100 + i, 13_000)], None);
        rows += &row(
            &format!("gb_last_cut{i}"),
            '+',
            &exon(12_100 + i, 13_000, 12_500, writing),
            None,
        );
        rows += &row(&format!("gd_last{i}"), '-', &[(30_000, 30_900 - i)], None);
        rows += &row(
            &format!("gd_last_cut{i}"),
            '-',
            &exon(30_000, 30_900 - i, 30_400, writing),
            None,
        );
    }
    // GB: a full-length read whose first exon is cut.
    let mut blocks = exon(10_000, 10_500, 10_250, writing);
    blocks.extend([(11_000, 11_500), (12_000, 13_000)]);
    rows += &row("gb_first_cut", '+', &blocks, None);
    // GE: eight reads that skip the middle exon, with the last exon cut. They are enough
    // for an isoform made from reads.
    for i in 0..8u32 {
        let mut blocks = vec![(40_000 + i % 3, 40_500)];
        blocks.extend(exon(42_000, 43_000 - i % 2, 42_600, writing));
        rows += &row(&format!("ge_skip_cut{i}"), '+', &blocks, None);
    }
    rows
}

#[test]
fn reads_written_as_abutting_blocks_cluster_like_the_same_reads_in_one_block() {
    let reference = five_gene_reference();
    let one_block = flow(
        "abutting-reads-one-block",
        &reads_of_five_genes(Writing::OneBlock),
        &reference,
    );
    let abutting = flow(
        "abutting-reads-abutting",
        &reads_of_five_genes(Writing::Abutting),
        &reference,
    );

    // The catalog, the reads clustered with each isoform, the isoform chosen for each
    // read, the counts and the reads set aside do not depend on how the reads are
    // written.
    for file in [
        "s_isoform.bed",
        "s_read_to_isoform.tsv",
        "s_read_to_isoform.unique.tsv",
        "s_isoform_count.csv",
        "s_unused.bed",
    ] {
        assert_eq!(
            text(&abutting, file),
            text(&one_block, file),
            "{file} differs when reads are written as abutting blocks"
        );
    }

    // The catalog is the five annotated isoforms and one made from the reads of GE that
    // skip its middle exon. No isoform has blocks that abut. Before the change the cut
    // reads of every gene made an isoform with two blocks that abut, and the isoform
    // that skips an exon was written with three blocks.
    let catalog = catalog(&abutting);
    assert_eq!(catalog.len(), 6, "{catalog:?}");
    for (isoform, blocks) in &catalog {
        assert!(
            blocks.windows(2).all(|pair| pair[0].1 < pair[1].0),
            "{isoform} is written with blocks that abut: {blocks:?}"
        );
    }
    let skipping = catalog
        .iter()
        .find(|(_, blocks)| matches!(blocks[..], [(_, 40_500), (42_000, _)]))
        .map(|(isoform, _)| isoform.as_str())
        .unwrap_or_else(|| panic!("no isoform skips the middle exon of GE: {catalog:?}"));

    // Every read is counted with the isoform it was drawn from. Before the change the
    // isoforms made from the cut reads of GB and GD were counted with the 12 reads that
    // lie in the last exon, cut or not, which left 12 for T2 and for T4; those of GA and
    // GC stood in the catalog with a count of 0; and the read whose first exon is cut
    // was set aside.
    let counts = counts(&abutting);
    assert_eq!(count_of(&counts, "T1"), "18");
    assert_eq!(count_of(&counts, "T2"), "25");
    assert_eq!(count_of(&counts, "T3"), "18");
    assert_eq!(count_of(&counts, "T4"), "24");
    assert_eq!(count_of(&counts, "T5"), "12");
    assert_eq!(count_of(&counts, skipping), "8");
    assert_eq!(text(&abutting, "s_unused.bed"), "");
}

/// Five annotated isoforms. `writing` says how one exon of each of the first four is
/// written: the last exon of T2 and of T4 (on the minus strand), the only exon of T5,
/// and the middle exon of T6. T7 skips that exon.
fn cut_reference(writing: Writing) -> String {
    let mut t2 = vec![(10_000, 10_500), (11_000, 11_500)];
    t2.extend(exon(12_000, 13_000, 12_400, writing));
    let mut t4 = exon(30_000, 31_000, 30_600, writing);
    t4.extend([(31_500, 32_000), (32_500, 33_000)]);
    let mut t6 = vec![(50_000, 50_500)];
    t6.extend(exon(51_000, 51_600, 51_300, writing));
    t6.push((52_000, 53_000));
    row("T2", '+', &t2, Some("GB"))
        + &row("T4", '-', &t4, Some("GD"))
        + &row(
            "T5",
            '+',
            &exon(40_000, 42_000, 41_000, writing),
            Some("GE"),
        )
        + &row("T6", '+', &t6, Some("GF"))
        + &row("T7", '+', &[(50_000, 50_500), (52_000, 53_000)], Some("GF"))
}

fn reads_of_the_cut_reference() -> String {
    let mut rows = String::new();
    for i in 0..12u32 {
        rows += &row(
            &format!("gb{i}"),
            '+',
            &[
                (10_000 + i % 3, 10_500),
                (11_000, 11_500),
                (12_000, 13_000 - i % 2),
            ],
            None,
        );
        rows += &row(
            &format!("gd{i}"),
            '-',
            &[
                (30_000 + i % 2, 31_000),
                (31_500, 32_000),
                (32_500, 33_000 - i % 3),
            ],
            None,
        );
        rows += &row(
            &format!("ge{i}"),
            '+',
            &[(40_000 + i % 3, 42_000 - i % 2)],
            None,
        );
        rows += &row(
            &format!("gf_with{i}"),
            '+',
            &[
                (50_000 + i % 3, 50_500),
                (51_000, 51_600),
                (52_000, 53_000 - i % 2),
            ],
            None,
        );
    }
    for i in 0..6u32 {
        rows += &row(&format!("gb_last{i}"), '+', &[(12_100 + i, 13_000)], None);
        rows += &row(&format!("gd_last{i}"), '-', &[(30_000, 30_900 - i)], None);
    }
    for i in 0..8u32 {
        rows += &row(
            &format!("gf_skip{i}"),
            '+',
            &[(50_000 + i % 3, 50_500), (52_000, 53_000 - i % 2)],
            None,
        );
    }
    // Two reads whose middle exon ends 6 bases before the point where the two blocks of
    // T6's middle exon meet. No other read has that splice site and no supported site
    // lies within the correction offset, so they are set aside as rare.
    for i in 0..2u32 {
        rows += &row(
            &format!("gf_near{i}"),
            '+',
            &[(50_000, 50_500), (51_000, 51_294), (52_000, 53_000)],
            None,
        );
    }
    rows
}

#[test]
fn a_reference_written_with_abutting_blocks_takes_its_reads_and_keeps_its_blocks() {
    let reads = reads_of_the_cut_reference();
    let one_block = flow(
        "abutting-reference-one-block",
        &reads,
        &cut_reference(Writing::OneBlock),
    );
    let annotated = cut_reference(Writing::Abutting);
    let abutting = flow("abutting-reference-abutting", &reads, &annotated);

    // The reads clustered with each isoform, the isoform chosen for each read, the
    // counts and the reads set aside do not depend on how the annotation is written.
    for file in [
        "s_read_to_isoform.tsv",
        "s_read_to_isoform.unique.tsv",
        "s_isoform_count.csv",
        "s_unused.bed",
    ] {
        assert_eq!(
            text(&abutting, file),
            text(&one_block, file),
            "{file} differs when the annotation is written with abutting blocks"
        );
    }

    // Before the change every isoform written with abutting blocks was counted with no
    // read, and a copy of it made from its reads was counted instead.
    let counts = counts(&abutting);
    let expected = [
        ("T2", "18"),
        ("T4", "18"),
        ("T5", "12"),
        ("T6", "12"),
        ("T7", "8"),
    ];
    assert_eq!(counts.len(), expected.len(), "{counts:?}");
    for (isoform, count) in expected {
        assert_eq!(count_of(&counts, isoform), count, "{isoform}");
    }

    // The point where two blocks of T6 meet is not a splice site: the two reads with a
    // site 6 bases from it are not corrected to it. Before the change they were, and
    // made an isoform with an exon that ends there.
    assert_eq!(names(&abutting, "s_unused.bed"), ["gf_near0", "gf_near1"]);

    // Each annotated isoform is written out with the blocks the annotation gives it.
    let standard_columns = |rows: &str| -> Vec<String> {
        let mut rows: Vec<String> = rows
            .lines()
            .map(|line| line.split('\t').take(12).collect::<Vec<_>>().join("\t"))
            .collect();
        rows.sort();
        rows
    };
    assert_eq!(
        standard_columns(&text(&abutting, "s_isoform.bed")),
        standard_columns(&annotated)
    );
}

/// Four annotated isoforms. `writing` says how one exon of each of the first three is
/// written: the last exon of T2 and of T4 (on the minus strand) and the middle exon of
/// T6. T7 skips that exon.
fn reference_to_describe_against(writing: Writing) -> String {
    let mut t2 = vec![(10_000, 10_500), (11_000, 11_500)];
    t2.extend(exon(12_000, 13_000, 12_400, writing));
    let mut t4 = exon(30_000, 31_000, 30_600, writing);
    t4.extend([(31_500, 32_000), (32_500, 33_000)]);
    let mut t6 = vec![(50_000, 50_500)];
    t6.extend(exon(51_000, 51_600, 51_300, writing));
    t6.push((52_000, 53_000));
    row("T2", '+', &t2, Some("GB"))
        + &row("T4", '-', &t4, Some("GD"))
        + &row("T6", '+', &t6, Some("GF"))
        + &row("T7", '+', &[(50_000, 50_500), (52_000, 53_000)], Some("GF"))
}

/// In each gene, 12 reads of the annotated isoform and 8 with one splice site 100
/// bases from the annotated one: enough for an isoform made from reads.
fn reads_with_a_site_of_their_own() -> String {
    let mut rows = String::new();
    for i in 0..12u32 {
        rows += &row(
            &format!("gb{i}"),
            '+',
            &[
                (10_000 + i % 3, 10_500),
                (11_000, 11_500),
                (12_000, 13_000 - i % 2),
            ],
            None,
        );
        rows += &row(
            &format!("gd{i}"),
            '-',
            &[
                (30_000 + i % 2, 31_000),
                (31_500, 32_000),
                (32_500, 33_000 - i % 3),
            ],
            None,
        );
        rows += &row(
            &format!("gf{i}"),
            '+',
            &[
                (50_000 + i % 3, 50_500),
                (51_000, 51_600),
                (52_000, 53_000 - i % 2),
            ],
            None,
        );
    }
    for i in 0..8u32 {
        rows += &row(
            &format!("gb_site{i}"),
            '+',
            &[
                (10_000 + i % 3, 10_400),
                (11_000, 11_500),
                (12_000, 13_000 - i % 2),
            ],
            None,
        );
        rows += &row(
            &format!("gd_site{i}"),
            '-',
            &[
                (30_000 + i % 2, 31_000),
                (31_600, 32_000),
                (32_500, 33_000 - i % 3),
            ],
            None,
        );
        rows += &row(
            &format!("gf_site{i}"),
            '+',
            &[
                (50_000 + i % 3, 50_500),
                (51_000, 51_600),
                (52_100, 53_000 - i % 2),
            ],
            None,
        );
    }
    rows
}

#[test]
fn isoforms_are_described_alike_against_a_reference_written_with_abutting_blocks() {
    let reads = reads_with_a_site_of_their_own();
    let one_block = flow(
        "abutting-description-one-block",
        &reads,
        &reference_to_describe_against(Writing::OneBlock),
    );
    let abutting = flow(
        "abutting-description-abutting",
        &reads,
        &reference_to_describe_against(Writing::Abutting),
    );

    for file in DESCRIPTION_FILES {
        assert_eq!(
            text(&abutting, file),
            text(&one_block, file),
            "{file} differs when the annotation is written with abutting blocks"
        );
    }

    // The catalog is the four annotated isoforms and one isoform made from reads in
    // each gene.
    let class4 = classes(&abutting, "s_class4.txt");
    let class12 = classes(&abutting, "s_class12.txt");
    assert_eq!(class4.len(), 7, "{class4:?}");

    // An annotated isoform matches itself. Before the change the three that are written
    // with blocks that abut were `new_junction`.
    for isoform in ["T2", "T4", "T6", "T7"] {
        assert_eq!(class4[isoform], format!("all_matched>=_{isoform}"));
        assert_eq!(class12[isoform], "reference");
    }

    // An isoform made from reads differs from the annotated one by its splice site, and
    // by nothing at the point where two blocks of the annotated one meet. Before the
    // change the three were `intron_retention` in `_class12.txt`.
    let made_from_reads: Vec<&String> = class4
        .keys()
        .filter(|isoform| !isoform.starts_with('T'))
        .collect();
    assert_eq!(made_from_reads.len(), 3, "{class4:?}");
    for isoform in made_from_reads {
        assert_eq!(class4[isoform], "new_junction", "{isoform}");
        assert_eq!(class12[isoform], "new_junction", "{isoform}");
    }

    // Exons are numbered as exons: no isoform here has more than three. Before the
    // change each of the three isoforms made from reads missed an exon 4.
    let description = text(&abutting, "s_desc.txt");
    assert!(!description.contains("exon 4"), "{description}");
}

/// A gene on each strand: its annotated isoform of three exons, and in the isoform
/// file that isoform, one spliced like it, and one for each of four Figure 2 events.
/// Every exon is written as the two writings say.
fn records_to_describe(isoform_writing: Writing, reference_writing: Writing) -> (String, String) {
    let mut isoforms = String::new();
    let mut reference = String::new();
    for (gene, strand, shift) in [("G", '+', 0), ("H", '-', 10_000)] {
        let placed = |exons: &[(u32, u32)], writing: Writing| {
            let exons: Vec<(u32, u32)> = exons
                .iter()
                .map(|(start, end)| (start + shift, end + shift))
                .collect();
            each_exon(&exons, writing)
        };
        let annotated = [(1_000, 1_200), (1_400, 1_600), (1_800, 2_200)];
        let annotated_id = format!("annotated_{gene}");
        reference += &row(
            &annotated_id,
            strand,
            &placed(&annotated, reference_writing),
            Some(gene),
        );
        isoforms += &row(
            &annotated_id,
            strand,
            &placed(&annotated, isoform_writing),
            Some(gene),
        );
        for (name, exons) in [
            ("same", &annotated[..]),
            (
                "moved_site",
                &[(1_000, 1_200), (1_400, 1_600), (1_850, 2_200)],
            ),
            ("retained", &[(1_000, 1_200), (1_400, 2_200)]),
            ("skipped", &[(1_000, 1_200), (1_800, 2_200)]),
            ("shorter", &[(1_450, 1_600), (1_800, 2_200)]),
        ] {
            isoforms += &bed_row(
                &format!("{name}_{gene}"),
                strand,
                &placed(exons, isoform_writing),
                "nanopore_read",
                gene,
            );
        }
    }
    (isoforms, reference)
}

#[test]
fn desc_reads_abutting_blocks_of_either_input_as_one_exon() {
    let (isoforms, reference) = records_to_describe(Writing::OneBlock, Writing::OneBlock);
    let one_block = desc("abutting-desc-one-block", &isoforms, &reference);

    // Written with one block for each exon, the isoforms are these events.
    let class4 = classes(&one_block, "s_class4.txt");
    let class12 = classes(&one_block, "s_class12.txt");
    for gene in ["G", "H"] {
        let class12_of = |name: &str| class12.get(&format!("{name}_{gene}")).map(String::as_str);
        let matched = format!("all_matched>=_annotated_{gene}");
        assert_eq!(class4[&format!("annotated_{gene}")], matched);
        assert_eq!(class4[&format!("same_{gene}")], matched);
        assert_eq!(class12_of("annotated"), Some("reference"));
        assert_eq!(class12_of("same"), None);
        assert_eq!(class12_of("moved_site"), Some("new_junction"));
        assert_eq!(class12_of("retained"), Some("intron_retention"));
        assert_eq!(class12_of("skipped"), Some("inner_miss_exon"));
        let truncated = if gene == "G" {
            "5'missing"
        } else {
            "3'missing"
        };
        assert_eq!(class12_of("shorter"), Some(truncated));
    }

    // They are the same events when the exons of the isoforms, of the references or of
    // both are each written as two blocks that abut.
    for (label, isoform_writing, reference_writing) in [
        ("isoforms", Writing::Abutting, Writing::OneBlock),
        ("references", Writing::OneBlock, Writing::Abutting),
        ("both", Writing::Abutting, Writing::Abutting),
    ] {
        let (isoforms, reference) = records_to_describe(isoform_writing, reference_writing);
        let abutting = desc(&format!("abutting-desc-{label}"), &isoforms, &reference);
        for file in DESCRIPTION_FILES {
            assert_eq!(
                text(&abutting, file),
                text(&one_block, file),
                "{file} differs when the exons of {label} are written as abutting blocks"
            );
        }
    }
}

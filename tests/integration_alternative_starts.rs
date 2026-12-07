//! Reads that start where the longer isoform has no exon.
//!
//! Junction clustering merges a read into a longer isoform when the read's splice chain
//! is the 3' part of that isoform's: most reads are truncated at the 5' end. It did not
//! look at where the read starts. A read whose first exon begins inside an intron of the
//! longer isoform, or runs through that intron, was merged as well, and unique counting
//! then found that it fits no isoform. Twelve reads with a start of their own were
//! reported as `starts_in_intron` and not counted.
//!
//! Such reads now make an isoform when enough of them start together: at least
//! `--junction-correction-min-support` (5) within `--sl-5prime-cluster-offset` (15) of
//! one another, more than `--junction-correction-offset` (10) before the exon. Fewer
//! are merged and reported as before: one read starting in an intron is more likely an
//! unspliced or broken molecule than a transcript start.

mod common;

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;
use std::process::{Command, Output};

use common::{assert_success, TestDir};

const REFERENCE: &[(u32, u32)] = &[(1000, 1200), (1400, 1600), (1800, 2600)];

/// A read of the reference's last two exons whose first exon begins at `start`: inside
/// the second exon from 1400 on, inside the first intron before that.
fn starting_at(start: u32) -> Vec<(u32, u32)> {
    vec![(start, 1600), (1800, 2600)]
}

/// On the minus strand the exons are mirrored about position 6000 and put on `chr2`, so
/// both strands hold the same transcript.
fn placed(minus: bool, exons: &[(u32, u32)]) -> Vec<(u32, u32)> {
    let mut exons = exons.to_vec();
    if minus {
        exons = exons.iter().map(|&(s, e)| (6000 - e, 6000 - s)).collect();
        exons.sort_unstable();
    }
    exons
}

fn record(name: &str, minus: bool, exons: &[(u32, u32)], gene: Option<&str>) -> String {
    let exons = placed(minus, exons);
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

/// The reference on both strands (`refP` in gene `GP`, `refM` in `GM`); three reads of
/// it, and for every `(prefix, starts)` one read per start, on each strand.
fn write_inputs(label: &str, groups: &[(&str, &[u32])]) -> TestDir {
    write_inputs_with(label, groups, &[])
}

/// `(prefix, count, exons)`: that many more reads with those exons.
type MoreReads<'a> = (&'a str, usize, &'a [(u32, u32)]);

/// As [`write_inputs`], with the reads of `others` on each strand as well.
fn write_inputs_with(label: &str, groups: &[(&str, &[u32])], others: &[MoreReads<'_>]) -> TestDir {
    let input = TestDir::new(label);
    let mut reference = String::new();
    let mut reads = String::new();
    for (minus, tag) in [(false, "P"), (true, "M")] {
        reference += &record(
            &format!("ref{tag}"),
            minus,
            REFERENCE,
            Some(&format!("G{tag}")),
        );
        for index in 0..3 {
            reads += &record(&format!("full{tag}{index}"), minus, REFERENCE, None);
        }
        for (prefix, starts) in groups {
            for (index, &start) in starts.iter().enumerate() {
                reads += &record(
                    &format!("{prefix}{tag}{index}"),
                    minus,
                    &starting_at(start),
                    None,
                );
            }
        }
        for (prefix, count, exons) in others {
            for index in 0..*count {
                reads += &record(&format!("{prefix}{tag}{index}"), minus, exons, None);
            }
        }
    }
    fs::write(input.join("ref.bed"), reference).unwrap();
    fs::write(input.join("reads.bed"), reads).unwrap();
    input
}

fn flow(input: &Path, out: &Path) -> Output {
    let output = Command::new(env!("CARGO_BIN_EXE_trackcluster"))
        .args(["flow", "--prefix", "s", "--threads", "1"])
        .args(["--heartbeat-seconds", "0", "--max-reads-per-gene", "0"])
        .arg("--reads")
        .arg(input.join("reads.bed"))
        .arg("--reference")
        .arg(input.join("ref.bed"))
        .arg("--output-root")
        .arg(out)
        .output()
        .unwrap();
    assert_success(&output, "flow");
    output
}

fn lines(path: &Path) -> Vec<String> {
    fs::read_to_string(path)
        .unwrap_or_else(|error| panic!("read {path:?}: {error}"))
        .lines()
        .map(str::to_owned)
        .collect()
}

/// One catalog isoform: its exons in plus-strand terms and its count.
struct Isoform {
    minus: bool,
    annotated: bool,
    exons: Vec<(u32, u32)>,
    count: f64,
}

fn catalog(out: &Path) -> Vec<Isoform> {
    let counts: BTreeMap<String, f64> = lines(&out.join("s_isoform_count.csv"))[1..]
        .iter()
        .map(|line| {
            let fields: Vec<&str> = line.split(',').collect();
            (fields[1].to_owned(), fields[2].parse().unwrap())
        })
        .collect();
    let mut isoforms: Vec<Isoform> = lines(&out.join("s_isoform.bed"))
        .iter()
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            let start: u32 = fields[1].parse().unwrap();
            let numbers = |field: &str| -> Vec<u32> {
                field
                    .trim_end_matches(',')
                    .split(',')
                    .map(|value| value.parse().unwrap())
                    .collect()
            };
            let exons: Vec<(u32, u32)> = numbers(fields[11])
                .iter()
                .zip(numbers(fields[10]))
                .map(|(offset, size)| (start + offset, start + offset + size))
                .collect();
            let minus = fields[0] == "chr2";
            Isoform {
                minus,
                annotated: fields[16] == "isoform_anno",
                // Mirroring twice gives the plus-strand exons back.
                exons: placed(minus, &exons),
                count: counts[fields[3]],
            }
        })
        .collect();
    isoforms.sort_by_key(|isoform| (isoform.minus, !isoform.annotated, isoform.exons.clone()));
    isoforms
}

/// Reads of the unassigned report as `(read, reason)`.
fn unassigned(out: &Path) -> Vec<(String, String)> {
    lines(&out.join("s_unassigned_reads.tsv"))[1..]
        .iter()
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            (fields[0].to_owned(), fields[2].to_owned())
        })
        .collect()
}

/// The isoform each read was counted with, as `annotated` or `read-derived`.
fn counted_with(out: &Path) -> BTreeMap<String, &'static str> {
    lines(&out.join("s_read_to_isoform.unique.tsv"))
        .iter()
        .map(|line| {
            let (read, isoform) = line.split_once('\t').unwrap();
            let kind = if isoform.starts_with("ref") {
                "annotated"
            } else {
                "read-derived"
            };
            (read.to_owned(), kind)
        })
        .collect()
}

#[test]
fn reads_that_start_inside_an_intron_make_an_isoform_and_are_counted() {
    // Six reads start about 100 bases inside the first intron, four are truncated
    // inside the second exon, and one starts 50 bases further out than the six.
    let input = write_inputs(
        "alt-start",
        &[
            ("start", &[1300, 1302, 1298, 1305, 1300, 1296]),
            ("truncated", &[1450, 1450, 1450, 1450]),
            ("lone", &[1250]),
        ],
    );
    let out = TestDir::new("alt-start-out");
    flow(&input, &out);

    let isoforms = catalog(&out);
    assert_eq!(
        isoforms.len(),
        4,
        "the reference and one new isoform per strand"
    );
    for strand in isoforms.chunks(2) {
        let (reference, started) = (&strand[0], &strand[1]);
        assert!(reference.annotated && !started.annotated);
        // It begins where most of its reads begin.
        assert_eq!(
            started.exons,
            [(1300, 1600), (1800, 2600)],
            "minus={}",
            started.minus
        );
        // The reads truncated inside the exon fit both isoforms and are shared.
        assert_eq!(reference.count + started.count, 14.0);
        assert!(started.count >= 7.0, "{}", started.count);
        assert!(reference.count >= 3.0, "{}", reference.count);
    }
    // These reads used to be reported as `starts_in_intron` and not counted.
    assert!(unassigned(&out).is_empty(), "{:?}", unassigned(&out));
    let counted = counted_with(&out);
    for (read, kind) in &counted {
        if read.starts_with("start") || read.starts_with("lone") {
            assert_eq!(*kind, "read-derived", "{read}");
        }
        if read.starts_with("full") {
            assert_eq!(*kind, "annotated", "{read}");
        }
    }
    assert_eq!(counted.len(), 28);
}

#[test]
fn an_alternative_start_is_where_most_of_its_reads_start() {
    // Seven reads start inside the first intron: three at 1300 and the others up to
    // nine bases further in. The middle one of the seven starts at 1303, and the
    // isoform used to begin there, where one read begins.
    let input = write_inputs(
        "alt-start-mode",
        &[("start", &[1300, 1300, 1300, 1303, 1306, 1306, 1309])],
    );
    let out = TestDir::new("alt-start-mode-out");
    flow(&input, &out);

    let isoforms = catalog(&out);
    assert_eq!(isoforms.len(), 4);
    for strand in isoforms.chunks(2) {
        let started = &strand[1];
        assert_eq!(
            started.exons,
            [(1300, 1600), (1800, 2600)],
            "minus={}",
            started.minus
        );
        assert_eq!(started.count, 7.0);
    }
}

#[test]
fn an_alternative_start_is_voted_by_its_reads_when_none_starts_on_the_middle() {
    // Two isoforms share the splice chain of the start. Seven reads start at 1300 and
    // end at 2400, a 3' end of their own. One read starts at 1285 and five at 1297, and
    // these six end at 2600. The middle of the thirteen starts is 1300, where none of
    // the six starts: their isoform used to keep the start of its longest read, 1285.
    let input = write_inputs_with(
        "alt-start-off-middle",
        &[("early", &[1285]), ("most", &[1297; 5])],
        &[("short", 7, &[(1300, 1600), (1800, 2400)])],
    );
    let out = TestDir::new("alt-start-off-middle-out");
    flow(&input, &out);

    let isoforms = catalog(&out);
    for minus in [false, true] {
        let ending_at_2600: Vec<&Isoform> = isoforms
            .iter()
            .filter(|isoform| {
                isoform.minus == minus
                    && !isoform.annotated
                    && isoform.exons.last() == Some(&(1800, 2600))
            })
            .collect();
        assert_eq!(ending_at_2600.len(), 1, "minus={minus}");
        assert_eq!(
            ending_at_2600[0].exons,
            [(1297, 1600), (1800, 2600)],
            "minus={minus}"
        );
    }
}

#[test]
fn a_few_reads_that_start_inside_an_intron_are_still_reported() {
    let input = write_inputs("alt-start-few", &[("start", &[1300, 1302, 1298, 1305])]);
    let out = TestDir::new("alt-start-few-out");
    flow(&input, &out);

    let isoforms = catalog(&out);
    assert_eq!(isoforms.len(), 2);
    assert!(isoforms
        .iter()
        .all(|isoform| isoform.annotated && isoform.count == 3.0));
    let report = unassigned(&out);
    assert_eq!(report.len(), 8);
    assert!(report
        .iter()
        .all(|(read, reason)| read.starts_with("start") && reason == "starts_in_intron"));
}

#[test]
fn reads_that_run_through_an_intron_make_an_isoform_too() {
    // The first exon of these reads covers the whole first intron and begins inside
    // the first exon. They used to be reported as `retains_intron`.
    let input = write_inputs(
        "alt-start-through",
        &[("through", &[1100, 1101, 1099, 1100, 1102, 1100])],
    );
    let out = TestDir::new("alt-start-through-out");
    flow(&input, &out);

    let isoforms = catalog(&out);
    assert_eq!(isoforms.len(), 4);
    for strand in isoforms.chunks(2) {
        assert_eq!(strand[0].count, 3.0);
        assert_eq!(strand[1].exons, [(1100, 1600), (1800, 2600)]);
        assert_eq!(strand[1].count, 6.0);
    }
    assert!(unassigned(&out).is_empty());
}

#[test]
fn a_start_a_few_bases_before_the_exon_is_a_truncated_read() {
    // Twenty reads start six bases before the exon, where aligners leave the first
    // bases of a truncated read, and two start eleven and thirteen bases before it.
    let pile = [1394u32; 20];
    let input = write_inputs(
        "alt-start-near",
        &[("pile", &pile), ("edge", &[1389, 1387])],
    );
    let out = TestDir::new("alt-start-near-out");
    flow(&input, &out);

    let isoforms = catalog(&out);
    assert_eq!(isoforms.len(), 2, "no isoform besides the reference");
    assert!(isoforms
        .iter()
        .all(|isoform| isoform.annotated && isoform.count == 25.0));
    assert!(unassigned(&out).is_empty());
}

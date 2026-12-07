//! Ends of isoforms made from reads.
//!
//! The ends are voted on by the isoform's full-length reads, as trackclusterTU sets the
//! ends of a transcript unit: each end is the coordinate most of them share. Before, an
//! isoform kept the ends of its longest read, so one read that ran on set them. An end
//! that clustering kept apart because enough reads end there lies where most of those
//! reads end, and reads within the offset of that coordinate end there too.

mod common;

use std::fs;
use std::path::Path;
use std::process::Command;

use common::{assert_success, TestDir};

/// Mirror axis for the minus-strand copy of a plus-strand locus.
const AXIS: u32 = 3000;

fn bed(chrom: &str, strand: &str, name: &str, exons: &[(u32, u32)], gene: Option<&str>) -> String {
    let mut exons = exons.to_vec();
    exons.sort_unstable();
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

fn mirrored(exons: &[(u32, u32)]) -> Vec<(u32, u32)> {
    exons.iter().map(|&(s, e)| (AXIS - e, AXIS - s)).collect()
}

/// A plus-strand locus on chr1 and its mirror image on the minus strand of chr2.
fn both_strands(
    reference: &[(&str, Vec<(u32, u32)>)],
    reads: &[(String, Vec<(u32, u32)>)],
) -> (String, String) {
    let mut ref_bed = String::new();
    for (name, exons) in reference {
        ref_bed += &bed("chr1", "+", &format!("{name}P"), exons, Some("P"));
        ref_bed += &bed(
            "chr2",
            "-",
            &format!("{name}M"),
            &mirrored(exons),
            Some("M"),
        );
    }
    let mut read_bed = String::new();
    for (name, exons) in reads {
        read_bed += &bed("chr1", "+", &format!("p_{name}"), exons, None);
        read_bed += &bed("chr2", "-", &format!("m_{name}"), &mirrored(exons), None);
    }
    (ref_bed, read_bed)
}

fn lines(path: &Path) -> Vec<String> {
    fs::read_to_string(path)
        .unwrap_or_else(|error| panic!("read {path:?}: {error}"))
        .lines()
        .filter(|line| !line.trim().is_empty())
        .map(str::to_owned)
        .collect()
}

/// Span and member-read count of every read-derived isoform on `chrom`, by start.
fn novel_isoforms(out: &Path, chrom: &str) -> Vec<(u32, u32, usize)> {
    let mapping = lines(&out.with_extension("read_to_isoform.tsv"));
    let mut isoforms: Vec<(u32, u32, usize)> = lines(out)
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
        .collect();
    isoforms.sort_unstable();
    isoforms
}

fn clusterj(input: &Path) -> std::path::PathBuf {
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
    out
}

/// The annotated transcript splices differently, so the reads make an isoform of their own.
fn reference() -> Vec<(&'static str, Vec<(u32, u32)>)> {
    vec![("ref", vec![(800, 1050), (1700, 2100)])]
}

/// Reads of one spliced isoform (introns 1100-1500 and 1600-1800).
///
/// Eight complete reads start at 1000 to 1010 and end between 1960 and 2050, two of
/// them at 2000; too few end at any one place for clustering to protect that end. One
/// complete read starts 250 bases upstream, at 750. Six reads truncated at the 5' end
/// (missing the first intron) all end at 1997.
fn reads_with_one_long_read() -> Vec<(String, Vec<(u32, u32)>)> {
    let mut reads = Vec::new();
    let complete = [
        (1000, 2000),
        (1000, 2000),
        (1000, 1985),
        (1003, 2020),
        (1003, 2035),
        (1010, 1970),
        (1000, 2050),
        (1000, 1960),
    ];
    for (index, (start, end)) in complete.into_iter().enumerate() {
        reads.push((
            format!("complete{index}"),
            vec![(start, 1100), (1500, 1600), (1800, end)],
        ));
    }
    reads.push((
        "long".to_owned(),
        vec![(750, 1100), (1500, 1600), (1800, 2003)],
    ));
    for index in 0..6 {
        reads.push((
            format!("truncated{index}"),
            vec![(1550, 1600), (1800, 1997)],
        ));
    }
    reads
}

#[test]
fn one_long_read_does_not_set_where_an_isoform_starts() {
    let input = TestDir::new("isoform-ends-long-read");
    let (reference, reads) = both_strands(&reference(), &reads_with_one_long_read());
    fs::write(input.join("ref.bed"), reference).unwrap();
    fs::write(input.join("reads.bed"), reads).unwrap();
    let out = clusterj(&input);

    // The isoform used to span the long read, 750-2003. The six truncated reads,
    // which would outvote the complete ones at 1997, are members but do not vote.
    assert_eq!(novel_isoforms(&out, "chr1"), [(1000, 2000, 15)]);
    assert_eq!(
        novel_isoforms(&out, "chr2"),
        [(AXIS - 2000, AXIS - 1000, 15)]
    );
}

#[test]
fn an_alternative_poly_a_site_ends_where_most_of_its_reads_end() {
    // One splice chain, two poly(A) sites 300 bases apart, each with enough reads to
    // be kept apart. The longest read starts at 900 and ends at 2304, four bases past
    // where most reads of the distal site end. Each isoform ends where most reads of
    // its site end, not where its longest read does, and its 5' end is voted.
    let input = TestDir::new("isoform-ends-apa");
    let mut reads = Vec::new();
    for (index, (start, end)) in [
        (1000, 2000),
        (1000, 2000),
        (1000, 2000),
        (1000, 2000),
        (1000, 2000),
        (1003, 1995),
        (1003, 1995),
        (1003, 1995),
        (1000, 2300),
        (1000, 2300),
        (1000, 2300),
        (1000, 2300),
        (1000, 2302),
        (1000, 2302),
        (900, 2304),
    ]
    .into_iter()
    .enumerate()
    {
        reads.push((
            format!("read{index}"),
            vec![(start, 1100), (1500, 1600), (1800, end)],
        ));
    }
    let (reference, reads) = both_strands(&reference(), &reads);
    fs::write(input.join("ref.bed"), reference).unwrap();
    fs::write(input.join("reads.bed"), reads).unwrap();
    let out = clusterj(&input);

    assert_eq!(
        novel_isoforms(&out, "chr1"),
        [(1000, 2000, 8), (1000, 2300, 7)]
    );
    assert_eq!(
        novel_isoforms(&out, "chr2"),
        [(AXIS - 2300, AXIS - 1000, 7), (AXIS - 2000, AXIS - 1000, 8)]
    );
}

#[test]
fn reads_running_past_a_voted_end_are_still_counted() {
    let input = TestDir::new("isoform-ends-flow");
    let mut ref_bed = String::new();
    for (name, exons) in reference() {
        ref_bed += &bed("chr1", "+", name, &exons, Some("G"));
    }
    let mut read_bed = String::new();
    for (name, exons) in reads_with_one_long_read() {
        read_bed += &bed("chr1", "+", &name, &exons, None);
    }
    fs::write(input.join("ref.bed"), ref_bed).unwrap();
    fs::write(input.join("reads.bed"), read_bed).unwrap();

    let out = TestDir::new("isoform-ends-flow-out");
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

    let catalog: Vec<Vec<String>> = lines(&out.join("s_isoform.bed"))
        .iter()
        .map(|line| line.split('\t').map(str::to_owned).collect())
        .collect();
    let novel: Vec<&Vec<String>> = catalog
        .iter()
        .filter(|fields| fields[16] != "isoform_anno")
        .collect();
    assert_eq!(novel.len(), 1);
    assert_eq!(
        (novel[0][1].as_str(), novel[0][2].as_str()),
        ("1000", "2000")
    );

    // The long read starts 250 bases before the isoform and is counted with it, as
    // are the truncated reads.
    let counts = lines(&out.join("s_isoform_count.csv"));
    assert!(
        counts.contains(&format!("G,{},15", novel[0][3])),
        "{counts:?}"
    );
    // Only the header: no read is left without an isoform.
    assert_eq!(lines(&out.join("s_unassigned_reads.tsv")).len(), 1);
}

#[test]
fn the_three_prime_offset_decides_which_read_ends_count_as_the_same() {
    // `alt` shares its last exon with `main`, but its 3' end lies 25 bases short of
    // where `main`'s reads end. Two reads show `alt`, ten show `main`, and twelve reads in
    // the last exon fit both.
    let input = TestDir::new("isoform-ends-offset");
    let mut isoforms = bed(
        "chr1",
        "+",
        "main",
        &[(100, 200), (300, 400), (500, 800)],
        Some("G"),
    );
    isoforms += &bed(
        "chr1",
        "+",
        "alt",
        &[(100, 200), (350, 400), (500, 775)],
        Some("G"),
    );
    let mut reads = String::new();
    let mut mapping = String::new();
    let mut add = |prefix: &str, count: usize, exons: &[(u32, u32)], isoform: &str| {
        for index in 0..count {
            let name = format!("{prefix}{index:02}");
            reads += &bed("chr1", "+", &name, exons, None);
            mapping += &format!("{name}\t{isoform}\n");
        }
    };
    add(
        "shows_main",
        10,
        &[(150, 200), (300, 400), (500, 800)],
        "main",
    );
    add("shows_alt", 2, &[(150, 200), (350, 400), (500, 778)], "alt");
    add("last_exon", 12, &[(510, 779)], "main");
    fs::write(input.join("isoform.bed"), &isoforms).unwrap();
    fs::write(input.join("reads.bed"), &reads).unwrap();
    fs::write(input.join("read_to_isoform.tsv"), &mapping).unwrap();

    let count = |offset: Option<&str>, out: &str| {
        let mut command = Command::new(env!("CARGO_BIN_EXE_trackcluster"));
        command
            .args(["count", "--reads"])
            .arg(input.join("reads.bed"))
            .arg("--reference")
            .arg(input.join("isoform.bed"))
            .arg("--isoform")
            .arg(input.join("isoform.bed"))
            .arg("--read-to-isoform")
            .arg(input.join("read_to_isoform.tsv"))
            .arg("--out")
            .arg(input.join(out));
        if let Some(offset) = offset {
            command.args(["--unique-assignment-3prime-offset", offset]);
        }
        assert_success(&command.output().unwrap(), "count");
        let provenance =
            fs::read_to_string(input.join(out).with_extension("provenance.tsv")).unwrap();
        (lines(&input.join(out)), provenance)
    };

    // The last-exon reads are shared ten to two.
    let (counts, provenance) = count(None, "default.csv");
    assert_eq!(counts, ["gene,isoform_id,count", "G,main,20", "G,alt,4"]);
    assert!(provenance.contains("unique_assignment_three_prime_offset\t30\n"));

    // Within 15 bases, `alt`'s 3' end is the nearer one, and it takes every one of them.
    let (counts, provenance) = count(Some("15"), "narrow.csv");
    assert_eq!(counts, ["gene,isoform_id,count", "G,main,10", "G,alt,14"]);
    assert!(provenance.contains("unique_assignment_three_prime_offset\t15\n"));
}

#[test]
fn the_longest_read_with_an_unsupported_end_does_not_make_a_second_isoform() {
    // Eight reads end at one site, 2000 or 1995. The longest read of the same splice
    // chain ends 26 bases further on, where no other read ends. While each read was
    // judged by the reads around its own end, it could not take in the reads of the
    // supported site and stayed a track of its own, with two reads whose ends were
    // supported nowhere; its voted ends then fell beside the supported ones, and two
    // isoforms that no read could tell apart used to be reported. The three are
    // reads at the edge of the pile.
    let input = TestDir::new("isoform-ends-twin");
    let mut reads = Vec::new();
    for (index, (start, end)) in [
        (1000, 2000),
        (1000, 2000),
        (1000, 2000),
        (1000, 2000),
        (1000, 2000),
        (1003, 1995),
        (1003, 1995),
        (1003, 1995),
        (950, 2026),
        (1010, 2040),
        (1010, 1960),
    ]
    .into_iter()
    .enumerate()
    {
        reads.push((
            format!("read{index:02}"),
            vec![(start, 1100), (1500, 1600), (1800, end)],
        ));
    }
    let (reference, reads) = both_strands(&reference(), &reads);
    fs::write(input.join("ref.bed"), reference).unwrap();
    fs::write(input.join("reads.bed"), reads).unwrap();
    let out = clusterj(&input);

    // One isoform with the supported 3' end and the start most reads share.
    assert_eq!(novel_isoforms(&out, "chr1"), [(1000, 2000, 11)]);
    assert_eq!(
        novel_isoforms(&out, "chr2"),
        [(AXIS - 2000, AXIS - 1000, 11)]
    );
}

/// Run `flow` on `input` with `batch_size` and return its isoforms, as fields, and the
/// lines of its count table.
fn flow_catalog_and_counts(
    input: &Path,
    out: &Path,
    batch_size: &str,
) -> (Vec<Vec<String>>, Vec<String>) {
    let output = Command::new(env!("CARGO_BIN_EXE_trackcluster"))
        .args(["flow", "--prefix", "s", "--threads", "1"])
        .args(["--heartbeat-seconds", "0", "--batch-size", batch_size])
        .arg("--reads")
        .arg(input.join("reads.bed"))
        .arg("--reference")
        .arg(input.join("ref.bed"))
        .arg("--output-root")
        .arg(out)
        .output()
        .unwrap();
    assert_success(&output, "flow");
    assert_eq!(lines(&out.join("s_unassigned_reads.tsv")).len(), 1);
    let catalog = lines(&out.join("s_isoform.bed"))
        .iter()
        .map(|line| line.split('\t').map(str::to_owned).collect())
        .collect();
    (catalog, lines(&out.join("s_isoform_count.csv")))
}

#[test]
fn reads_ending_at_the_annotated_end_are_counted_with_the_annotated_isoform() {
    // The annotated isoform has the reads' splice chain and ends at 2060. Six reads end
    // 10 bases before that. Five end 52 to 55 bases before it, 42 to 45 from where the
    // six end: the edge of the same pile.
    //
    // Reads were once merged in the order of their genomic position. On the plus strand
    // the five were merged into the six first, and the six, now carrying ends the
    // annotated isoform does not reach, were kept from it: it was left without a read
    // beside a copy of it with all eleven. Then each read was judged by its own end,
    // and the five made an isoform of their own, further than 50 bases from the
    // annotated end. The eleven are now one pile, which ends 10 bases from it.
    let input = TestDir::new("isoform-ends-annotated");
    let mut reads = Vec::new();
    for (index, start) in [1010, 1004, 1020, 1012, 1008, 1015].into_iter().enumerate() {
        reads.push((
            format!("main{index}"),
            vec![(start, 1100), (1500, 1600), (1800, 2050)],
        ));
    }
    for (index, (start, end)) in [
        (1006, 2005),
        (1018, 2005),
        (1011, 2006),
        (1002, 2007),
        (1016, 2008),
    ]
    .into_iter()
    .enumerate()
    {
        reads.push((
            format!("short{index}"),
            vec![(start, 1100), (1500, 1600), (1800, end)],
        ));
    }
    let annotated = vec![("ann", vec![(1000, 1100), (1500, 1600), (1800, 2060)])];
    let (reference, reads) = both_strands(&annotated, &reads);
    fs::write(input.join("ref.bed"), reference).unwrap();
    fs::write(input.join("reads.bed"), reads).unwrap();

    for batch_size in ["500", "1", "0"] {
        let out = TestDir::new(&format!("isoform-ends-annotated-out-{batch_size}"));
        let (catalog, counts) = flow_catalog_and_counts(&input, &out, batch_size);
        for (chrom, gene, name) in [("chr1", "P", "annP"), ("chr2", "M", "annM")] {
            let novel = catalog
                .iter()
                .filter(|fields| fields[0] == chrom && fields[16] != "isoform_anno")
                .count();
            assert_eq!(novel, 0, "{chrom} batch={batch_size}");
            assert!(
                counts.contains(&format!("{gene},{name},11")),
                "{chrom} batch={batch_size}: {counts:?}"
            );
        }
    }
}

#[test]
fn a_pile_is_one_isoform_whichever_of_its_reads_reaches_furthest() {
    // The annotated transcript splices differently. Twelve reads end at 2000, five run
    // 27 bases on and five stop 30 bases short. Measured from the read that reaches
    // furthest, the five at 1970 were 57 bases away: the pile made two isoforms ending
    // at 2027 and 1970, with the twelve divided between them. It is one isoform that
    // ends where most of its reads end.
    let input = TestDir::new("isoform-ends-one-pile");
    let mut reads = Vec::new();
    for (name, count, start, end) in [
        ("mode", 12, 1010, 2000),
        ("past", 5, 1005, 2027),
        ("short", 5, 1010, 1970),
    ] {
        for index in 0..count {
            reads.push((
                format!("{name}{index}"),
                vec![(start, 1100), (1500, 1600), (1800, end)],
            ));
        }
    }
    let (reference, reads) = both_strands(&reference(), &reads);
    fs::write(input.join("ref.bed"), reference).unwrap();
    fs::write(input.join("reads.bed"), reads).unwrap();

    for batch_size in ["500", "1", "0"] {
        let out = TestDir::new(&format!("isoform-ends-one-pile-out-{batch_size}"));
        let (catalog, counts) = flow_catalog_and_counts(&input, &out, batch_size);
        for (chrom, gene, span) in [
            ("chr1", "P", (1010, 2000)),
            ("chr2", "M", (AXIS - 2000, AXIS - 1010)),
        ] {
            let novel: Vec<&Vec<String>> = catalog
                .iter()
                .filter(|fields| fields[0] == chrom && fields[16] != "isoform_anno")
                .collect();
            assert_eq!(novel.len(), 1, "{chrom} batch={batch_size}");
            assert_eq!(
                (novel[0][1].parse().unwrap(), novel[0][2].parse().unwrap()),
                span,
                "{chrom} batch={batch_size}"
            );
            assert!(
                counts.contains(&format!("{gene},{},22", novel[0][3])),
                "{chrom} batch={batch_size}: {counts:?}"
            );
        }
        assert_eq!(lines(&out.join("s_shared_reads.tsv")).len(), 1);
    }
}

#[test]
fn a_lone_longer_read_is_counted_with_the_pile() {
    // Eight reads end at 2000. One read with their splice junctions starts 110 bases
    // earlier and runs 228 bases further; no other read ends near it. It holds more
    // exon bases than any read of the pile and used to make an isoform of its own.
    // One read does not show another isoform where a pile ends: it is counted with
    // theirs, which starts and ends where most of its reads do.
    let input = TestDir::new("isoform-ends-lone-read");
    let mut reads: Vec<(String, Vec<(u32, u32)>)> = (0..8)
        .map(|index| {
            (
                format!("core{index}"),
                vec![(1010, 1100), (1500, 1600), (1800, 2000)],
            )
        })
        .collect();
    reads.push((
        "lone".to_owned(),
        vec![(900, 1100), (1500, 1600), (1800, 2228)],
    ));
    let (reference, reads) = both_strands(&reference(), &reads);
    fs::write(input.join("ref.bed"), reference).unwrap();
    fs::write(input.join("reads.bed"), reads).unwrap();

    for batch_size in ["500", "1", "0"] {
        let out = TestDir::new(&format!("isoform-ends-lone-read-out-{batch_size}"));
        let (catalog, counts) = flow_catalog_and_counts(&input, &out, batch_size);
        for (chrom, gene, span) in [
            ("chr1", "P", (1010, 2000)),
            ("chr2", "M", (AXIS - 2000, AXIS - 1010)),
        ] {
            let novel: Vec<&Vec<String>> = catalog
                .iter()
                .filter(|fields| fields[0] == chrom && fields[16] != "isoform_anno")
                .collect();
            assert_eq!(novel.len(), 1, "{chrom} batch={batch_size}");
            assert_eq!(
                (novel[0][1].parse().unwrap(), novel[0][2].parse().unwrap()),
                span,
                "{chrom} batch={batch_size}"
            );
            assert!(
                counts.contains(&format!("{gene},{},9", novel[0][3])),
                "{chrom} batch={batch_size}: {counts:?}"
            );
        }
        assert_eq!(lines(&out.join("s_shared_reads.tsv")).len(), 1);
    }
}

/// Span and count of every read-derived isoform on `chrom`, by start.
fn novel_counts(
    catalog: &[Vec<String>],
    counts: &[String],
    chrom: &str,
) -> Vec<(u32, u32, String)> {
    let mut isoforms: Vec<(u32, u32, String)> = catalog
        .iter()
        .filter(|fields| fields[0] == chrom && fields[16] != "isoform_anno")
        .map(|fields| {
            let count = counts
                .iter()
                .find_map(|line| {
                    line.rsplit_once(',')
                        .filter(|(id, _)| id.ends_with(&fields[3]))
                })
                .map(|(_, count)| count.to_owned())
                .unwrap_or_default();
            (
                fields[1].parse().unwrap(),
                fields[2].parse().unwrap(),
                count,
            )
        })
        .collect();
    isoforms.sort();
    isoforms
}

#[test]
fn a_read_without_introns_is_counted_with_an_isoform_only_as_the_isoform_ends() {
    // The annotated transcript splices differently. Its middle exon covers the last
    // exon of the reads, so a read without introns there belongs to the gene; it is no
    // fragment of the annotated transcript, whose last exon lies further on.
    let annotated = vec![("ref", vec![(800, 1050), (1700, 2100), (2400, 2500)])];
    let spliced = |start: u32, end: u32| vec![(start, 1100), (1500, 1600), (1800, end)];
    let core = |reads: &mut Vec<(String, Vec<(u32, u32)>)>| {
        for index in 0..8 {
            reads.push((format!("core{index}"), spliced(1010, 2000)));
        }
    };

    // Eight reads end at 2000, and the read that is kept, the one with the most exon
    // bases, ends 40 bases past them: the isoform ends at 2000. A read without introns
    // ends 65 bases past 2000 and 25 past the read that is kept, within the 50 bases
    // a read may run on. Compared with that read it was clustered with the isoform,
    // fitted no isoform in unique counting, and was listed as unassigned. It does not
    // end where the isoform ends, and is an isoform of its own.
    let mut past = Vec::new();
    core(&mut past);
    past.push(("reach".to_owned(), spliced(1000, 2040)));
    past.push(("past".to_owned(), vec![(1850, 2065)]));

    // Here the read that is kept ends 25 bases before the others. A read without
    // introns ends 40 bases past the isoform's end and 65 past that read: compared
    // with that read it was an isoform of its own. It ends where the isoform ends, and
    // is counted with it.
    let mut near = Vec::new();
    core(&mut near);
    near.push(("early".to_owned(), spliced(900, 1975)));
    near.push(("near_end".to_owned(), vec![(1850, 2040)]));

    for (label, reads, expected) in [
        ("past", past, vec![(1010, 2000, "9"), (1850, 2065, "1")]),
        ("near", near, vec![(1010, 2000, "10")]),
    ] {
        let input = TestDir::new(&format!("isoform-ends-fragment-{label}"));
        let (reference, reads) = both_strands(&annotated, &reads);
        fs::write(input.join("ref.bed"), reference).unwrap();
        fs::write(input.join("reads.bed"), reads).unwrap();
        for batch_size in ["500", "1", "0"] {
            let out = TestDir::new(&format!("isoform-ends-fragment-{label}-out-{batch_size}"));
            // No read is left unassigned: `flow_catalog_and_counts` checks that.
            let (catalog, counts) = flow_catalog_and_counts(&input, &out, batch_size);
            let plus: Vec<(u32, u32, String)> = expected
                .iter()
                .map(|&(start, end, count)| (start, end, count.to_owned()))
                .collect();
            let mut minus: Vec<(u32, u32, String)> = expected
                .iter()
                .map(|&(start, end, count)| (AXIS - end, AXIS - start, count.to_owned()))
                .collect();
            minus.sort();
            assert_eq!(
                novel_counts(&catalog, &counts, "chr1"),
                plus,
                "{label} batch={batch_size}"
            );
            assert_eq!(
                novel_counts(&catalog, &counts, "chr2"),
                minus,
                "{label} batch={batch_size}"
            );
        }
    }
}

#[test]
fn a_read_without_introns_runs_on_as_far_as_the_reads_of_one_end_scatter() {
    // Eight spliced reads end at 2000. A read without introns in their last exon ends
    // 40 bases past that. The spliced reads of an isoform end up to
    // `--same-junction-3prime-offset` (50) from where it ends, so the read is one of
    // them: it used to be an end of its own, and now is with a distance of 30.
    let annotated = vec![("ref", vec![(800, 1050), (1700, 2100), (2400, 2500)])];
    let mut reads: Vec<(String, Vec<(u32, u32)>)> = (0..8)
        .map(|index| {
            (
                format!("core{index}"),
                vec![(1010, 1100), (1500, 1600), (1800, 2000)],
            )
        })
        .collect();
    reads.push(("on".to_owned(), vec![(1850, 2040)]));
    let input = TestDir::new("isoform-ends-reach");
    let (reference, reads) = both_strands(&annotated, &reads);
    fs::write(input.join("ref.bed"), reference).unwrap();
    fs::write(input.join("reads.bed"), reads).unwrap();

    for (offset, expected) in [
        (None, vec![(1010, 2000, "9")]),
        (Some("30"), vec![(1010, 2000, "8"), (1850, 2040, "1")]),
    ] {
        let out = TestDir::new(&format!(
            "isoform-ends-reach-out-{}",
            offset.unwrap_or("default")
        ));
        let flow = |count_only: bool| {
            let mut command = Command::new(env!("CARGO_BIN_EXE_trackcluster"));
            command
                .args(["flow", "--prefix", "s", "--threads", "1"])
                .args(["--heartbeat-seconds", "0", "--reference"])
                .arg(input.join("ref.bed"))
                .arg("--output-root")
                .arg(&*out);
            if count_only {
                // A recount is not told the distance: it takes it from the record of
                // each gene's clustering.
                command.arg("--count-only");
            } else {
                command.arg("--reads").arg(input.join("reads.bed"));
                if let Some(offset) = offset {
                    command.args(["--same-junction-3prime-offset", offset]);
                }
            }
            assert_success(&command.output().unwrap(), "flow");
        };
        for count_only in [false, true] {
            flow(count_only);
            let label = format!("offset={offset:?} count_only={count_only}");
            assert_eq!(
                lines(&out.join("s_unassigned_reads.tsv")).len(),
                1,
                "{label}"
            );
            let catalog: Vec<Vec<String>> = lines(&out.join("s_isoform.bed"))
                .iter()
                .map(|line| line.split('\t').map(str::to_owned).collect())
                .collect();
            let counts = lines(&out.join("s_isoform_count.csv"));
            let plus: Vec<(u32, u32, String)> = expected
                .iter()
                .map(|&(start, end, count)| (start, end, count.to_owned()))
                .collect();
            let mut minus: Vec<(u32, u32, String)> = expected
                .iter()
                .map(|&(start, end, count)| (AXIS - end, AXIS - start, count.to_owned()))
                .collect();
            minus.sort();
            assert_eq!(novel_counts(&catalog, &counts, "chr1"), plus, "{label}");
            assert_eq!(novel_counts(&catalog, &counts, "chr2"), minus, "{label}");
            let provenance =
                fs::read_to_string(out.join("s_unique_assignment.provenance.tsv")).unwrap();
            assert!(
                provenance.contains(&format!(
                    "same_junction_three_prime_offset\t{}\n",
                    offset.unwrap_or("50")
                )),
                "{label}: {provenance}"
            );
        }
    }
}

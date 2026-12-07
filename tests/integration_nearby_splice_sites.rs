//! Splice sites a few bases apart in junction-mode clustering.
//!
//! Junctions within the correction offset are merged as one junction seen imprecisely.
//! That used to erase a real alternative splice site near another one. An intron that
//! enough reads carry exactly now stands on its own, while rare copies of an intron are
//! corrected to it.
//!
//! A splice site that too few reads share is corrected to the nearest supported site of
//! its own kind. It used to go to the supported site on its right first, whatever the
//! distance and whether an exon starts or ends there, so the two strands disagreed.

mod common;

use std::fs;
use std::path::{Path, PathBuf};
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
    let mut exons: Vec<(u32, u32)> = exons.iter().map(|&(s, e)| (AXIS - e, AXIS - s)).collect();
    exons.sort_unstable();
    exons
}

/// Write a plus-strand locus on chr1 (gene `P`) and its mirror image on the minus
/// strand of chr2 (gene `M`).
fn write_both_strands(
    input: &Path,
    reference: &[(&str, Vec<(u32, u32)>)],
    reads: &[(String, Vec<(u32, u32)>)],
) {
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
    fs::write(input.join("ref.bed"), ref_bed).unwrap();
    fs::write(input.join("reads.bed"), read_bed).unwrap();
}

fn lines(path: &Path) -> Vec<String> {
    fs::read_to_string(path)
        .unwrap_or_else(|error| panic!("read {path:?}: {error}"))
        .lines()
        .filter(|line| !line.trim().is_empty())
        .map(str::to_owned)
        .collect()
}

fn clusterj(input: &Path) -> PathBuf {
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

/// An isoform as `(annotated, exons, member reads)`.
type Isoform = (bool, Vec<(u32, u32)>, usize);

/// Every isoform on `chrom`.
fn isoforms(out: &Path, chrom: &str) -> Vec<Isoform> {
    let mapping = lines(&out.with_extension("read_to_isoform.tsv"));
    let mut isoforms: Vec<Isoform> = lines(out)
        .iter()
        .map(|line| line.split('\t').map(str::to_owned).collect::<Vec<_>>())
        .filter(|fields| fields[0] == chrom)
        .map(|fields| {
            let start: u32 = fields[1].parse().unwrap();
            let numbers = |field: &str| -> Vec<u32> {
                field
                    .trim_end_matches(',')
                    .split(',')
                    .map(|n| n.parse().unwrap())
                    .collect()
            };
            let exons = numbers(&fields[11])
                .into_iter()
                .zip(numbers(&fields[10]))
                .map(|(offset, size)| (start + offset, start + offset + size))
                .collect();
            let members = mapping
                .iter()
                .filter(|row| row.split('\t').nth(1) == Some(fields[3].as_str()))
                .count();
            (fields[16] == "isoform_anno", exons, members)
        })
        .collect();
    isoforms.sort();
    isoforms
}

fn copies(prefix: &str, count: usize, exons: &[(u32, u32)]) -> Vec<(String, Vec<(u32, u32)>)> {
    (0..count)
        .map(|index| (format!("{prefix}{index:02}"), exons.to_vec()))
        .collect()
}

#[test]
fn a_supported_splice_site_near_the_annotated_one_makes_its_own_isoform() {
    // Eight reads use an acceptor 6 bases from the annotated one; three use the
    // annotated one. All eleven used to be merged into the annotated isoform.
    let input = TestDir::new("nearby-sites-alternative");
    let mut reads = copies("alt", 8, &[(100, 200), (306, 400)]);
    reads.extend(copies("canonical", 3, &[(100, 200), (300, 400)]));
    write_both_strands(&input, &[("ref", vec![(100, 200), (300, 400)])], &reads);
    let out = clusterj(&input);

    assert_eq!(
        isoforms(&out, "chr1"),
        [
            (false, vec![(100, 200), (306, 400)], 8),
            (true, vec![(100, 200), (300, 400)], 3),
        ]
    );
    assert_eq!(
        isoforms(&out, "chr2"),
        [
            (false, mirrored(&[(100, 200), (306, 400)]), 8),
            (true, mirrored(&[(100, 200), (300, 400)]), 3),
        ]
    );
}

#[test]
fn reads_are_counted_with_the_isoform_that_has_their_splice_site() {
    let input = TestDir::new("nearby-sites-flow");
    let mut reads = String::new();
    for (name, exons) in copies("alt", 8, &[(100, 200), (306, 400)])
        .into_iter()
        .chain(copies("canonical", 3, &[(100, 200), (300, 400)]))
    {
        reads += &bed("chr1", "+", &name, &exons, None);
    }
    fs::write(
        input.join("ref.bed"),
        bed("chr1", "+", "R", &[(100, 200), (300, 400)], Some("G")),
    )
    .unwrap();
    fs::write(input.join("reads.bed"), reads).unwrap();

    let out = TestDir::new("nearby-sites-flow-out");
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
    assert_eq!(counts.len(), 3, "{counts:?}");
    assert!(counts.contains(&"G,R,3".to_owned()), "{counts:?}");
    assert!(
        counts
            .iter()
            .any(|row| row.starts_with("G,tc_novel_v1:") && row.ends_with(":100-200;306-400,8")),
        "{counts:?}"
    );
    // Only the header: every read has an isoform.
    assert_eq!(lines(&out.join("s_unassigned_reads.tsv")).len(), 1);
}

/// The annotated transcript splices differently, so the reads below make isoforms of
/// their own.
fn other_chain() -> Vec<(&'static str, Vec<(u32, u32)>)> {
    vec![("ref", vec![(50, 150), (900, 1000)])]
}

#[test]
fn rare_copies_of_an_intron_are_corrected_to_it() {
    // Sixty reads splice 400-500. Five place the acceptor 4 bases off: enough reads for
    // the minimum support of a site, but one in twelve of the intron they are copies
    // of. One of the five is the longest read, which used to give the isoform its
    // junctions.
    let input = TestDir::new("nearby-sites-rare-copies");
    let mut reads = copies("exact", 60, &[(100, 200), (300, 400), (500, 600)]);
    reads.extend(copies("off", 4, &[(100, 200), (300, 400), (504, 600)]));
    reads.push((
        "off_longest".to_owned(),
        vec![(60, 200), (300, 400), (504, 640)],
    ));
    write_both_strands(&input, &other_chain(), &reads);
    let out = clusterj(&input);

    let novel = |chrom: &str| -> Vec<(Vec<(u32, u32)>, usize)> {
        isoforms(&out, chrom)
            .into_iter()
            .filter(|(annotated, _, _)| !annotated)
            .map(|(_, exons, members)| (exons, members))
            .collect()
    };
    assert_eq!(
        novel("chr1"),
        [(vec![(100, 200), (300, 400), (500, 600)], 65)]
    );
    assert_eq!(
        novel("chr2"),
        [(mirrored(&[(100, 200), (300, 400), (500, 600)]), 65)]
    );
}

#[test]
fn an_intron_in_a_tenth_as_many_reads_is_kept() {
    // The same locus with six reads at the other acceptor: a tenth of sixty.
    let input = TestDir::new("nearby-sites-tenth");
    let mut reads = copies("exact", 60, &[(100, 200), (300, 400), (500, 600)]);
    reads.extend(copies("other", 6, &[(100, 200), (300, 400), (504, 600)]));
    write_both_strands(&input, &other_chain(), &reads);
    let out = clusterj(&input);

    let novel: Vec<(Vec<(u32, u32)>, usize)> = isoforms(&out, "chr1")
        .into_iter()
        .filter(|(annotated, _, _)| !annotated)
        .map(|(_, exons, members)| (exons, members))
        .collect();
    assert_eq!(
        novel,
        [
            (vec![(100, 200), (300, 400), (500, 600)], 60),
            (vec![(100, 200), (300, 400), (504, 600)], 6),
        ]
    );
}

#[test]
fn gaps_that_no_two_reads_share_are_still_merged() {
    // Reads each open a gap at a different place in the last exon, 3 bases apart.
    // Every gap start is next to others, so no site lacks support, but no two reads
    // have the same intron: this is one event seen imprecisely, not one per read.
    // Junction correction is switched off; with its default support these reads are
    // set aside as rare before merging.
    let member_counts = |name: &str, gaps: u32| -> [Vec<usize>; 2] {
        let input = TestDir::new(name);
        let mut reads = copies("plain", 12, &[(100, 200), (300, 900)]);
        for step in 0..gaps {
            reads.extend(copies(
                &format!("gap{step}_"),
                1,
                &[(100, 200), (300, 500 + 3 * step), (560 + 3 * step, 900)],
            ));
        }
        write_both_strands(&input, &[("ref", vec![(100, 200), (300, 900)])], &reads);
        let out = Command::new(env!("CARGO_BIN_EXE_trackcluster"))
            .args([
                "clusterj",
                "--junction-correction-min-support",
                "1",
                "--reads",
            ])
            .arg(input.join("reads.bed"))
            .arg("--reference")
            .arg(input.join("ref.bed"))
            .arg("--out")
            .arg(input.join("iso.bed"))
            .output()
            .unwrap();
        assert_success(&out, "clusterj");
        ["chr1", "chr2"].map(|chrom| {
            let mut counts: Vec<usize> = isoforms(&input.join("iso.bed"), chrom)
                .into_iter()
                .filter(|(annotated, _, _)| !annotated)
                .map(|(_, _, members)| members)
                .collect();
            counts.sort_unstable();
            counts
        })
    };

    // Four gaps span 9 bases, within the junction offset of 10: one isoform.
    assert_eq!(member_counts("nearby-sites-smear", 4), [vec![4], vec![4]]);

    // Seven span 18 bases. A read is merged into an isoform that is kept and within
    // the offset of it; it is not passed on from read to read. The seven therefore
    // make two isoforms, the same two on either strand. They used to be chained into
    // one, however far apart the first and the last were.
    assert_eq!(
        member_counts("nearby-sites-wide-smear", 7),
        [vec![3, 4], vec![3, 4]]
    );
}

/// Isoforms as `(exons, member reads)`, with the exons of `chr2` mirrored back so that
/// both strands read the same.
fn members_by_exons(out: &Path, chrom: &str) -> Vec<(Vec<(u32, u32)>, usize)> {
    let mut found: Vec<(Vec<(u32, u32)>, usize)> = isoforms(out, chrom)
        .into_iter()
        .map(|(_, exons, members)| {
            let exons = if chrom == "chr2" {
                mirrored(&exons)
            } else {
                exons
            };
            (exons, members)
        })
        .collect();
    found.sort();
    found
}

#[test]
fn a_read_is_clustered_with_the_nearer_of_two_annotated_sites_on_both_strands() {
    // Annotated transcripts end their first exon at 1200 and at 1212. Three reads end
    // it at 1203 and two at 1209. The three used to join the transcript at 1212 on the
    // plus strand, and the two the transcript at 1200 on the minus strand.
    let input = TestDir::new("nearby-sites-nearer");
    let mut reads = copies("at1203_", 3, &[(1000, 1203), (1500, 1700)]);
    reads.extend(copies("at1209_", 2, &[(1000, 1209), (1500, 1700)]));
    write_both_strands(
        &input,
        &[
            ("at1200", vec![(1000, 1200), (1500, 1700)]),
            ("at1212", vec![(1000, 1212), (1500, 1700)]),
        ],
        &reads,
    );
    let out = clusterj(&input);

    for chrom in ["chr1", "chr2"] {
        assert_eq!(
            members_by_exons(&out, chrom),
            [
                (vec![(1000, 1200), (1500, 1700)], 3),
                (vec![(1000, 1212), (1500, 1700)], 2),
            ],
            "{chrom}"
        );
    }
}

#[test]
fn a_read_between_two_equal_introns_joins_the_same_one_on_both_strands() {
    // Two annotated transcripts whose intron lies three bases apart, neither with reads
    // of its own. One read has the donor of the first and the acceptor of the second:
    // each of its splice sites is supported, and its intron is as near to one annotated
    // intron as to the other. It used to join the upstream transcript on the plus
    // strand and the downstream one on the minus strand.
    let input = TestDir::new("nearby-sites-intron-tie");
    write_both_strands(
        &input,
        &[
            ("upstream", vec![(1000, 1200), (1400, 2000)]),
            ("downstream", vec![(1000, 1203), (1403, 2000)]),
        ],
        &[("between".to_owned(), vec![(1000, 1200), (1403, 2000)])],
    );
    let out = clusterj(&input);

    for chrom in ["chr1", "chr2"] {
        assert_eq!(
            members_by_exons(&out, chrom),
            [
                (vec![(1000, 1200), (1400, 2000)], 1),
                (vec![(1000, 1203), (1403, 2000)], 0),
            ],
            "{chrom}"
        );
    }
}

#[test]
fn two_equal_groups_of_reads_keep_the_same_splice_site_on_both_strands() {
    // Annotated transcripts end their first exon at 1200 and at 1204, so neither site
    // is corrected. Three reads use each site, too few for either intron to stand on
    // its own, and the six become one isoform. Its reads have as many exon bases and
    // the same 3' end, and the genomic start used to decide whose site the isoform
    // gets: 1204 on the plus strand and 1200 on the minus strand.
    let input = TestDir::new("nearby-sites-equal-groups");
    let mut reads = copies("at1200_", 3, &[(1000, 1200), (2000, 2400)]);
    reads.extend(copies("at1204_", 3, &[(1004, 1204), (2000, 2400)]));
    write_both_strands(
        &input,
        &[
            ("at1200", vec![(900, 1200), (2800, 2950)]),
            ("at1204", vec![(900, 1204), (2500, 2700)]),
        ],
        &reads,
    );
    let out = clusterj(&input);

    for chrom in ["chr1", "chr2"] {
        assert_eq!(
            members_by_exons(&out, chrom),
            [
                (vec![(900, 1200), (2800, 2950)], 0),
                (vec![(900, 1204), (2500, 2700)], 0),
                (vec![(1000, 1204), (2000, 2400)], 6),
            ],
            "{chrom}"
        );
    }
}

#[test]
fn reads_of_a_short_exon_are_kept_and_counted_on_both_strands() {
    // A nine-base exon, 1400-1409. Three reads see it start six bases late, at 1406:
    // three bases from where the exon ends. Their exon start used to be moved onto the
    // exon end on the plus strand, which left no exon, and the reads were dropped.
    let input = TestDir::new("nearby-sites-short-exon");
    let reads = copies("late", 3, &[(1000, 1200), (1406, 1409), (1600, 1800)]);
    write_both_strands(
        &input,
        &[("ref", vec![(1000, 1200), (1400, 1409), (1600, 1800)])],
        &reads,
    );
    let out = clusterj(&input);
    for chrom in ["chr1", "chr2"] {
        assert_eq!(
            members_by_exons(&out, chrom),
            [(vec![(1000, 1200), (1400, 1409), (1600, 1800)], 3)],
            "{chrom}"
        );
    }

    let flow_out = TestDir::new("nearby-sites-short-exon-out");
    let output = Command::new(env!("CARGO_BIN_EXE_trackcluster"))
        .args(["flow", "--prefix", "s", "--threads", "1"])
        .args(["--heartbeat-seconds", "0"])
        .arg("--reads")
        .arg(input.join("reads.bed"))
        .arg("--reference")
        .arg(input.join("ref.bed"))
        .arg("--output-root")
        .arg(&*flow_out)
        .output()
        .unwrap();
    assert_success(&output, "flow");
    let counts = lines(&flow_out.join("s_isoform_count.csv"));
    assert!(counts.contains(&"P,refP,3".to_owned()), "{counts:?}");
    assert!(counts.contains(&"M,refM,3".to_owned()), "{counts:?}");
}

#[test]
fn a_boundary_is_not_corrected_to_a_site_of_the_other_kind() {
    // Six reads end an exon at 1300, inside the annotated exon, and splice on to 1500.
    // One read starts an exon at 1303 after a gap of its own. No exon starts near 1303
    // in anything else, so that read has no supported site and is set aside. It used to
    // be moved onto 1300, where the six reads end an exon, and kept as an isoform.
    let input = TestDir::new("nearby-sites-other-kind");
    let mut reads = copies("ending", 6, &[(1000, 1300), (1500, 1700)]);
    reads.push((
        "starting".to_owned(),
        vec![(1000, 1100), (1303, 1400), (1500, 1700)],
    ));
    write_both_strands(
        &input,
        &[
            ("ref", vec![(1000, 1400), (1500, 1700)]),
            ("skip", vec![(1000, 1100), (1500, 1700)]),
        ],
        &reads,
    );
    let out = clusterj(&input);

    let unused = lines(&out.with_extension("unused.bed"));
    for (chrom, name) in [("chr1", "p_starting"), ("chr2", "m_starting")] {
        assert!(
            unused
                .iter()
                .any(|line| line.split('\t').nth(3) == Some(name)),
            "{chrom}: {unused:?}"
        );
        let novel: Vec<(Vec<(u32, u32)>, usize)> = isoforms(&out, chrom)
            .into_iter()
            .filter(|(annotated, _, _)| !annotated)
            .map(|(_, exons, members)| {
                let exons = if chrom == "chr2" {
                    mirrored(&exons)
                } else {
                    exons
                };
                (exons, members)
            })
            .collect();
        assert_eq!(novel, [(vec![(1000, 1300), (1500, 1700)], 6)], "{chrom}");
    }
}

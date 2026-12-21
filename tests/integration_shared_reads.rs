//! Reads that fit several isoforms equally well.
//!
//! Most long reads are truncated at the 5' end, so a read often shows nothing that
//! separates the isoforms it is compatible with. Unique assignment used to give such a
//! read to the isoform with the nearest ends, which is the shortest one, and a few
//! bases of difference decided. It now shares those reads among the isoforms in
//! proportion to the reads that do tell them apart.

mod common;

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;
use std::process::{Command, Output};

use common::{assert_success, TestDir};

fn bed(name: &str, exons: &[(u32, u32)], gene: Option<&str>, score: u32) -> String {
    stranded_bed(name, exons, gene, score, '+')
}

fn stranded_bed(
    name: &str,
    exons: &[(u32, u32)],
    gene: Option<&str>,
    score: u32,
    strand: char,
) -> String {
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
        "chr1\t{start}\t{end}\t{name}\t{score}\t{strand}\t0\t0\t0\t{}\t{sizes}\t{starts}\tnone\tnone\tnone\t{frames}\t{kind}\t{}\tnone\tnone\n",
        exons.len(),
        gene.unwrap_or("none")
    )
}

fn reads(prefix: &str, count: usize, exons: &[(u32, u32)]) -> String {
    (0..count)
        .map(|index| bed(&format!("{prefix}{index:02}"), exons, None, 0))
        .collect()
}

fn write_inputs(label: &str, reference: &str, reads: &str) -> TestDir {
    let input = TestDir::new(label);
    fs::write(input.join("ref.bed"), reference).unwrap();
    fs::write(input.join("reads.bed"), reads).unwrap();
    input
}

fn flow(input: &Path, out: &Path, extra: &[&str]) -> Output {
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
    output
}

fn lines(path: &Path) -> Vec<String> {
    fs::read_to_string(path)
        .unwrap_or_else(|error| panic!("read {path:?}: {error}"))
        .lines()
        .filter(|line| !line.trim().is_empty())
        .map(str::to_owned)
        .collect()
}

const FULL: &[(u32, u32)] = &[(100, 200), (300, 400), (500, 600), (700, 800)];
const KEEP: &[(u32, u32)] = &[(100, 200), (300, 400), (500, 600)];
const SKIP: &[(u32, u32)] = &[(100, 200), (500, 600)];

#[test]
fn fragments_go_to_the_isoform_that_other_reads_identify() {
    // `frag` is an annotated two-exon transcript with its own acceptor, shown by one
    // read. Twenty reads inside the last exon fit it and `full` alike.
    let frag: &[(u32, u32)] = &[(500, 600), (704, 800)];
    let input = write_inputs(
        "shared-fragments",
        &(bed("full", FULL, Some("G"), 0) + &bed("frag", frag, Some("G"), 0)),
        &(reads("fragment", 20, &[(710, 800)])
            + &reads("complete", 10, FULL)
            + &reads("variant", 1, frag)),
    );
    let out = TestDir::new("shared-fragments-out");
    let output = flow(&input, &out, &[]);

    // The nearest ends gave all twenty fragments to `frag`. Ten reads identify `full`
    // and one identifies `frag`, so the fragments are now shared about ten to one.
    assert_eq!(
        lines(&out.join("s_isoform_count.csv")),
        ["gene,isoform_id,count", "G,frag,3", "G,full,28"]
    );
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains(
            "20 of 31 assigned read(s) fit several isoforms equally well and were shared among them in proportion to isoform abundance"
        ),
        "{stderr}"
    );
    // Reads that identify an isoform stay with it.
    for line in lines(&out.join("s_read_to_isoform.unique.tsv")) {
        let (read, isoform) = line.split_once('\t').unwrap();
        if read.starts_with("complete") {
            assert_eq!(isoform, "full", "{read}");
        }
        if read.starts_with("variant") {
            assert_eq!(isoform, "frag", "{read}");
        }
    }
}

fn skipped_exon_inputs() -> TestDir {
    // `skip` lacks the middle exon; only reads reaching it tell the two apart.
    write_inputs(
        "shared-skip",
        &(bed("keep", KEEP, Some("G"), 0) + &bed("skip", SKIP, Some("G"), 0)),
        &(reads("shows_keep", 6, &[(350, 400), (500, 600)])
            + &reads("shows_skip", 2, &[(150, 200), (500, 600)])
            + &reads("fragment", 8, &[(520, 600)])),
    )
}

#[test]
fn two_expressed_isoforms_share_the_reads_that_fit_both() {
    let input = skipped_exon_inputs();
    let out = TestDir::new("shared-skip-out");
    flow(&input, &out, &[]);
    // Six to two among the reads that can tell, so six to two among the eight that
    // cannot. All eight used to go to `keep`.
    assert_eq!(
        lines(&out.join("s_isoform_count.csv")),
        ["gene,isoform_id,count", "G,keep,12", "G,skip,4"]
    );
    let mapping = fs::read(out.join("s_read_to_isoform.unique.tsv")).unwrap();

    // The same reads go to the same isoforms in a second run and in a recount.
    let again = TestDir::new("shared-skip-again");
    flow(&input, &again, &[]);
    assert_eq!(
        fs::read(again.join("s_read_to_isoform.unique.tsv")).unwrap(),
        mapping
    );
    let recount = Command::new(env!("CARGO_BIN_EXE_trackcluster"))
        .args(["flow", "--count-only", "--prefix", "s", "--threads", "1"])
        .args(["--heartbeat-seconds", "0"])
        .arg("--reference")
        .arg(input.join("ref.bed"))
        .arg("--output-root")
        .arg(&*out)
        .output()
        .unwrap();
    assert_success(&recount, "recount");
    assert_eq!(
        fs::read(out.join("s_read_to_isoform.unique.tsv")).unwrap(),
        mapping
    );

    let provenance = fs::read_to_string(out.join("s_unique_assignment.provenance.tsv")).unwrap();
    for row in [
        "fit_ranking\tsplice_evidence,splice_site_distance,intron_overhang,three_prime_end,five_prime_overhang\n",
        "reads_fitting_several_isoforms\tshared_in_proportion_to_isoform_abundance\n",
        "complete_read_weight\t50\n",
        "sl_evidence_sw_score\tnone\n",
    ] {
        assert!(provenance.contains(row), "missing {row:?} in {provenance}");
    }
}

/// The unique mapping as read -> isoform.
/// Exons given for the plus strand as they are, or mirrored about 10,000 onto the minus
/// strand: the same transcript read the other way.
fn mirrored_for(strand: char, exons: &[(u32, u32)]) -> Vec<(u32, u32)> {
    if strand == '-' {
        exons
            .iter()
            .rev()
            .map(|&(start, end)| (10_000 - end, 10_000 - start))
            .collect()
    } else {
        exons.to_vec()
    }
}

#[test]
fn reads_left_over_go_to_equal_isoforms_in_turn_and_alike_on_either_strand() {
    // Two isoforms are made from reads, each with one of two second exons, from six
    // full-length reads each, so they share alike. Two annotated transcripts start
    // later, and no read begins where they do. The other 15 reads are fragments that
    // show neither second exon: 7 fit the two isoforms alone, 5 fit the first later
    // start as well, and 3 fit all four.
    const TAIL: [(u32, u32); 4] = [(500, 600), (700, 800), (900, 1000), (1100, 1200)];
    let with_tail = |head: &[(u32, u32)], tail: &[(u32, u32)]| [head, tail].concat();
    let early = with_tail(&[(100, 200), (300, 340)], &TAIL);
    let late = with_tail(&[(100, 200), (360, 400)], &TAIL);
    let later_a = with_tail(&[(530, 600)], &TAIL[1..]);
    let later_b = with_tail(&[(730, 800)], &TAIL[2..]);

    // What a run on one strand gives, with the exons of the isoforms turned back to the
    // plus strand: the reads counted for every isoform, and the isoform of every read.
    type Exons = Vec<(u32, u32)>;
    let run = |strand: char| -> (BTreeMap<Exons, usize>, BTreeMap<String, Exons>) {
        let row = |name: &str, exons: &[(u32, u32)], gene: Option<&str>| {
            stranded_bed(name, &mirrored_for(strand, exons), gene, 0, strand)
        };
        let copies = |prefix: &str, count: usize, exons: &[(u32, u32)]| -> String {
            (0..count)
                .map(|index| row(&format!("{prefix}{index:02}"), exons, None))
                .collect()
        };
        let label = if strand == '-' { "minus" } else { "plus" };
        let input = write_inputs(
            &format!("shared-odd-{label}"),
            &(row("later_a", &later_a, Some("G")) + &row("later_b", &later_b, Some("G"))),
            &(copies("early", 6, &early)
                + &copies("late", 6, &late)
                // Begins 25 bases before the first later start: past its 5' end.
                + &copies("fits_two", 7, &with_tail(&[(505, 600)], &TAIL[1..]))
                // Begins 30 bases inside the first later start, and before the second.
                + &copies("fits_three", 5, &with_tail(&[(560, 600)], &TAIL[1..]))
                // Begins 30 bases inside the second later start.
                + &copies("fits_four", 3, &with_tail(&[(760, 800)], &TAIL[2..]))),
        );
        let out = TestDir::new(&format!("shared-odd-{label}-out"));
        flow(&input, &out, &[]);

        let mut exons_of: BTreeMap<String, Exons> = BTreeMap::new();
        for line in lines(&out.join("s_isoform.bed")) {
            let fields: Vec<&str> = line.split('\t').collect();
            let start: u32 = fields[1].parse().unwrap();
            let numbers = |field: &str| -> Vec<u32> {
                field
                    .split(',')
                    .filter(|number| !number.is_empty())
                    .map(|number| number.parse().unwrap())
                    .collect()
            };
            let exons: Exons = numbers(fields[11])
                .iter()
                .zip(numbers(fields[10]))
                .map(|(offset, size)| (start + offset, start + offset + size))
                .collect();
            exons_of.insert(fields[3].to_owned(), mirrored_for(strand, &exons));
        }
        let mut counted: BTreeMap<Exons, usize> = BTreeMap::new();
        let mut isoform_of: BTreeMap<String, Exons> = BTreeMap::new();
        for (read, isoform) in unique_mapping(&out) {
            let exons = exons_of[&isoform].clone();
            *counted.entry(exons.clone()).or_default() += 1;
            isoform_of.insert(read, exons);
        }
        assert_eq!(shared_rows(&out).len(), 15, "{label}");
        (counted, isoform_of)
    };

    let (counted, isoform_of) = run('+');
    // Each of the three classes of fragments leaves one read over. All three went to
    // the same isoform: 15 reads and 12. The annotated transcripts receive none.
    let isoforms: Vec<&Exons> = counted.keys().collect();
    assert_eq!(isoforms, [&early, &late], "{counted:?}");
    let mut sizes: Vec<usize> = counted.values().copied().collect();
    sizes.sort_unstable();
    assert_eq!(sizes, [13, 14], "{counted:?}");
    assert_eq!(isoform_of.len(), 27);

    // An isoform made from reads has its coordinates in its name, and of these two
    // names the other one comes first when the gene lies on the minus strand. While
    // ties went by name, the other isoform had the 15 reads there, and each of the 15
    // fragments was counted for the other isoform.
    let (counted_on_minus, isoform_on_minus) = run('-');
    assert_eq!(counted_on_minus, counted);
    assert_eq!(isoform_on_minus, isoform_of);
}

fn unique_mapping(out: &Path) -> BTreeMap<String, String> {
    lines(&out.join("s_read_to_isoform.unique.tsv"))
        .iter()
        .map(|line| {
            let (read, isoform) = line.split_once('\t').unwrap();
            (read.to_owned(), isoform.to_owned())
        })
        .collect()
}

/// The rows of the shared-reads list after its header.
fn shared_rows(out: &Path) -> Vec<Vec<String>> {
    let report = lines(&out.join("s_shared_reads.tsv"));
    assert_eq!(report[0], "read_id\tgene\tisoform_id\tisoforms_fit");
    report[1..]
        .iter()
        .map(|line| line.split('\t').map(str::to_owned).collect())
        .collect()
}

#[test]
fn the_shared_reads_are_listed_with_the_isoform_each_was_given() {
    let input = skipped_exon_inputs();
    let out = TestDir::new("shared-list-out");
    let output = flow(&input, &out, &[]);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("s_shared_reads.tsv"), "{stderr}");

    let mapping = unique_mapping(&out);
    let shared = shared_rows(&out);
    // The eight fragments, in read order, each with the isoform the mapping gives it.
    assert_eq!(
        shared.iter().map(|row| row[0].clone()).collect::<Vec<_>>(),
        (0..8)
            .map(|index| format!("fragment{index:02}"))
            .collect::<Vec<_>>()
    );
    for row in &shared {
        assert_eq!(row[1], "G");
        assert_eq!(row[2], mapping[&row[0]]);
        assert_eq!(row[3], "2");
    }
    // Two of them were given to `skip`, six to `keep`.
    assert_eq!(shared.iter().filter(|row| row[2] == "skip").count(), 2);

    // Every other assigned read shows which isoform it comes from.
    let listed: Vec<&String> = shared.iter().map(|row| &row[0]).collect();
    for (read, isoform) in &mapping {
        if !listed.contains(&read) {
            assert!(read.starts_with(&format!("shows_{isoform}")), "{read}");
        }
    }
    assert_eq!(mapping.len() - shared.len(), 8);
}

#[test]
fn the_list_is_header_only_when_every_read_identifies_its_isoform() {
    let input = write_inputs(
        "shared-none",
        &(bed("keep", KEEP, Some("G"), 0) + &bed("skip", SKIP, Some("G"), 0)),
        &(reads("shows_keep", 3, &[(350, 400), (500, 600)])
            + &reads("shows_skip", 2, &[(150, 200), (500, 600)])),
    );
    let out = TestDir::new("shared-none-out");
    let output = flow(&input, &out, &[]);
    assert_eq!(shared_rows(&out), Vec::<Vec<String>>::new());
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(!stderr.contains("fit several isoforms"), "{stderr}");
}

#[test]
fn the_list_follows_the_assignment_mode_and_survives_a_recount() {
    let input = skipped_exon_inputs();
    let out = TestDir::new("shared-mode-out");
    flow(&input, &out, &[]);
    let list = out.join("s_shared_reads.tsv");
    let first = fs::read(&list).unwrap();
    let evidence = out.join("s_assignment_evidence.tsv");
    let original = fs::read(&evidence).unwrap();

    let recount = |mode: &str| {
        let output = Command::new(env!("CARGO_BIN_EXE_trackcluster"))
            .args(["flow", "--count-only", "--prefix", "s", "--threads", "1"])
            .args(["--heartbeat-seconds", "0", "--assignment-mode", mode])
            .arg("--reference")
            .arg(input.join("ref.bed"))
            .arg("--output-root")
            .arg(&*out)
            .output()
            .unwrap();
        assert_success(&output, &format!("recount {mode}"));
    };
    // Fractional counting gives no read a single isoform, so there is no list.
    recount("fractional");
    assert!(!list.exists());
    assert!(!evidence.exists());
    recount("unique");
    assert_eq!(fs::read(&list).unwrap(), first);
    assert_eq!(fs::read(&evidence).unwrap(), original);
}

#[test]
fn poly_a_tails_can_be_summarised_without_the_shared_reads() {
    let input = skipped_exon_inputs();
    let out = TestDir::new("shared-polya-out");
    flow(&input, &out, &[]);
    let mapping = unique_mapping(&out);
    let shared: Vec<String> = shared_rows(&out)
        .into_iter()
        .map(|row| row[0].clone())
        .collect();

    // The mapping without the shared reads, as the documented awk command writes it.
    let identified = input.join("identified.tsv");
    fs::write(
        &identified,
        mapping
            .iter()
            .filter(|(read, _)| !shared.contains(read))
            .map(|(read, isoform)| format!("{read}\t{isoform}\n"))
            .collect::<String>(),
    )
    .unwrap();
    let tails = input.join("polya.tsv");
    fs::write(
        &tails,
        "readname\tcontig\tposition\tleader_start\tadapter_start\tpolya_start\ttranscript_start\tread_rate\tpolya_length\tqc_tag\n"
            .to_owned()
            + &mapping
                .keys()
                .map(|read| format!("{read}\tchr1\t500\t0\t1\t2\t3\t100.0\t80.0\tPASS\n"))
                .collect::<String>(),
    )
    .unwrap();

    let assigned_reads = |read_to_isoform: &Path, label: &str| -> Vec<(String, String)> {
        let prefix = input.join(label);
        let output = Command::new(env!("CARGO_BIN_EXE_trackcluster"))
            .args(["polya-aggregate", "--sample", "S1", "--nanopolish"])
            .arg(&tails)
            .arg("--isoforms")
            .arg(out.join("s_isoform.bed"))
            .arg("--read-to-isoform")
            .arg(read_to_isoform)
            .arg("--out")
            .arg(&prefix)
            .output()
            .unwrap();
        assert_success(&output, label);
        let table = lines(&input.join(format!("{label}.isoform_polya.tsv")));
        let header: Vec<&str> = table[0].split('\t').collect();
        let column = |name: &str| header.iter().position(|field| *field == name).unwrap();
        table[1..]
            .iter()
            .map(|line| {
                let fields: Vec<&str> = line.split('\t').collect();
                (
                    fields[column("isoform_id")].to_owned(),
                    fields[column("assigned_reads")].to_owned(),
                )
            })
            .collect()
    };
    let pair = |isoform: &str, reads: &str| (isoform.to_owned(), reads.to_owned());
    assert_eq!(
        assigned_reads(&out.join("s_read_to_isoform.unique.tsv"), "all"),
        [pair("keep", "12"), pair("skip", "4")]
    );
    // Only the reads that show their isoform remain.
    assert_eq!(
        assigned_reads(&identified, "identified"),
        [pair("keep", "6"), pair("skip", "2")]
    );
}

#[test]
fn every_sample_gets_its_share_of_the_shared_reads() {
    // Two samples with the same mix. Dealing shared reads out in read-name order
    // would hand one sample all of the minor isoform's share.
    let input = TestDir::new("shared-samples");
    fs::write(
        input.join("ref.bed"),
        bed("keep", KEEP, Some("G"), 0) + &bed("skip", SKIP, Some("G"), 0),
    )
    .unwrap();
    for sample in ["S1", "S2"] {
        fs::write(
            input.join(format!("{sample}.bed")),
            reads(
                &format!("{sample}_shows_keep"),
                3,
                &[(350, 400), (500, 600)],
            ) + &reads(
                &format!("{sample}_shows_skip"),
                1,
                &[(150, 200), (500, 600)],
            ) + &reads(&format!("{sample}_fragment"), 20, &[(520, 600)]),
        )
        .unwrap();
    }
    fs::write(
        input.join("samples.tsv"),
        "sample\tgroup\treads\nS1\ta\tS1.bed\nS2\tb\tS2.bed\n",
    )
    .unwrap();
    let out = TestDir::new("shared-samples-out");
    let output = Command::new(env!("CARGO_BIN_EXE_trackcluster"))
        .args(["flow", "--prefix", "s", "--threads", "1"])
        .args(["--heartbeat-seconds", "0", "--manifest"])
        .arg(input.join("samples.tsv"))
        .arg("--reference")
        .arg(input.join("ref.bed"))
        .arg("--output-root")
        .arg(&*out)
        .output()
        .unwrap();
    assert_success(&output, "manifest flow");

    // In each sample 3 reads show `keep` and 1 shows `skip`, so the 20 fragments
    // are shared 15 to 5 independently in each sample.
    assert_eq!(
        lines(&out.join("s_isoform_count.csv")),
        ["gene,isoform_id,count", "G,keep,36", "G,skip,12"]
    );
    let matrix: BTreeMap<String, (f64, f64)> = lines(&out.join("s.isoform_counts.matrix.tsv"))
        .iter()
        .skip(1)
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            (
                fields[1].to_owned(),
                (fields[2].parse().unwrap(), fields[3].parse().unwrap()),
            )
        })
        .collect();
    let (skip_s1, skip_s2) = matrix["skip"];
    assert_eq!(skip_s1 + skip_s2, 12.0);
    assert_eq!((skip_s1, skip_s2), (6.0, 6.0));
    let (keep_s1, keep_s2) = matrix["keep"];
    assert_eq!(keep_s1 + skip_s1, 24.0);
    assert_eq!(keep_s2 + skip_s2, 24.0);
}

#[test]
fn sl_evidence_keeps_reads_with_their_isoform_in_flow_and_recount() {
    // 400 reads show the annotated isoform. Three reads start inside its second exon
    // and carry SL evidence (BED score 20), so clustering keeps their start as an
    // isoform of its own. Three complete copies are too few to outweigh 400 reads by
    // abundance: they are fewer than one read in fifty. The evidence itself has to
    // keep them there.
    let later_start: &[(u32, u32)] = &[(320, 400), (500, 600)];
    let sl_reads: String = (0..3)
        .map(|index| bed(&format!("sl{index}"), later_start, None, 20))
        .collect();
    let input = write_inputs(
        "shared-sl",
        &bed("long", KEEP, Some("G"), 0),
        &(reads("shows_long", 400, &[(150, 200), (300, 400), (500, 600)]) + &sl_reads),
    );
    let counts = |out: &Path| -> Vec<String> {
        lines(&out.join("s_isoform_count.csv"))
            .iter()
            .skip(1)
            .map(|line| line.rsplit(',').next().unwrap().to_owned())
            .collect()
    };

    let out = TestDir::new("shared-sl-out");
    flow(&input, &out, &["--sw-score", "11"]);
    assert_eq!(counts(&out), ["400", "3"]);
    let sl_isoform = lines(&out.join("s_read_to_isoform.unique.tsv"))
        .iter()
        .find(|line| line.starts_with("sl0\t"))
        .unwrap()
        .to_owned();
    assert!(sl_isoform.ends_with("320-400;500-600"), "{sl_isoform}");

    // A recount that does not repeat --sw-score still uses the cutoff the gene was
    // clustered with.
    let recount = Command::new(env!("CARGO_BIN_EXE_trackcluster"))
        .args(["count", "--prefix", "s", "--reference"])
        .arg(input.join("ref.bed"))
        .arg("--output-root")
        .arg(&*out)
        .output()
        .unwrap();
    assert_success(&recount, "count --output-root");
    assert_eq!(counts(&out), ["400", "3"]);
    let provenance = fs::read_to_string(out.join("s_unique_assignment.provenance.tsv")).unwrap();
    assert!(
        provenance.contains("sl_evidence_sw_score\t11\n"),
        "{provenance}"
    );

    // Without SL evidence the same three reads are fragments of the long isoform.
    let plain = TestDir::new("shared-sl-plain");
    flow(&input, &plain, &[]);
    assert_eq!(counts(&plain), ["403"]);
}

#[test]
fn a_recount_keeps_the_offsets_of_its_run() {
    // `short` and `long` differ by 60 bp at their 3' end. Four reads end between the two,
    // nearer to `short`: a 3' offset of 0 gives it all four, and 30 makes both ends as
    // near. Two reads start 10 bp inside the intron: they are counted with a junction
    // offset of 15, but not with 3.
    let input = write_inputs(
        "recount-offsets",
        &(bed("short", &[(1000, 1200), (2000, 2600)], Some("G"), 0)
            + &bed("long", &[(1000, 1200), (2000, 2660)], Some("G"), 0)),
        &(reads("shows_short", 6, &[(1050, 1200), (2000, 2600)])
            + &reads("shows_long", 6, &[(1050, 1200), (2000, 2660)])
            + &reads("between", 4, &[(1100, 1200), (2000, 2620)])
            + &reads("intron", 2, &[(1990, 2600)])),
    );
    let out = TestDir::new("recount-offsets-out");
    let check = |[short, long]: [u32; 2], [junction, three_prime]: [u32; 2]| {
        assert_eq!(
            lines(&out.join("s_isoform_count.csv")),
            [
                "gene,isoform_id,count".to_owned(),
                format!("G,long,{long}"),
                format!("G,short,{short}"),
            ]
        );
        let provenance = lines(&out.join("s_unique_assignment.provenance.tsv"));
        for row in [
            format!("unique_assignment_junction_offset\t{junction}"),
            format!("unique_assignment_three_prime_offset\t{three_prime}"),
        ] {
            assert!(
                provenance.contains(&row),
                "missing {row:?} in {provenance:?}"
            );
        }
    };

    let junction = "--unique-assignment-junction-offset";
    let three_prime = "--unique-assignment-3prime-offset";
    flow(&input, &out, &[junction, "3", three_prime, "0"]);
    check([10, 6], [3, 0]);

    for command in [&["count"][..], &["flow", "--count-only"]] {
        let recount = |offsets: &[&str]| {
            let output = Command::new(env!("CARGO_BIN_EXE_trackcluster"))
                .args(command)
                .args(["--prefix", "s", "--reference"])
                .arg(input.join("ref.bed"))
                .arg("--output-root")
                .arg(&*out)
                .args(offsets)
                .output()
                .unwrap();
            assert_success(&output, &format!("{command:?} {offsets:?}"));
        };
        recount(&[]);
        check([10, 6], [3, 0]);
        // A given offset is used, and the other one is still that of the run.
        recount(&[three_prime, "30"]);
        check([8, 8], [3, 30]);
        recount(&[junction, "15"]);
        check([12, 6], [15, 0]);
    }
}

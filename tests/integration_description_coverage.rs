//! Which catalog isoforms the description files cover, and what they say.
//!
//! `_desc.txt`, `_class4.txt` and `_class12.txt` compare an isoform with the annotated
//! transcripts of its gene. Three kinds of isoform fell outside that comparison:
//!
//! - an isoform of a gene found by `--find-novel-genes` has no reference, and had no
//!   row in any of the files. It now has a `novel_gene` row;
//! - an isoform that junction clustering keeps for a supported splice site a few bases
//!   from an annotated one was described as spliced like the reference. It is now an
//!   alternative splice site (`new_junction`);
//! - an isoform with a reference's splice chain whose length differs by under 5% is not
//!   a Figure 2 event and has no `class12` row. That is unchanged and deliberate; the
//!   run log now says how many isoforms and reads this concerns.

mod common;

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;
use std::process::{Command, Output};

use common::{assert_success, TestDir};

/// The annotated transcript of the gene the tests below add reads to.
const REFERENCE: &[(u32, u32)] = &[(1000, 1200), (1400, 1600), (1800, 2600)];

/// One BED record. On the minus strand the exons are mirrored about position 6000 and
/// put on `chr2`, so both strands hold the same transcript.
fn record(name: &str, minus: bool, exons: &[(u32, u32)], gene: Option<&str>) -> String {
    let mut exons = exons.to_vec();
    if minus {
        exons = exons.iter().map(|&(s, e)| (6000 - e, 6000 - s)).collect();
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

/// Reads with the same exons: a name prefix, how many, and the exons.
type ReadGroup<'a> = (&'a str, usize, &'a [(u32, u32)]);

/// The reference on both strands (`refP` in gene `GP`, `refM` in gene `GM`), and on each
/// strand the reads of every group.
fn write_inputs(label: &str, groups: &[ReadGroup<'_>]) -> TestDir {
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
        for (prefix, count, exons) in groups {
            for index in 0..*count {
                reads += &record(&format!("{prefix}{tag}{index}"), minus, exons, None);
            }
        }
    }
    fs::write(input.join("ref.bed"), reference).unwrap();
    fs::write(input.join("reads.bed"), reads).unwrap();
    input
}

fn flow(input: &Path, out: &Path, extra: &[&str]) -> Output {
    let mut command = Command::new(env!("CARGO_BIN_EXE_trackcluster"));
    command
        .args(["flow", "--prefix", "s", "--threads", "1"])
        .args(["--heartbeat-seconds", "0", "--max-reads-per-gene", "0"])
        .arg("--reference")
        .arg(input.join("ref.bed"))
        .arg("--output-root")
        .arg(out);
    if !extra.contains(&"--count-only") {
        command.arg("--reads").arg(input.join("reads.bed"));
    }
    let output = command.args(extra).output().unwrap();
    assert_success(&output, &format!("flow {extra:?}"));
    output
}

/// The data rows of a description file, as `isoform_id` -> remaining columns.
fn rows(path: &Path) -> BTreeMap<String, Vec<String>> {
    let text = fs::read_to_string(path).unwrap_or_else(|error| panic!("read {path:?}: {error}"));
    let mut lines = text.lines();
    assert!(
        lines
            .next()
            .unwrap()
            .starts_with("#schema\ttrackcluster-description-v2\t"),
        "{path:?}"
    );
    assert!(
        lines.next().unwrap().starts_with("isoform_id\t"),
        "{path:?}"
    );
    let mut out = BTreeMap::new();
    for line in lines {
        let mut fields = line.split('\t').map(str::to_owned);
        let isoform_id = fields.next().unwrap();
        assert!(
            out.insert(isoform_id.clone(), fields.collect()).is_none(),
            "{isoform_id} has two rows in {path:?}"
        );
    }
    out
}

/// Catalog isoforms as `(chromosome, isoform_id, annotated)`.
fn catalog(out: &Path) -> Vec<(String, String, bool)> {
    fs::read_to_string(out.join("s_isoform.bed"))
        .unwrap()
        .lines()
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            (
                fields[0].to_owned(),
                fields[3].to_owned(),
                fields[16] == "isoform_anno",
            )
        })
        .collect()
}

/// The one read-derived isoform on each strand's chromosome.
fn read_derived(out: &Path) -> Vec<(String, String)> {
    let mut found: Vec<(String, String)> = catalog(out)
        .into_iter()
        .filter(|(_, _, annotated)| !annotated)
        .map(|(chrom, isoform_id, _)| (chrom, isoform_id))
        .collect();
    found.sort();
    assert_eq!(
        found
            .iter()
            .map(|(chrom, _)| chrom.as_str())
            .collect::<Vec<_>>(),
        ["chr1", "chr2"],
        "expected one read-derived isoform per strand"
    );
    found
}

#[test]
fn an_isoform_of_a_discovered_gene_has_a_novel_gene_row_in_every_file() {
    // Three reads of the annotated gene, and five spliced reads far from any gene.
    let input = write_inputs(
        "description-novel",
        &[
            ("known", 3, REFERENCE),
            ("novel", 5, &[(4000, 4100), (4300, 4500)]),
        ],
    );
    let out = TestDir::new("description-novel-out");
    let output = flow(&input, &out, &["--find-novel-genes"]);

    let novel = read_derived(&out);
    let (desc, class4, class12) = (
        rows(&out.join("s_desc.txt")),
        rows(&out.join("s_class4.txt")),
        rows(&out.join("s_class12.txt")),
    );
    for (chrom, isoform_id) in &novel {
        assert!(isoform_id.starts_with("tc_novel_v1:"), "{isoform_id}");
        let description = &desc[isoform_id];
        assert_eq!(description[0], "none", "{chrom}: reference_id");
        assert!(
            description[1].starts_with("NOVEL_"),
            "{chrom}: {description:?}"
        );
        assert_eq!(description[2..], ["No reference.", "No reference."]);
        assert_eq!(class4[isoform_id], ["no_reference"], "{chrom}");
        assert_eq!(class12[isoform_id], ["novel_gene"], "{chrom}");
    }
    // Every catalog isoform is in every file, so the log has nothing to report.
    for (_, isoform_id, _) in catalog(&out) {
        for (name, table) in [("desc", &desc), ("class4", &class4), ("class12", &class12)] {
            assert!(
                table.contains_key(&isoform_id),
                "{isoform_id} not in {name}"
            );
        }
    }
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(!stderr.contains("have no class12 row"), "{stderr}");

    // A recount writes the same rows again.
    let before = fs::read(out.join("s_class12.txt")).unwrap();
    fs::remove_file(out.join("s_class12.txt")).unwrap();
    flow(&input, &out, &["--count-only"]);
    assert_eq!(fs::read(out.join("s_class12.txt")).unwrap(), before);

    // Without discovery the reads are not in the catalog and the value is never written.
    let plain = TestDir::new("description-novel-plain-out");
    flow(&input, &plain, &[]);
    assert!(catalog(&plain).iter().all(|(_, _, annotated)| *annotated));
    for name in ["s_desc.txt", "s_class4.txt", "s_class12.txt"] {
        let text = fs::read_to_string(plain.join(name)).unwrap();
        assert!(!text.contains("novel_gene") && !text.contains("no_reference"));
    }
}

#[test]
fn an_isoform_kept_for_a_nearby_splice_site_is_an_alternative_splice_site() {
    // Eight reads use an acceptor six bases from the annotated one. Junction clustering
    // keeps them as an isoform of their own because the site has enough reads.
    let input = write_inputs(
        "description-near-site",
        &[
            ("annotated", 3, REFERENCE),
            ("near", 8, &[(1000, 1200), (1406, 1600), (1800, 2600)]),
        ],
    );
    let out = TestDir::new("description-near-site-out");
    let output = flow(&input, &out, &[]);

    let (desc, class4, class12) = (
        rows(&out.join("s_desc.txt")),
        rows(&out.join("s_class4.txt")),
        rows(&out.join("s_class12.txt")),
    );
    for (chrom, isoform_id) in read_derived(&out) {
        let reference = if chrom == "chr1" { "refP" } else { "refM" };
        // It used to be described as spliced like the reference, with no class12 row.
        assert_eq!(class12[&isoform_id], ["new_junction"], "{chrom}");
        assert_eq!(class4[&isoform_id], ["new_junction"], "{chrom}");
        let description = &desc[&isoform_id];
        assert_eq!(description[0], reference, "{chrom}");
        assert_eq!(
            description[2..],
            ["Exon miss: exon 2 to 2", "Exon extra: exon 2 to 2"],
            "{chrom}"
        );
    }
    for reference in ["refP", "refM"] {
        assert_eq!(class12[reference], ["reference"]);
        assert_eq!(desc[reference][2..], ["No miss exon.", "No extra exon."]);
    }
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(!stderr.contains("have no class12 row"), "{stderr}");
}

#[test]
fn an_isoform_within_five_percent_of_its_reference_has_no_class12_row_and_the_log_says_so() {
    // Six reads end 55 bases early: the reference's splice chain, and 4.6% shorter.
    // Clustering keeps them for their own 3' end, and Figure 2I asks for 5%.
    let within: &[(u32, u32)] = &[(1000, 1200), (1400, 1600), (1800, 2545)];
    let input = write_inputs(
        "description-within",
        &[("annotated", 3, REFERENCE), ("early", 6, within)],
    );
    let out = TestDir::new("description-within-out");
    let output = flow(&input, &out, &[]);

    let (desc, class4, class12) = (
        rows(&out.join("s_desc.txt")),
        rows(&out.join("s_class4.txt")),
        rows(&out.join("s_class12.txt")),
    );
    for (chrom, isoform_id) in read_derived(&out) {
        let reference = if chrom == "chr1" { "refP" } else { "refM" };
        assert!(!class12.contains_key(&isoform_id), "{chrom}");
        assert_eq!(class4[&isoform_id], [format!("all_matched_<_{reference}")]);
        assert_eq!(
            desc[&isoform_id],
            [
                reference,
                &format!("G{}", &reference[3..]),
                "No miss exon.",
                "No extra exon."
            ]
        );
    }
    assert_eq!(class12.len(), 2);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains(
            "flow: 2 of 4 isoform(s), holding 12 read(s), have no class12 row: \
matched_splice_chain_within_5_percent=2 (12 reads)"
        ),
        "{stderr}"
    );

    // At 100 bases (8.3%) the same isoform is a missing UTR, and nothing is reported.
    let beyond: &[(u32, u32)] = &[(1000, 1200), (1400, 1600), (1800, 2500)];
    let input = write_inputs(
        "description-beyond",
        &[("annotated", 3, REFERENCE), ("early", 6, beyond)],
    );
    let out = TestDir::new("description-beyond-out");
    let output = flow(&input, &out, &[]);
    let class12 = rows(&out.join("s_class12.txt"));
    for (chrom, isoform_id) in read_derived(&out) {
        assert_eq!(class12[&isoform_id], ["full_matched<"], "{chrom}");
    }
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(!stderr.contains("have no class12 row"), "{stderr}");
}

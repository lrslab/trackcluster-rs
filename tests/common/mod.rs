//! Reused by separate integration binaries, each using part of this module.
#![allow(dead_code)]

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

#[path = "../../src/test_support/dir.rs"]
mod dir;
pub use dir::TestDir;

pub fn trackcluster() -> Command {
    Command::new(env!("CARGO_BIN_EXE_trackcluster"))
}

#[track_caller]
pub fn run_trackcluster(args: &[&str]) -> Output {
    trackcluster()
        .args(args)
        .output()
        .unwrap_or_else(|e| panic!("run trackcluster {args:?}: {e}"))
}

/// Assert subprocess success while retaining both output streams in failure diagnostics.
pub fn assert_success(output: &Output, context: &str) {
    assert!(
        output.status.success(),
        "{context} failed with {}\nstdout:\n{}\nstderr:\n{}",
        output.status,
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
}

/// A bigGenePred row on the plus strand of chr1: an isoform of `gene`, or a read.
pub fn bed_row(name: &str, exons: &[(u32, u32)], gene: Option<&str>, score: u32) -> String {
    scored_bed("chr1", "+", name, exons, gene, score)
}

pub fn bed(name: &str, exons: &[(u32, u32)], gene: Option<&str>) -> String {
    bed_row(name, exons, gene, 0)
}

pub fn bed_on(
    chrom: &str,
    strand: &str,
    name: &str,
    exons: &[(u32, u32)],
    gene: Option<&str>,
) -> String {
    scored_bed(chrom, strand, name, exons, gene, 0)
}

pub fn scored_bed(
    chrom: &str,
    strand: impl std::fmt::Display,
    name: &str,
    exons: &[(u32, u32)],
    gene: Option<&str>,
    score: u32,
) -> String {
    let start = exons[0].0;
    let end = exons.last().unwrap().1;
    let sizes: String = exons.iter().map(|(s, e)| format!("{},", e - s)).collect();
    let starts: String = exons
        .iter()
        .map(|(s, _)| format!("{},", s - start))
        .collect();
    let kind = match gene {
        Some(_) => "isoform_anno",
        None => "nanopore_read",
    };
    format!(
        "{chrom}\t{start}\t{end}\t{name}\t{score}\t{strand}\t0\t0\t0\t{}\t{sizes}\t{starts}\tnone\tnone\tnone\t{}\t{kind}\t{}\tnone\tnone\n",
        exons.len(),
        "-1,".repeat(exons.len()),
        gene.unwrap_or("none")
    )
}

pub fn reads(prefix: &str, count: usize, exons: &[(u32, u32)]) -> String {
    (0..count)
        .map(|index| bed(&format!("{prefix}{index}"), exons, None))
        .collect()
}

pub fn write_inputs(label: &str, reference: &str, reads: &str) -> TestDir {
    let input = TestDir::new(label);
    fs::write(input.join("ref.bed"), reference).unwrap();
    fs::write(input.join("reads.bed"), reads).unwrap();
    input
}

pub fn column(path: &Path, index: usize) -> Vec<String> {
    nonempty_lines(path)
        .iter()
        .map(|line| line.split('\t').nth(index).unwrap().to_owned())
        .collect()
}

/// Reads that are counted correctly only with the option their isoforms were clustered with.
pub struct ClusteringOption {
    pub name: &'static str,
    pub value: &'static str,
    pub reference: String,
    pub reads: String,
    /// The count of each isoform when counting is not given the option.
    pub counts_without: &'static [&'static str],
    /// The count of each isoform when it is.
    pub counts_with: &'static [&'static str],
    /// The row that then states it in the provenance file.
    pub provenance: &'static str,
}

/// The two clustering options that unique assignment depends on.
pub fn clustering_options() -> [ClusteringOption; 2] {
    let copies = |name: &str, count: usize, exons: &[(u32, u32)], score: u32| -> String {
        (0..count)
            .map(|index| bed_row(&format!("{name}{index}"), exons, None, score))
            .collect()
    };
    [
        // Three reads without introns end 80 bp past the isoform.
        ClusteringOption {
            name: "--same-junction-3prime-offset",
            value: "100",
            reference: bed_row("only", &[(1000, 1200), (2000, 2600)], Some("G"), 0),
            reads: copies("spliced", 6, &[(1050, 1200), (2000, 2600)], 0)
                + &copies("past_end", 3, &[(2300, 2680)], 0),
            counts_without: &["6"],
            counts_with: &["9"],
            provenance: "same_junction_three_prime_offset\t100",
        },
        // Three reads start later than the others and carry SL evidence (BED score 20),
        // so clustering makes them an isoform of their own.
        ClusteringOption {
            name: "--sw-score",
            value: "11",
            reference: bed_row("long", &[(100, 200), (300, 400), (500, 600)], Some("G"), 0),
            reads: copies("long", 400, &[(150, 200), (300, 400), (500, 600)], 0)
                + &copies("sl", 3, &[(320, 400), (500, 600)], 20),
            counts_without: &["403", "0"],
            counts_with: &["400", "3"],
            provenance: "sl_evidence_sw_score\t11",
        },
    ]
}

/// A reference `flow` accepts, and how many records had to be repaired for that.
///
/// Legacy references written by the Python tools can end a record's last block one base
/// past the transcript end, which the parser rejects. That one repair, documented as the
/// lenient BED rule of `validate-bed --lenient`, is applied to a copy in `work`: the
/// block is shortened by the one base. Anything else is left for `flow` to reject.
pub fn usable_reference(reference: &Path, work: &Path) -> (PathBuf, usize) {
    let text = fs::read_to_string(reference).unwrap();
    let mut repaired = 0usize;
    let mut out = String::with_capacity(text.len());
    for line in text.lines() {
        let mut fields: Vec<String> = line.split('\t').map(str::to_owned).collect();
        if fields.len() >= 12 {
            let number = |field: &str| field.parse::<u64>().ok();
            let list = |field: &str| -> Option<Vec<u64>> {
                field
                    .trim_end_matches(',')
                    .split(',')
                    .map(|value| value.parse::<u64>().ok())
                    .collect()
            };
            if let (Some(start), Some(end), Some(mut sizes), Some(starts)) = (
                number(&fields[1]),
                number(&fields[2]),
                list(&fields[10]),
                list(&fields[11]),
            ) {
                if let (Some(size), Some(offset)) = (sizes.last_mut(), starts.last()) {
                    if start + offset + *size == end + 1 && *size > 1 {
                        *size -= 1;
                        repaired += 1;
                        fields[10] = sizes.iter().map(|size| format!("{size},")).collect();
                    }
                }
            }
        }
        out.push_str(&fields.join("\t"));
        out.push('\n');
    }
    if repaired == 0 {
        return (reference.to_path_buf(), 0);
    }
    let path = work.join("reference.repaired.bed");
    fs::write(&path, out).unwrap();
    (path, repaired)
}

pub fn repo_path(path: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join(path)
}

pub fn example(name: &str) -> PathBuf {
    repo_path("examples").join(name)
}

pub fn normalized_lines(path: &Path) -> Vec<String> {
    fs::read_to_string(path)
        .unwrap_or_else(|error| panic!("read {path:?}: {error}"))
        .lines()
        .map(str::trim)
        .filter(|line| !line.is_empty())
        .map(str::to_owned)
        .collect()
}

pub fn mapped_gene_key(path: &Path, biological_gene: &str) -> String {
    fs::read_to_string(path)
        .expect("read gene path mapping")
        .lines()
        .filter(|line| !line.starts_with('#') && *line != "gene_id\tpath_key")
        .find_map(|line| {
            let (gene, key) = line.split_once('\t')?;
            (gene == biological_gene).then(|| key.to_owned())
        })
        .expect("biological gene is present in path mapping")
}

pub fn nonempty_lines(path: &Path) -> Vec<String> {
    let mut rows = lines(path);
    rows.retain(|line| !line.trim().is_empty());
    rows
}

pub fn lines(path: &Path) -> Vec<String> {
    fs::read_to_string(path)
        .unwrap_or_else(|error| panic!("read {path:?}: {error}"))
        .lines()
        .map(str::to_owned)
        .collect()
}

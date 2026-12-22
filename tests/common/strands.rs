//! Paired plus- and minus-strand fixtures for junction clustering.
use crate::common::{assert_success, bed_on as bed, trackcluster};
use std::fs;
use std::path::{Path, PathBuf};

/// Mirror axis for the minus-strand copy of a plus-strand locus.
pub const AXIS: u32 = 3000;

/// Reflect then restore genomic order so BED block offsets stay nonnegative.
pub fn mirrored(exons: &[(u32, u32)]) -> Vec<(u32, u32)> {
    let mut exons: Vec<(u32, u32)> = exons.iter().map(|&(s, e)| (AXIS - e, AXIS - s)).collect();
    exons.sort_unstable();
    exons
}

/// Write a plus-strand locus on chr1 (gene `P`) and its mirror image on the minus
/// strand of chr2 (gene `M`).
pub fn write_both_strands(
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

pub fn clusterj(input: &Path) -> PathBuf {
    let out = input.join("iso.bed");
    let output = trackcluster()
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

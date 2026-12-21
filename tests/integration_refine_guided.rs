mod common;

use common::{assert_success, TestDir};
use std::{
    fs,
    path::Path,
    process::{Command, Output},
};

fn tx(chrom: &str, strand: &str, gene: &str, id: &str, exons: &[(u32, u32)]) -> String {
    let lo = exons[0].0;
    let hi = exons.last().unwrap().1;
    let sizes = exons
        .iter()
        .map(|(a, b)| (b - a).to_string())
        .collect::<Vec<_>>()
        .join(",");
    let offsets = exons
        .iter()
        .map(|(a, _)| (a - lo).to_string())
        .collect::<Vec<_>>()
        .join(",");
    format!("{chrom}\t{lo}\t{hi}\t{id}\t0\t{strand}\t0\t0\t0\t{}\t{sizes},\t{offsets},\tnone\tnone\tnone\tnone\tisoform_anno\t{gene}\n",exons.len())
}

fn run(dir: &Path, out: &str) -> Output {
    Command::new(env!("CARGO_BIN_EXE_trackcluster"))
        .arg("refine-guided")
        .arg("--models")
        .arg(dir.join("in.bed"))
        .arg("--reads")
        .arg(dir.join("reads.bed"))
        .arg("--assignments")
        .arg(dir.join("pairs"))
        .arg("-o")
        .arg(dir.join(out))
        .output()
        .unwrap()
}

#[test]
fn guided_rescue_uses_raw_chains_original_gene_and_unique_best_score() {
    let root = TestDir::new("guided_evidence");
    let parent = [(10, 50), (100, 150), (200, 250)];
    let short = [(110, 150), (200, 249)];
    let minus = [(12, 50), (100, 135)];
    let mut models = String::new();
    let mut reads = String::new();
    let mut pairs = String::new();
    let mut add =
        |id: &str, gene: &str, chrom: &str, strand: &str, model: &[(u32, u32)], names: &[&str]| {
            models.push_str(&tx(chrom, strand, gene, id, model));
            for &name in names {
                reads.push_str(&tx(chrom, strand, "none", name, model));
                pairs.push_str(&format!("{name}\t{id}\n"));
            }
        };
    add("P", "G", "a", "+", &parent, &["a1", "a2"]);
    add("other_gene", "H", "a", "+", &short, &["h"]);
    add("unexpressed", "G", "a", "+", &short, &[]);
    add("tc_novel_v1:weak", "G", "a", "+", &short, &["w"]);
    add("M", "G", "b", "-", &parent, &["m1", "m2"]);
    add(
        "tc_novel_v1:supported",
        "G",
        "b",
        "-",
        &minus,
        &["s1", "s2"],
    );
    add("T1", "G", "c", "+", &parent, &["t1"]);
    add("T2", "G", "c", "+", &parent, &["t2"]);
    add("tc_novel_v1:tied", "G", "c", "+", &short, &["t"]);
    add("tc_novel_v1:alone", "G", "d", "+", &short, &["d"]);
    add("tc_novel_v1:mono", "G", "d", "-", &[(5, 40)], &["single"]);
    reads.push_str(&tx("a", "+", "none", "unassigned", &short));
    fs::write(root.join("in.bed"), models).unwrap();
    fs::write(root.join("reads.bed"), &reads).unwrap();
    fs::write(root.join("pairs"), &pairs).unwrap();
    assert_success(&run(root.path(), "out"), "guided evidence");
    let changes = fs::read_to_string(root.join("out/displaced.tsv")).unwrap();
    assert!(changes.contains("w\ttc_novel_v1:weak\tP\treassigned"));
    assert!(changes.contains("t\ttc_novel_v1:tied\t\ttied_best"));
    assert!(changes.contains("d\ttc_novel_v1:alone\t\tno_compatible_expressed_model"));
    let ev = fs::read_to_string(root.join("out/evidence.tsv")).unwrap();
    assert!(ev.contains("tc_novel_v1:weak\tG\ta\t+\t2\tlow_chain_support\t1\t1\tfalse\t1\tP\t0"));
    assert!(ev
        .contains("tc_novel_v1:supported\tG\tb\t-\t2\tsupported_novel_chain\t2\t2\ttrue\t1\tM\t2"));
    let counts = fs::read_to_string(root.join("out/counts.csv")).unwrap();
    assert!(
        counts.contains("G,P,3\n")
            && counts.contains("G,tc_novel_v1:mono,1\n")
            && counts.contains("G,unexpressed,0\n")
    );
    let final_map = fs::read_to_string(root.join("out/read_to_isoform.tsv")).unwrap();
    assert_eq!(final_map.lines().count() + 2, pairs.lines().count());
    assert!(!final_map.contains("unassigned"));
    assert_success(&run(root.path(), "out"), "verified reuse");
    fs::write(root.join("out/counts.csv"), "broken").unwrap();
    assert!(!run(root.path(), "out").status.success());
    fs::write(
        root.join("reads.bed"),
        format!("{reads}{}", tx("a", "+", "none", "w", &short)),
    )
    .unwrap();
    assert!(!run(root.path(), "duplicate").status.success());
    fs::write(root.join("reads.bed"), "").unwrap();
    assert!(!run(root.path(), "missing").status.success());
    assert!(!root.join("duplicate").exists() && !root.join("missing").exists());
}

#[test]
fn shared_gene_memberships_preserve_mass_and_cannot_vote_twice() {
    let root = TestDir::new("shared_guided_evidence");
    let exons = [(1, 50), (90, 150)];
    let catalog =
        tx("a", "+", "G", "reference", &exons) + &tx("a", "+", "H", "tc_novel_v1:weak", &exons);
    fs::write(root.join("in.bed"), catalog).unwrap();
    let reads = tx("a", "+", "none", "shared", &exons) + &tx("a", "+", "none", "h", &exons);
    fs::write(root.join("reads.bed"), reads).unwrap();
    fs::write(root.join("pairs"),"shared\treference\nshared\ttc_novel_v1:weak\nshared\ttc_novel_v1:weak\nh\ttc_novel_v1:weak\n").unwrap();
    assert_success(&run(root.path(), "out"), "per-gene membership accounting");
    assert_eq!(
        fs::read_to_string(root.join("out/counts.csv")).unwrap(),
        "gene,isoform_id,count\nG,reference,0.5\n"
    );
    assert_eq!(
        fs::read_to_string(root.join("out/read_to_isoform.tsv")).unwrap(),
        ""
    );
    let detail = fs::read_to_string(root.join("out/shared_assignments.tsv")).unwrap();
    assert!(
        detail.contains("shared\treference\t2\t0.5\t0.5")
            && detail.contains("shared\ttc_novel_v1:weak\t2\t0.5\t0")
    );
    let ev = fs::read_to_string(root.join("out/evidence.tsv")).unwrap();
    assert!(ev.contains("tc_novel_v1:weak\tH\ta\t+\t2\tlow_chain_support\t1.5\t1\tfalse"));
}

#[test]
fn refinement_rejects_pooled_and_mixed_sample_prefixes() {
    let root = TestDir::new("guard-single-library");
    let exons = [(10, 50), (100, 150)];
    fs::write(root.join("in.bed"), tx("a", "+", "G", "M", &exons)).unwrap();
    for id in ["S2::b", "b", "S1::b"] {
        let input = tx("a", "+", "none", "S1::a", &exons) + &tx("a", "+", "none", id, &exons);
        fs::write(root.join("reads.bed"), input).unwrap();
        fs::write(root.join("pairs"), format!("S1::a\tM\n{id}\tM\n")).unwrap();
        let result = run(root.path(), "out");
        if id == "S1::b" {
            assert_success(&result, "same library");
        } else {
            assert!(!result.status.success());
            assert!(String::from_utf8_lossy(&result.stderr).contains("one library"));
            assert!(!root.join("out").exists());
        }
    }
}

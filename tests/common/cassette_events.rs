use super::{assert_success, fixture, fs, genome, run, tx};
use std::{collections::HashMap, path::Path};

fn read(dir: &Path) -> Vec<HashMap<String, String>> {
    csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(dir.join("events/cassette_events.tsv"))
        .unwrap()
        .deserialize()
        .map(Result::unwrap)
        .collect()
}

#[test]
fn filtered_and_initially_unassigned_reads_still_count_once_on_both_strands() {
    for minus in [false, true] {
        let root = fixture(&[(0, 20), (80, 100)], minus, &[b'C'; 40], 0, 2, genome());
        let (st, ex, inc, coords) = if minus {
            (
                "-",
                [(412, 432), (492, 512)],
                [(412, 432), (452, 472), (492, 512)],
                ["432", "452", "472", "492"],
            )
        } else {
            (
                "+",
                [(0, 20), (80, 100)],
                [(0, 20), (40, 60), (80, 100)],
                ["20", "40", "60", "80"],
            )
        };
        fs::write(root.join("ref.bed"), tx("r", st, &inc)).unwrap();
        fs::write(root.join("models.bed"), tx("x", st, &ex)).unwrap();
        fs::write(root.join("ids"), "r0\tx\n").unwrap();
        assert_success(&run(&root, "default", &[]), "original");
        assert!(!root.join("default/cassette_events.tsv").exists());
        let flags = ["--report-cassette-events"];
        assert_success(&run(&root, "events", &flags), "event report");
        assert_success(&run(&root, "events", &flags), "verified reuse");
        for f in [
            "read_to_isoform.tsv",
            "counts.csv",
            "models.bed",
            "audit.json",
            "changes.tsv",
            "decisions.tsv",
        ] {
            assert_eq!(
                fs::read(root.join("default").join(f)).unwrap(),
                fs::read(root.join("events").join(f)).unwrap()
            );
        }
        let rows = read(&root);
        assert_eq!(rows.len(), 1);
        let r = &rows[0];
        assert_eq!(r["strand"], st);
        for (col, n) in ["skip_start", "exon_start", "exon_end", "skip_end"]
            .into_iter()
            .zip(coords)
        {
            assert_eq!(r[col], n);
        }
        assert_eq!(r["skip_raw"], "2");
        assert_eq!(r["skip_strict"], "2");
        assert_eq!(r["skip_native_match"], "1");
        assert_eq!(r["skip_final_match"], "0");
        assert_eq!(r["skip_unassigned"], "2");
        assert_eq!(r["skip_model_total"], "0");
        assert_eq!(r["include_raw"], "0");
        fs::write(root.join("events/cassette_events.tsv"), "unverified").unwrap();
        assert!(!run(&root, "events", &flags).status.success());
    }
}

#[test]
fn inclusion_needs_a_complete_path_and_strict_checks_both_anchors() {
    for (ex, want) in [
        (vec![(0, 20), (40, 60), (80, 100)], ("2", "2")),
        (vec![(0, 20), (40, 60), (80, 88)], ("2", "0")),
        (vec![(0, 20), (40, 48), (51, 60), (80, 100)], ("0", "0")),
        (vec![(0, 20), (40, 60)], ("0", "0")),
    ] {
        let bases = vec![b'C'; ex.iter().map(|(a, b)| b - a).sum()];
        let root = fixture(&ex, false, &bases, 0, 2, genome());
        let r = tx("r", "+", &[(0, 20), (40, 60), (80, 100)]);
        fs::write(root.join("ref.bed"), r).unwrap();
        fs::write(root.join("models.bed"), tx("x", "+", &ex)).unwrap();
        assert_success(
            &run(&root, "events", &["--report-cassette-events"]),
            "inclusion",
        );
        let rows = read(&root);
        let arm = rows.iter().find(|x| {
            x["skip_start"] == "20"
                && x["exon_start"] == "40"
                && x["exon_end"] == "60"
                && x["skip_end"] == "80"
        });
        if want.0 == "0" {
            assert!(arm.is_none());
        } else {
            let x = arm.unwrap();
            assert_eq!(x["include_raw"], want.0);
            assert_eq!(x["include_strict"], want.1);
            assert_eq!(x["skip_raw"], "0");
            assert_eq!(x["include_final_match"], "2");
        }
    }
}

#[test]
fn alternative_exons_share_one_skip_count_and_opposite_strand_is_separate() {
    let ex = [(0, 20), (80, 100)];
    let root = fixture(&ex, false, &[b'C'; 40], 0, 2, genome());
    let r = tx("r1", "+", &[(0, 20), (40, 60), (80, 100)])
        + &tx("r2", "+", &[(0, 20), (41, 60), (80, 100)])
        + &tx("r3", "-", &[(0, 20), (40, 60), (80, 100)])
        + &tx("r4", "+", &[(0, 20), (40, 60), (80, 100)])
        + &tx("r5", "+", &ex);
    fs::write(root.join("ref.bed"), r).unwrap();
    fs::write(root.join("models.bed"), tx("x", "+", &ex)).unwrap();
    assert_success(
        &run(&root, "events", &["--report-cassette-events"]),
        "alternatives",
    );
    let rows = read(&root);
    assert_eq!(rows.len(), 2);
    for r in rows {
        assert_eq!(r["strand"], "+");
        assert_eq!(r["included_paths"], "2");
        assert_eq!(r["skip_raw"], "2");
        assert_eq!(r["skip_final_match"], "2");
        assert_eq!(r["skip_unassigned"], "0");
    }
}

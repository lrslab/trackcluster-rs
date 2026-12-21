#[path = "common/cassette_events.rs"]
mod cassette_events;
mod common;
#[path = "common/confirm_ends.rs"]
mod confirm_ends;
#[path = "common/recurrence.rs"]
mod recurrence;
use common::{assert_success, TestDir};
use noodles_sam::{
    alignment::{
        io::Write as _,
        record::{
            cigar::{op::Kind, Op},
            Flags, MappingQuality,
        },
        record_buf::{Cigar, QualityScores, Sequence},
        RecordBuf,
    },
    header::record::value::{map::ReferenceSequence, Map},
};
use std::{
    fs,
    num::NonZeroUsize,
    path::Path,
    process::{Command, Output},
};
fn tx(id: &str, strand: &str, exons: &[(usize, usize)]) -> String {
    let lo = exons[0].0;
    let hi = exons.last().unwrap().1;
    let sizes = exons
        .iter()
        .map(|&(a, b)| (b - a).to_string())
        .collect::<Vec<_>>()
        .join(",");
    let starts = exons
        .iter()
        .map(|&(a, _)| (a - lo).to_string())
        .collect::<Vec<_>>()
        .join(",");
    format!("chr1\t{lo}\t{hi}\t{id}\t0\t{strand}\t0\t0\t0\t{}\t{sizes},\t{starts},\tnone\tnone\tnone\tnone\tisoform_anno\tG\n",exons.len())
}
fn fixture(
    exons: &[(usize, usize)],
    minus: bool,
    seq: &[u8],
    clip: usize,
    n: usize,
    mut genome: Vec<u8>,
) -> TestDir {
    let root = TestDir::new("filter_chains");
    if minus {
        genome.reverse();
        for x in &mut genome {
            *x = match *x {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'A',
            }
        }
    }
    let mut fa = b">chr1\n".to_vec();
    fa.extend(&genome);
    fa.push(b'\n');
    fs::write(root.join("ref.fa"), fa).unwrap();
    fs::write(root.join("ref.fa.fai"), "chr1\t512\t6\t512\t513\n").unwrap();
    let header = noodles_sam::Header::builder()
        .add_reference_sequence(
            "chr1".to_owned(),
            Map::<ReferenceSequence>::new(NonZeroUsize::new(512).unwrap()),
        )
        .build();
    let mut w = noodles_bam::io::Writer::new(fs::File::create(root.join("reads.bam")).unwrap());
    w.write_header(&header).unwrap();
    let mut ops = vec![];
    for (i, &(a, b)) in exons.iter().enumerate() {
        if i > 0 {
            ops.push(Op::new(Kind::Skip, a - exons[i - 1].1));
        }
        ops.push(Op::new(Kind::Match, b - a));
    }
    if clip > 0 {
        ops.push(Op::new(Kind::SoftClip, clip));
    }
    if minus {
        ops.reverse();
    }
    let first = if minus {
        512 - exons.last().unwrap().1
    } else {
        exons[0].0
    };
    let cigar: Cigar = ops.into_iter().collect();
    assert_eq!(cigar.read_length(), seq.len());
    let mut pairs = String::new();
    for i in 0..n {
        let id = format!("r{i}");
        pairs.push_str(&format!("{id}\tx\n"));
        let buf = RecordBuf::builder()
            .set_name(id.as_str())
            .set_flags(if minus {
                Flags::REVERSE_COMPLEMENTED
            } else {
                Flags::empty()
            })
            .set_reference_sequence_id(0)
            .set_alignment_start((first + 1).to_string().parse().unwrap())
            .set_mapping_quality(MappingQuality::try_from(60).unwrap())
            .set_cigar(cigar.clone())
            .set_sequence(Sequence::from(seq.to_vec()))
            .set_quality_scores(QualityScores::from(vec![30; seq.len()]))
            .build();
        w.write_alignment_record(&header, &buf).unwrap();
    }
    w.try_finish().unwrap();
    fs::write(root.join("ids"), pairs).unwrap();
    root
}
fn run(root: &Path, d: &str, flags: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_trackcluster"))
        .current_dir(root)
        .args([
            "refine-isoforms",
            "--bam",
            "reads.bam",
            "--reference",
            "ref.bed",
            "--models",
            "models.bed",
            "--genome",
            "ref.fa",
            "--assignments",
            "ids",
            "--out-dir",
            d,
        ])
        .args(flags)
        .output()
        .unwrap()
}
fn genome() -> Vec<u8> {
    let mut g = vec![b'C'; 512];
    for p in [20, 60] {
        g[p..p + 2].copy_from_slice(b"GT");
    }
    for p in [38, 78] {
        g[p..p + 2].copy_from_slice(b"AG");
    }
    g
}
#[test]
fn exact_anchor_presets_and_noncanonical_veto() {
    for (mutate, support, expected) in [
        (false, 5, "accepted"),
        (false, 2, "depth"),
        (true, 5, "motif"),
    ] {
        let ex = [(0, 20), (40, 60)];
        let mut g = genome();
        if mutate {
            g[20] = b'C';
        }
        let root = fixture(&ex, false, &[b'C'; 40], 0, support, g);
        fs::write(root.join("models.bed"), tx("x", "+", &ex)).unwrap();
        fs::write(root.join("ref.bed"), tx("r", "+", &[(0, 60)])).unwrap();
        assert_success(&run(&root, "out", &["--preset", "strict"]), "strict");
        assert!(fs::read_to_string(root.join("out/decisions.tsv"))
            .unwrap()
            .contains(&format!("\t{expected}\t")));
        assert_success(&run(&root, "out", &["--preset", "strict"]), "reuse");
        fs::write(root.join("out/counts.csv"), "mutated").unwrap();
        assert!(!run(&root, "out", &["--preset", "strict"]).status.success());
        fs::write(root.join("ids"), "r0\tx\nr0\tx\n").unwrap();
        assert!(!run(&root, "dupe", &[]).status.success());
        assert!(!root.join("dupe").exists());
    }
}
#[test]
fn shorter_rescue_requires_distinct_start_on_both_strands() {
    for minus in [false, true] {
        for (start, should_move) in [(52, true), (42, false)] {
            let seq = vec![if minus { b'G' } else { b'C' }; 60 - start + 28];
            let root = fixture(&[(start, 60), (80, 108)], minus, &seq, 0, 5, genome());
            let catalog = if minus {
                tx("x", "-", &[(404, 432), (452, 472), (492, 512)])
            } else {
                tx("x", "+", &[(0, 20), (40, 60), (80, 108)])
            };
            for name in ["models.bed", "ref.bed"] {
                fs::write(root.join(name), &catalog).unwrap();
            }
            assert_success(&run(&root, "out", &["--rescue"]), "shorter chain");
            let rows = fs::read_to_string(root.join("out/changes.tsv")).unwrap();
            assert_eq!(
                rows.lines().skip(1).count(),
                if should_move { 5 } else { 0 }
            );
            assert_eq!(rows.contains("\tshorter"), should_move);
            assert_eq!(
                fs::read_to_string(root.join("out/read_to_isoform.tsv"))
                    .unwrap()
                    .lines()
                    .count(),
                5
            );
        }
    }
}
#[test]
fn clipped_exon_needs_tail_and_visible_junction() {
    for (tail, has_gap, accepted) in [
        (b"AAA", true, true),
        (b"ATT", true, false),
        (b"AAA", false, false),
    ] {
        let mut seq = vec![b'C'; 48];
        seq.extend(tail);
        let mut g = genome();
        g[88] = b'T';
        let root = fixture(&[(0, 20), (40, 60)], false, &seq, 11, 6, g);
        let mut catalog = tx("x", "+", &[(0, 20), (40, 60)]);
        if has_gap {
            catalog += &tx("t", "+", &[(45, 60), (80, 105)]);
        }
        for name in ["models.bed", "ref.bed"] {
            fs::write(root.join(name), &catalog).unwrap();
        }
        assert_success(&run(&root, "out", &["--terminal"]), "clipped exon");
        let log = fs::read_to_string(root.join("out/decisions.tsv")).unwrap();
        assert_eq!(log.contains("chr1:+:20-40,60-80\tterminal"), accepted);
    }
}

#[test]
fn weaker_junction_requires_a_strong_second_anchor_and_tail() {
    let ex = [(0, 20), (40, 60), (80, 100)];
    for (both, tail, expected) in [
        (false, true, true),
        (true, true, false),
        (false, false, false),
    ] {
        let mut seq = vec![b'C'; 60];
        seq[15..18].fill(b'T');
        if both {
            seq[35..38].fill(b'T');
        }
        if tail {
            seq.extend(b"AAAAAA");
        }
        let root = fixture(&ex, false, &seq, seq.len() - 60, 12, genome());
        fs::write(root.join("models.bed"), tx("x", "+", &ex)).unwrap();
        fs::write(root.join("ref.bed"), tx("r", "+", &[(0, 100)])).unwrap();
        for (dir, args, ok) in [
            ("normal", vec![], false),
            ("weak", vec!["--multi-anchor"], expected),
            (
                "strict",
                vec!["--preset", "strict", "--multi-anchor"],
                false,
            ),
        ] {
            assert_success(&run(&root, dir, &args), dir);
            let s = fs::read_to_string(root.join(format!("{dir}/decisions.tsv"))).unwrap();
            assert_eq!(s.contains("\tmulti_anchor\t"), ok);
            assert_eq!(s.contains("\tanchor\t"), !ok);
        }
    }
}
#[test]
fn low_depth_is_opt_in_and_needs_clean_junction_and_tail() {
    let ex = [(0, 20), (40, 60)];
    for (mutate, tail, expected) in [
        (false, true, true),
        (true, true, false),
        (false, false, false),
    ] {
        let mut seq = vec![b'C'; 40];
        if mutate {
            seq[18] = b'G';
        }
        if tail {
            seq.extend(b"AAAAAA");
        }
        let root = fixture(&ex, false, &seq, seq.len() - 40, 2, genome());
        fs::write(root.join("models.bed"), tx("x", "+", &ex)).unwrap();
        fs::write(root.join("ref.bed"), tx("r", "+", &[(0, 60)])).unwrap();
        for (dir, args, ok) in [
            ("normal", vec![], false),
            ("low", vec!["--allow-low-depth"], expected),
        ] {
            assert_success(&run(&root, dir, &args), dir);
            let s = fs::read_to_string(root.join(format!("{dir}/decisions.tsv"))).unwrap();
            assert_eq!(s.contains("\tlow_depth\t"), ok);
            assert_eq!(s.contains("\tdepth\t"), !ok);
        }
    }
}

#[test]
fn dropped_reassignment_preserves_positive_ids_and_existing_reads() {
    for minus in [false, true] {
        let ex = [(0, 20), (40, 60)];
        let root = fixture(&ex, minus, &[b'C'; 40], 0, 2, genome());
        let (original, alt) = if minus {
            (
                tx("x", "-", &[(452, 472), (492, 512)]),
                tx("a", "-", &[(452, 470), (492, 512)]),
            )
        } else {
            (tx("x", "+", &ex), tx("a", "+", &[(0, 20), (42, 60)]))
        };
        fs::write(root.join("models.bed"), original + &alt).unwrap();
        fs::write(root.join("ref.bed"), &alt).unwrap();
        fs::write(root.join("ids"), "r0\tx\nr1\ta\n").unwrap();
        for (name, opts, n) in [
            ("off", vec![], 1),
            ("one", vec!["--reassign-dropped", "1"], 1),
            ("two", vec!["--reassign-dropped", "2"], 2),
        ] {
            assert_success(&run(&root, name, &opts), "drop test");
            let s = fs::read_to_string(root.join(format!("{name}/read_to_isoform.tsv"))).unwrap();
            assert_eq!(s.lines().count(), n);
            assert!(s.contains("r1\ta\n") && s.lines().all(|x| x.ends_with("\ta")));
        }
        assert!(!root.join("off/reassignment.tsv").exists());
        assert!(fs::read_to_string(root.join("two/changes.tsv"))
            .unwrap()
            .contains("r0\tx\ta\treassigned"));
        assert!(!run(&root, "two", &["--reassign-dropped", "1"])
            .status
            .success());
        assert!(!run(&root, "wide", &["--reassign-dropped", "16"])
            .status
            .success());
    }
}

#[test]
fn dropped_reassignment_vetoes_ties_silent_models_and_wrong_gene() {
    for status in ["ambiguous", "inactive", "incompatible", "end_conflict"] {
        let ex = [(0, 20), (40, 60)];
        let root = fixture(&ex, false, &[b'C'; 40], 0, 2, genome());
        let mut a = tx("a", "+", &[(0, 20), (42, 60)]);
        if status == "ambiguous" {
            a += &tx("b", "+", &[(0, 20), (38, 60)]);
        }
        if status == "incompatible" {
            a = a.replace("\tG\n", "\tOTHER\n");
        }
        if status == "end_conflict" {
            a = tx("a", "+", &[(0, 20), (42, 200)]);
        }
        fs::write(root.join("models.bed"), tx("x", "+", &ex) + &a).unwrap();
        fs::write(root.join("ref.bed"), a).unwrap();
        if status != "inactive" {
            fs::write(root.join("ids"), "r0\tx\nr1\ta\n").unwrap();
        }
        assert_success(&run(&root, "out", &["--reassign-dropped", "5"]), "guard");
        let v = fs::read_to_string(root.join("out/reassignment.tsv")).unwrap();
        assert!(v.contains(&format!("r0\tx\t\t{status}\t")), "{v}");
    }
}

#[test]
fn a_visible_exact_chain_needs_a_matching_three_prime_end_to_veto() {
    let ex = [(0, 20), (40, 60)];
    for (hi, wanted) in [(60, "visible_chain_conflict"), (200, "nearby")] {
        let root = fixture(&ex, false, &[b'C'; 40], 0, 2, genome());
        let a = tx("a", "+", &[(0, 20), (42, 60)]);
        fs::write(
            root.join("models.bed"),
            tx("x", "+", &[(0, 20), (43, 60)]) + &a,
        )
        .unwrap();
        fs::write(
            root.join("ref.bed"),
            a + &tx("z", "+", &[(0, 20), (40, hi)]),
        )
        .unwrap();
        fs::write(root.join("ids"), "r0\tx\nr1\ta\n").unwrap();
        assert_success(
            &run(&root, "out", &["--reassign-dropped", "5"]),
            "visible guard",
        );
        let v = fs::read_to_string(root.join("out/reassignment.tsv")).unwrap();
        assert!(v.contains(&format!("\t{wanted}\t")), "{v}");
    }
}

#[test]
fn replicate_support_is_optional_exact_and_non_recursive() {
    let ex = [(0, 20), (40, 60), (80, 100)];
    let make = |n| {
        let root = fixture(&ex, false, &[b'C'; 60], 0, n, genome());
        fs::write(root.join("models.bed"), tx("x", "+", &ex)).unwrap();
        fs::write(
            root.join("ref.bed"),
            tx("a", "+", &[(0, 20), (40, 100)]) + &tx("b", "+", &[(0, 60), (80, 100)]),
        )
        .unwrap();
        assert_success(&run(&root, "base", &[]), "first pass");
        root
    };
    let strong = make(5);
    let weak = make(2);
    let p = strong.join("base");
    let peer = p.to_str().unwrap();
    let mismatch = run(
        &weak,
        "incompatible",
        &["--library-type", "drna", "--replicate-evidence", peer],
    );
    assert!(!mismatch.status.success());
    assert!(String::from_utf8_lossy(&mismatch.stderr).contains("incompatible peer library_type"));
    let saved = fs::read(p.join("run.json")).unwrap();
    let mut manifest: serde_json::Value = serde_json::from_slice(&saved).unwrap();
    manifest["request"]["binary"] = serde_json::json!("different-build");
    fs::write(p.join("run.json"), serde_json::to_vec(&manifest).unwrap()).unwrap();
    let mismatch = run(&weak, "incompatible", &["--replicate-evidence", peer]);
    assert!(!mismatch.status.success());
    assert!(String::from_utf8_lossy(&mismatch.stderr).contains("incompatible peer binary"));
    fs::write(p.join("run.json"), saved).unwrap();
    assert_eq!(
        fs::read_to_string(weak.join("base/read_to_isoform.tsv")).unwrap(),
        ""
    );
    assert_success(
        &run(
            &weak,
            "rep",
            &["--replicate-evidence", peer, "--reassign-dropped", "5"],
        ),
        "replicate pass",
    );
    assert_eq!(
        fs::read_to_string(weak.join("rep/read_to_isoform.tsv")).unwrap(),
        "r0\tx\nr1\tx\n"
    );
    assert!(fs::read_to_string(weak.join("rep/decisions.tsv"))
        .unwrap()
        .contains("\treplicate_accepted\t2\t2\t"));
    assert!(!run(
        &weak,
        "twice",
        &["--replicate-evidence", peer, "--replicate-evidence", peer]
    )
    .status
    .success());
    assert!(!run(&weak, "self", &["--replicate-evidence", "base"])
        .status
        .success());
    assert!(!run(
        &strong,
        "cycle",
        &["--replicate-evidence", weak.join("rep").to_str().unwrap()]
    )
    .status
    .success());
    fs::write(weak.join("ref.bed"), tx("new", "+", &ex)).unwrap();
    assert!(!run(&weak, "mismatch", &["--replicate-evidence", peer])
        .status
        .success());
    fs::copy(strong.join("ref.bed"), weak.join("ref.bed")).unwrap();
    fs::write(p.join("decisions.tsv"), "corrupt").unwrap();
    assert!(!run(&weak, "corrupt", &["--replicate-evidence", peer])
        .status
        .success());
}
#[test]
fn replicate_support_never_licenses_a_new_splice_site() {
    let ex = [(0, 20), (40, 60), (80, 100)];
    let make = |n| {
        let root = fixture(&ex, false, &[b'C'; 60], 0, n, genome());
        fs::write(root.join("models.bed"), tx("x", "+", &ex)).unwrap();
        fs::write(root.join("ref.bed"), tx("a", "+", &[(0, 20), (40, 100)])).unwrap();
        assert_success(&run(&root, "base", &[]), "base");
        root
    };
    let strong = make(10);
    let weak = make(1);
    assert_success(
        &run(
            &weak,
            "rep",
            &[
                "--replicate-evidence",
                strong.join("base").to_str().unwrap(),
            ],
        ),
        "second pass",
    );
    assert_eq!(
        fs::read_to_string(weak.join("rep/read_to_isoform.tsv")).unwrap(),
        ""
    );
}

#[test]
fn review_reports_two_exons_on_either_strand_without_changing_outputs() {
    for minus in [false, true] {
        let ex = [(0, 20), (40, 60)];
        let root = fixture(
            &ex,
            minus,
            &[if minus { b'G' } else { b'C' }; 40],
            0,
            10,
            genome(),
        );
        let (model, visible) = if minus {
            (
                tx("x", "-", &[(452, 472), (492, 512)]),
                tx("r", "-", &[(452, 512)]),
            )
        } else {
            (tx("x", "+", &ex), tx("r", "+", &[(0, 60)]))
        };
        fs::write(root.join("models.bed"), &model).unwrap();
        fs::write(root.join("ref.bed"), visible).unwrap();
        assert_success(&run(&root, "plain", &[]), "original");
        assert!(!root.join("plain/chain_review.tsv").exists());
        let options = ["--review-min-reads", "10"];
        assert_success(&run(&root, "inspect", &options), "report");
        for f in [
            "counts.csv",
            "models.bed",
            "decisions.tsv",
            "changes.tsv",
            "read_to_isoform.tsv",
            "audit.json",
        ] {
            assert_eq!(
                fs::read(root.join("plain").join(f)).unwrap(),
                fs::read(root.join("inspect").join(f)).unwrap()
            );
        }
        let text = fs::read_to_string(root.join("inspect/chain_review.tsv")).unwrap();
        assert_eq!(text.lines().count(), 2);
        assert!(text.contains("\t2\t1\t2\t10\t10\t"));
        assert!(!run(&root, "inspect", &["--review-min-reads", "11"])
            .status
            .success());
        assert_success(
            &run(&root, "above", &["--review-min-reads", "11"]),
            "larger threshold",
        );
        assert_eq!(
            fs::read_to_string(root.join("above/chain_review.tsv"))
                .unwrap()
                .lines()
                .count(),
            1
        );
        fs::write(root.join("ref.bed"), model).unwrap();
        assert_success(&run(&root, "known", &options), "no review of visible chain");
        assert_eq!(
            fs::read_to_string(root.join("known/chain_review.tsv"))
                .unwrap()
                .lines()
                .count(),
            1
        );
        assert!(!run(
            &root,
            "bad",
            &["--restore-reviewed", "--review-min-reads", "10"]
        )
        .status
        .success());
        assert!(!run(&root, "bad2", &["--review-min-reads", "0"])
            .status
            .success());
    }
}

#[test]
fn review_counts_raw_chains_even_if_the_model_is_missing() {
    let root = fixture(
        &[(0, 20), (40, 60), (80, 100)],
        false,
        &[b'C'; 60],
        0,
        10,
        genome(),
    );
    let mono = tx("x", "+", &[(0, 100)]);
    for f in ["models.bed", "ref.bed"] {
        fs::write(root.join(f), &mono).unwrap();
    }
    assert_success(
        &run(&root, "review", &["--review-min-reads", "10"]),
        "review missing chain",
    );
    let text = fs::read_to_string(root.join("review/chain_review.tsv")).unwrap();
    assert!(text.contains("\t3\t2\t4\t10\t10\t"));
    assert!(text.contains("\tno_positive_native\t0\n"));
    assert_eq!(
        fs::read(root.join("ids")).unwrap(),
        fs::read(root.join("review/read_to_isoform.tsv")).unwrap()
    );
    assert!(!run(
        &root,
        "missing_threshold",
        &["--review-min-new-junctions", "3"]
    )
    .status
    .success());
    let options = [
        "--review-min-reads",
        "10",
        "--review-min-new-junctions",
        "3",
    ];
    assert_success(&run(&root, "novel", &options), "report below threshold");
    let report = fs::read_to_string(root.join("novel/chain_review.tsv")).unwrap();
    assert!(report.contains("\t2\tno_positive_native\t0\n"));
    fs::write(root.join("ref.bed"), tx("r", "+", &[(0, 20), (40, 100)])).unwrap();
    assert_success(&run(&root, "shared", &options), "one annotated junction");
    let report = fs::read_to_string(root.join("shared/chain_review.tsv")).unwrap();
    assert!(report.contains("\t1\tno_positive_native\t0\n"));
}

#[test]
fn library_reports_partition_only_positive_models_and_preserve_quantification() {
    let parent = [(0, 20), (40, 60), (80, 100)];
    let child = [(0, 20), (40, 60)];
    let root = fixture(&child, false, &[b'C'; 40], 0, 7, genome());
    let inactive = tx("unused", "+", &parent);
    let model = tx("x", "+", &child);
    fs::write(root.join("models.bed"), format!("{model}{inactive}")).unwrap();
    fs::write(root.join("ref.bed"), &inactive).unwrap();
    assert_success(&run(&root, "plain", &[]), "plain");
    assert!(!root.join("plain/discovery.bed").exists());
    for mode in ["drna", "pcr-cdna"] {
        assert_success(&run(&root, mode, &["--library-type", mode]), mode);
        for f in [
            "counts.csv",
            "models.bed",
            "read_to_isoform.tsv",
            "audit.json",
            "changes.tsv",
            "decisions.tsv",
        ] {
            assert_eq!(
                fs::read(root.join("plain").join(f)).unwrap(),
                fs::read(root.join(mode).join(f)).unwrap()
            );
        }
        for (name, is_main) in [("discovery.bed", true), ("fragment_review.bed", false)] {
            let text = fs::read_to_string(root.join(mode).join(name)).unwrap();
            assert_eq!(text.contains("\tx\t"), is_main == (mode == "drna"));
            assert!(!text.contains("unused"));
        }
    }
    assert!(!run(&root, "drna", &["--library-type", "pcr-cdna"])
        .status
        .success());
    fs::write(root.join("pcr-cdna/discovery.bed"), "modified").unwrap();
    assert!(!run(&root, "pcr-cdna", &["--library-type", "pcr-cdna"])
        .status
        .success());
    assert!(!run(&root, "bad", &["--library-type", "cdna"])
        .status
        .success());
    fs::write(root.join("ref.bed"), format!("{model}{inactive}")).unwrap();
    assert_success(
        &run(&root, "visible", &["--library-type", "pcr-cdna"]),
        "visible",
    );
    assert!(fs::read_to_string(root.join("visible/discovery.bed"))
        .unwrap()
        .contains("\tx\t"));
}

#[test]
fn pcr_extension_boundary_is_inclusive_on_both_strands() {
    for minus in [true, false] {
        for extension in [19, 20] {
            let child = [(0, 20), (40, 60 + extension)];
            let sequence = vec![if minus { b'G' } else { b'C' }; 40 + extension];
            let root = fixture(&child, minus, &sequence, 0, 7, genome());
            let (model, reference) = if minus {
                (
                    tx("x", "-", &[(452 - extension, 472), (492, 512)]),
                    tx("p", "-", &[(412, 432), (452, 472), (492, 512)]),
                )
            } else {
                (
                    tx("x", "+", &child),
                    tx("p", "+", &[(0, 20), (40, 60), (80, 100)]),
                )
            };
            fs::write(root.join("models.bed"), model).unwrap();
            fs::write(root.join("ref.bed"), reference).unwrap();
            assert_success(&run(&root, "out", &["--library-type", "pcr-cdna"]), "pcr");
            let text = fs::read_to_string(root.join("out/library_chains.tsv")).unwrap();
            assert!(text.contains(&format!("\t1\t{extension}\tchr1:")), "{text}");
            assert_eq!(text.contains("\tdiscovery\t"), extension == 20);
            assert_eq!(text.contains("\treview\t"), extension == 19);
        }
    }
}

#[test]
fn reject_a_pooled_assignment_table_before_scanning_the_bam() {
    let ex = [(0, 20), (40, 60), (80, 100)];
    let root = fixture(&ex, false, &[b'C'; 60], 0, 2, genome());
    fs::write(root.join("models.bed"), tx("x", "+", &ex)).unwrap();
    fs::write(root.join("ref.bed"), tx("a", "+", &ex)).unwrap();
    fs::write(root.join("ids"), "A::r0\tx\nB::r1\tx\n").unwrap();
    let result = run(&root, "pooled", &[]);
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("one library"));
    assert!(!root.join("pooled").exists());
}

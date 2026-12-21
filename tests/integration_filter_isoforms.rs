mod common;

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
use std::{fs, num::NonZeroUsize, path::Path, process::Command};

fn command(root: &Path) -> Command {
    let mut c = Command::new(env!("CARGO_BIN_EXE_trackcluster"));
    c.current_dir(root).args([
        "filter-isoforms",
        "--isoform",
        "catalog.bed",
        "--reference",
        "reference.bed",
        "--bam",
        "reads.bam",
        "--genome",
        "genome.fa",
        "--out",
        "kept.bed",
        "--report",
        "audit.tsv",
    ]);
    c
}
fn fixture() -> TestDir {
    let d = TestDir::new("filter");
    // The plus-strand intron [40,80) is GT/AG, [120,160) on minus is GC/AG.
    let mut g = vec![b'A'; 240];
    for (x, b) in [(40, b"GT"), (78, b"AG"), (120, b"CT"), (158, b"GC")] {
        g[x..x + 2].copy_from_slice(b);
    }
    // Asymmetric exonic sequence catches an accidental reverse-complement of BAM SEQ.
    g[160] = b'C';
    fs::write(
        d.join("genome.fa"),
        format!(">chr1\n{}\n", String::from_utf8(g).unwrap()),
    )
    .unwrap();
    fs::write(d.join("genome.fa.fai"), "chr1\t240\t6\t240\t241\n").unwrap();
    fs::write(
        d.join("reference.bed"),
        "chr1\t0\t30\tguide\t0\t+\t0\t30\t0\t2\t10,10,\t0,20,\n",
    )
    .unwrap();
    fs::write(
        d.join("catalog.bed"),
        concat!(
            "chr1\t20\t100\tforward\t0\t+\t20\t100\t0\t2\t20,20,\t0,60,\n",
            "chr1\t20\t126\twrong_end\t0\t+\t20\t126\t0\t2\t20,46,\t0,60,\n",
            "chr1\t100\t180\treverse\t0\t-\t100\t180\t0\t2\t20,20,\t0,60,\n",
            "chr1\t0\t80\tannotated_other_end\t0\t+\t0\t80\t0\t3\t6,4,60,\t0,6,20,\n",
            "chr1\t5\t10\tsingle\t0\t+\t5\t10\t0\t1\t5,\t0,\n"
        ),
    )
    .unwrap();
    d
}
fn record(name: &str, minus: bool, ops: &[(Kind, usize)], err: bool) -> RecordBuf {
    let cigar: Cigar = ops.iter().map(|&(k, n)| Op::new(k, n)).collect();
    let n = cigar.read_length();
    let mut seq = vec![b'A'; n];
    if minus {
        seq[20] = b'C';
    }
    if err {
        seq[16] = b'T';
    }
    RecordBuf::builder()
        .set_name(name)
        .set_flags(if minus {
            Flags::REVERSE_COMPLEMENTED
        } else {
            Flags::empty()
        })
        .set_reference_sequence_id(0)
        .set_alignment_start(if minus { "101" } else { "21" }.parse().unwrap())
        .set_mapping_quality(MappingQuality::try_from(60).unwrap())
        .set_cigar(cigar)
        .set_sequence(Sequence::from(seq))
        .set_quality_scores(QualityScores::from(vec![30; n]))
        .build()
}
fn write_bam(root: &Path, reads: &[RecordBuf]) {
    let h = noodles_sam::Header::builder()
        .add_reference_sequence(
            "chr1".to_string(),
            Map::<ReferenceSequence>::new(NonZeroUsize::new(240).unwrap()),
        )
        .build();
    let mut w = noodles_bam::io::Writer::new(fs::File::create(root.join("reads.bam")).unwrap());
    w.write_header(&h).unwrap();
    for r in reads {
        w.write_alignment_record(&h, r).unwrap();
    }
    w.try_finish().unwrap();
}
const SPLICE: &[(Kind, usize)] = &[(Kind::Match, 20), (Kind::Skip, 40), (Kind::Match, 20)];

#[test]
fn raw_chain_matches_do_not_pool_alternative_end_counts_or_these_excluded_flags() {
    use Kind::*;
    let d = fixture();
    let mut records = vec![
        record(
            "split",
            false,
            &[
                (SoftClip, 2),
                (Match, 18),
                (SequenceMatch, 2),
                (Skip, 40),
                (Match, 1),
                (SequenceMatch, 19),
            ],
            false,
        ),
        record("p2", false, SPLICE, false),
        record("mistake", false, SPLICE, true),
        record(
            "ins",
            false,
            &[(Match, 20), (Insertion, 1), (Skip, 40), (Match, 20)],
            false,
        ),
        record(
            "del",
            false,
            &[(Match, 20), (Skip, 40), (Deletion, 1), (Match, 19)],
            false,
        ),
    ];
    for i in 0..5 {
        records.push(record(&format!("minus{i}"), true, SPLICE, i > 0));
    }
    for (i, f) in [
        Flags::DUPLICATE,
        Flags::QC_FAIL,
        Flags::SECONDARY,
        Flags::SUPPLEMENTARY,
    ]
    .into_iter()
    .enumerate()
    {
        let mut r = record(&format!("discard{i}"), false, SPLICE, false);
        *r.flags_mut() = f;
        records.push(r);
    }
    for q in [None, MappingQuality::new(29)] {
        let mut r = record("low", false, SPLICE, false);
        *r.mapping_quality_mut() = q;
        records.push(r);
    }
    write_bam(&d, &records);
    assert_success(&command(&d).output().unwrap(), "filter evidence");
    let audit = fs::read_to_string(d.join("audit.tsv")).unwrap();
    assert!(
        audit.contains("forward\tnovel_chain\t1\t5\t5\t1\t2\t\t\n"),
        "{audit}"
    );
    assert!(audit.contains("wrong_end\tnovel_chain\t0\t5\t0\t1\t2\tlow_end_support"));
    assert!(audit.contains("reverse\tnovel_chain\t0\t5\t5\t1\t1\tweak_junction_flanks"));
    assert!(audit.contains("annotated_other_end\tannotated_chain\t1\tNA\tNA"));
    assert!(audit.contains("single\tunspliced\t1\tNA\tNA"));
    let out = fs::read_to_string(d.join("kept.bed")).unwrap();
    assert_eq!(out.lines().count(), 3);
    assert!(!out.contains("reverse"));
    records.reverse();
    write_bam(&d, &records);
    assert_success(&command(&d).output().unwrap(), "reversed input");
    assert_eq!(fs::read_to_string(d.join("audit.tsv")).unwrap(), audit);
    assert_success(
        &command(&d)
            .args(["--min-flank-reads", "1"])
            .output()
            .unwrap(),
        "threshold inclusive",
    );
    assert!(fs::read_to_string(d.join("kept.bed"))
        .unwrap()
        .contains("reverse"));
}

#[test]
fn rejects_duplicate_support_invalid_parameters_and_aliases_without_overwriting_inputs() {
    let d = fixture();
    write_bam(
        &d,
        &[
            record("r", false, SPLICE, false),
            record("r", false, SPLICE, false),
        ],
    );
    let result = command(&d).output().unwrap();
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("repeated primary"));
    assert!(!d.join("audit.tsv").exists() && !d.join("kept.bed").exists());
    write_bam(&d, &[record("r", false, SPLICE, false)]);
    for arg in [
        ["--min-flank-fraction", "NaN"],
        ["--min-chain-reads", "0"],
        ["--min-mapq", "255"],
    ] {
        assert!(!command(&d).args(arg).output().unwrap().status.success());
    }
    let original = fs::read(d.join("genome.fa.fai")).unwrap();
    fs::hard_link(d.join("genome.fa.fai"), d.join("kept.bed")).unwrap();
    assert!(!command(&d).output().unwrap().status.success());
    assert_eq!(fs::read(d.join("genome.fa.fai")).unwrap(), original);
    assert!(!d.join("audit.tsv").exists());
}

#[test]
fn wrong_reference_build_fails_before_publication() {
    let d = fixture();
    write_bam(&d, &[record("r", false, SPLICE, false)]);
    fs::write(d.join("genome.fa.fai"), "chr1\t241\t6\t240\t241\n").unwrap();
    let out = command(&d).output().unwrap();
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("lengths disagree"));
    assert!(!d.join("kept.bed").exists());
}

#[test]
fn recurrent_deletion_is_flagged_without_rewriting_the_splice_chain() {
    use Kind::*;
    let d = fixture();
    let mut genome = fs::read(d.join("genome.fa")).unwrap();
    genome[6 + 26..6 + 28].copy_from_slice(b"GT");
    genome[6 + 34..6 + 36].copy_from_slice(b"AG");
    fs::write(d.join("genome.fa"), &genome).unwrap();
    let deletion = [
        (Match, 6),
        (Deletion, 10),
        (Match, 4),
        (Skip, 40),
        (Match, 20),
    ];
    let mut records = (0..5)
        .map(|i| {
            record(
                &format!("r{i}"),
                false,
                if i < 3 { &deletion } else { SPLICE },
                false,
            )
        })
        .collect::<Vec<_>>();
    let run = |reads: &[RecordBuf]| {
        write_bam(&d, reads);
        assert_success(&command(&d).output().unwrap(), "check deletion support");
        fs::read_to_string(d.join("audit.tsv"))
            .unwrap()
            .lines()
            .nth(1)
            .unwrap()
            .to_owned()
    };
    assert_eq!(
        run(&records),
        "forward\tnovel_chain\t0\t5\t5\t1\t5\trecurrent_splice_like_deletion\t26-36:3"
    );
    records.push(record("extra", false, SPLICE, false));
    assert_eq!(run(&records), "forward\tnovel_chain\t1\t6\t6\t1\t6\t\t");
    genome[6 + 26] = b'T';
    fs::write(d.join("genome.fa"), genome).unwrap();
    assert_eq!(
        run(&records[..5]),
        "forward\tnovel_chain\t1\t5\t5\t1\t5\t\t"
    );
}

const COUNTS: &str = concat!(
    "gene,isoform_id,count\n",
    "X,wrong_end,2.5\n",
    "X,forward,2.5\n",
    "Y,reverse,1\n",
    "Z,single,50\n",
    "X,annotated_other_end,20\n",
);

fn ranking(root: &Path, profile: &str) -> Command {
    let mut c = Command::new(env!("CARGO_BIN_EXE_trackcluster"));
    c.current_dir(root).args([
        "rank-isoforms",
        "--isoform",
        "catalog.bed",
        "--counts",
        "counts.csv",
        "--reference",
        "reference.bed",
        "--bam",
        "reads.bam",
        "--genome",
        "genome.fa",
        "--profile",
        profile,
        "--out",
        "ranking.tsv",
    ]);
    c
}

fn ranked_rows(root: &Path) -> Vec<std::collections::HashMap<String, String>> {
    csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(root.join("ranking.tsv"))
        .unwrap()
        .deserialize()
        .map(Result::unwrap)
        .collect()
}

#[test]
fn ranking_keeps_the_tail_counts_each_chain_once_and_is_input_order_invariant() {
    let d = fixture();
    fs::write(d.join("counts.csv"), COUNTS).unwrap();
    let mut reads: Vec<_> = (0..5)
        .map(|i| record(&format!("p{i}"), false, SPLICE, false))
        .collect();
    reads.push(record("m", true, SPLICE, false));
    // Add a competing downstream acceptor. It counts for the donor but
    // cannot confirm the whole plus-strand chain.
    reads.push(record(
        "other",
        false,
        &[(Kind::Match, 20), (Kind::Skip, 50), (Kind::Match, 20)],
        false,
    ));
    write_bam(&d, &reads);
    let out = ranking(&d, "incomplete")
        .args([
            "--features",
            "--review-bed",
            "review.bed",
            "--top-k",
            "1",
            "--core-bed",
            "core.bed",
        ])
        .output()
        .unwrap();
    assert_success(&out, "rank catalog");
    let rows = ranked_rows(&d);
    assert_eq!(rows.len(), 2);
    let review = fs::read_to_string(d.join("review.bed")).unwrap();
    assert_eq!(review.lines().count(), 1);
    assert_eq!(
        review.split('\t').nth(3).unwrap(),
        rows[0]["representative_id"]
    );
    let f = rows.iter().find(|r| r["chain"] == "chr1:+:40-80").unwrap();
    assert_eq!(f["representative_id"], "forward");
    assert_eq!(f["isoform_ids_json"], r#"["forward","wrong_end"]"#);
    assert_eq!(f["native_support"], "5");
    assert_eq!(f["exact_chain_reads"], "5");
    assert_eq!(f["both50"], "5");
    assert_eq!(f["any_pass_filter"], "1");
    assert_eq!(f["end_reads"], "5");
    assert_eq!(f["min_usage"].parse::<f32>().unwrap(), 5. / 6.);
    assert_eq!(f["novel_introns"], "1");
    let m = rows
        .iter()
        .find(|r| r["chain"] == "chr1:-:120-160")
        .unwrap();
    assert_eq!(m["exact_chain_reads"], "1");
    assert_eq!(m["any_pass_filter"], "0");
    assert_eq!(m["end_reads"], "1");
    assert_eq!(m["downstream_a"], "0");
    for (index, r) in rows.iter().enumerate() {
        assert_eq!(r["rank"], (index + 1).to_string());
        assert_eq!(r["model"], "priority-v4");
        assert!(r["transfer_margin"].is_empty());
        let expected = r["rc3_margin"].parse::<f32>().unwrap()
            + r["novel_bonus"].parse::<f32>().unwrap()
            - r["evidence_penalty"].parse::<f32>().unwrap();
        assert_eq!(r["model_margin"].parse::<f32>().unwrap(), expected);
        let score = r["score"].parse::<f32>().unwrap();
        assert_eq!(
            r["core"] == "1",
            score >= r["core_cutoff"].parse::<f32>().unwrap()
        );
        assert!(r["core"] == "0" || r["review"] == "1");
        assert_eq!(r["profile"], "incomplete");
        assert_eq!(
            r["review"] == "1",
            r["score"].parse::<f32>().unwrap() >= r["cutoff"].parse::<f32>().unwrap()
        );
    }
    let core = fs::read_to_string(d.join("core.bed")).unwrap();
    let ids: Vec<_> = core
        .lines()
        .map(|line| line.split('\t').nth(3).unwrap())
        .collect();
    let core_ids: Vec<_> = rows
        .iter()
        .filter(|r| r["core"] == "1")
        .map(|r| r["representative_id"].as_str())
        .collect();
    assert_eq!(ids, core_ids);
    assert!(!ranking(&d, "incomplete")
        .args(["--core-bed", "shared.bed", "--rescue-bed", "shared.bed"])
        .output()
        .unwrap()
        .status
        .success());
    reads.reverse();
    write_bam(&d, &reads);
    let cat = fs::read_to_string(d.join("catalog.bed")).unwrap();
    fs::write(
        d.join("catalog.bed"),
        cat.lines().rev().collect::<Vec<_>>().join("\n") + "\n",
    )
    .unwrap();
    let mut counts = COUNTS.lines().collect::<Vec<_>>();
    counts[1..].reverse();
    fs::write(d.join("counts.csv"), counts.join("\n") + "\n").unwrap();
    assert_success(
        &ranking(&d, "incomplete")
            .arg("--features")
            .output()
            .unwrap(),
        "rerank",
    );
    assert_eq!(rows, ranked_rows(&d));
}

#[test]
fn ranking_excludes_zero_support_and_uses_inclusive_tier_without_a_budget() {
    let d = fixture();
    write_bam(&d, &[]);
    fs::write(
        d.join("counts.csv"),
        COUNTS.replace("reverse,1", "reverse,0"),
    )
    .unwrap();
    let run = || {
        ranking(&d, "complete")
            .args(["--review-bed", "review.bed"])
            .output()
            .unwrap()
    };
    assert_success(&run(), "full guide");
    let rows = ranked_rows(&d);
    assert_eq!(rows.len(), 1);
    assert_eq!(rows[0]["profile"], "complete");
    assert_eq!(rows[0]["exact_chain_reads"], "0");
    assert!(!rows[0].contains_key("min_pair"));
    assert_eq!(
        fs::read_to_string(d.join("review.bed"))
            .unwrap()
            .lines()
            .count(),
        usize::from(rows[0]["review"] == "1")
    );
    fs::write(
        d.join("counts.csv"),
        COUNTS
            .replace("reverse,1", "reverse,0")
            .replace(",2.5", ",0"),
    )
    .unwrap();
    assert_success(&run(), "no candidates");
    assert!(ranked_rows(&d).is_empty());
    assert!(fs::read(d.join("review.bed")).unwrap().is_empty());
}

#[test]
fn ranking_rejects_count_mismatches_nonfinite_support_aliases_and_bad_budgets() {
    let d = fixture();
    write_bam(&d, &[]);
    for bad in ["NaN", "-2", "inf", "1e100", ""] {
        fs::write(d.join("counts.csv"), COUNTS.replace("2.5", bad)).unwrap();
        assert!(!ranking(&d, "complete").output().unwrap().status.success());
    }
    for bad in [
        COUNTS.replace("X,forward,2.5\n", ""),
        format!("{COUNTS}X,forward,1\n"),
        format!("{COUNTS}X,other,2\n"),
        COUNTS.replace("isoform_id", "id"),
    ] {
        fs::write(d.join("counts.csv"), bad).unwrap();
        assert!(!ranking(&d, "complete").output().unwrap().status.success());
    }
    fs::write(d.join("counts.csv"), COUNTS).unwrap();
    for extra in [
        vec!["--review-bed", "./ranking.tsv"],
        vec!["--review-bed", "genome.fa.fai"],
        vec!["--top-k", "1"],
        vec!["--review-bed", "review.bed", "--top-k", "0"],
    ] {
        assert!(!ranking(&d, "incomplete")
            .args(extra)
            .output()
            .unwrap()
            .status
            .success());
    }
    assert!(!ranking(&d, "unknown").output().unwrap().status.success());
    assert!(!d.join("ranking.tsv").exists());
    fs::hard_link(d.join("counts.csv"), d.join("ranking.tsv")).unwrap();
    assert!(!ranking(&d, "complete").output().unwrap().status.success());
    assert_eq!(fs::read_to_string(d.join("counts.csv")).unwrap(), COUNTS);
}

#[test]
fn ranking_requires_consecutive_introns_to_flag_a_guide_fragment() {
    let d = fixture();
    // On +, candidate introns 40-80,100-120 form a prefix. On -, they form
    // a suffix. The third candidate skips the middle intron of the guide.
    let mut references = String::new();
    let mut catalog = String::new();
    let mut counts = String::from("gene,isoform_id,count\n");
    for (strand, id) in [("+", "plus"), ("-", "minus")] {
        references.push_str(&format!(
            "chr1\t0\t220\tref_{id}\t0\t{strand}\t0\t220\t0\t4\t40,20,20,40,\t0,80,120,180,\n"
        ));
        catalog.push_str(&format!(
            "chr1\t20\t136\t{id}\t0\t{strand}\t20\t136\t0\t3\t20,20,16,\t0,60,100,\n"
        ));
        counts.push_str(&format!("Y,{id},1\n"));
    }
    catalog.push_str("chr1\t20\t204\tcombo\t0\t+\t20\t204\t0\t3\t20,60,24,\t0,60,160,\n");
    counts.push_str("Y,combo,9\n");
    fs::write(d.join("reference.bed"), references).unwrap();
    fs::write(d.join("catalog.bed"), catalog).unwrap();
    fs::write(d.join("counts.csv"), counts).unwrap();
    write_bam(&d, &[]);
    assert_success(
        &ranking(&d, "incomplete")
            .arg("--features")
            .output()
            .unwrap(),
        "partial chains",
    );
    let rows = ranked_rows(&d);
    assert_eq!(rows.len(), 3);
    for r in rows {
        let id = &r["representative_id"];
        assert_eq!(r["n_novel"], "0");
        assert_eq!(r["partial"] == "1", id != "combo");
        assert_eq!(r["prefix"] == "1", id == "plus");
        assert_eq!(r["suffix"] == "1", id == "minus");
        assert_eq!(r["known_pair_fraction"] == "1", id != "combo");
        assert_eq!(r["first_exon"], if id == "minus" { "16" } else { "20" });
    }
}

#[test]
fn a_canonical_seed_with_minor_deletion_jitter_moves_to_the_warning_block() {
    use Kind::*;
    let d = fixture();
    fs::write(d.join("counts.csv"), COUNTS).unwrap();
    let mut fa = fs::read(d.join("genome.fa")).unwrap();
    fa[6 + 26..6 + 28].copy_from_slice(b"GT");
    fa[6 + 34..6 + 36].copy_from_slice(b"AG");
    fs::write(d.join("genome.fa"), &fa).unwrap();
    let seed = [
        (Match, 6),
        (Deletion, 10),
        (Match, 4),
        (Skip, 40),
        (Match, 20),
    ];
    let jitter = [
        (Match, 5),
        (Deletion, 10),
        (Match, 5),
        (Skip, 40),
        (Match, 20),
    ];
    let mut reads = vec![
        record("a", false, &seed, false),
        record("b", false, &seed, false),
        record("c", false, &jitter, false),
        record("d", false, SPLICE, false),
    ];
    write_bam(&d, &reads);
    for profile in ["incomplete", "complete"] {
        assert_success(
            &ranking(&d, profile).output().unwrap(),
            "rank a clustered gap",
        );
        let rows = ranked_rows(&d);
        let tail = rows.last().unwrap();
        assert_eq!(tail["chain"], "chr1:+:40-80");
        assert_eq!(tail["exact_chain_reads"], "4");
        assert_eq!(tail["splice_like_gaps"], "26-36:2/3");
        assert_eq!(tail["core"], "0");
        assert!(tail["representative_flags"].contains("recurrent_splice_like_deletion"));
        assert_eq!(tail["review"], "0");
        assert!(
            tail["score"].parse::<f32>().unwrap() < tail["model_margin"].parse::<f32>().unwrap()
        );
    }
    // Repeated observations of an intact exon end the strict majority.
    reads.push(record("e", false, SPLICE, false));
    reads.push(record("f", false, SPLICE, false));
    write_bam(&d, &reads);
    assert_success(
        &ranking(&d, "complete").output().unwrap(),
        "preserve an unresolved tie",
    );
    for r in ranked_rows(&d) {
        assert_eq!(r["splice_like_gaps"], "");
    }
    // The supporting motif must be located at the repeated seed.
    fa[6 + 26] = b'C';
    fs::write(d.join("genome.fa"), fa).unwrap();
    write_bam(&d, &reads[..4]);
    assert_success(
        &ranking(&d, "complete").output().unwrap(),
        "noncanonical deletion",
    );
    for r in ranked_rows(&d) {
        assert_eq!(r["splice_like_gaps"], "");
    }
}

#[test]
fn reverse_strand_deletions_need_two_uninterrupted_flanks() {
    use Kind::*;
    let d = fixture();
    fs::write(d.join("counts.csv"), COUNTS).unwrap();
    let mut fa = fs::read(d.join("genome.fa")).unwrap();
    fa[6 + 165..6 + 167].copy_from_slice(b"CT");
    fa[6 + 173..6 + 175].copy_from_slice(b"AC");
    fs::write(d.join("genome.fa"), &fa).unwrap();
    for (n, expected) in [(5, "165-175:3/3"), (2, "")] {
        let ops = [
            (Match, 20),
            (Skip, 40),
            (Match, 5),
            (Deletion, 10),
            (Match, n),
        ];
        let reads: Vec<_> = (0..3)
            .map(|i| record(&format!("rev{i}"), true, &ops, false))
            .collect();
        write_bam(&d, &reads);
        assert_success(
            &ranking(&d, "complete").output().unwrap(),
            "audit minus-strand gap",
        );
        let rows = ranked_rows(&d);
        let r = rows
            .iter()
            .find(|r| r["chain"] == "chr1:-:120-160")
            .unwrap();
        assert_eq!(r["splice_like_gaps"], expected);
        if n == 5 {
            assert_eq!(r["review"], "0");
        }
    }
}

#[test]
fn optional_recovery_adds_observed_chains_but_no_fabricated_counts() {
    use Kind::*;
    let d = fixture();
    fs::write(d.join("counts.csv"), COUNTS).unwrap();
    let mut fa = fs::read(d.join("genome.fa")).unwrap();
    fa[6 + 48..6 + 50].copy_from_slice(b"GT");
    fa[6 + 88..6 + 90].copy_from_slice(b"AG");
    fs::write(d.join("genome.fa"), &fa).unwrap();
    let ops = [(Match, 28), (Skip, 42), (Match, 25)];
    let mut reads = vec![
        record("one", false, &ops, false),
        record("two", false, &ops, false),
        record("orig", false, SPLICE, false),
    ];
    write_bam(&d, &reads);
    assert_success(
        &ranking(&d, "complete").arg("--features").output().unwrap(),
        "no supplement",
    );
    let original = ranked_rows(&d);
    assert_eq!(original.len(), 2);
    let recover = || {
        ranking(&d, "complete")
            .args([
                "--features",
                "--rescue-bed",
                "more.bed",
                "--review-bed",
                "first.bed",
                "--top-k",
                "1",
            ])
            .output()
            .unwrap()
    };
    assert_success(&recover(), "optional raw candidates");
    let rows = ranked_rows(&d);
    assert_eq!(rows.len(), 3);
    let add = rows.iter().find(|r| r["origin"] == "recovered").unwrap();
    assert_eq!(add["chain"], "chr1:+:48-90");
    assert_eq!(add["native_support"], "0");
    assert_eq!(add["exact_chain_reads"], "2");
    assert_eq!(add["models"], "0");
    assert_eq!(add["min_clean"], "2");
    let bed = fs::read_to_string(d.join("more.bed")).unwrap();
    assert_eq!(bed.lines().count(), 1);
    assert!(bed.starts_with("chr1\t20\t115\tTC_recovery_"));
    assert_eq!(bed.split('\t').nth(3).unwrap(), add["representative_id"]);
    assert_eq!(
        fs::read_to_string(d.join("first.bed"))
            .unwrap()
            .lines()
            .count(),
        1
    );
    for q in original {
        let v = rows.iter().find(|r| r["chain"] == q["chain"]).unwrap();
        for (key, val) in q {
            if key != "rank" {
                assert_eq!(v[&key], val, "{key}");
            }
        }
    }
    reads.reverse();
    write_bam(&d, &reads);
    assert_success(&recover(), "permuted observations");
    assert_eq!(ranked_rows(&d), rows);
    assert_eq!(fs::read_to_string(d.join("counts.csv")).unwrap(), COUNTS);
    // A singleton or reused query cannot create two independent molecules.
    write_bam(&d, &reads[..2]);
    assert_success(&recover(), "one read is insufficient");
    assert_eq!(ranked_rows(&d).len(), 2);
    assert!(fs::read(d.join("more.bed")).unwrap().is_empty());
    write_bam(&d, &[reads[1].clone(), reads[1].clone()]);
    assert!(!recover().status.success());
}

#[test]
fn no_supplement_for_a_zero_count_original_or_unknown_splice_motif() {
    use Kind::*;
    let d = fixture();
    fs::write(
        d.join("counts.csv"),
        COUNTS
            .replace("X,forward,2.5", "X,forward,0")
            .replace("X,wrong_end,2.5", "X,wrong_end,0"),
    )
    .unwrap();
    let new = [(Match, 28), (Skip, 42), (Match, 25)];
    let mut r = vec![];
    for i in 0..5 {
        r.push(record(&format!("a{i}"), false, SPLICE, false));
        r.push(record(&format!("b{i}"), false, &new, false));
    }
    write_bam(&d, &r);
    assert_success(
        &ranking(&d, "incomplete")
            .args(["--rescue-bed", "more.bed"])
            .output()
            .unwrap(),
        "skip excluded hypotheses",
    );
    assert_eq!(ranked_rows(&d).len(), 1);
    assert!(fs::read(d.join("more.bed")).unwrap().is_empty());
    let original = fs::read(d.join("catalog.bed")).unwrap();
    for name in [
        "catalog.bed",
        "reference.bed",
        "counts.csv",
        "genome.fa",
        "reads.bam",
        "ranking.tsv",
    ] {
        assert!(!ranking(&d, "complete")
            .args(["--rescue-bed", name])
            .output()
            .unwrap()
            .status
            .success());
    }
    assert_eq!(fs::read(d.join("catalog.bed")).unwrap(), original);
}

#[test]
fn longer_molecules_support_separate_structural_warnings_and_keep_original_counts() {
    use Kind::*;
    let d = fixture();
    // Reference and observed path: 40-80,100-120,140-180. The shortened
    // transcripts omit the last intron and an interior intron, respectively.
    fs::write(
        d.join("reference.bed"),
        "chr1\t0\t220\tref\t0\t+\t0\t220\t0\t4\t40,20,20,40,\t0,80,120,180,\n",
    )
    .unwrap();
    fs::write(
        d.join("catalog.bed"),
        concat!(
            "chr1\t20\t136\tprefix\t0\t+\t20\t136\t0\t3\t20,20,16,\t0,60,100,\n",
            "chr1\t20\t204\treta\t0\t+\t20\t204\t0\t3\t20,60,24,\t0,60,160,\n"
        ),
    )
    .unwrap();
    let counts = "gene,isoform_id,count\nY,prefix,3\nY,reta,10\n";
    fs::write(d.join("counts.csv"), counts).unwrap();
    let full = &[
        (Match, 20),
        (Skip, 40),
        (Match, 20),
        (Skip, 20),
        (Match, 20),
        (Skip, 40),
        (Match, 40),
    ];
    let mut reads = vec![
        record(
            "short",
            false,
            &[
                (Match, 20),
                (Skip, 40),
                (Match, 20),
                (Skip, 20),
                (Match, 16),
            ],
            false,
        ),
        record(
            "long",
            false,
            &[
                (Match, 20),
                (Skip, 40),
                (Match, 60),
                (Skip, 40),
                (Match, 24),
            ],
            false,
        ),
    ];
    for i in 0..8 {
        reads.push(record(&format!("parent{i}"), false, full, false));
    }
    write_bam(&d, &reads);
    let run = |profile| {
        assert_success(
            &ranking(&d, profile)
                .args([
                    "--features",
                    "--review-bed",
                    "review.bed",
                    "--core-bed",
                    "core.bed",
                ])
                .output()
                .unwrap(),
            "rank competing chains",
        );
        ranked_rows(&d)
    };
    let rows = run("incomplete");
    assert_eq!(rows.len(), 2);
    for r in &rows {
        let short = r["representative_id"] == "prefix";
        assert_eq!(
            r["caution"],
            if short {
                "competing_3prime_extension"
            } else {
                "competing_internal_splice,end_supported_alternative"
            }
        );
        assert_eq!(r["native_support"], if short { "3" } else { "10" });
        assert_eq!(r["exact_chain_reads"], "1");
        assert_eq!(r["longer3"], if short { "8" } else { "0" });
        assert_eq!(r["at_donor"], r["longer3"]);
        assert_eq!(r["skip_internal"], if short { "0" } else { "8" });
        assert_eq!(r["guide_skip"], if short { "0" } else { "1" });
        assert_eq!(r["internal_span"], if short { "20" } else { "60" });
        assert_eq!(r["core"], "0");
        let score = r["score"].parse::<f64>().unwrap();
        if short {
            assert_eq!(r["review"], "0");
            assert!(score < 0.);
        } else {
            assert_eq!(r["review"], "1");
            assert!((1.0..1.5).contains(&score));
            assert!(
                r["retention_margin"].parse::<f32>().unwrap()
                    >= r["review_threshold"].parse::<f32>().unwrap()
            );
        }
    }
    let bed = fs::read_to_string(d.join("review.bed")).unwrap();
    assert_eq!(bed.lines().count(), 1);
    assert_eq!(bed.split('\t').nth(3), Some("reta"));
    assert_eq!(fs::metadata(d.join("core.bed")).unwrap().len(), 0);
    // Mere catalog support is insufficient. Remove the intact read
    // supporting the alternative while leaving all eight parents.
    let no_alternative: Vec<_> = reads
        .iter()
        .filter(|q| !q.name().is_some_and(|s| s.starts_with(b"long")))
        .cloned()
        .collect();
    write_bam(&d, &no_alternative);
    let absent = run("incomplete");
    let dropped = absent
        .iter()
        .find(|q| q["representative_id"] == "reta")
        .unwrap();
    assert_eq!(dropped["exact_chain_reads"], "0");
    assert_eq!(dropped["native_support"], "10");
    assert_eq!(dropped["missing_gap"], "20");
    assert_eq!(dropped["core"], "0");
    assert_eq!(dropped["novel_bonus"], "0");
    assert_eq!(
        dropped["caution"],
        "competing_internal_splice,no_exact_chain,unobserved_omission"
    );
    assert_eq!(dropped["review"], "0");
    assert_eq!(fs::metadata(d.join("review.bed")).unwrap().len(), 0);
    let comprehensive = run("complete");
    let absent = comprehensive
        .iter()
        .find(|q| q["representative_id"] == "reta")
        .unwrap();
    assert_eq!(absent["caution"], "no_exact_chain,unobserved_omission");
    assert_eq!(absent["review"], "0");
    assert_eq!(absent["core"], "0");
    assert!(absent["score"].parse::<f64>().unwrap() < 0.);
    reads.reverse();
    write_bam(&d, &reads);
    assert_eq!(run("incomplete"), rows);
    // A competing molecule alone cannot veto a plausible alternative in
    // the comprehensive profile when there is no local splice competition.
    assert!(run("complete").iter().all(|r| r["caution"].is_empty()));
    reads.retain(|q| !q.name().is_some_and(|s| s.starts_with(b"parent0")));
    write_bam(&d, &reads);
    let rows = run("incomplete");
    let retained = rows
        .iter()
        .find(|r| r["representative_id"] == "reta")
        .unwrap();
    assert_eq!(retained["skip_internal"], "7");
    assert!(retained["caution"].is_empty());
    assert_eq!(fs::read_to_string(d.join("counts.csv")).unwrap(), counts);
}

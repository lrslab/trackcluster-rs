use super::*;

fn library(weak: usize, strong: usize, minus: bool, mq: u8, private_bases: bool) -> TestDir {
    let r = TestDir::new("count_recurrence");
    let strand = if minus { "-" } else { "+" };
    let core = [(0, 20), (40, 60), (80, 100)];
    let parent = [(0, 20), (40, 100)];
    let transform = |e: &[(usize, usize)]| -> Vec<_> {
        if minus {
            e.iter().rev().map(|&(l, h)| (512 - h, 512 - l)).collect()
        } else {
            e.to_vec()
        }
    };
    let mut g = genome();
    if minus {
        g = g
            .into_iter()
            .rev()
            .map(|c| match c {
                b'A' => b'T',
                b'T' => b'A',
                b'G' => b'C',
                _ => b'G',
            })
            .collect();
    }
    fs::write(
        r.join("ref.fa"),
        format!(">chr1\n{}\n", String::from_utf8(g).unwrap()),
    )
    .unwrap();
    fs::write(r.join("ref.fa.fai"), "chr1\t512\t6\t512\t513\n").unwrap();
    let a = tx("x", strand, &transform(&core));
    let b = tx("p", strand, &transform(&parent));
    fs::write(r.join("models.bed"), a + &b).unwrap();
    fs::write(
        r.join("ref.bed"),
        if private_bases {
            b
        } else {
            b + &tx("z", strand, &transform(&[(0, 60), (80, 100)]))
        },
    )
    .unwrap();
    let h = noodles_sam::Header::builder()
        .add_reference_sequence(
            "chr1".to_owned(),
            Map::<ReferenceSequence>::new(NonZeroUsize::new(512).unwrap()),
        )
        .build();
    let mut w = noodles_bam::io::Writer::new(fs::File::create(r.join("reads.bam")).unwrap());
    w.write_header(&h).unwrap();
    let mut pairs = String::new();
    for (n, id, ex) in [
        (weak, "x", transform(&core)),
        (strong, "p", transform(&parent)),
    ] {
        for j in 0..n {
            let name = format!("{id}_{j}");
            let mut ops = vec![];
            for (i, &(l, h)) in ex.iter().enumerate() {
                if i > 0 {
                    ops.push(Op::new(Kind::Skip, l - ex[i - 1].1));
                }
                ops.push(Op::new(Kind::Match, h - l));
            }
            let cigar: Cigar = ops.into_iter().collect();
            let len = cigar.read_length();
            let base = if private_bases {
                b'A'
            } else if minus {
                b'G'
            } else {
                b'C'
            };
            let rec = RecordBuf::builder()
                .set_name(name.as_str())
                .set_flags(if minus {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                })
                .set_reference_sequence_id(0)
                .set_alignment_start((ex[0].0 + 1).to_string().parse().unwrap())
                .set_mapping_quality(MappingQuality::try_from(mq).unwrap())
                .set_cigar(cigar)
                .set_sequence(Sequence::from(vec![base; len]))
                .set_quality_scores(QualityScores::from(vec![30; len]))
                .build();
            w.write_alignment_record(&h, &rec).unwrap();
            pairs.push_str(&format!("{name}\t{id}\n"));
        }
    }
    w.try_finish().unwrap();
    fs::write(r.join("ids"), pairs).unwrap();
    r
}

fn invoke(root: &Path, name: &str, id: &str, peers: &[&Path], depth: bool) -> Output {
    let mut a = vec![
        "--preset",
        "balanced",
        "--library-type",
        "drna",
        "--min-local-percent",
        "1",
        "--reject-deletion",
        "--recurrence-id",
        id,
    ];
    if peers.is_empty() {
        a.push("--write-recurrence");
    }
    for p in peers {
        a.extend(["--recurrence-peer", p.to_str().unwrap()]);
    }
    if depth {
        a.push("--recurrence-depth");
    }
    run(root, name, &a)
}
fn read(root: &Path, part: &str) -> String {
    fs::read_to_string(root.join(part)).unwrap()
}

#[test]
fn both_strands_local_floor_and_no_default_change() {
    for minus in [true, false] {
        let a = library(5, 501, minus, 60, false);
        let b = library(6, 599, minus, 60, false);
        let c = library(5, 500, minus, 60, false);
        assert_success(&invoke(&b, "b", "b", &[], false), "peer export");
        assert_success(&invoke(&a, "a", "a", &[], false), "local export");
        assert_success(&invoke(&c, "c", "c", &[], false), "exactly one percent");
        assert!(read(&a, "a/decisions.tsv").contains("\tlow_local_fraction\t5\t0\t"));
        assert!(read(&c, "c/decisions.tsv").contains("\taccepted\t5\t5\t"));
        assert_success(
            &invoke(&a, "rescued", "a", &[&b.join("b")], false),
            "low fraction",
        );
        assert!(read(&a, "rescued/decisions.tsv").contains("\trecurrent_fraction\t5\t5\t"));
        assert_eq!(read(&a, "ids"), read(&a, "rescued/read_to_isoform.tsv"));
        assert_eq!(read(&a, "rescued/recurrence_reads.tsv").lines().count(), 6);
        assert!(
            !invoke(&a, "duplicate", "a", &[&b.join("b"), &b.join("b")], false)
                .status
                .success()
        );
        assert!(!invoke(&a, "self", "other_id", &[&a.join("a")], false)
            .status
            .success());
        assert!(!invoke(&a, "alias", "b", &[&b.join("b")], false)
            .status
            .success());
        assert!(!invoke(&c, "recursive", "c", &[&a.join("rescued")], false)
            .status
            .success());
        assert!(!invoke(&a, "rescued", "a", &[&b.join("b")], true)
            .status
            .success());
        fs::write(b.join("b/recurrence_witnesses.tsv"), "modified").unwrap();
        assert!(!invoke(&a, "corrupt", "a", &[&b.join("b")], false)
            .status
            .success());
    }
}

#[test]
fn independent_depth_gate_pooled_minimum_and_peer_order() {
    let a = library(4, 10, false, 60, false);
    let b = library(3, 11, false, 60, false);
    let c = library(3, 15, false, 60, false);
    let d = library(2, 17, false, 60, false);
    for (root, id) in [(&a, "a"), (&b, "b"), (&c, "c"), (&d, "d")] {
        assert_success(&invoke(root, "out", id, &[], false), "first pass");
    }
    for (name, depth, peers, ok) in [
        ("no", false, vec![b.join("out"), c.join("out")], false),
        ("nine", true, vec![b.join("out"), d.join("out")], false),
        ("ten", true, vec![b.join("out"), c.join("out")], true),
        ("swap", true, vec![c.join("out"), b.join("out")], true),
    ] {
        let paths: Vec<_> = peers.iter().map(|p| p.as_path()).collect();
        assert_success(&invoke(&a, name, "a", &paths, depth), "test repeated depth");
        assert_eq!(
            read(&a, &format!("{name}/decisions.tsv")).contains("recurrent_depth"),
            ok
        );
    }
    assert_eq!(read(&a, "ids"), read(&a, "ten/read_to_isoform.tsv"));
    assert_eq!(
        read(&a, "ten/recurrence.tsv"),
        read(&a, "swap/recurrence.tsv")
    );
    assert_eq!(read(&a, "ten/run.json"), read(&a, "swap/run.json"));
}

#[test]
fn failed_anchors_mq19_singletons_and_ambiguous_sample_ids_do_not_vote() {
    for (n, q, bad) in [(6, 60, true), (6, 19, false), (1, 60, false)] {
        let a = library(n, 710, false, q, bad);
        assert_success(&invoke(&a, "export", "S1", &[], false), "vetoed export");
        assert_eq!(
            read(&a, "export/recurrence_witnesses.tsv").lines().count(),
            1
        );
        assert!(!invoke(&a, "invalid", "a,b", &[], false).status.success());
        assert!(!invoke(&a, "invalid", "a", &[], true).status.success());
    }
}

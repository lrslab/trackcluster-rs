use super::{assert_success, fixture, fs, genome, run, tx, TestDir};

const EX: [(usize, usize); 3] = [(0, 20), (40, 60), (80, 100)];
const FLAGS: [&str; 3] = ["--library-type", "drna", "--reject-deletion"];

fn locus(depth: usize, tail: bool) -> TestDir {
    let mut seq = vec![b'C'; 60];
    if tail {
        seq.extend_from_slice(b"AAAAAAAA");
    }
    let root = fixture(&EX, false, &seq, if tail { 8 } else { 0 }, depth, genome());
    let reference = tx("r1", "+", &EX[..2]) + &tx("r2", "+", &EX[1..]);
    fs::write(root.join("ref.bed"), reference).unwrap();
    fs::write(root.join("models.bed"), tx("x", "+", &EX)).unwrap();
    root
}

fn peer(depth: usize) -> TestDir {
    let dir = locus(depth, true);
    let args = [&FLAGS[..], &["--write-chain-ends"]].concat();
    assert_success(&run(&dir, "panel", &args), "export endpoints");
    let s = fs::read_to_string(dir.join("panel/chain_ends.tsv")).unwrap();
    assert!(s.contains(&format!("\t{depth}\n")), "{s}");
    dir
}

#[test]
fn require_independent_peers_and_restore_only_a_confirmed_molecule() {
    let one = peer(5);
    let two = peer(6);
    let a = one.join("panel");
    let b = two.join("panel");
    let aa = a.to_str().unwrap();
    let bb = b.to_str().unwrap();
    let pair = |p, q| {
        [
            &FLAGS[..],
            &["--confirm-chain-ends", p, "--confirm-chain-ends", q],
        ]
        .concat()
    };
    let m = locus(1, true);
    assert_success(&run(&m, "before", &FLAGS), "original");
    let calls = |x: &str| fs::read_to_string(m.join(x).join("read_to_isoform.tsv")).unwrap();
    assert!(!calls("before").contains("r0\tx"));
    assert_success(&run(&m, "after", &pair(aa, bb)), "confirm");
    assert_success(&run(&m, "after", &pair(bb, aa)), "reuse");
    assert!(calls("after").contains("r0\tx"));
    let r = fs::read_to_string(m.join("after/end_confirmations.tsv")).unwrap();
    assert!(r.contains("\t2\t11\n"), "{r}");
    let singleton = [&FLAGS[..], &["--confirm-chain-ends", aa]].concat();
    assert!(!run(&m, "one", &singleton).status.success());
    assert!(!run(&m, "dup", &pair(bb, bb)).status.success());
    assert!(!run(&one, "self", &pair(aa, bb)).status.success());
    let no_tail = locus(1, false);
    assert_success(&run(&no_tail, "no_tail", &pair(aa, bb)), "no tail");
    let r = fs::read_to_string(no_tail.join("no_tail/end_confirmations.tsv")).unwrap();
    assert_eq!(r.lines().count(), 1);
    fs::write(a.join("chain_ends.tsv"), "mutated").unwrap();
    assert!(!run(&m, "corrupt", &pair(aa, bb)).status.success());
}

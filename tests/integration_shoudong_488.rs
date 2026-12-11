mod common;

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};
use std::process::Command;

use common::{assert_success, TestDir};
use trackcluster_rs::count::read_read_to_isoform_tsv;
use trackcluster_rs::io::bed::{count_rejected_reads_tsv, read_bed12};
use trackcluster_rs::model::{Coord, Interval, Strand, Transcript};

fn bed(path: &Path) -> Vec<Transcript> {
    read_bed12(path)
        .and_then(|rows| rows.collect())
        .unwrap_or_else(|error| panic!("read {}: {error}", path.display()))
}

fn splice_chain(tx: &Transcript) -> Vec<Interval> {
    let mut chain = tx.introns();
    if tx.strand == Strand::Minus {
        chain.reverse();
    }
    chain
}

// The full-length reads of each retained novel chain in this fixture all have distinct
// starts and distinct ends. Each coordinate gets one vote, so the strand-oriented
// lower median determines each end (docs/behavior/cluster.md, "Junction-mode isoform ends").
fn voted_end(mut positions: Vec<Coord>, strand: Strand) -> Coord {
    positions.sort_unstable();
    assert!(
        positions.windows(2).all(|pair| pair[0] != pair[1]),
        "expected distinct full-length read ends in this fixture"
    );
    let index = match strand {
        Strand::Plus => (positions.len() - 1) / 2,
        Strand::Minus => positions.len() / 2,
        Strand::Unknown => panic!("expected a stranded Shoudong gene"),
    };
    positions[index]
}

fn novel_id(tx: &Transcript) -> String {
    // Independently encode the published catalog ID using the Python exon coordinates.
    let hex = |text: &str| text.bytes().map(|b| format!("{b:02x}")).collect::<String>();
    let gene = hex(tx.metadata().gene_id().expect("gene in Python BED"));
    let chrom = hex(&tx.chrom);
    let strand = match tx.strand {
        Strand::Plus => 'p',
        Strand::Minus => 'm',
        Strand::Unknown => panic!("expected a stranded Shoudong gene"),
    };
    let exons = tx
        .exons
        .iter()
        .map(|e| format!("{}-{}", e.start, e.end))
        .collect::<Vec<_>>()
        .join(";");
    format!("tc_novel_v1:{gene}:{chrom}:{strand}:{exons}")
}

// Python 0.1.8 keeps every score-zero read at sw_score=-1, after junction correction.
// Its BED provides independent corrected structures for every molecule. On these two
// loci no chain reaches the five reads needed for a distinct terminal site or alternative
// start. No-SL clustering therefore keeps the reference and the maximal 3'-anchored
// splice chains. A 5' fragment belongs to every compatible retained chain.
fn catalog_from_python(
    python: &[Transcript],
    reference: &Transcript,
    reads: &[Transcript],
) -> (Vec<Transcript>, Vec<(String, String)>) {
    let mut input_ids: BTreeSet<_> = reads.iter().map(|tx| tx.name.as_str()).collect();
    assert_eq!(input_ids.len(), reads.len(), "duplicate input molecule");
    assert!(input_ids.insert(&reference.name));
    assert_eq!(
        python.len(),
        input_ids.len(),
        "expected the unmerged Python sw_score=-1 catalog"
    );
    assert_eq!(
        python
            .iter()
            .map(|tx| tx.name.as_str())
            .collect::<BTreeSet<_>>(),
        input_ids,
        "expected the Python sw_score=-1 output with a row per input molecule and reference"
    );

    let reference_chain = splice_chain(reference);
    let mut groups: BTreeMap<Vec<Interval>, Vec<&Transcript>> = BTreeMap::new();
    groups.entry(reference_chain.clone()).or_default();
    for tx in python {
        assert_eq!((&tx.chrom, tx.strand), (&reference.chrom, reference.strand));
        if tx.name == reference.name {
            assert_eq!(tx.exons, reference.exons, "Python reference structure");
        } else {
            let chain = splice_chain(tx);
            assert!(!chain.is_empty(), "expected a spliced Shoudong read");
            groups.entry(chain).or_default().push(tx);
        }
    }
    assert!(
        groups.values().all(|group| group.len() < 5),
        "fixture has a chain with terminal-site support"
    );

    let mut catalog = Vec::new();
    let mut pairs = Vec::new();
    for (chain, full_length) in &groups {
        let isoform = if *chain == reference_chain {
            reference.clone()
        } else {
            if groups
                .keys()
                .any(|other| other.len() > chain.len() && other.ends_with(chain))
            {
                continue;
            }
            let start = voted_end(
                full_length.iter().map(|tx| tx.tx_start).collect(),
                reference.strand,
            );
            let end = voted_end(
                full_length.iter().map(|tx| tx.tx_end).collect(),
                reference.strand,
            );
            // Each voted span occurs in the independent Python BED at these loci.
            let mut tx = full_length
                .iter()
                .copied()
                .find(|tx| (tx.tx_start, tx.tx_end) == (start, end))
                .expect("Python record with the voted ends")
                .clone();
            tx.name = novel_id(&tx);
            tx
        };
        for (fragment, members) in &groups {
            if chain.ends_with(fragment) {
                pairs.extend(
                    members
                        .iter()
                        .map(|read| (read.name.clone(), isoform.name.clone())),
                );
            }
        }
        catalog.push(isoform);
    }

    pairs.sort_unstable();
    let mut coverage: BTreeMap<&str, f64> = BTreeMap::new();
    for candidates in pairs.chunk_by(|left, right| left.0 == right.0) {
        for (_, isoform) in candidates {
            *coverage.entry(isoform).or_default() += 1.0 / candidates.len() as f64;
        }
    }
    for tx in &mut catalog {
        let support = coverage.get(tx.name.as_str()).copied().unwrap_or_default();
        tx.metadata_mut().set_name2(format!("|{support}"));
    }
    catalog.sort_by(|left, right| left.name.cmp(&right.name));
    (catalog, pairs)
}

fn check_gene(gene: &str, read_count: usize) {
    let root = std::env::var_os("TRACKCLUSTER_SHOUDONG_488_ROOT")
        .filter(|path| !path.is_empty())
        .expect("set TRACKCLUSTER_SHOUDONG_488_ROOT to the dataset directory containing tracktest");
    let dir = PathBuf::from(root).join("tracktest").join(gene);
    let reads_path = dir.join(format!("{gene}_nano.bed"));
    let reference_path = dir.join(format!("{gene}_gff.bed"));
    let reads = bed(&reads_path);
    assert_eq!(reads.len(), read_count, "{gene} input reads");
    assert!(
        reads
            .iter()
            .all(|read| read.score == 0 && read.metadata().sample_group() == Some("488_aba_1_s")),
        "{gene} score-zero reads from sample 488_aba_1_s"
    );
    let refs = bed(&reference_path);
    let [reference] = refs.as_slice() else {
        panic!("expected one reference for {gene}")
    };
    assert_eq!(reference.metadata().gene_id(), Some(gene));
    let python = bed(&dir.join(format!("{gene}_simple_coveragej.bed")));
    let unused = bed(&dir.join(format!("{gene}_unused.bed")));
    assert!(unused.is_empty(), "{gene} Python retained every molecule");
    let (catalog, pairs) = catalog_from_python(&python, reference, &reads);

    let out = TestDir::new(gene);
    for threshold in ["-1", "11"] {
        let actual = out.join(format!("sw_{threshold}.bed"));
        let case = format!("{gene} --sw-score {threshold}");
        let output = Command::new(env!("CARGO_BIN_EXE_trackcluster"))
            .arg("clusterj")
            .arg("--reads")
            .arg(&reads_path)
            .arg("--reference")
            .arg(&reference_path)
            .arg("--out")
            .arg(&actual)
            .args(["--sw-score", threshold])
            .output()
            .expect("run clusterj");
        assert_success(&output, &case);

        let observed = bed(&actual);
        assert_eq!(observed.len(), catalog.len(), "{case} isoform count");
        for (row, expected) in observed.iter().zip(&catalog) {
            assert_eq!(row, expected, "{case} catalog row for {}", expected.name);
        }
        assert_eq!(
            read_read_to_isoform_tsv(actual.with_extension("read_to_isoform.tsv")).unwrap(),
            pairs,
            "{case} molecule assignments"
        );
        assert_eq!(
            bed(&actual.with_extension("unused.bed")),
            unused,
            "{case} unused reads"
        );
        assert_eq!(
            count_rejected_reads_tsv(actual.with_extension("rejected_reads.tsv")).unwrap(),
            0,
            "{case} rejected reads"
        );
    }
}

#[test]
#[ignore = "requires the external Shoudong 488 Python fixture"]
fn shoudong_488_plus_strand_catalog_and_membership() {
    check_gene("ATC24-1G10010", 5);
}

#[test]
#[ignore = "requires the external Shoudong 488 Python fixture"]
fn shoudong_488_minus_strand_catalog_and_membership() {
    check_gene("ATC24-1G10020", 28);
}

use std::fs;
use std::ops::Deref;
use std::path::{Path, PathBuf};
use std::process::Output;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{SystemTime, UNIX_EPOCH};

static NEXT_TEMP_ID: AtomicU64 = AtomicU64::new(0);

/// An integration-test directory removed automatically, including during unwinding.
#[derive(Debug)]
pub struct TestDir {
    path: PathBuf,
}

impl TestDir {
    pub fn new(label: &str) -> Self {
        let nonce = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .expect("time went backwards")
            .as_nanos();
        let sequence = NEXT_TEMP_ID.fetch_add(1, Ordering::Relaxed);
        let path = std::env::temp_dir().join(format!(
            "trackcluster-test-{label}-{}-{nonce}-{sequence}",
            std::process::id()
        ));
        fs::create_dir_all(&path).expect("create managed test directory");
        Self { path }
    }

    pub fn path(&self) -> &Path {
        &self.path
    }
}

impl AsRef<Path> for TestDir {
    fn as_ref(&self) -> &Path {
        self.path()
    }
}

impl Deref for TestDir {
    type Target = Path;

    fn deref(&self) -> &Self::Target {
        self.path()
    }
}

impl Drop for TestDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.path);
    }
}

/// Assert subprocess success while retaining both output streams in failure diagnostics.
#[allow(dead_code)]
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
#[allow(dead_code)]
pub fn bed_row(name: &str, exons: &[(u32, u32)], gene: Option<&str>, score: u32) -> String {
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
        "chr1\t{start}\t{end}\t{name}\t{score}\t+\t0\t0\t0\t{}\t{sizes}\t{starts}\tnone\tnone\tnone\t{}\t{kind}\t{}\tnone\tnone\n",
        exons.len(),
        "-1,".repeat(exons.len()),
        gene.unwrap_or("none")
    )
}

/// Reads that are counted correctly only with the option their isoforms were clustered with.
#[allow(dead_code)]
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
#[allow(dead_code)]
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
#[allow(dead_code)]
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

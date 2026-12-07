//! A standing check on real genes that are kept outside version control.
//!
//! `tests/genes/` holds the reads and the annotation of seven genes from three species:
//! `unc52` (C. elegans, 17 annotated transcripts of up to 35 exons), four C. nigoni genes
//! with one annotated transcript each, and human `gene-ARPC4` and `gene-CCDC82`. The
//! worm reads carry SL scores. The folder is git-ignored, so each gene is checked when its
//! folder is present and skipped otherwise; the small made-up gene below keeps the
//! checks themselves under test everywhere.
//!
//! For every gene the test runs `flow` and checks what must hold whatever the clustering
//! and counting rules are:
//!
//! - every input read is in exactly one place: assigned to an isoform, in `_unused.bed`,
//!   in `_novel.bed`, rejected, or listed in `_unassigned_reads.tsv`;
//! - an isoform's count is the number of reads assigned to it;
//! - no read is counted with an isoform whose splice sites differ from its own while
//!   another isoform has exactly its splice sites and the read fits that one;
//! - no read without introns is clustered with a spliced isoform it does not fit as the
//!   isoform ends: it lies in the isoform's last exon, within the clustering tolerances;
//! - every catalog isoform has a description and a `class4` row. Which isoforms have no
//!   `class12` row, and why, is part of the recorded numbers: that file leaves out
//!   isoforms that are no Figure 2 event on purpose.
//!
//! A second test runs every gene again on the other strand, as its mirror image, and
//! with another batch size. Neither may change which isoforms are found, which reads are
//! clustered with each, which reads are left out, or which isoform a read is counted
//! for. Clustering used to merge reads in the order of their genomic position, and on
//! these genes up to 1,689 of 1,769 reads ended up with another isoform when the gene
//! lay on the other strand. Reads that fit several isoforms equally well used to be
//! dealt out by isoform name where the isoforms tied, and the name of an isoform made
//! from reads holds its coordinates: in unc52, CniI.g359 and ARPC4, 2 to 21 such reads
//! were counted for another isoform on the other strand.
//!
//! It also compares one line of numbers per gene with `tests/golden/real_genes/summary.tsv`,
//! so that a change to clustering, counting or description shows as a diff of a few
//! numbers. After an intended change, record the new numbers with
//! `TRACKCLUSTER_UPDATE_REAL_GENES=1 cargo test --test integration_real_genes` and review
//! the diff of that file.
//!
//! `TRACKCLUSTER_REAL_GENES_ROOT` names a further directory of `<gene>/<gene>_nano.bed`
//! and `<gene>/<gene>_gff.bed` folders, such as the `tracktest` output of the Python
//! flow. Its genes get the checks, and their numbers are printed, not compared.

mod common;

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

use common::{assert_success, usable_reference, TestDir};
use sha2::{Digest, Sha256};
use trackcluster_rs::io::bed::read_bed12;
use trackcluster_rs::model::{Strand, Transcript};

/// Read-end bases that unique assignment lets lie in an intron: the default of
/// `--unique-assignment-junction-offset`.
const END_OVERHANG: u32 = 15;
/// How far clustering lets a read without introns reach into the last intron of an
/// isoform: the default of `--junction-correction-offset`.
const FRAGMENT_OVERHANG: u32 = 10;
/// How far clustering and unique counting let a read without introns run past the 3' end
/// of an isoform: the default of `--same-junction-3prime-offset`.
const FRAGMENT_REACH: u32 = 50;
/// The `--sw-score` cutoff of the SL runs: a read with a higher BED score has SL evidence.
const SL_CUTOFF: &str = "11";
const SUMMARY_FILE: &str = "tests/golden/real_genes/summary.tsv";
const UPDATE_VARIABLE: &str = "TRACKCLUSTER_UPDATE_REAL_GENES";
const EXTRA_ROOT_VARIABLE: &str = "TRACKCLUSTER_REAL_GENES_ROOT";
/// Mirror axis for the copy of a gene on the other strand: beyond every coordinate.
const MIRROR_AXIS: u32 = 400_000_000;
/// A batch size other than the default of 500 that cuts every gene into several batches.
const OTHER_BATCH_SIZE: &str = "37";

/// The genes under `tests/genes/`, and whether their BED score column holds SL evidence.
const GENES: &[(&str, bool)] = &[
    ("unc52", true),
    ("CniI.g359", true),
    ("CniII.g3599", true),
    ("CniII.g3637", true),
    ("CniII.g4212", true),
    ("gene-ARPC4", false),
    ("gene-CCDC82", false),
];

const UNASSIGNED_REASONS: &[&str] = &[
    "starts_in_intron",
    "exon_in_intron",
    "retains_intron",
    "not_in_terminal_exon",
    "junction_mismatch",
    "no_exon_overlap",
];

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Mode {
    /// The `flow` defaults: no read has SL evidence.
    SlOff,
    /// `--sw-score 11`: the BED score is SL evidence.
    Sl,
}

impl Mode {
    fn label(self) -> &'static str {
        match self {
            Self::SlOff => "sl_off",
            Self::Sl => "sw_score_11",
        }
    }
}

/// The two input files of one gene folder.
struct GeneInputs {
    name: String,
    reads: PathBuf,
    reference: PathBuf,
}

/// The inputs of `<root>/<name>/`, or `None` when the folder does not hold both files.
fn gene_inputs(root: &Path, name: &str) -> Option<GeneInputs> {
    let reads = root.join(name).join(format!("{name}_nano.bed"));
    let reference = root.join(name).join(format!("{name}_gff.bed"));
    (reads.is_file() && reference.is_file()).then(|| GeneInputs {
        name: name.to_owned(),
        reads,
        reference,
    })
}

/// The first twelve hex digits of the SHA-256 of both input files, to tell when the local
/// data is not the data the summary was recorded from.
fn inputs_digest(inputs: &GeneInputs) -> String {
    let mut hasher = Sha256::new();
    hasher.update(fs::read(&inputs.reads).unwrap());
    hasher.update(fs::read(&inputs.reference).unwrap());
    hasher
        .finalize()
        .iter()
        .take(6)
        .map(|byte| format!("{byte:02x}"))
        .collect()
}

fn run_flow(inputs: &GeneInputs, reference: &Path, mode: Mode, out: &Path, extra: &[&str]) {
    let mut command = Command::new(env!("CARGO_BIN_EXE_trackcluster"));
    command
        .args(["flow", "--prefix", "s", "--threads", "1"])
        .args(["--heartbeat-seconds", "0", "--max-reads-per-gene", "0"])
        .args(extra)
        .arg("--reads")
        .arg(&inputs.reads)
        .arg("--reference")
        .arg(reference)
        .arg("--output-root")
        .arg(out);
    if mode == Mode::Sl {
        command.args(["--sw-score", SL_CUTOFF]);
    }
    let output = command.output().unwrap();
    assert_success(
        &output,
        &format!("flow on {} ({})", inputs.name, mode.label()),
    );
}

fn transcripts(path: &Path) -> Vec<Transcript> {
    read_bed12(path)
        .unwrap_or_else(|error| panic!("open {path:?}: {error}"))
        .collect::<Result<_, _>>()
        .unwrap_or_else(|error| panic!("read {path:?}: {error}"))
}

/// The rows of a tab-separated file without its first `skip` lines.
fn table(path: &Path, skip: usize) -> Vec<Vec<String>> {
    fs::read_to_string(path)
        .unwrap_or_else(|error| panic!("read {path:?}: {error}"))
        .lines()
        .skip(skip)
        .filter(|line| !line.is_empty())
        .map(|line| line.split('\t').map(str::to_owned).collect())
        .collect()
}

fn is_annotated(transcript: &Transcript) -> bool {
    transcript.metadata().transcript_type() == Some("isoform_anno")
}

fn splice_chain(transcript: &Transcript) -> Vec<(u32, u32)> {
    transcript
        .introns()
        .iter()
        .map(|intron| (intron.start.get(), intron.end.get()))
        .collect()
}

/// Whether `part` is a run of consecutive introns of `chain`.
fn is_part_of(part: &[(u32, u32)], chain: &[(u32, u32)]) -> bool {
    !part.is_empty() && chain.windows(part.len()).any(|window| window == part)
}

/// Whether a read whose splice chain is part of `isoform`'s fits it as unique assignment
/// sees it: no read exon covers an intron of the isoform, except that an end of the read
/// may reach at most [`END_OVERHANG`] bases into one.
fn fits_apart_from_its_splice_sites(read: &Transcript, isoform: &Transcript) -> bool {
    let last = read.exons.len() - 1;
    read.exons.iter().enumerate().all(|(index, exon)| {
        isoform.introns().iter().all(|intron| {
            let overlap = exon.overlap_len(*intron);
            overlap == 0
                || (overlap <= END_OVERHANG
                    && ((index == 0 && intron.start < exon.start && intron.end < exon.end)
                        || (index == last && exon.start < intron.start && exon.end < intron.end)))
        })
    })
}

/// Whether a read without introns lies in the 3' terminal exon of a spliced `isoform`,
/// as junction clustering requires of its fragments: it may run [`FRAGMENT_REACH`]
/// bases past the isoform's 3' end and [`FRAGMENT_OVERHANG`] bases into its last intron.
fn lies_in_the_last_exon(read: &Transcript, isoform: &Transcript) -> bool {
    let (first, last) = (isoform.exons[0], isoform.exons[isoform.exons.len() - 1]);
    let (start, end) = (read.tx_start.get(), read.tx_end.get());
    let within = match isoform.strand {
        Strand::Minus => {
            start + FRAGMENT_REACH >= first.start.get()
                && end <= first.end.get() + FRAGMENT_OVERHANG
        }
        _ => {
            start + FRAGMENT_OVERHANG >= last.start.get() && end <= last.end.get() + FRAGMENT_REACH
        }
    };
    let exon = if isoform.strand == Strand::Minus {
        first
    } else {
        last
    };
    within && start < exon.end.get() && end > exon.start.get()
}

/// Everything one `flow` run wrote that the checks need.
struct Run {
    label: String,
    /// Input read IDs in file order; a repeated ID is listed again.
    input_ids: Vec<String>,
    reads: HashMap<String, Transcript>,
    references: Vec<Transcript>,
    catalog: Vec<Transcript>,
    counts: BTreeMap<String, f64>,
    /// `(read, isoform)` of the unique mapping.
    assigned: Vec<(String, String)>,
    /// `(read, isoform)` of the clustering memberships: every isoform a read was merged
    /// into.
    clustered: Vec<(String, String)>,
    unused: Vec<String>,
    unmatched: Vec<String>,
    rejected: Vec<String>,
    /// `(read, reason)` of the unassigned report.
    unassigned: Vec<(String, String)>,
    shared: usize,
    described: BTreeSet<String>,
    class4: BTreeMap<String, String>,
    class12: BTreeSet<String>,
}

fn load_run(label: &str, inputs: &GeneInputs, reference: &Path, out: &Path) -> Run {
    let file = |suffix: &str| out.join(format!("s{suffix}"));
    let names = |path: PathBuf| -> Vec<String> {
        transcripts(&path).into_iter().map(|tx| tx.name).collect()
    };
    let input = transcripts(&inputs.reads);
    let first_column = |path: PathBuf, skip: usize| -> BTreeSet<String> {
        table(&path, skip)
            .into_iter()
            .map(|row| row[0].clone())
            .collect()
    };
    Run {
        label: label.to_owned(),
        input_ids: input.iter().map(|tx| tx.name.clone()).collect(),
        reads: input.into_iter().map(|tx| (tx.name.clone(), tx)).collect(),
        references: transcripts(reference),
        catalog: transcripts(&file("_isoform.bed")),
        counts: csv::Reader::from_path(file("_isoform_count.csv"))
            .unwrap()
            .records()
            .map(|record| {
                let record = record.unwrap();
                (record[1].to_owned(), record[2].parse::<f64>().unwrap())
            })
            .collect(),
        assigned: table(&file("_read_to_isoform.unique.tsv"), 0)
            .into_iter()
            .map(|row| (row[0].clone(), row[1].clone()))
            .collect(),
        clustered: table(&file("_read_to_isoform.tsv"), 0)
            .into_iter()
            .map(|row| (row[0].clone(), row[1].clone()))
            .collect(),
        unused: names(file("_unused.bed")),
        unmatched: names(file("_novel.bed")),
        rejected: table(&file("_rejected_reads.tsv"), 1)
            .into_iter()
            .map(|row| row[2].clone())
            .collect(),
        unassigned: table(&file("_unassigned_reads.tsv"), 1)
            .into_iter()
            .map(|row| (row[0].clone(), row[2].clone()))
            .collect(),
        shared: table(&file("_shared_reads.tsv"), 1).len(),
        described: first_column(file("_desc.txt"), 2),
        class4: table(&file("_class4.txt"), 2)
            .into_iter()
            .map(|row| (row[0].clone(), row[1].clone()))
            .collect(),
        class12: first_column(file("_class12.txt"), 2),
    }
}

/// What is wrong with a run, one sentence per problem. Empty when the checks hold.
fn violations(run: &Run) -> Vec<String> {
    let mut found = Vec::new();
    let mut problem = |text: String| found.push(format!("{}: {text}", run.label));

    // Every input read is in exactly one place.
    let mut places: BTreeMap<&str, Vec<&str>> = BTreeMap::new();
    for (place, ids) in [
        (
            "assigned",
            run.assigned
                .iter()
                .map(|(read, _)| read.as_str())
                .collect::<Vec<_>>(),
        ),
        ("unused", run.unused.iter().map(String::as_str).collect()),
        (
            "unmatched",
            run.unmatched.iter().map(String::as_str).collect(),
        ),
        (
            "rejected",
            run.rejected.iter().map(String::as_str).collect(),
        ),
        (
            "unassigned",
            run.unassigned
                .iter()
                .map(|(read, _)| read.as_str())
                .collect(),
        ),
    ] {
        for id in ids {
            places.entry(id).or_default().push(place);
        }
    }
    let input: BTreeSet<&str> = run.input_ids.iter().map(String::as_str).collect();
    if input.len() != run.input_ids.len() {
        problem(format!(
            "{} input read IDs are repeated",
            run.input_ids.len() - input.len()
        ));
    }
    let lost: Vec<&str> = input
        .iter()
        .copied()
        .filter(|id| !places.contains_key(id))
        .collect();
    if !lost.is_empty() {
        problem(format!(
            "{} input read(s) are in none of the outputs, for example {}",
            lost.len(),
            lost[0]
        ));
    }
    for (id, places) in &places {
        if places.len() > 1 {
            problem(format!("read {id} is in several places: {places:?}"));
        }
        if !input.contains(id) {
            problem(format!("read {id} ({}) is not an input read", places[0]));
        }
    }

    // The catalog: unique IDs, every reference transcript, a count for every isoform.
    let catalog: HashMap<&str, &Transcript> = run
        .catalog
        .iter()
        .map(|tx| (tx.name.as_str(), tx))
        .collect();
    if catalog.len() != run.catalog.len() {
        problem("the catalog repeats an isoform ID".to_owned());
    }
    for reference in &run.references {
        match catalog.get(reference.name.as_str()) {
            Some(isoform) if is_annotated(isoform) => {}
            _ => problem(format!(
                "annotated transcript {} is not in the catalog",
                reference.name
            )),
        }
    }
    let mut assigned_reads: BTreeMap<&str, f64> = BTreeMap::new();
    for (read, isoform) in &run.assigned {
        if !catalog.contains_key(isoform.as_str()) {
            problem(format!(
                "read {read} is assigned to {isoform}, which is not in the catalog"
            ));
        }
        *assigned_reads.entry(isoform.as_str()).or_default() += 1.0;
    }
    for isoform in &run.catalog {
        let counted = run.counts.get(&isoform.name).copied();
        let assigned = assigned_reads
            .get(isoform.name.as_str())
            .copied()
            .unwrap_or(0.0);
        if counted != Some(assigned) {
            problem(format!(
                "isoform {} has count {counted:?} and {assigned} assigned read(s)",
                isoform.name
            ));
        }
    }
    for isoform in run.counts.keys() {
        if !catalog.contains_key(isoform.as_str()) {
            problem(format!("counted isoform {isoform} is not in the catalog"));
        }
    }

    // No read is counted against its own splice sites.
    let chains: Vec<(&Transcript, Vec<(u32, u32)>)> = run
        .catalog
        .iter()
        .map(|tx| (tx, splice_chain(tx)))
        .collect();
    let chain_of: HashMap<&str, &Vec<(u32, u32)>> = chains
        .iter()
        .map(|(tx, chain)| (tx.name.as_str(), chain))
        .collect();
    let mut against_own_sites = Vec::new();
    for (read_id, isoform_id) in &run.assigned {
        let (Some(read), Some(given)) = (run.reads.get(read_id), chain_of.get(isoform_id.as_str()))
        else {
            continue;
        };
        let read_chain = splice_chain(read);
        if read_chain.is_empty() || is_part_of(&read_chain, given) {
            continue;
        }
        let better = chains.iter().find(|(isoform, chain)| {
            isoform.chrom == read.chrom
                && isoform.strand == read.strand
                && is_part_of(&read_chain, chain)
                && fits_apart_from_its_splice_sites(read, isoform)
        });
        if let Some((isoform, _)) = better {
            against_own_sites.push((read_id, isoform_id, &isoform.name));
        }
    }
    if let Some((read, given, exact)) = against_own_sites.first() {
        problem(format!(
            "{} read(s) are counted with an isoform whose splice sites differ from theirs although \
another isoform has them exactly, for example {read}: counted with {given}, exact in {exact}",
            against_own_sites.len()
        ));
    }

    // No read without introns is clustered with a spliced isoform it does not fit as the
    // isoform ends. Clustering compared such a read with the one read the isoform was
    // kept as, which can end tens of bases from where the isoform ends.
    let misplaced: Vec<(&String, &String)> = run
        .clustered
        .iter()
        .filter(|(read_id, isoform_id)| {
            match (run.reads.get(read_id), catalog.get(isoform_id.as_str())) {
                (Some(read), Some(isoform)) => {
                    read.exons.len() == 1
                        && isoform.exons.len() > 1
                        && !lies_in_the_last_exon(read, isoform)
                }
                _ => false,
            }
        })
        .map(|(read_id, isoform_id)| (read_id, isoform_id))
        .collect();
    if let Some((read, isoform)) = misplaced.first() {
        problem(format!(
            "{} read(s) without introns are clustered with a spliced isoform they do not fit, \
for example {read} with {isoform}",
            misplaced.len()
        ));
    }

    // Descriptions cover the catalog. `class12` may leave an isoform out; why is recorded
    // in the summary and not judged here.
    for isoform in &run.catalog {
        let id = isoform.name.as_str();
        if !run.described.contains(id) {
            problem(format!("isoform {id} has no description row"));
        }
        if !run.class4.contains_key(id) {
            problem(format!("isoform {id} has no class4 row"));
        }
    }
    for (read, reason) in &run.unassigned {
        if !UNASSIGNED_REASONS.contains(&reason.as_str()) {
            problem(format!(
                "read {read} is unassigned for an unknown reason {reason:?}"
            ));
        }
    }
    found
}

const SUMMARY_COLUMNS: &[&str] = &[
    "gene",
    "mode",
    "inputs",
    "repaired_reference_records",
    "reads",
    "unmatched",
    "assigned",
    "unused",
    "unassigned",
    "shared",
    "isoforms",
    "annotated",
    "reads_on_annotated",
    "one_read_isoforms",
    "without_class12",
    "unassigned_reasons",
];

/// The numbers of one run, in the order of [`SUMMARY_COLUMNS`].
fn summary_row(run: &Run, gene: &str, mode: Mode, digest: &str, repaired: usize) -> Vec<String> {
    let annotated: HashSet<&str> = run
        .catalog
        .iter()
        .filter(|tx| is_annotated(tx))
        .map(|tx| tx.name.as_str())
        .collect();
    let count = |id: &str| run.counts.get(id).copied().unwrap_or(0.0);
    let mut reasons: BTreeMap<&str, usize> = BTreeMap::new();
    for (_, reason) in &run.unassigned {
        *reasons.entry(reason.as_str()).or_default() += 1;
    }
    let reasons = if reasons.is_empty() {
        "-".to_owned()
    } else {
        reasons
            .iter()
            .map(|(reason, reads)| format!("{reason}={reads}"))
            .collect::<Vec<_>>()
            .join(";")
    };
    vec![
        gene.to_owned(),
        mode.label().to_owned(),
        digest.to_owned(),
        repaired.to_string(),
        run.input_ids
            .iter()
            .collect::<BTreeSet<_>>()
            .len()
            .to_string(),
        run.unmatched.len().to_string(),
        run.assigned.len().to_string(),
        run.unused.len().to_string(),
        run.unassigned.len().to_string(),
        run.shared.to_string(),
        run.catalog.len().to_string(),
        annotated.len().to_string(),
        format!("{}", annotated.iter().map(|id| count(id)).sum::<f64>()),
        run.catalog
            .iter()
            .filter(|tx| !is_annotated(tx) && count(&tx.name) == 1.0)
            .count()
            .to_string(),
        without_class12(run),
        reasons,
    ]
}

/// The isoforms without a `class12` row by reason, named as in the `flow` log, or `-`.
fn without_class12(run: &Run) -> String {
    let mut reasons: BTreeMap<&str, usize> = BTreeMap::new();
    for isoform in &run.catalog {
        if run.class12.contains(&isoform.name) {
            continue;
        }
        let reason = match run.class4.get(&isoform.name) {
            None => "no_reference_at_locus",
            Some(class4) if class4.starts_with("all_matched") => {
                "matched_splice_chain_within_5_percent"
            }
            Some(_) => "no_figure2_event",
        };
        *reasons.entry(reason).or_default() += 1;
    }
    if reasons.is_empty() {
        return "-".to_owned();
    }
    reasons
        .iter()
        .map(|(reason, isoforms)| format!("{reason}={isoforms}"))
        .collect::<Vec<_>>()
        .join(";")
}

/// Run one gene in one mode: its summary row and whatever the checks found.
fn check_gene(inputs: &GeneInputs, mode: Mode) -> (Vec<String>, Vec<String>) {
    let work = TestDir::new(&format!("real-gene-{}-{}", inputs.name, mode.label()));
    let (reference, repaired) = usable_reference(&inputs.reference, &work);
    let out = work.join("out");
    run_flow(inputs, &reference, mode, &out, &[]);
    let label = format!("{} ({})", inputs.name, mode.label());
    let run = load_run(&label, inputs, &reference, &out);
    let row = summary_row(&run, &inputs.name, mode, &inputs_digest(inputs), repaired);
    (row, violations(&run))
}

/// Write `source` to `target` with every record reflected about [`MIRROR_AXIS`] and its
/// strand flipped: the same gene on the other strand.
fn write_mirrored(source: &Path, target: &Path) {
    let text = fs::read_to_string(source).unwrap_or_else(|error| panic!("{source:?}: {error}"));
    let mut out = String::with_capacity(text.len());
    for line in text.lines() {
        let mut fields: Vec<String> = line.split('\t').map(str::to_owned).collect();
        if fields.len() < 12 {
            out.push_str(line);
            out.push('\n');
            continue;
        }
        let number = |field: &str| -> u32 {
            field
                .parse()
                .unwrap_or_else(|_| panic!("number {field:?} in {source:?}"))
        };
        let numbers = |field: &str| -> Vec<u32> {
            field.trim_end_matches(',').split(',').map(number).collect()
        };
        let (start, end) = (number(&fields[1]), number(&fields[2]));
        let mut blocks: Vec<(u32, u32)> = numbers(&fields[11])
            .into_iter()
            .zip(numbers(&fields[10]))
            .map(|(offset, size)| (end - start - offset - size, size))
            .collect();
        blocks.sort_unstable();
        fields[1] = (MIRROR_AXIS - end).to_string();
        fields[2] = (MIRROR_AXIS - start).to_string();
        fields[5] = match fields[5].as_str() {
            "+" => "-".to_owned(),
            "-" => "+".to_owned(),
            other => other.to_owned(),
        };
        // Records without a coding region carry 0 and 0 here.
        let (thick_start, thick_end) = (number(&fields[6]), number(&fields[7]));
        if (thick_start, thick_end) != (0, 0) {
            fields[6] = (MIRROR_AXIS - thick_end).to_string();
            fields[7] = (MIRROR_AXIS - thick_start).to_string();
        }
        fields[10] = blocks.iter().map(|(_, size)| format!("{size},")).collect();
        fields[11] = blocks
            .iter()
            .map(|(offset, _)| format!("{offset},"))
            .collect();
        // The exon frames of a bigGenePred record follow its blocks.
        if let Some(frames) = fields.get_mut(15) {
            let listed: Vec<String> = frames
                .trim_end_matches(',')
                .split(',')
                .map(str::to_owned)
                .collect();
            if listed.len() == blocks.len() {
                *frames = listed
                    .iter()
                    .rev()
                    .map(|frame| format!("{frame},"))
                    .collect();
            }
        }
        out.push_str(&fields.join("\t"));
        out.push('\n');
    }
    fs::write(target, out).unwrap();
}

/// What clustering and counting made of a gene, in a form that does not depend on the
/// strand.
#[derive(Debug, PartialEq, Eq)]
struct Clustering {
    /// The reads clustered with every isoform. An annotated isoform is named by its ID,
    /// one made from reads by its exons, turned back when the gene was run mirrored.
    members: BTreeMap<String, BTreeSet<String>>,
    /// The isoform every counted read is counted for, named in the same way.
    counted: BTreeMap<String, String>,
    unused: BTreeSet<String>,
    /// `(read, reason)` of the unassigned report.
    unassigned: BTreeSet<(String, String)>,
}

fn clustering(out: &Path, mirrored: bool) -> Clustering {
    let file = |suffix: &str| out.join(format!("s{suffix}"));
    let mut key_of: HashMap<String, String> = HashMap::new();
    for isoform in transcripts(&file("_isoform.bed")) {
        let key = if is_annotated(&isoform) {
            isoform.name.clone()
        } else {
            let mut exons: Vec<(u32, u32)> = isoform
                .exons
                .iter()
                .map(|exon| (exon.start.get(), exon.end.get()))
                .map(|(start, end)| {
                    if mirrored {
                        (MIRROR_AXIS - end, MIRROR_AXIS - start)
                    } else {
                        (start, end)
                    }
                })
                .collect();
            exons.sort_unstable();
            format!("{exons:?}")
        };
        key_of.insert(isoform.name, key);
    }
    let mut members: BTreeMap<String, BTreeSet<String>> = key_of
        .values()
        .map(|key| (key.clone(), BTreeSet::new()))
        .collect();
    for row in table(&file("_read_to_isoform.tsv"), 0) {
        let key = key_of
            .get(&row[1])
            .unwrap_or_else(|| panic!("{out:?}: a read is clustered with unknown {}", row[1]));
        members.get_mut(key).unwrap().insert(row[0].clone());
    }
    let counted = table(&file("_read_to_isoform.unique.tsv"), 0)
        .into_iter()
        .map(|row| {
            let key = key_of
                .get(&row[1])
                .unwrap_or_else(|| panic!("{out:?}: a read is counted for unknown {}", row[1]));
            (row[0].clone(), key.clone())
        })
        .collect();
    Clustering {
        members,
        counted,
        unused: transcripts(&file("_unused.bed"))
            .into_iter()
            .map(|tx| tx.name)
            .collect(),
        unassigned: table(&file("_unassigned_reads.tsv"), 1)
            .into_iter()
            .map(|row| (row[0].clone(), row[2].clone()))
            .collect(),
    }
}

/// How `actual` differs from `expected`, one sentence per kind of difference.
fn clustering_differences(what: &str, expected: &Clustering, actual: &Clustering) -> Vec<String> {
    let mut found = Vec::new();
    let only = |left: &Clustering, right: &Clustering| -> Vec<String> {
        left.members
            .iter()
            .filter(|(key, _)| !right.members.contains_key(*key))
            .map(|(key, reads)| format!("{key} ({} reads)", reads.len()))
            .collect()
    };
    let (missing, added) = (only(expected, actual), only(actual, expected));
    if !missing.is_empty() || !added.is_empty() {
        found.push(format!(
            "{what}: {} isoform(s) are missing and {} are new; missing {:?}, new {:?}",
            missing.len(),
            added.len(),
            missing.iter().take(3).collect::<Vec<_>>(),
            added.iter().take(3).collect::<Vec<_>>()
        ));
    }
    let moved: usize = expected
        .members
        .iter()
        .filter_map(|(key, reads)| {
            Some(reads.symmetric_difference(actual.members.get(key)?).count())
        })
        .sum();
    if moved > 0 {
        found.push(format!(
            "{what}: {moved} read membership(s) differ in isoforms that both have"
        ));
    }
    let counted_elsewhere = expected
        .counted
        .iter()
        .filter(|(read, isoform)| actual.counted.get(*read) != Some(*isoform))
        .count()
        + actual
            .counted
            .keys()
            .filter(|read| !expected.counted.contains_key(*read))
            .count();
    if counted_elsewhere > 0 {
        found.push(format!(
            "{what}: {counted_elsewhere} read(s) are counted for another isoform, or in one run only"
        ));
    }
    if expected.unused != actual.unused {
        found.push(format!(
            "{what}: {} unused read(s) differ",
            expected.unused.symmetric_difference(&actual.unused).count()
        ));
    }
    if expected.unassigned != actual.unassigned {
        found.push(format!(
            "{what}: {} unassigned read(s) differ",
            expected
                .unassigned
                .symmetric_difference(&actual.unassigned)
                .count()
        ));
    }
    found
}

/// Run a gene as it is, with another batch size, and on the other strand: what the two
/// further runs change, one sentence per difference. Empty when they change nothing.
fn strand_and_batch_differences(inputs: &GeneInputs, mode: Mode) -> Vec<String> {
    let work = TestDir::new(&format!(
        "real-gene-strand-{}-{}",
        inputs.name,
        mode.label()
    ));
    let (reference, _) = usable_reference(&inputs.reference, &work);
    let label = format!("{} ({})", inputs.name, mode.label());

    let plain = work.join("plain");
    run_flow(inputs, &reference, mode, &plain, &[]);
    let expected = clustering(&plain, false);
    let mut found = Vec::new();

    // Another batch size gives the same files, byte for byte.
    let batched = work.join("batched");
    run_flow(
        inputs,
        &reference,
        mode,
        &batched,
        &["--batch-size", OTHER_BATCH_SIZE],
    );
    for suffix in [
        "_isoform.bed",
        "_read_to_isoform.tsv",
        "_read_to_isoform.unique.tsv",
        "_isoform_count.csv",
    ] {
        let name = format!("s{suffix}");
        if fs::read(plain.join(&name)).unwrap() != fs::read(batched.join(&name)).unwrap() {
            found.push(format!(
                "{label}: {name} differs with --batch-size {OTHER_BATCH_SIZE}"
            ));
        }
    }

    // The gene on the other strand gives the same isoforms with the same reads, and
    // counts every read for the same isoform.
    let mirrored = GeneInputs {
        name: inputs.name.clone(),
        reads: work.join("mirrored_reads.bed"),
        reference: work.join("mirrored_reference.bed"),
    };
    write_mirrored(&inputs.reads, &mirrored.reads);
    write_mirrored(&reference, &mirrored.reference);
    let other_strand = work.join("mirrored");
    run_flow(&mirrored, &mirrored.reference, mode, &other_strand, &[]);
    found.extend(clustering_differences(
        &format!("{label} on the other strand"),
        &expected,
        &clustering(&other_strand, true),
    ));
    found
}

fn print_rows(rows: &[Vec<String>]) {
    eprintln!("{}", SUMMARY_COLUMNS.join("\t"));
    for row in rows {
        eprintln!("{}", row.join("\t"));
    }
}

fn summary_path() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join(SUMMARY_FILE)
}

/// The recorded rows by `(gene, mode)`.
fn recorded_summary() -> BTreeMap<(String, String), Vec<String>> {
    let Ok(text) = fs::read_to_string(summary_path()) else {
        return BTreeMap::new();
    };
    text.lines()
        .filter(|line| !line.starts_with('#') && !line.is_empty())
        .skip(1)
        .map(|line| {
            let row: Vec<String> = line.split('\t').map(str::to_owned).collect();
            ((row[0].clone(), row[1].clone()), row)
        })
        .collect()
}

fn write_summary(rows: &BTreeMap<(String, String), Vec<String>>) {
    let mut text = format!(
        "# Numbers of `flow` on the real genes under tests/genes, checked by tests/integration_real_genes.rs.\n\
# Record again with {UPDATE_VARIABLE}=1 cargo test --test integration_real_genes, and review the diff.\n\
{}\n",
        SUMMARY_COLUMNS.join("\t")
    );
    // In the order of `GENES`, the plain run before the SL run.
    for (gene, _) in GENES {
        for mode in [Mode::SlOff, Mode::Sl] {
            if let Some(row) = rows.get(&((*gene).to_owned(), mode.label().to_owned())) {
                text.push_str(&row.join("\t"));
                text.push('\n');
            }
        }
    }
    let path = summary_path();
    fs::create_dir_all(path.parent().unwrap()).unwrap();
    fs::write(path, text).unwrap();
}

/// How `actual` differs from `expected`, column by column.
fn row_difference(expected: &[String], actual: &[String]) -> String {
    SUMMARY_COLUMNS
        .iter()
        .enumerate()
        .filter(|(index, _)| expected.get(*index) != actual.get(*index))
        .map(|(index, column)| {
            format!(
                "{column} {} -> {}",
                expected.get(index).map_or("<absent>", String::as_str),
                actual.get(index).map_or("<absent>", String::as_str)
            )
        })
        .collect::<Vec<_>>()
        .join(", ")
}

#[test]
fn real_genes_keep_their_reads_and_their_recorded_numbers() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/genes");
    let mut rows = Vec::new();
    let mut problems = Vec::new();
    for (name, has_sl_scores) in GENES {
        let Some(inputs) = gene_inputs(&root, name) else {
            eprintln!("skipping {name}: no reads and reference under {root:?}");
            continue;
        };
        let modes: &[Mode] = if *has_sl_scores {
            &[Mode::SlOff, Mode::Sl]
        } else {
            &[Mode::SlOff]
        };
        for mode in modes {
            let (row, found) = check_gene(&inputs, *mode);
            rows.push(row);
            problems.extend(found);
        }
    }
    if rows.is_empty() {
        eprintln!("skipping the real-gene check: none of the gene folders is present");
        return;
    }
    print_rows(&rows);
    assert!(problems.is_empty(), "{}", problems.join("\n"));

    let mut recorded = recorded_summary();
    if std::env::var_os(UPDATE_VARIABLE).is_some() {
        // Rows of genes that are not present here are kept as they were recorded.
        for row in rows {
            recorded.insert((row[0].clone(), row[1].clone()), row);
        }
        write_summary(&recorded);
        eprintln!("recorded the summary in {SUMMARY_FILE}");
        return;
    }
    let mut differences = Vec::new();
    for row in &rows {
        match recorded.get(&(row[0].clone(), row[1].clone())) {
            None => differences.push(format!("{} ({}): no recorded row", row[0], row[1])),
            Some(expected) if expected[2] != row[2] => differences.push(format!(
                "{} ({}): the local reads or reference are not the files the summary was recorded from",
                row[0], row[1]
            )),
            Some(expected) if expected != row => differences.push(format!(
                "{} ({}): {}",
                row[0],
                row[1],
                row_difference(expected, row)
            )),
            Some(_) => {}
        }
    }
    assert!(
        differences.is_empty(),
        "the real genes no longer give the numbers recorded in {SUMMARY_FILE}:\n  {}\n\
If the change is intended, record the new numbers with {UPDATE_VARIABLE}=1 and review the diff.",
        differences.join("\n  ")
    );
}

#[test]
fn real_genes_give_the_same_isoforms_on_either_strand_and_at_any_batch_size() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/genes");
    let mut cases: Vec<(GeneInputs, Mode)> = Vec::new();
    for (name, has_sl_scores) in GENES {
        let Some(_) = gene_inputs(&root, name) else {
            eprintln!("skipping {name}: no reads and reference under {root:?}");
            continue;
        };
        cases.push((gene_inputs(&root, name).unwrap(), Mode::SlOff));
        if *has_sl_scores {
            cases.push((gene_inputs(&root, name).unwrap(), Mode::Sl));
        }
    }
    // Three runs for every gene and mode: the genes are run side by side.
    let problems: Vec<String> = std::thread::scope(|scope| {
        let running: Vec<_> = cases
            .iter()
            .map(|(inputs, mode)| scope.spawn(move || strand_and_batch_differences(inputs, *mode)))
            .collect();
        running
            .into_iter()
            .flat_map(|thread| thread.join().unwrap())
            .collect()
    });
    assert!(problems.is_empty(), "{}", problems.join("\n"));
}

#[test]
fn genes_of_a_further_directory_pass_the_checks() {
    let Some(root) = std::env::var_os(EXTRA_ROOT_VARIABLE) else {
        eprintln!("skipping: set {EXTRA_ROOT_VARIABLE} to a directory of gene folders");
        return;
    };
    let root = PathBuf::from(root);
    let (rows, problems) = check_directory(&root);
    assert!(
        !rows.is_empty(),
        "no gene folder with reads and a reference under {root:?}"
    );
    print_rows(&rows);
    assert!(problems.is_empty(), "{}", problems.join("\n"));
}

/// Check every gene folder of `root` with the `flow` defaults.
fn check_directory(root: &Path) -> (Vec<Vec<String>>, Vec<String>) {
    let mut names: Vec<String> = fs::read_dir(root)
        .unwrap_or_else(|error| panic!("read {root:?}: {error}"))
        .filter_map(|entry| entry.ok()?.file_name().into_string().ok())
        .collect();
    names.sort();
    let mut rows = Vec::new();
    let mut problems = Vec::new();
    for name in names {
        if let Some(inputs) = gene_inputs(root, &name) {
            let (row, found) = check_gene(&inputs, Mode::SlOff);
            rows.push(row);
            problems.extend(found);
        }
    }
    (rows, problems)
}

/// One BED record of the made-up gene.
fn record(name: &str, chrom: &str, exons: &[(u32, u32)], gene: Option<&str>) -> String {
    let start = exons[0].0;
    let end = exons.last().unwrap().1;
    let sizes = exons
        .iter()
        .map(|(s, e)| format!("{},", e - s))
        .collect::<String>();
    let starts = exons
        .iter()
        .map(|(s, _)| format!("{},", s - start))
        .collect::<String>();
    let frames = "-1,".repeat(exons.len());
    let kind = if gene.is_some() {
        "isoform_anno"
    } else {
        "nanopore_read"
    };
    format!(
        "{chrom}\t{start}\t{end}\t{name}\t0\t+\t0\t0\t0\t{}\t{sizes}\t{starts}\tnone\tnone\tnone\t{frames}\t{kind}\t{}\tnone\tnone\n",
        exons.len(),
        gene.unwrap_or("none")
    )
}

const TINY_REFERENCE: &[(u32, u32)] = &[(1000, 1200), (1400, 1600), (1800, 2600)];

/// A gene folder with one read of every fate: assigned, unused, unmatched and unassigned.
fn tiny_gene(root: &Path) -> GeneInputs {
    let folder = root.join("tiny");
    fs::create_dir_all(&folder).unwrap();
    fs::write(
        folder.join("tiny_gff.bed"),
        record("ref", "chr1", TINY_REFERENCE, Some("TINY")),
    )
    .unwrap();
    let mut reads = String::new();
    for index in 0..3 {
        reads += &record(&format!("full{index}"), "chr1", TINY_REFERENCE, None);
    }
    for index in 0..2 {
        let truncated = [(1450, 1600), (1800, 2600)];
        reads += &record(&format!("truncated{index}"), "chr1", &truncated, None);
    }
    // Start inside the first intron, too few and too far apart to be a start of their
    // own: clustered with the reference, and then they fit no isoform.
    for (index, start) in [1250, 1300, 1350].into_iter().enumerate() {
        let deep = [(start, 1600), (1800, 2600)];
        reads += &record(&format!("deep{index}"), "chr1", &deep, None);
    }
    // A splice site no other read has, 50 bases from the annotated one.
    let stray = [(1000, 1200), (1450, 1600), (1800, 2600)];
    reads += &record("stray", "chr1", &stray, None);
    reads += &record("elsewhere", "chr9", &[(500, 900)], None);
    fs::write(folder.join("tiny_nano.bed"), reads).unwrap();
    gene_inputs(root, "tiny").unwrap()
}

fn tiny_run(work: &Path) -> (GeneInputs, Run) {
    let inputs = tiny_gene(&work.join("genes"));
    let out = work.join("out");
    run_flow(&inputs, &inputs.reference, Mode::SlOff, &out, &[]);
    let run = load_run("tiny", &inputs, &inputs.reference, &out);
    (inputs, run)
}

#[test]
fn a_small_made_up_gene_passes_the_checks_and_gives_the_expected_numbers() {
    let work = TestDir::new("real-genes-tiny");
    let (inputs, run) = tiny_run(&work);
    assert_eq!(violations(&run), Vec::<String>::new());

    let row = summary_row(&run, "tiny", Mode::SlOff, "digest", 0);
    let numbers: BTreeMap<&str, &str> = SUMMARY_COLUMNS
        .iter()
        .copied()
        .zip(row.iter().map(String::as_str))
        .collect();
    for (column, expected) in [
        ("reads", "10"),
        ("unmatched", "1"),
        ("assigned", "5"),
        ("unused", "1"),
        ("unassigned", "3"),
        ("shared", "0"),
        ("isoforms", "1"),
        ("annotated", "1"),
        ("reads_on_annotated", "5"),
        ("one_read_isoforms", "0"),
        ("without_class12", "-"),
        ("unassigned_reasons", "starts_in_intron=3"),
    ] {
        assert_eq!(numbers[column], expected, "{column}");
    }

    // The same folder through the directory check.
    let (rows, problems) = check_directory(inputs.reads.parent().unwrap().parent().unwrap());
    assert_eq!(rows.len(), 1);
    assert_eq!(rows[0][0], "tiny");
    assert_eq!(problems, Vec::<String>::new());
}

/// A gene folder whose reads end at two places: six 10 bases before the annotated 3' end
/// and five 52 to 55 bases before it. Merged in the order of genomic position, the six
/// were kept from the annotated isoform on the plus strand and joined it on the minus
/// strand.
fn two_ends_gene(root: &Path) -> GeneInputs {
    let folder = root.join("ends");
    fs::create_dir_all(&folder).unwrap();
    let chain = |start: u32, end: u32| [(start, 1100), (1500, 1600), (1800, end)];
    fs::write(
        folder.join("ends_gff.bed"),
        record("ref", "chr1", &chain(1000, 2060), Some("ENDS")),
    )
    .unwrap();
    let mut reads = String::new();
    for (index, start) in [1010, 1004, 1020, 1012, 1008, 1015].into_iter().enumerate() {
        reads += &record(&format!("main{index}"), "chr1", &chain(start, 2050), None);
    }
    for (index, (start, end)) in [
        (1006, 2005),
        (1018, 2005),
        (1011, 2006),
        (1002, 2007),
        (1016, 2008),
    ]
    .into_iter()
    .enumerate()
    {
        reads += &record(&format!("short{index}"), "chr1", &chain(start, end), None);
    }
    fs::write(folder.join("ends_nano.bed"), reads).unwrap();
    gene_inputs(root, "ends").unwrap()
}

#[test]
fn made_up_genes_give_the_same_isoforms_on_either_strand_and_at_any_batch_size() {
    let work = TestDir::new("real-genes-made-up-strands");
    for inputs in [tiny_gene(&work), two_ends_gene(&work)] {
        assert_eq!(
            strand_and_batch_differences(&inputs, Mode::SlOff),
            Vec::<String>::new(),
            "{}",
            inputs.name
        );
    }
}

#[test]
fn a_mirrored_gene_is_the_same_gene_on_the_other_strand() {
    let work = TestDir::new("real-genes-mirror");
    let inputs = two_ends_gene(&work);
    let (once, twice) = (work.join("once.bed"), work.join("twice.bed"));
    write_mirrored(&inputs.reads, &once);
    write_mirrored(&once, &twice);
    // Mirrored twice, a file is itself again.
    assert_eq!(
        fs::read_to_string(&twice).unwrap(),
        fs::read_to_string(&inputs.reads).unwrap()
    );

    // `main0` is 1010-1100, 1500-1600, 1800-2050 on the plus strand.
    let mirrored = transcripts(&once);
    let main = mirrored.iter().find(|tx| tx.name == "main0").unwrap();
    assert_eq!(main.strand, trackcluster_rs::model::Strand::Minus);
    let exons: Vec<(u32, u32)> = main
        .exons
        .iter()
        .map(|exon| (MIRROR_AXIS - exon.end.get(), MIRROR_AXIS - exon.start.get()))
        .rev()
        .collect();
    assert_eq!(exons, [(1010, 1100), (1500, 1600), (1800, 2050)]);
    assert!(main
        .exons
        .windows(2)
        .all(|pair| pair[0].end < pair[1].start));
}

#[test]
fn the_strand_check_reports_isoforms_and_reads_that_differ() {
    let reads = |names: &[&str]| -> BTreeSet<String> {
        names.iter().map(|name| (*name).to_owned()).collect()
    };
    // Every read is counted for the first isoform it was clustered with.
    let of = |members: &[(&str, &[&str])], unused: &[&str]| Clustering {
        members: members
            .iter()
            .map(|(isoform, names)| ((*isoform).to_owned(), reads(names)))
            .collect(),
        counted: members
            .iter()
            .rev()
            .flat_map(|(isoform, names)| {
                names
                    .iter()
                    .map(|name| ((*name).to_owned(), (*isoform).to_owned()))
            })
            .collect(),
        unused: reads(unused),
        unassigned: BTreeSet::new(),
    };
    let expected = of(&[("ref", &["a", "b"]), ("[(1, 2)]", &["c"])], &["u"]);
    assert_eq!(
        clustering_differences("gene", &expected, &expected),
        Vec::<String>::new()
    );

    // The annotated isoform lost a read to an isoform the other run does not have.
    let actual = of(&[("ref", &["a"]), ("[(1, 3)]", &["b", "c"])], &[]);
    let found = clustering_differences("gene", &expected, &actual);
    assert_eq!(found.len(), 4, "{found:?}");
    assert!(
        found[0].contains("1 isoform(s) are missing and 1 are new"),
        "{found:?}"
    );
    assert!(
        found[1].contains("1 read membership(s) differ"),
        "{found:?}"
    );
    // `b` and `c` are counted for the new isoform.
    assert!(
        found[2].contains("2 read(s) are counted for another isoform"),
        "{found:?}"
    );
    assert!(found[3].contains("1 unused read(s) differ"), "{found:?}");

    // A read that fits two isoforms is clustered with both and counted for one.
    let shared = |counted_for: &str| {
        let mut run = of(&[("ref", &["a", "b"]), ("[(1, 2)]", &["b"])], &[]);
        run.counted.insert("b".to_owned(), counted_for.to_owned());
        run
    };
    let found = clustering_differences("gene", &shared("ref"), &shared("[(1, 2)]"));
    assert_eq!(found.len(), 1, "{found:?}");
    assert!(
        found[0].contains("1 read(s) are counted for another isoform"),
        "{found:?}"
    );
}

#[test]
fn the_checks_report_a_lost_read_a_wrong_isoform_and_a_missing_description() {
    let work = TestDir::new("real-genes-tiny-broken");
    let (_, run) = tiny_run(&work);
    let mentions = |run: &Run, text: &str| violations(run).iter().any(|found| found.contains(text));

    // A read that is in no output.
    let mut lost = tiny_run_copy(&run);
    lost.assigned.retain(|(read, _)| read != "full0");
    assert!(
        mentions(&lost, "in none of the outputs"),
        "{:?}",
        violations(&lost)
    );
    assert!(
        mentions(&lost, "assigned read(s)"),
        "{:?}",
        violations(&lost)
    );

    // A read in two places.
    let mut twice = tiny_run_copy(&run);
    twice.unused.push("full0".to_owned());
    assert!(
        mentions(&twice, "in several places"),
        "{:?}",
        violations(&twice)
    );

    // Reads counted with an isoform whose acceptor is 12 bases from theirs, while the
    // reference has exactly their splice site.
    let mut wrong = tiny_run_copy(&run);
    let variant = "chr1\t1000\t2600\tvariant\t0\t+\t0\t0\t0\t3\t200,200,788,\t0,400,812,\tnone\tnone\tnone\t-1,-1,-1,\tnanopore_read\tTINY\tnone\tnone\n";
    let variant_path = work.join("variant.bed");
    fs::write(&variant_path, variant).unwrap();
    wrong.catalog.extend(transcripts(&variant_path));
    for (read, isoform) in &mut wrong.assigned {
        if read.starts_with("truncated") {
            *isoform = "variant".to_owned();
        }
    }
    wrong.counts.insert("variant".to_owned(), 2.0);
    wrong.counts.insert("ref".to_owned(), 3.0);
    wrong.described.insert("variant".to_owned());
    wrong
        .class4
        .insert("variant".to_owned(), "new_junction".to_owned());
    wrong.class12.insert("variant".to_owned());
    assert_eq!(
        violations(&wrong).len(),
        1,
        "only the splice-site check should fail: {:?}",
        violations(&wrong)
    );
    assert!(
        mentions(
            &wrong,
            "2 read(s) are counted with an isoform whose splice sites differ"
        ),
        "{:?}",
        violations(&wrong)
    );

    // A read without introns clustered with the reference, although it runs 100 bases
    // past the last exon.
    let mut misplaced = tiny_run_copy(&run);
    let fragment_path = work.join("fragment.bed");
    fs::write(
        &fragment_path,
        record("fragment", "chr1", &[(2500, 2700)], None),
    )
    .unwrap();
    for fragment in transcripts(&fragment_path) {
        misplaced.reads.insert(fragment.name.clone(), fragment);
    }
    misplaced
        .clustered
        .push(("fragment".to_owned(), "ref".to_owned()));
    assert_eq!(
        violations(&misplaced).len(),
        1,
        "only the fragment check should fail: {:?}",
        violations(&misplaced)
    );
    assert!(
        mentions(
            &misplaced,
            "1 read(s) without introns are clustered with a spliced isoform they do not fit"
        ),
        "{:?}",
        violations(&misplaced)
    );

    // An isoform without a description or a class4 row.
    let mut undescribed = tiny_run_copy(&run);
    undescribed.described.clear();
    undescribed.class4.clear();
    assert!(mentions(&undescribed, "has no description row"));
    assert!(mentions(&undescribed, "has no class4 row"));

    // Why an isoform has no class12 row is recorded, not judged.
    let mut unclassified = tiny_run_copy(&run);
    unclassified.class12.clear();
    assert_eq!(violations(&unclassified), Vec::<String>::new());
    assert_eq!(
        without_class12(&unclassified),
        "matched_splice_chain_within_5_percent=1"
    );
    unclassified
        .class4
        .insert("ref".to_owned(), "new_combination".to_owned());
    assert_eq!(without_class12(&unclassified), "no_figure2_event=1");
}

/// A copy of a loaded run to tamper with.
fn tiny_run_copy(run: &Run) -> Run {
    Run {
        label: run.label.clone(),
        input_ids: run.input_ids.clone(),
        reads: run.reads.clone(),
        references: run.references.clone(),
        catalog: run.catalog.clone(),
        counts: run.counts.clone(),
        assigned: run.assigned.clone(),
        clustered: run.clustered.clone(),
        unused: run.unused.clone(),
        unmatched: run.unmatched.clone(),
        rejected: run.rejected.clone(),
        unassigned: run.unassigned.clone(),
        shared: run.shared,
        described: run.described.clone(),
        class4: run.class4.clone(),
        class12: run.class12.clone(),
    }
}

#[test]
fn a_last_block_one_base_past_the_transcript_end_is_repaired_and_nothing_else() {
    let work = TestDir::new("real-genes-repair");
    let reference = work.join("legacy.bed");
    // The first record's last block ends at 2601 for a transcript ending at 2600; the
    // second record is valid; the third is two bases out, which is not the legacy case.
    let valid = record("valid", "chr1", TINY_REFERENCE, Some("G"));
    let legacy = valid
        .replace("valid", "legacy")
        .replace("200,200,800,", "200,200,801,");
    let broken = valid
        .replace("valid", "broken")
        .replace("200,200,800,", "200,200,802,");
    fs::write(&reference, format!("{legacy}{valid}{broken}")).unwrap();

    let (repaired_path, repaired) = usable_reference(&reference, &work);
    assert_eq!(repaired, 1);
    let text = fs::read_to_string(repaired_path).unwrap();
    let sizes: Vec<&str> = text
        .lines()
        .map(|line| line.split('\t').nth(10).unwrap())
        .collect();
    assert_eq!(sizes, ["200,200,800,", "200,200,800,", "200,200,802,"]);

    // A valid reference is used as it is.
    let untouched = work.join("valid.bed");
    fs::write(&untouched, &valid).unwrap();
    assert_eq!(usable_reference(&untouched, &work), (untouched, 0));
}

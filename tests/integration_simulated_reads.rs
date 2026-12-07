//! A score against known answers: `flow` on simulated reads whose isoform is known.
//!
//! The other checks ask whether results are consistent: every read is accounted for, a
//! gene gives the same isoforms on either strand, recorded numbers have not moved. This
//! one asks whether results are right. Reads are simulated from annotated transcripts, so
//! the isoform each read came from is known. `flow` is run on them, and its isoforms and
//! counts are compared with that truth.
//!
//! `tests/independent/simulated_reads_v1/README.md` describes the simulation, the scores,
//! how to read them and what they cannot show. In short:
//!
//! - **Genes.** Four made-up genes in that folder are scored on every checkout. Six real
//!   annotations under the git-ignored `tests/genes/` are scored where they are present
//!   and skipped otherwise.
//! - **Reads.** A read is a copy of one transcript. Its ends scatter as the ends of real
//!   reads do (`end_noise.tsv`), most reads are truncated at the 5' side, and 3 splice
//!   boundaries in 1,000 are placed 4 to 15 bases from the true one.
//! - **Cases.** Every gene is simulated under two models of truncation and with two
//!   seeds. The reads of a seed are given to `flow` with three references: every
//!   isoform; every isoform but every third, which then has to be found from the reads;
//!   and every isoform with a decoy for each, a copy that starts later and has no reads.
//! - **Scores.** How many reads are counted, how far the counts are from the true ones,
//!   how many true isoforms are found, how many isoforms are reported that are none of
//!   the true ones, and how many reads are counted for decoys.
//!
//! The scores of every case are compared with the recorded ones in that folder, so that
//! a change to clustering or counting shows as a few numbers that got better or worse.
//! After an intended change, record the new scores and review the diff:
//!
//! ```text
//! TRACKCLUSTER_UPDATE_SIMULATED_READS=1 cargo test --test integration_simulated_reads
//! git diff tests/independent/simulated_reads_v1
//! ```
//!
//! `TRACKCLUSTER_SIMULATED_READS_BIN` names another `trackcluster` program, such as a
//! build of an earlier commit. Its scores on the same reads are printed, not compared.
//! `TRACKCLUSTER_SIMULATED_READS_KEEP` names a directory in which the reads, the truth
//! and the outputs of every case are kept for a closer look.

mod common;

use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

use common::{assert_success, usable_reference, TestDir};
use sha2::{Digest, Sha256};
use trackcluster_rs::io::bed::read_bed12;
use trackcluster_rs::model::Strand;

const CORPUS: &str = "tests/independent/simulated_reads_v1";
const MADE_UP_SCORES: &str = "expected_scores.tsv";
const REAL_SCORES: &str = "expected_scores_real_genes.tsv";
const UPDATE_VARIABLE: &str = "TRACKCLUSTER_UPDATE_SIMULATED_READS";
const PROGRAM_VARIABLE: &str = "TRACKCLUSTER_SIMULATED_READS_BIN";
const KEEP_VARIABLE: &str = "TRACKCLUSTER_SIMULATED_READS_KEEP";

/// The made-up genes of the corpus, and how many reads are simulated from each.
const MADE_UP_GENES: &[(&str, usize)] = &[
    ("plain", 1500),
    ("few", 1500),
    ("many", 1500),
    ("nested", 2000),
];

/// Real annotations under the git-ignored `tests/genes/`, and how many reads are
/// simulated from each. Only the annotation is used: the reads are simulated.
const REAL_GENES: &[(&str, &str, usize)] = &[
    (
        "EEF2",
        "three_gene_minimal_20261024/reference/EEF2.bigg",
        3000,
    ),
    (
        "RPL4",
        "three_gene_minimal_20261024/reference/RPL4.bigg",
        3000,
    ),
    (
        "QSOX1",
        "three_gene_minimal_20261024/reference/QSOX1.bigg",
        2000,
    ),
    ("ARPC4", "gene-ARPC4/gene-ARPC4_gff.bed", 2000),
    ("CCDC82", "gene-CCDC82/gene-CCDC82_gff.bed", 1500),
    ("unc52", "unc52/unc52_gff.bed", 1500),
];

const SEEDS: &[u64] = &[1, 2];

/// A limit that holds whatever scores are recorded: in every case at least this share of
/// the reads is counted.
const LEAST_COUNTED_PERCENT: f64 = 90.0;
/// A second such limit: with every isoform in the reference, at most this share of the
/// reads is counted for isoforms that are none of the true ones.
const MOST_UNMATCHED_PERCENT: f64 = 1.0;
/// A third: at most this share of the reads is counted for decoys.
const MOST_DECOY_PERCENT: f64 = 1.0;
/// When scores got worse, the true isoforms of this many cases are listed one by one.
const CASES_LISTED_BY_ISOFORM: usize = 2;

/// Reads of 100 that reach the 5' end of their transcript when truncated reads start
/// anywhere: the share of real EEF2 reads that have every exon.
const FULL_LENGTH_PERCENT: u64 = 42;
/// A transcript shorter than this is read in full when truncated reads start anywhere.
const ALWAYS_FULL_BELOW: i64 = 400;
/// Constant-rate truncation follows a read from its 3' end in stretches of this many
/// bases.
const STRETCH: i64 = 64;
/// The chance, in a million, that a read breaks within one stretch. It makes a read
/// last 3,627 bases on average, so that a transcript as long as EEF2 (3,158 bases) is
/// read to its start 42 times in 100.
const BREAKS_PER_MILLION_STRETCHES: u64 = 17_491;
/// No read is cut closer to the 3' end of its transcript than this.
const SHORTEST_CUT: i64 = 150;
/// No read is shorter than this.
const SHORTEST_READ: i64 = 100;
/// Splice boundaries of 1,000 that are placed wrongly.
const MISPLACED_PER_THOUSAND: u64 = 3;
/// A wrongly placed boundary lies this many bases from the true one, at least and at most.
const MISPLACED_BY: (i64, i64) = (4, 15);
/// A wrongly placed boundary leaves an exon block and an intron of at least this length.
const SHORTEST_BLOCK: i64 = 20;
/// An isoform is 1, 2, 4, ... times as abundant as the rarest: this many steps.
const ABUNDANCE_STEPS: u64 = 8;
/// With hidden isoforms, every isoform of this many is left out of the reference,
/// counted from the second most abundant.
const HIDE_EVERY: usize = 3;
/// A decoy starts at least this many exonic bases from either end of its isoform.
const DECOY_FROM_EITHER_END: i64 = 200;
/// A decoy is drawn again when a true isoform has its splice sites and both its ends
/// within this many bases: reads could not tell the two apart. Junction clustering takes
/// 3' ends this close to be one end (`--same-junction-3prime-offset`).
const DECOY_APART: i64 = 50;
/// Draws for one decoy before its isoform is left without one.
const DECOY_ATTEMPTS: usize = 20;
/// Decoys are drawn from a random stream of their own, so that a seed gives the same
/// reads with and without them.
const DECOY_STREAM: u64 = 0x5eed_dec0_ded0_0001;

/// SplitMix64. The simulator uses this generator and whole-number arithmetic only, so a
/// seed gives the same reads on every platform.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// A whole number from 0 up to, not including, `bound`.
    fn below(&mut self, bound: u64) -> u64 {
        u64::try_from((u128::from(self.next()) * u128::from(bound)) >> 64)
            .expect("the high half of a 128-bit product fits 64 bits")
    }

    /// As [`Rng::below`], for the signed coordinates of the simulator.
    fn below_signed(&mut self, bound: i64) -> i64 {
        let bound = u64::try_from(bound).expect("a positive bound");
        i64::try_from(self.below(bound)).expect("below a signed bound")
    }

    fn chance(&mut self, numerator: u64, denominator: u64) -> bool {
        self.below(denominator) < numerator
    }
}

/// A transcript, a reported isoform or a read: exons in genomic order, half-open.
#[derive(Clone, Debug, PartialEq, Eq)]
struct Model {
    name: String,
    chrom: String,
    minus: bool,
    exons: Vec<(i64, i64)>,
}

impl Model {
    /// The inner exon boundaries: what tells one spliced isoform from another.
    fn splice_sites(&self) -> Vec<i64> {
        self.exons
            .windows(2)
            .flat_map(|pair| [pair[0].1, pair[1].0])
            .collect()
    }

    fn three_prime(&self) -> i64 {
        if self.minus {
            self.exons[0].0
        } else {
            self.exons[self.exons.len() - 1].1
        }
    }

    fn five_prime(&self) -> i64 {
        if self.minus {
            self.exons[self.exons.len() - 1].1
        } else {
            self.exons[0].0
        }
    }

    fn length(&self) -> i64 {
        self.exons.iter().map(|(start, end)| end - start).sum()
    }

    /// The exons in the direction of transcription, on an axis that grows from 5' to 3'.
    fn oriented(&self) -> Vec<(i64, i64)> {
        flip(self.minus, &self.exons)
    }
}

/// Blocks in genomic order turned into the direction of transcription, or back: on the
/// minus strand the order and the sign are reversed, which is its own inverse.
fn flip(minus: bool, blocks: &[(i64, i64)]) -> Vec<(i64, i64)> {
    if minus {
        blocks
            .iter()
            .rev()
            .map(|&(start, end)| (-end, -start))
            .collect()
    } else {
        blocks.to_vec()
    }
}

/// The records of a BED file, and whether each is an annotated isoform.
fn models(path: &Path) -> Vec<(Model, bool)> {
    read_bed12(path)
        .unwrap_or_else(|error| panic!("open {path:?}: {error}"))
        .map(|record| {
            let transcript = record.unwrap_or_else(|error| panic!("read {path:?}: {error}"));
            let minus = match transcript.strand {
                Strand::Plus => false,
                Strand::Minus => true,
                Strand::Unknown => panic!("{path:?}: {} has no strand", transcript.name),
            };
            let annotated = transcript.metadata().transcript_type() == Some("isoform_anno");
            let exons = transcript
                .exons
                .iter()
                .map(|exon| (i64::from(exon.start.get()), i64::from(exon.end.get())))
                .collect();
            let model = Model {
                name: transcript.name.clone(),
                chrom: transcript.chrom.clone(),
                minus,
                exons,
            };
            (model, annotated)
        })
        .collect()
}

fn corpus() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join(CORPUS)
}

/// The measured end scatter of `end_noise.tsv`: offsets, and the reads seen at each.
struct EndNoise {
    three_prime: Vec<(i64, u64)>,
    five_prime: Vec<(i64, u64)>,
}

impl EndNoise {
    fn load() -> Self {
        let path = corpus().join("end_noise.tsv");
        let text =
            fs::read_to_string(&path).unwrap_or_else(|error| panic!("read {path:?}: {error}"));
        let mut noise = Self {
            three_prime: Vec::new(),
            five_prime: Vec::new(),
        };
        for line in text.lines().filter(|line| !line.starts_with('#')).skip(1) {
            let fields: Vec<&str> = line.split('\t').collect();
            let row = (fields[1].parse().unwrap(), fields[2].parse().unwrap());
            match fields[0] {
                "three_prime" => noise.three_prime.push(row),
                "five_prime" => noise.five_prime.push(row),
                other => panic!("{path:?}: unknown end {other:?}"),
            }
        }
        noise
    }
}

/// One offset of `table`, each with the chance its reads give it.
fn draw(table: &[(i64, u64)], rng: &mut Rng) -> i64 {
    let total: u64 = table.iter().map(|(_, reads)| reads).sum();
    let mut pick = rng.below(total);
    for &(offset, reads) in table {
        if pick < reads {
            return offset;
        }
        pick -= reads;
    }
    unreachable!("the pick is below the total")
}

/// How the 5' side of a read is cut short.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Truncation {
    /// 42 reads of 100 reach the 5' end. The others start anywhere along the transcript
    /// with equal chance, so a long transcript loses as large a share of itself as a
    /// short one.
    Anywhere,
    /// A read breaks at a constant rate as it is read from its 3' end, so reads have the
    /// same lengths whatever the transcript, and a long transcript is rarely read in
    /// full. Sharing reads among isoforms by abundance assumes this model.
    ConstantRate,
}

impl Truncation {
    const BOTH: [Self; 2] = [Self::Anywhere, Self::ConstantRate];

    fn label(self) -> &'static str {
        match self {
            Self::Anywhere => "anywhere",
            Self::ConstantRate => "constant_rate",
        }
    }
}

/// How many bases of a transcript of `length` are read from its 3' end before the read
/// breaks: `length` or more when the read reaches the start.
fn bases_before_a_break(length: i64, rng: &mut Rng) -> i64 {
    let mut read = 0;
    while read < length {
        if rng.chance(BREAKS_PER_MILLION_STRETCHES, 1_000_000) {
            return read + rng.below_signed(STRETCH);
        }
        read += STRETCH;
    }
    read
}

/// The exon blocks of one read of `transcript`, in genomic order.
fn simulate_read(
    transcript: &Model,
    truncation: Truncation,
    noise: &EndNoise,
    rng: &mut Rng,
) -> Vec<(i64, i64)> {
    let exons = transcript.oriented();
    let length = transcript.length();
    let past_three_prime_end = draw(&noise.three_prime, rng);
    // Where the read starts and ends, in bases from the 5' end of the transcript.
    let mut start = match truncation {
        Truncation::Anywhere => {
            if rng.chance(FULL_LENGTH_PERCENT, 100) || length < ALWAYS_FULL_BELOW {
                draw(&noise.five_prime, rng)
            } else {
                rng.below_signed(length - SHORTEST_CUT + 1)
            }
        }
        Truncation::ConstantRate => {
            let read = bases_before_a_break(length, rng);
            if read >= length || length <= SHORTEST_CUT {
                draw(&noise.five_prime, rng)
            } else {
                length - read.max(SHORTEST_CUT)
            }
        }
    };
    let end = length + past_three_prime_end;
    if end - start < SHORTEST_READ {
        start = end - SHORTEST_READ;
    }

    // Lay that stretch of the transcript over its exons.
    let mut blocks: Vec<(i64, i64)> = Vec::new();
    let mut position = 0;
    let last = exons.len() - 1;
    for (index, &(exon_start, exon_end)) in exons.iter().enumerate() {
        let (low, high) = (position, position + exon_end - exon_start);
        // A read may begin before the first exon and run on past the last one.
        let from = if index == 0 && start < low {
            start
        } else {
            start.max(low)
        };
        let to = if index == last && end > high {
            end
        } else {
            end.min(high)
        };
        if to > from {
            blocks.push((exon_start + from - low, exon_start + to - low));
        }
        position = high;
    }

    // Place a few splice boundaries wrongly, as an aligner does.
    for index in 0..blocks.len().saturating_sub(1) {
        for upstream_side in [true, false] {
            if !rng.chance(MISPLACED_PER_THOUSAND, 1000) {
                continue;
            }
            let size = MISPLACED_BY.0 + rng.below_signed(MISPLACED_BY.1 - MISPLACED_BY.0 + 1);
            let shift = if rng.chance(1, 2) { size } else { -size };
            let (upstream, downstream) = (blocks[index], blocks[index + 1]);
            if upstream_side {
                let moved = upstream.1 + shift;
                if moved - upstream.0 >= SHORTEST_BLOCK && moved < downstream.0 - SHORTEST_BLOCK {
                    blocks[index].1 = moved;
                }
            } else {
                let moved = downstream.0 + shift;
                if downstream.1 - moved >= SHORTEST_BLOCK && moved > upstream.1 + SHORTEST_BLOCK {
                    blocks[index + 1].0 = moved;
                }
            }
        }
    }

    flip(transcript.minus, &blocks)
}

/// A copy of `isoform` that starts `skip` exonic bases past its 5' end and keeps
/// everything downstream. A first block shorter than [`SHORTEST_BLOCK`] is dropped, so
/// that the copy starts at the next exon.
fn later_start(isoform: &Model, skip: i64, name: String) -> Model {
    let mut blocks: Vec<(i64, i64)> = Vec::new();
    let mut position = 0;
    for (start, end) in isoform.oriented() {
        let (low, high) = (position, position + end - start);
        position = high;
        if high > skip {
            blocks.push((start + (skip - low).max(0), end));
        }
    }
    if blocks.len() > 1 && blocks[0].1 - blocks[0].0 < SHORTEST_BLOCK {
        blocks.remove(0);
    }
    Model {
        name,
        chrom: isoform.chrom.clone(),
        minus: isoform.minus,
        exons: flip(isoform.minus, &blocks),
    }
}

/// Whether reads could tell two isoforms apart: not when they have the same splice
/// sites and both their ends lie within [`DECOY_APART`] bases.
fn indistinguishable(one: &Model, other: &Model) -> bool {
    one.chrom == other.chrom
        && one.minus == other.minus
        && one.splice_sites() == other.splice_sites()
        && (one.three_prime() - other.three_prime()).abs() <= DECOY_APART
        && (one.five_prime() - other.five_prime()).abs() <= DECOY_APART
}

/// A decoy for every isoform long enough: a copy of it that starts later and that no
/// read comes from, as an annotated isoform that is not expressed. Each is given with
/// the index of the isoform it is a copy of.
///
/// A decoy keeps the 3' end of its isoform and every exon downstream of its start. Its
/// start is drawn with equal chance from [`DECOY_FROM_EITHER_END`] exonic bases past the
/// 5' end of the isoform to as many before the 3' end. A decoy that reads could not tell
/// from a true isoform is drawn again.
fn decoys(isoforms: &[Model], seed: u64) -> Vec<(usize, Model)> {
    let mut rng = Rng(seed ^ DECOY_STREAM);
    let mut out = Vec::new();
    for (index, isoform) in isoforms.iter().enumerate() {
        let length = isoform.length();
        if length <= 2 * DECOY_FROM_EITHER_END {
            continue;
        }
        for _ in 0..DECOY_ATTEMPTS {
            let skip =
                DECOY_FROM_EITHER_END + rng.below_signed(length - 2 * DECOY_FROM_EITHER_END + 1);
            let decoy = later_start(isoform, skip, format!("decoy_{}", isoform.name));
            if !isoforms
                .iter()
                .any(|other| indistinguishable(&decoy, other))
            {
                out.push((index, decoy));
                break;
            }
        }
    }
    out
}

/// The reference record of a decoy: the record of its isoform with the decoy's name and
/// exons. `source` is that record, a line of a BED file in the format `flow --reference`
/// reads.
fn decoy_line(source: &str, source_name: &str, decoy: &Model) -> String {
    let mut fields: Vec<String> = source.split('\t').map(str::to_owned).collect();
    assert!(fields.len() >= 12, "not a BED12 record: {source:?}");
    let start = decoy.exons[0].0;
    fields[1] = start.to_string();
    fields[2] = decoy.exons[decoy.exons.len() - 1].1.to_string();
    fields[3] = decoy.name.clone();
    fields[9] = decoy.exons.len().to_string();
    fields[10] = decoy
        .exons
        .iter()
        .map(|(from, to)| format!("{},", to - from))
        .collect();
    fields[11] = decoy
        .exons
        .iter()
        .map(|(from, _)| format!("{},", from - start))
        .collect();
    for field in fields.iter_mut().skip(12) {
        if field == source_name {
            field.clone_from(&decoy.name);
        }
    }
    // Column 16 holds one reading frame per exon.
    if fields.len() > 15 && fields[15].starts_with("-1,") {
        fields[15] = "-1,".repeat(decoy.exons.len());
    }
    fields.join("\t") + "\n"
}

struct Simulation {
    /// Every read with the index of the isoform it came from.
    reads: Vec<(usize, Model)>,
    /// The isoforms left out of the reference `flow` is given.
    hidden: BTreeSet<usize>,
}

/// `reads` reads of the `isoforms` of one gene.
///
/// Abundances are drawn before any read, so a seed gives a gene the same abundances and
/// the same hidden isoforms under either truncation model, and the same reads with and
/// without hidden isoforms.
fn simulate(
    isoforms: &[Model],
    reads: usize,
    seed: u64,
    truncation: Truncation,
    hide: bool,
    noise: &EndNoise,
) -> Simulation {
    let mut rng = Rng(seed);
    let abundance: Vec<u64> = isoforms
        .iter()
        .map(|_| 1 << rng.below(ABUNDANCE_STEPS))
        .collect();
    let total: u64 = abundance.iter().sum();
    let mut by_abundance: Vec<usize> = (0..isoforms.len()).collect();
    by_abundance.sort_by_key(|&index| (Reverse(abundance[index]), index));
    let hidden = if hide {
        by_abundance
            .iter()
            .skip(1)
            .step_by(HIDE_EVERY)
            .copied()
            .collect()
    } else {
        BTreeSet::new()
    };
    let reads = (0..reads)
        .map(|number| {
            let mut pick = rng.below(total);
            let isoform = abundance
                .iter()
                .position(|&share| {
                    if pick < share {
                        true
                    } else {
                        pick -= share;
                        false
                    }
                })
                .expect("the pick is below the total");
            let transcript = &isoforms[isoform];
            let read = Model {
                name: format!("sim{number:06}"),
                chrom: transcript.chrom.clone(),
                minus: transcript.minus,
                exons: simulate_read(transcript, truncation, noise, &mut rng),
            };
            (isoform, read)
        })
        .collect();
    Simulation { reads, hidden }
}

/// A read as a line of the BED format `flow` reads.
fn read_line(read: &Model) -> String {
    let start = read.exons[0].0;
    let end = read.exons[read.exons.len() - 1].1;
    assert!(start >= 0, "{} starts before the chromosome", read.name);
    let sizes: String = read
        .exons
        .iter()
        .map(|(from, to)| format!("{},", to - from))
        .collect();
    let starts: String = read
        .exons
        .iter()
        .map(|(from, _)| format!("{},", from - start))
        .collect();
    format!(
        "{}\t{start}\t{end}\t{name}\t0\t{}\t0\t0\t0\t{}\t{sizes}\t{starts}\t{name}\tnone\tnone\t{}\tnanopore_read\tnone\tsim\tnone\n",
        read.chrom,
        if read.minus { '-' } else { '+' },
        read.exons.len(),
        "-1,".repeat(read.exons.len()),
        name = read.name,
    )
}

/// One isoform as `flow` reported it.
struct Reported {
    model: Model,
    annotated: bool,
    count: f64,
}

/// The catalog and the counts in the output root of one `flow` run.
fn reported(out: &Path) -> Vec<Reported> {
    let mut counts: BTreeMap<String, f64> = BTreeMap::new();
    let path = out.join("s_isoform_count.csv");
    let mut reader =
        csv::Reader::from_path(&path).unwrap_or_else(|error| panic!("open {path:?}: {error}"));
    for record in reader.records() {
        let record = record.unwrap_or_else(|error| panic!("read {path:?}: {error}"));
        let count: f64 = record[2]
            .parse()
            .unwrap_or_else(|error| panic!("{path:?}: count {:?}: {error}", &record[2]));
        *counts.entry(record[1].to_owned()).or_default() += count;
    }
    models(&out.join("s_isoform.bed"))
        .into_iter()
        .map(|(model, annotated)| {
            let count = counts.get(&model.name).copied().unwrap_or(0.0);
            Reported {
                model,
                annotated,
                count,
            }
        })
        .collect()
}

/// The true isoform a reported isoform stands for, if any.
///
/// A spliced isoform stands for the true isoform that has exactly its splice sites;
/// when several true isoforms have them, for the one whose 3' end is nearest. An isoform
/// without introns stands for a true isoform without introns when each covers at least
/// half of the other.
fn matching_truth(isoform: &Model, truth: &[Model]) -> Option<usize> {
    let same_strand = |other: &Model| other.chrom == isoform.chrom && other.minus == isoform.minus;
    if isoform.exons.len() > 1 {
        let sites = isoform.splice_sites();
        return truth
            .iter()
            .enumerate()
            .filter(|(_, other)| same_strand(other) && other.splice_sites() == sites)
            .min_by_key(|(index, other)| {
                ((other.three_prime() - isoform.three_prime()).abs(), *index)
            })
            .map(|(index, _)| index);
    }
    let (start, end) = isoform.exons[0];
    truth
        .iter()
        .enumerate()
        .filter(|(_, other)| same_strand(other) && other.exons.len() == 1)
        .filter_map(|(index, other)| {
            let overlap = end.min(other.exons[0].1) - start.max(other.exons[0].0);
            (2 * overlap >= end - start && 2 * overlap >= other.length())
                .then_some((overlap, Reverse(index)))
        })
        .max()
        .map(|(_, Reverse(index))| index)
}

/// What became of the reads of one true isoform.
struct IsoformScore {
    true_reads: usize,
    /// Reads counted for the reported isoforms that stand for this one.
    counted: f64,
    /// Reported isoforms that stand for this one and hold reads or were built from reads.
    reported: usize,
    /// One of them was built from reads, not taken from the reference.
    built_from_reads: bool,
}

/// The scores of one run against its truth.
struct Score {
    reads: usize,
    /// Reads counted for any isoform.
    counted: f64,
    /// The summed difference between counted and true reads of every true isoform, plus
    /// the reads on reported isoforms that stand for none.
    count_error: f64,
    /// True isoforms that have reads, and those of them that are counted at all.
    true_isoforms: usize,
    found: usize,
    /// Reported isoforms beyond the first that stand for the same true isoform.
    extra: usize,
    /// Isoforms built from reads that stand for no true isoform, and the reads on them.
    unmatched: usize,
    unmatched_reads: f64,
    /// Hidden isoforms that have reads, and those of them built again from the reads.
    hidden: usize,
    hidden_found: usize,
    /// Decoys in the reference, those of them counted with any read, and the reads on
    /// them.
    decoys: usize,
    decoys_counted: usize,
    decoy_reads: f64,
    reported: usize,
    isoforms: Vec<IsoformScore>,
}

/// Score a run. `decoys` names the decoys in the reference: annotated isoforms that no
/// read comes from. Every read counted for one is a read counted wrongly.
fn score(
    truth: &[Model],
    true_reads: &[usize],
    hidden: &BTreeSet<usize>,
    decoys: &BTreeSet<String>,
    reported: &[Reported],
) -> Score {
    let mut isoforms: Vec<IsoformScore> = true_reads
        .iter()
        .map(|&true_reads| IsoformScore {
            true_reads,
            counted: 0.0,
            reported: 0,
            built_from_reads: false,
        })
        .collect();
    let (mut unmatched, mut unmatched_reads) = (0usize, 0.0f64);
    let (mut decoys_counted, mut decoy_reads) = (0usize, 0.0f64);
    for isoform in reported {
        if isoform.annotated && decoys.contains(&isoform.model.name) {
            decoys_counted += usize::from(isoform.count > 0.0);
            decoy_reads += isoform.count;
            continue;
        }
        match matching_truth(&isoform.model, truth) {
            Some(index) => {
                let entry = &mut isoforms[index];
                entry.counted += isoform.count;
                if isoform.count > 0.0 || !isoform.annotated {
                    entry.reported += 1;
                }
                entry.built_from_reads |= !isoform.annotated;
            }
            None => {
                assert!(
                    !isoform.annotated,
                    "annotated isoform {} is none of the true isoforms",
                    isoform.model.name
                );
                unmatched += 1;
                unmatched_reads += isoform.count;
            }
        }
    }
    let with_reads = |entry: &&IsoformScore| entry.true_reads > 0;
    let hidden_with_reads = || {
        isoforms
            .iter()
            .enumerate()
            .filter(|(index, entry)| hidden.contains(index) && entry.true_reads > 0)
    };
    Score {
        reads: true_reads.iter().sum(),
        counted: reported.iter().map(|isoform| isoform.count).sum(),
        count_error: isoforms
            .iter()
            .map(|entry| (entry.counted - entry.true_reads as f64).abs())
            .sum::<f64>()
            + unmatched_reads
            + decoy_reads,
        true_isoforms: isoforms.iter().filter(with_reads).count(),
        found: isoforms
            .iter()
            .filter(with_reads)
            .filter(|entry| entry.counted > 0.0)
            .count(),
        extra: isoforms
            .iter()
            .map(|entry| entry.reported.saturating_sub(1))
            .sum(),
        unmatched,
        unmatched_reads,
        hidden: hidden_with_reads().count(),
        hidden_found: hidden_with_reads()
            .filter(|(_, entry)| entry.built_from_reads)
            .count(),
        decoys: decoys.len(),
        decoys_counted,
        decoy_reads,
        reported: reported.len(),
        isoforms,
    }
}

const COLUMNS: &[&str] = &[
    "gene",
    "truncation",
    "seed",
    "reference",
    "input",
    "reads",
    "counted_pct",
    "count_error_pct",
    "true_isoforms",
    "found",
    "extra",
    "unmatched",
    "unmatched_reads",
    "hidden",
    "hidden_found",
    "decoys",
    "decoys_counted",
    "decoy_reads",
    "reported",
];
/// The columns that name a case.
const KEY_COLUMNS: usize = 4;
const INPUT_COLUMN: usize = 4;

/// Whether a larger value of a score column is better, worse, or neither.
fn larger_is(column: &str) -> Option<&'static str> {
    match column {
        "counted_pct" | "found" | "hidden_found" => Some("better"),
        "count_error_pct" | "extra" | "unmatched" | "unmatched_reads" | "decoys_counted"
        | "decoy_reads" => Some("worse"),
        _ => None,
    }
}

fn percent(part: f64, reads: usize) -> String {
    format!("{:.1}", 100.0 * part / reads as f64)
}

/// One gene to simulate reads from.
struct Gene {
    name: String,
    annotation: PathBuf,
    reads: usize,
}

/// The reference `flow` is given in a case. The reads of a seed are the same with each.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Reference {
    /// Every true isoform.
    Complete,
    /// Every true isoform but every third, counted from the second most abundant, which
    /// then has to be built from the reads.
    ThirdHidden,
    /// Every true isoform, and a decoy for each: a copy that starts later and that no
    /// read comes from.
    WithDecoys,
}

impl Reference {
    const ALL: [Self; 3] = [Self::Complete, Self::ThirdHidden, Self::WithDecoys];

    fn label(self) -> &'static str {
        match self {
            Self::Complete => "complete",
            Self::ThirdHidden => "third_hidden",
            Self::WithDecoys => "with_decoys",
        }
    }
}

#[derive(Clone, Copy)]
struct Case {
    truncation: Truncation,
    seed: u64,
    reference: Reference,
}

impl Case {
    fn reference_label(self) -> &'static str {
        self.reference.label()
    }
}

/// The scores of one case as a row of [`COLUMNS`], and its true isoforms one by one.
struct Outcome {
    row: Vec<String>,
    per_isoform: String,
}

/// The first twelve hex digits of the SHA-256 of the reads and the reference of a case,
/// to tell when they are not the ones the scores were recorded from.
fn input_digest(reads: &str, reference: &str) -> String {
    let mut hasher = Sha256::new();
    hasher.update(reads.as_bytes());
    hasher.update(reference.as_bytes());
    hasher
        .finalize()
        .iter()
        .take(6)
        .map(|byte| format!("{byte:02x}"))
        .collect()
}

/// Simulate one case in `dir`, run `program` on it and score the result.
fn run_case(gene: &Gene, case: Case, noise: &EndNoise, dir: &Path, program: &Path) -> Outcome {
    fs::create_dir_all(dir).unwrap();
    let (annotation, _) = usable_reference(&gene.annotation, dir);
    let isoforms: Vec<Model> = models(&annotation)
        .into_iter()
        .map(|(model, _)| model)
        .collect();
    let simulation = simulate(
        &isoforms,
        gene.reads,
        case.seed,
        case.truncation,
        case.reference == Reference::ThirdHidden,
        noise,
    );
    let decoys = if case.reference == Reference::WithDecoys {
        decoys(&isoforms, case.seed)
    } else {
        Vec::new()
    };

    let reads: String = simulation
        .reads
        .iter()
        .map(|(_, read)| read_line(read))
        .collect();
    let truth: String = simulation
        .reads
        .iter()
        .map(|(isoform, read)| format!("{}\t{}\n", read.name, isoforms[*isoform].name))
        .collect();
    let hidden_names: BTreeSet<&str> = simulation
        .hidden
        .iter()
        .map(|&index| isoforms[index].name.as_str())
        .collect();
    let annotation_text = fs::read_to_string(&annotation).unwrap();
    let mut reference: String = annotation_text
        .lines()
        .filter(|line| {
            line.split('\t')
                .nth(3)
                .is_some_and(|name| !hidden_names.contains(name))
        })
        .map(|line| format!("{line}\n"))
        .collect();
    let record_of: BTreeMap<&str, &str> = annotation_text
        .lines()
        .filter_map(|line| Some((line.split('\t').nth(3)?, line)))
        .collect();
    for (source, decoy) in &decoys {
        let name = isoforms[*source].name.as_str();
        reference += &decoy_line(record_of[name], name, decoy);
    }
    let (reads_path, reference_path) = (dir.join("reads.bed"), dir.join("reference.bed"));
    fs::write(&reads_path, &reads).unwrap();
    fs::write(&reference_path, &reference).unwrap();
    fs::write(dir.join("truth.tsv"), truth).unwrap();
    fs::write(dir.join("annotation.bed"), &annotation_text).unwrap();
    let hidden_list: String = hidden_names
        .iter()
        .map(|name| format!("{name}\n"))
        .collect();
    fs::write(dir.join("hidden.txt"), hidden_list).unwrap();
    let decoy_list: String = decoys
        .iter()
        .map(|(source, decoy)| {
            format!(
                "{}\t{}\t{}\n",
                decoy.name,
                isoforms[*source].name,
                isoforms[*source].length() - decoy.length()
            )
        })
        .collect();
    fs::write(
        dir.join("decoys.tsv"),
        format!("decoy\tisoform\tstarts_later_by\n{decoy_list}"),
    )
    .unwrap();

    let out = dir.join("out");
    let label = format!(
        "{} ({}, seed {}, {})",
        gene.name,
        case.truncation.label(),
        case.seed,
        case.reference_label()
    );
    let output = Command::new(program)
        .args(["flow", "--prefix", "s", "--threads", "1"])
        .args(["--heartbeat-seconds", "0"])
        .arg("--reads")
        .arg(&reads_path)
        .arg("--reference")
        .arg(&reference_path)
        .arg("--output-root")
        .arg(&out)
        .output()
        .unwrap_or_else(|error| panic!("run {program:?}: {error}"));
    assert_success(&output, &format!("flow on simulated reads of {label}"));

    let mut true_reads = vec![0usize; isoforms.len()];
    for (isoform, _) in &simulation.reads {
        true_reads[*isoform] += 1;
    }
    let decoy_names: BTreeSet<String> =
        decoys.iter().map(|(_, decoy)| decoy.name.clone()).collect();
    let reported = reported(&out);
    let score = score(
        &isoforms,
        &true_reads,
        &simulation.hidden,
        &decoy_names,
        &reported,
    );

    let mut per_isoform = String::from(
        "isoform\texons\tin_reference\ttrue_reads\tcounted_reads\treported_isoforms\n",
    );
    for (index, (isoform, entry)) in isoforms.iter().zip(&score.isoforms).enumerate() {
        per_isoform += &format!(
            "{}\t{}\t{}\t{}\t{}\t{}\n",
            isoform.name,
            isoform.exons.len(),
            if simulation.hidden.contains(&index) {
                "no"
            } else {
                "yes"
            },
            entry.true_reads,
            entry.counted,
            entry.reported
        );
    }
    for (_, decoy) in &decoys {
        let counted = reported
            .iter()
            .find(|isoform| isoform.annotated && isoform.model.name == decoy.name)
            .map_or(0.0, |isoform| isoform.count);
        per_isoform += &format!(
            "{}\t{}\tdecoy\t0\t{counted}\t{}\n",
            decoy.name,
            decoy.exons.len(),
            usize::from(counted > 0.0)
        );
    }
    fs::write(dir.join("per_isoform.tsv"), &per_isoform).unwrap();

    let row = vec![
        gene.name.clone(),
        case.truncation.label().to_owned(),
        case.seed.to_string(),
        case.reference_label().to_owned(),
        input_digest(&reads, &reference),
        score.reads.to_string(),
        percent(score.counted, score.reads),
        percent(score.count_error, score.reads),
        score.true_isoforms.to_string(),
        score.found.to_string(),
        score.extra.to_string(),
        score.unmatched.to_string(),
        score.unmatched_reads.to_string(),
        score.hidden.to_string(),
        score.hidden_found.to_string(),
        score.decoys.to_string(),
        score.decoys_counted.to_string(),
        score.decoy_reads.to_string(),
        score.reported.to_string(),
    ];
    Outcome { row, per_isoform }
}

/// The program to score: this build, or the one [`PROGRAM_VARIABLE`] names.
fn program() -> PathBuf {
    std::env::var_os(PROGRAM_VARIABLE).map_or_else(
        || PathBuf::from(env!("CARGO_BIN_EXE_trackcluster")),
        PathBuf::from,
    )
}

/// Every case of every gene, scored. A gene with one isoform has none to hide, but it
/// has a decoy.
fn score_genes(genes: &[Gene], group: &str) -> Vec<Outcome> {
    let noise = EndNoise::load();
    let program = program();
    let temporary;
    let root = match std::env::var_os(KEEP_VARIABLE) {
        Some(keep) => PathBuf::from(keep).join(group),
        None => {
            temporary = TestDir::new(&format!("simulated-reads-{group}"));
            temporary.path().to_path_buf()
        }
    };
    fs::create_dir_all(&root).unwrap();
    let mut jobs: Vec<(&Gene, Case, PathBuf)> = Vec::new();
    for gene in genes {
        let isoforms = models(&usable_reference(&gene.annotation, &root).0).len();
        for truncation in Truncation::BOTH {
            for &seed in SEEDS {
                for reference in Reference::ALL {
                    if reference == Reference::ThirdHidden && isoforms < 2 {
                        continue;
                    }
                    let case = Case {
                        truncation,
                        seed,
                        reference,
                    };
                    let dir = root.join(format!(
                        "{}.{}.seed{seed}.{}",
                        gene.name,
                        truncation.label(),
                        case.reference_label()
                    ));
                    assert!(
                        !dir.exists(),
                        "{dir:?} exists already: point {KEEP_VARIABLE} at an empty directory"
                    );
                    jobs.push((gene, case, dir));
                }
            }
        }
    }

    // Every case runs `flow` as a process of its own, so the cases run side by side.
    let workers = std::thread::available_parallelism()
        .map_or(1, usize::from)
        .min(jobs.len())
        .max(1);
    let next = AtomicUsize::new(0);
    let outcomes: Vec<Mutex<Option<Outcome>>> = jobs.iter().map(|_| Mutex::new(None)).collect();
    std::thread::scope(|scope| {
        for _ in 0..workers {
            scope.spawn(|| loop {
                let index = next.fetch_add(1, Ordering::Relaxed);
                let Some((gene, case, dir)) = jobs.get(index) else {
                    break;
                };
                let outcome = run_case(gene, *case, &noise, dir, &program);
                *outcomes[index].lock().unwrap() = Some(outcome);
            });
        }
    });
    outcomes
        .into_iter()
        .map(|slot| slot.into_inner().unwrap().expect("every case was run"))
        .collect()
}

fn column(name: &str) -> usize {
    COLUMNS
        .iter()
        .position(|&column| column == name)
        .unwrap_or_else(|| panic!("no column {name}"))
}

fn number(row: &[String], name: &str) -> f64 {
    row[column(name)]
        .parse()
        .unwrap_or_else(|error| panic!("{name} {:?}: {error}", row[column(name)]))
}

/// The cases that break a limit that holds whatever scores are recorded.
fn broken_limits(rows: &[Vec<String>]) -> Vec<String> {
    let mut broken = Vec::new();
    for row in rows {
        let case = row[..KEY_COLUMNS].join(" ");
        let counted = number(row, "counted_pct");
        if counted < LEAST_COUNTED_PERCENT {
            broken.push(format!(
                "{case}: {counted}% of the reads are counted, fewer than {LEAST_COUNTED_PERCENT}%"
            ));
        }
        let unmatched = 100.0 * number(row, "unmatched_reads") / number(row, "reads");
        if row[column("reference")] != Reference::ThirdHidden.label()
            && unmatched > MOST_UNMATCHED_PERCENT
        {
            broken.push(format!(
                "{case}: {unmatched:.1}% of the reads are counted for isoforms that are none of the true ones, more than {MOST_UNMATCHED_PERCENT}%"
            ));
        }
        let on_decoys = 100.0 * number(row, "decoy_reads") / number(row, "reads");
        if on_decoys > MOST_DECOY_PERCENT {
            broken.push(format!(
                "{case}: {on_decoys:.1}% of the reads are counted for decoys, which no read comes from, more than {MOST_DECOY_PERCENT}%"
            ));
        }
    }
    broken
}

/// One line per kind of reference: how many reads are counted and how far the counts
/// are off, over all its cases.
fn summary(rows: &[Vec<String>]) -> String {
    Reference::ALL
        .iter()
        .filter_map(|reference| {
            let reference = reference.label();
            let cases: Vec<&Vec<String>> = rows
                .iter()
                .filter(|row| row[column("reference")] == reference)
                .collect();
            if cases.is_empty() {
                return None;
            }
            let range = |name: &str| {
                let values: Vec<f64> = cases.iter().map(|row| number(row, name)).collect();
                let low = values.iter().copied().fold(f64::INFINITY, f64::min);
                let high = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                let mean = values.iter().sum::<f64>() / values.len() as f64;
                format!("{low:.1} to {high:.1}, mean {mean:.1}")
            };
            let total = |name: &str| cases.iter().map(|row| number(row, name)).sum::<f64>();
            let on_decoys = if total("decoys") > 0.0 {
                format!(
                    "; {} of {} decoys counted, with {} reads",
                    total("decoys_counted"),
                    total("decoys"),
                    total("decoy_reads")
                )
            } else {
                String::new()
            };
            Some(format!(
                "{reference} reference, {} cases: counted_pct {}; count_error_pct {}{on_decoys}",
                cases.len(),
                range("counted_pct"),
                range("count_error_pct")
            ))
        })
        .collect::<Vec<_>>()
        .join("\n")
}

/// The rows as a table with aligned columns.
fn aligned(rows: &[Vec<String>]) -> String {
    let header: Vec<String> = COLUMNS.iter().map(|&column| column.to_owned()).collect();
    let all: Vec<&Vec<String>> = std::iter::once(&header).chain(rows).collect();
    let widths: Vec<usize> = (0..COLUMNS.len())
        .map(|column| all.iter().map(|row| row[column].len()).max().unwrap_or(0))
        .collect();
    all.iter()
        .map(|row| {
            row.iter()
                .zip(&widths)
                .map(|(value, &width)| format!("{value:<width$}"))
                .collect::<Vec<_>>()
                .join("  ")
                .trim_end()
                .to_owned()
        })
        .collect::<Vec<_>>()
        .join("\n")
}

fn key(row: &[String]) -> Vec<String> {
    row[..KEY_COLUMNS].to_vec()
}

/// The recorded rows of a scores file by case, in the order of the file.
fn recorded_scores(file: &str) -> Vec<Vec<String>> {
    let Ok(text) = fs::read_to_string(corpus().join(file)) else {
        return Vec::new();
    };
    text.lines()
        .filter(|line| !line.starts_with('#') && !line.is_empty())
        .skip(1)
        .map(|line| line.split('\t').map(str::to_owned).collect())
        .collect()
}

fn write_scores(file: &str, rows: &[Vec<String>]) {
    let mut text = format!(
        "# Scores of `flow` on simulated reads with known isoforms, checked by tests/integration_simulated_reads.rs.\n\
# README.md in this folder explains every column. Record again with\n\
# {UPDATE_VARIABLE}=1 cargo test --test integration_simulated_reads, and review the diff.\n\
{}\n",
        COLUMNS.join("\t")
    );
    for row in rows {
        text.push_str(&row.join("\t"));
        text.push('\n');
    }
    fs::write(corpus().join(file), text).unwrap();
}

/// How the scores of a case moved, column by column, and whether each move is for the
/// better or the worse; and whether any is for the worse.
fn row_difference(expected: &[String], actual: &[String]) -> (String, bool) {
    let mut any_worse = false;
    let moves: Vec<String> = COLUMNS
        .iter()
        .enumerate()
        .filter(|(index, _)| expected.get(*index) != actual.get(*index))
        .map(|(index, column)| {
            let before = expected.get(index).map_or("<absent>", String::as_str);
            let after = actual.get(index).map_or("<absent>", String::as_str);
            let direction = match (
                larger_is(column),
                before.parse::<f64>(),
                after.parse::<f64>(),
            ) {
                (Some(larger), Ok(before), Ok(after)) => {
                    if (after > before) == (larger == "better") {
                        " (better)"
                    } else {
                        any_worse = true;
                        " (worse)"
                    }
                }
                _ => "",
            };
            format!("{column} {before} -> {after}{direction}")
        })
        .collect();
    (moves.join(", "), any_worse)
}

/// Compare the scores with the recorded ones, or record them, or only print them.
///
/// `scored_genes` are the genes that were simulated here: recorded rows of other genes,
/// whose annotation is not present, are left as they are. `all_genes` gives the order of
/// the rows in the file.
fn check_against_recorded(
    file: &str,
    outcomes: &[Outcome],
    scored_genes: &[&str],
    all_genes: &[&str],
) {
    let rows: Vec<Vec<String>> = outcomes.iter().map(|outcome| outcome.row.clone()).collect();
    eprintln!("{}\n{}", aligned(&rows), summary(&rows));
    if std::env::var_os(PROGRAM_VARIABLE).is_some() {
        assert!(
            std::env::var_os(UPDATE_VARIABLE).is_none(),
            "{UPDATE_VARIABLE} records the scores of this build: unset {PROGRAM_VARIABLE}"
        );
        eprintln!(
            "scored {:?}: its scores are printed, not compared",
            program()
        );
        return;
    }
    let broken = broken_limits(&rows);
    assert!(
        broken.is_empty(),
        "simulated reads break a limit that holds whatever scores are recorded:\n  {}",
        broken.join("\n  ")
    );
    let recorded = recorded_scores(file);
    if std::env::var_os(UPDATE_VARIABLE).is_some() {
        // The rows of genes that are not present here are kept as they were recorded.
        let mut kept: Vec<Vec<String>> = recorded
            .into_iter()
            .filter(|row| !scored_genes.contains(&row[0].as_str()))
            .collect();
        kept.extend(rows);
        // In the order of `all_genes`, whichever genes were scored here.
        kept.sort_by_key(|row| {
            let gene = all_genes
                .iter()
                .position(|gene| *gene == row[0])
                .unwrap_or(usize::MAX);
            let seed: u64 = row[column("seed")].parse().unwrap_or(u64::MAX);
            (
                gene,
                row[column("truncation")].clone(),
                seed,
                row[column("reference")].clone(),
            )
        });
        write_scores(file, &kept);
        eprintln!("recorded the scores in {CORPUS}/{file}");
        return;
    }

    let recorded_by_case: BTreeMap<Vec<String>, &Vec<String>> =
        recorded.iter().map(|row| (key(row), row)).collect();
    let mut differences = Vec::new();
    let mut listed = 0usize;
    for outcome in outcomes {
        let row = &outcome.row;
        let case = row[..KEY_COLUMNS].join(" ");
        match recorded_by_case.get(&key(row)) {
            None => differences.push(format!("{case}: no recorded scores")),
            Some(expected) if expected[INPUT_COLUMN] != row[INPUT_COLUMN] => {
                differences.push(format!(
                    "{case}: the simulated reads or the reference are not the ones the scores were recorded from"
                ));
            }
            Some(expected) if *expected != row => {
                let (moves, any_worse) = row_difference(expected, row);
                let mut difference = format!("{case}: {moves}");
                if any_worse && listed < CASES_LISTED_BY_ISOFORM {
                    listed += 1;
                    for line in outcome.per_isoform.lines() {
                        difference += &format!("\n      {line}");
                    }
                }
                differences.push(difference);
            }
            Some(_) => {}
        }
    }
    let scored: BTreeSet<Vec<String>> = rows.iter().map(|row| key(row)).collect();
    for row in &recorded {
        if scored_genes.contains(&row[0].as_str()) && !scored.contains(&key(row)) {
            differences.push(format!(
                "{}: recorded, but no longer scored",
                row[..KEY_COLUMNS].join(" ")
            ));
        }
    }
    assert!(
        differences.is_empty(),
        "simulated reads no longer give the scores recorded in {CORPUS}/{file}:\n  {}\n\
If the change is intended, record the new scores with {UPDATE_VARIABLE}=1 and review the diff.\n\
{CORPUS}/README.md explains the columns; {KEEP_VARIABLE} keeps the reads and outputs of every case.",
        differences.join("\n  ")
    );
}

#[test]
fn made_up_genes_keep_their_recorded_scores() {
    let genes: Vec<Gene> = MADE_UP_GENES
        .iter()
        .map(|&(name, reads)| Gene {
            name: name.to_owned(),
            annotation: corpus().join("genes").join(format!("{name}.bed")),
            reads,
        })
        .collect();
    let outcomes = score_genes(&genes, "made_up");
    let names: Vec<&str> = genes.iter().map(|gene| gene.name.as_str()).collect();
    check_against_recorded(MADE_UP_SCORES, &outcomes, &names, &names);
}

#[test]
fn real_annotations_keep_their_recorded_scores() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/genes");
    let mut genes = Vec::new();
    for &(name, annotation, reads) in REAL_GENES {
        let annotation = root.join(annotation);
        if annotation.is_file() {
            genes.push(Gene {
                name: name.to_owned(),
                annotation,
                reads,
            });
        } else {
            eprintln!("skipping {name}: no annotation at {annotation:?}");
        }
    }
    if genes.is_empty() {
        eprintln!("skipping the real annotations: none is present under {root:?}");
        return;
    }
    let outcomes = score_genes(&genes, "real");
    let names: Vec<&str> = genes.iter().map(|gene| gene.name.as_str()).collect();
    let all: Vec<&str> = REAL_GENES.iter().map(|&(name, _, _)| name).collect();
    check_against_recorded(REAL_SCORES, &outcomes, &names, &all);
}

// The simulator and the scorer are checked themselves, so that a score can be trusted.

/// The isoforms of one made-up gene of the corpus.
fn made_up(gene: &str) -> Vec<Model> {
    models(&corpus().join("genes").join(format!("{gene}.bed")))
        .into_iter()
        .map(|(model, _)| model)
        .collect()
}

fn model(name: &str, minus: bool, exons: &[(i64, i64)]) -> Model {
    Model {
        name: name.to_owned(),
        chrom: "chr1".to_owned(),
        minus,
        exons: exons.to_vec(),
    }
}

/// The mirror image of a transcript or a read, on the other strand.
fn mirrored(model: &Model, axis: i64) -> Model {
    Model {
        name: model.name.clone(),
        chrom: model.chrom.clone(),
        minus: !model.minus,
        exons: model
            .exons
            .iter()
            .rev()
            .map(|&(start, end)| (axis - end, axis - start))
            .collect(),
    }
}

#[test]
fn a_seed_gives_the_same_reads_every_time_and_another_seed_gives_others() {
    let noise = EndNoise::load();
    let isoforms = made_up("many");
    let reads = |seed| {
        simulate(
            &isoforms,
            200,
            seed,
            Truncation::ConstantRate,
            false,
            &noise,
        )
        .reads
    };
    assert_eq!(reads(7), reads(7));
    assert_ne!(reads(7), reads(8));
}

#[test]
fn a_gene_on_the_other_strand_gives_the_mirror_image_of_the_same_reads() {
    const AXIS: i64 = 1_000_000;
    let noise = EndNoise::load();
    for gene in ["few", "nested"] {
        let isoforms = made_up(gene);
        let mirror: Vec<Model> = isoforms
            .iter()
            .map(|isoform| mirrored(isoform, AXIS))
            .collect();
        for truncation in Truncation::BOTH {
            let reads = simulate(&isoforms, 300, 3, truncation, false, &noise).reads;
            let mirror_reads = simulate(&mirror, 300, 3, truncation, false, &noise).reads;
            assert_eq!(reads.len(), mirror_reads.len());
            for ((isoform, read), (mirror_isoform, mirror_read)) in reads.iter().zip(&mirror_reads)
            {
                assert_eq!(isoform, mirror_isoform, "{gene} {truncation:?}");
                assert_eq!(&mirrored(read, AXIS), mirror_read, "{gene} {truncation:?}");
            }
        }
    }
}

#[test]
fn a_read_is_a_copy_of_its_transcript_with_scattered_ends_and_a_few_misplaced_boundaries() {
    let noise = EndNoise::load();
    for gene in ["plain", "few", "many", "nested"] {
        let isoforms = made_up(gene);
        for truncation in Truncation::BOTH {
            let simulation = simulate(&isoforms, 2000, 5, truncation, false, &noise);
            let (mut boundaries, mut misplaced) = (0usize, 0usize);
            for (isoform, read) in &simulation.reads {
                let transcript = &isoforms[*isoform];
                let what = format!("{gene} {truncation:?} {} of {}", read.name, transcript.name);
                assert_eq!(
                    (&read.chrom, read.minus),
                    (&transcript.chrom, transcript.minus),
                    "{what}"
                );
                assert!(read.length() >= SHORTEST_READ, "{what}");
                assert!(read.exons.len() <= transcript.exons.len(), "{what}");
                // The 3' end lies where real reads end around an annotated end. Every last
                // exon of the made-up genes is longer than that scatter.
                let past_the_end = if read.minus {
                    transcript.three_prime() - read.three_prime()
                } else {
                    read.three_prime() - transcript.three_prime()
                };
                assert!((-60..=20).contains(&past_the_end), "{what}: {past_the_end}");
                // Every splice boundary is one of the transcript, or 4 to 15 bases from one.
                let sites = transcript.splice_sites();
                for site in read.splice_sites() {
                    let nearest = sites
                        .iter()
                        .map(|known| (known - site).abs())
                        .min()
                        .expect("a spliced read comes from a spliced transcript");
                    boundaries += 1;
                    if nearest != 0 {
                        misplaced += 1;
                        assert!(
                            (MISPLACED_BY.0..=MISPLACED_BY.1).contains(&nearest),
                            "{what}: a boundary {nearest} bases from the nearest splice site"
                        );
                    }
                }
            }
            // 3 in 1,000, less the few that would leave a block or an intron too short.
            let per_thousand = 1000.0 * misplaced as f64 / boundaries as f64;
            assert!(
                (1.5..=4.5).contains(&per_thousand),
                "{gene} {truncation:?}: {misplaced} of {boundaries} boundaries are misplaced"
            );
        }
    }
}

#[test]
fn a_long_transcript_is_rarely_read_in_full_when_reads_break_at_a_constant_rate() {
    let noise = EndNoise::load();
    let read_in_full = |transcript: &Model, truncation| {
        let reads = simulate(
            std::slice::from_ref(transcript),
            4000,
            11,
            truncation,
            false,
            &noise,
        )
        .reads;
        let in_full = reads
            .iter()
            .filter(|(_, read)| read.exons.len() == transcript.exons.len())
            .count();
        100.0 * in_full as f64 / reads.len() as f64
    };
    // 2,740 bases: read in full about as often under either model.
    let plain = &made_up("plain")[0];
    let (anywhere, constant_rate) = (
        read_in_full(plain, Truncation::Anywhere),
        read_in_full(plain, Truncation::ConstantRate),
    );
    assert!((40.0..=47.0).contains(&anywhere), "{anywhere}");
    assert!((44.0..=52.0).contains(&constant_rate), "{constant_rate}");
    // 10,170 bases: seven times less often when reads break at a constant rate.
    let nested = made_up("nested");
    let long = nested
        .iter()
        .find(|isoform| isoform.name == "nested.long")
        .unwrap();
    let (anywhere, constant_rate) = (
        read_in_full(long, Truncation::Anywhere),
        read_in_full(long, Truncation::ConstantRate),
    );
    assert!((40.0..=47.0).contains(&anywhere), "{anywhere}");
    assert!((4.0..=9.0).contains(&constant_rate), "{constant_rate}");
}

#[test]
fn hiding_isoforms_leaves_the_reads_as_they_are() {
    let noise = EndNoise::load();
    let isoforms = made_up("many");
    let complete = simulate(&isoforms, 300, 2, Truncation::Anywhere, false, &noise);
    let hidden = simulate(&isoforms, 300, 2, Truncation::Anywhere, true, &noise);
    assert!(complete.hidden.is_empty());
    // Of ten isoforms: the second, fifth and eighth most abundant.
    assert_eq!(hidden.hidden.len(), 3);
    assert_eq!(complete.reads, hidden.reads);
    let other_model = simulate(&isoforms, 300, 2, Truncation::ConstantRate, true, &noise);
    assert_eq!(other_model.hidden, hidden.hidden);
}

#[test]
fn a_decoy_is_a_copy_of_its_isoform_that_starts_later() {
    const AXIS: i64 = 1_000_000;
    for gene in ["plain", "few", "many", "nested"] {
        let isoforms = made_up(gene);
        let drawn = decoys(&isoforms, 1);
        assert_eq!(drawn, decoys(&isoforms, 1), "{gene}");
        assert_ne!(drawn, decoys(&isoforms, 2), "{gene}");
        // Every isoform of the made-up genes is long enough to have one.
        assert_eq!(drawn.len(), isoforms.len(), "{gene}");
        for (index, decoy) in &drawn {
            let isoform = &isoforms[*index];
            let what = format!("{gene}: {} of {}", decoy.name, isoform.name);
            assert_eq!(decoy.name, format!("decoy_{}", isoform.name));
            assert_eq!(
                (&decoy.chrom, decoy.minus, decoy.three_prime()),
                (&isoform.chrom, isoform.minus, isoform.three_prime()),
                "{what}"
            );
            // It starts later and keeps everything downstream of its start.
            let (copy, whole) = (decoy.oriented(), isoform.oriented());
            let downstream = &whole[whole.len() - copy.len()..];
            assert_eq!(&copy[1..], &downstream[1..], "{what}");
            assert_eq!(copy[0].1, downstream[0].1, "{what}");
            assert!(copy[0].0 >= downstream[0].0, "{what}");
            assert!(
                copy.len() == 1 || copy[0].1 - copy[0].0 >= SHORTEST_BLOCK,
                "{what}"
            );
            let skipped = isoform.length() - decoy.length();
            assert!(
                (DECOY_FROM_EITHER_END..=isoform.length() - DECOY_FROM_EITHER_END + SHORTEST_BLOCK)
                    .contains(&skipped),
                "{what}: starts {skipped} bases later"
            );
            assert!(
                !isoforms.iter().any(|other| indistinguishable(decoy, other)),
                "{what}"
            );
        }
        // The same decoys on the other strand.
        let mirror: Vec<Model> = isoforms
            .iter()
            .map(|isoform| mirrored(isoform, AXIS))
            .collect();
        let mirrored_back: Vec<(usize, Model)> = decoys(&mirror, 1)
            .iter()
            .map(|(index, decoy)| (*index, mirrored(decoy, AXIS)))
            .collect();
        assert_eq!(mirrored_back, drawn, "{gene}");
    }
}

#[test]
fn no_decoy_is_drawn_that_reads_could_not_tell_from_a_true_isoform() {
    let long = model("long", false, THREE_EXONS);
    // The isoform an unlucky decoy of `long` could become: its last exon, from 2100 on.
    let late = model("late", false, &[(2100, 2600)]);
    let near = later_start(&long, 700, "near".to_owned());
    assert_eq!(near.exons, [(2100, 2600)]);
    assert!(indistinguishable(&near, &late));
    let further = later_start(&long, 800, "further".to_owned());
    assert!(!indistinguishable(&further, &late));
    for seed in 0..200 {
        for (_, decoy) in decoys(&[long.clone(), late.clone()], seed) {
            assert!(!indistinguishable(&decoy, &late), "seed {seed}: {decoy:?}");
            assert!(!indistinguishable(&decoy, &long), "seed {seed}: {decoy:?}");
        }
    }
    // A first block shorter than an aligner keeps is left out: the copy starts at the
    // next exon.
    let at_next_exon = later_start(&long, 190, "next".to_owned());
    assert_eq!(at_next_exon.exons, [(1400, 1600), (1800, 2600)]);
}

#[test]
fn a_decoy_is_written_as_the_record_of_its_isoform_with_other_exons() {
    let isoform = made_up("few").remove(0);
    let record = fs::read_to_string(corpus().join("genes/few.bed")).unwrap();
    let source = record
        .lines()
        .find(|line| line.split('\t').nth(3) == Some(isoform.name.as_str()))
        .unwrap();
    let decoy = later_start(&isoform, 1000, format!("decoy_{}", isoform.name));
    let line = decoy_line(source, &isoform.name, &decoy);
    let dir = TestDir::new("simulated-reads-decoy-line");
    let path = dir.join("decoy.bed");
    fs::write(&path, &line).unwrap();
    let written = models(&path);
    assert_eq!(written, [(decoy.clone(), true)]);
    let (fields, source_fields): (Vec<&str>, Vec<&str>) = (
        line.trim_end().split('\t').collect(),
        source.split('\t').collect(),
    );
    // The gene and the kind of record are those of the isoform.
    assert_eq!(fields.len(), source_fields.len());
    assert_eq!(fields[16..], source_fields[16..]);
    assert_eq!(fields[15], "-1,".repeat(decoy.exons.len()));
}

#[test]
fn reads_on_a_decoy_are_counted_wrongly_and_shown_apart() {
    let truth = two_true_isoforms();
    // `a` without its first exon: no true isoform has its splice sites.
    let decoy = model("decoy_a", false, &[(1450, 1600), (1800, 2600)]);
    let names: BTreeSet<String> = ["decoy_a".to_owned()].into();
    let answer = [
        reported_as(&truth[0], true, 27.0),
        reported_as(&truth[1], true, 10.0),
        reported_as(&decoy, true, 3.0),
    ];
    let scored = score(&truth, &[30, 10], &BTreeSet::new(), &names, &answer);
    assert_eq!(
        (scored.decoys, scored.decoys_counted, scored.decoy_reads),
        (1, 1, 3.0)
    );
    // Three reads of `a` are missing from it and surplus on the decoy.
    assert_eq!(scored.count_error, 6.0);
    assert_eq!(
        (scored.unmatched, scored.true_isoforms, scored.found),
        (0, 2, 2)
    );
    assert_eq!((scored.counted, scored.reported), (40.0, 3));

    // A decoy that is left without reads costs nothing.
    let answer = [
        reported_as(&truth[0], true, 30.0),
        reported_as(&truth[1], true, 10.0),
        reported_as(&decoy, true, 0.0),
    ];
    let scored = score(&truth, &[30, 10], &BTreeSet::new(), &names, &answer);
    assert_eq!(
        (scored.decoys, scored.decoys_counted, scored.decoy_reads),
        (1, 0, 0.0)
    );
    assert_eq!(scored.count_error, 0.0);
}

const THREE_EXONS: &[(i64, i64)] = &[(1000, 1200), (1400, 1600), (1800, 2600)];
const SKIPPED_EXON: &[(i64, i64)] = &[(1000, 1200), (1800, 2600)];

fn two_true_isoforms() -> [Model; 2] {
    [
        model("a", false, THREE_EXONS),
        model("b", false, SKIPPED_EXON),
    ]
}

fn reported_as(model: &Model, annotated: bool, count: f64) -> Reported {
    Reported {
        model: model.clone(),
        annotated,
        count,
    }
}

#[test]
fn a_perfect_answer_scores_no_error() {
    let truth = two_true_isoforms();
    let answer = [
        reported_as(&truth[0], true, 30.0),
        reported_as(&truth[1], true, 10.0),
    ];
    let scored = score(
        &truth,
        &[30, 10],
        &BTreeSet::new(),
        &BTreeSet::new(),
        &answer,
    );
    assert_eq!(
        (scored.reads, scored.counted, scored.count_error),
        (40, 40.0, 0.0)
    );
    assert_eq!((scored.true_isoforms, scored.found), (2, 2));
    assert_eq!((scored.extra, scored.unmatched, scored.reported), (0, 0, 2));
}

#[test]
fn the_scores_show_lost_reads_a_misplaced_read_a_made_up_isoform_and_a_split_one() {
    let truth = two_true_isoforms();
    // 30 reads of `a` and 10 of `b`. Two reads are counted nowhere, one read of `a` is
    // counted for `b`, `a` is reported a second time with another 3' end, and one read is
    // on an isoform with a splice site that no true isoform has.
    let a_again = model(
        "a_again",
        false,
        &[(1000, 1200), (1400, 1600), (1800, 2300)],
    );
    let made_up = model(
        "made_up",
        false,
        &[(1000, 1200), (1450, 1600), (1800, 2600)],
    );
    let answer = [
        reported_as(&truth[0], true, 24.0),
        reported_as(&a_again, false, 2.0),
        reported_as(&truth[1], true, 11.0),
        reported_as(&made_up, false, 1.0),
    ];
    let scored = score(
        &truth,
        &[30, 10],
        &BTreeSet::new(),
        &BTreeSet::new(),
        &answer,
    );
    assert_eq!((scored.reads, scored.counted), (40, 38.0));
    assert_eq!(scored.extra, 1);
    assert_eq!((scored.unmatched, scored.unmatched_reads), (1, 1.0));
    // `a` has 26 of its 30 reads, `b` has 11 for its 10, and one read is on the made-up
    // isoform: 4 + 1 + 1.
    assert_eq!(scored.count_error, 6.0);
    assert_eq!((scored.true_isoforms, scored.found), (2, 2));

    // Without `b` in the answer its ten reads are missing, and it is not found.
    let scored = score(
        &truth,
        &[30, 10],
        &BTreeSet::new(),
        &BTreeSet::new(),
        &answer[..1],
    );
    assert_eq!((scored.true_isoforms, scored.found), (2, 1));
    assert_eq!(scored.count_error, 16.0);
}

#[test]
fn isoforms_with_the_same_splice_sites_are_told_apart_by_their_three_prime_ends() {
    // Two poly(A) sites 300 bases apart, on the minus strand: the 3' end is the lower end.
    let truth = [
        model("far", true, &[(1000, 1900), (2400, 2600)]),
        model("near", true, &[(1300, 1900), (2400, 2600)]),
    ];
    let ends_near = model("built", true, &[(1320, 1900), (2400, 2590)]);
    let ends_far = model("built", true, &[(1010, 1900), (2400, 2600)]);
    assert_eq!(matching_truth(&ends_near, &truth), Some(1));
    assert_eq!(matching_truth(&ends_far, &truth), Some(0));
    // Another strand, or a splice site five bases away, is another isoform.
    let other_strand = model("built", false, &[(1300, 1900), (2400, 2600)]);
    let other_site = model("built", true, &[(1300, 1905), (2400, 2600)]);
    assert_eq!(matching_truth(&other_strand, &truth), None);
    assert_eq!(matching_truth(&other_site, &truth), None);
}

#[test]
fn an_isoform_without_introns_stands_for_one_that_it_mostly_covers() {
    let truth = [
        model("spliced", false, THREE_EXONS),
        model("single", false, &[(1900, 2500)]),
    ];
    let stands_for = |exons: &[(i64, i64)]| matching_truth(&model("built", false, exons), &truth);
    assert_eq!(stands_for(&[(1950, 2550)]), Some(1));
    // It covers less than half of the true one, or the true one less than half of it.
    assert_eq!(stands_for(&[(2300, 2600)]), None);
    assert_eq!(stands_for(&[(1000, 2550)]), None);
    // A spliced isoform stands for none without introns, and an isoform without introns
    // for no spliced one, though it lies in its last exon.
    assert_eq!(stands_for(&[(1000, 1200), (1900, 2500)]), None);
    let spliced_only = [model("spliced", false, THREE_EXONS)];
    let in_the_last_exon = model("built", false, &[(1800, 2600)]);
    assert_eq!(matching_truth(&in_the_last_exon, &spliced_only), None);
}

#[test]
fn a_hidden_isoform_is_found_only_when_it_is_built_from_the_reads() {
    let truth = two_true_isoforms();
    let hidden: BTreeSet<usize> = [1].into();
    let everything_on_a = [reported_as(&truth[0], true, 40.0)];
    let missed = score(
        &truth,
        &[30, 10],
        &hidden,
        &BTreeSet::new(),
        &everything_on_a,
    );
    assert_eq!(
        (missed.hidden, missed.hidden_found, missed.found),
        (1, 0, 1)
    );
    assert_eq!(missed.count_error, 20.0);

    // Built from reads, its ends are not exactly the true ones.
    let built = model("built", false, &[(1010, 1200), (1800, 2590)]);
    let answer = [
        reported_as(&truth[0], true, 30.0),
        reported_as(&built, false, 10.0),
    ];
    let found = score(&truth, &[30, 10], &hidden, &BTreeSet::new(), &answer);
    assert_eq!((found.hidden, found.hidden_found, found.found), (1, 1, 2));
    assert_eq!(found.count_error, 0.0);

    // A hidden isoform that has no read is not one to find.
    let without_reads = score(
        &truth,
        &[40, 0],
        &hidden,
        &BTreeSet::new(),
        &everything_on_a,
    );
    assert_eq!((without_reads.hidden, without_reads.true_isoforms), (0, 1));
}

fn recorded_row() -> Vec<String> {
    "nested anywhere 1 complete 0123456789ab 2000 98.7 38.1 9 9 0 1 2 0 0 0 0 0 10"
        .split(' ')
        .map(str::to_owned)
        .collect()
}

#[test]
fn a_score_that_moved_is_reported_with_its_direction() {
    let before = recorded_row();
    assert_eq!(before.len(), COLUMNS.len());
    let mut after = before.clone();
    after[column("counted_pct")] = "99.0".to_owned();
    after[column("count_error_pct")] = "40.2".to_owned();
    after[column("reported")] = "11".to_owned();
    assert_eq!(
        row_difference(&before, &after),
        (
            "counted_pct 98.7 -> 99.0 (better), count_error_pct 38.1 -> 40.2 (worse), reported 10 -> 11"
                .to_owned(),
            true
        )
    );
    after[column("count_error_pct")] = "30.0".to_owned();
    assert!(!row_difference(&before, &after).1);
}

#[test]
fn the_limits_report_lost_reads_and_reads_on_made_up_isoforms() {
    let good = recorded_row();
    assert!(broken_limits(std::slice::from_ref(&good)).is_empty());
    let mut lost = good.clone();
    lost[column("counted_pct")] = "89.9".to_owned();
    // 21 of 2,000 reads: more than one in a hundred.
    let mut made_up = good.clone();
    made_up[column("unmatched_reads")] = "21".to_owned();
    // With hidden isoforms a partly rebuilt isoform is none of the true ones: no limit.
    let mut hidden = made_up.clone();
    hidden[column("reference")] = "third_hidden".to_owned();
    // With decoys every true isoform is in the reference too.
    let mut with_decoys = made_up.clone();
    with_decoys[column("reference")] = "with_decoys".to_owned();
    let mut on_decoys = good.clone();
    on_decoys[column("reference")] = "with_decoys".to_owned();
    on_decoys[column("decoys")] = "9".to_owned();
    on_decoys[column("decoys_counted")] = "2".to_owned();
    on_decoys[column("decoy_reads")] = "20".to_owned();
    let mut too_many_on_decoys = on_decoys.clone();
    too_many_on_decoys[column("decoy_reads")] = "21".to_owned();
    let broken = broken_limits(&[
        good,
        lost,
        made_up,
        hidden,
        with_decoys,
        on_decoys,
        too_many_on_decoys,
    ]);
    assert_eq!(broken.len(), 4, "{broken:?}");
    assert!(broken[0].contains("89.9% of the reads are counted"));
    assert!(broken[1].contains("1.1% of the reads are counted for isoforms that are none"));
    assert!(broken[2].starts_with("nested anywhere 1 with_decoys: 1.1% of the reads"));
    assert!(broken[3].contains("1.1% of the reads are counted for decoys"));
}

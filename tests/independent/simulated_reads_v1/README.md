# Simulated reads with known isoforms, v1

This corpus scores `flow` against known answers. Reads are simulated from
annotated transcripts, so the isoform every read came from is known. `flow` runs
on the reads, and its isoforms and counts are compared with that truth by
[`tests/integration_simulated_reads.rs`](../../integration_simulated_reads.rs).

The other checks in this repository ask whether results are consistent: every
read is accounted for, a gene gives the same isoforms on either strand, recorded
numbers have not moved. None of them can tell a better rule from a worse one.
This one can, within the limits listed [at the end](#what-this-check-cannot-show).
[`simulated_truth_v1`](../simulated_truth_v1/README.md) is the small exact
corpus: 18 reads without noise that any working build recovers in full. This
corpus has thousands of reads with the faults of real reads, and no build
recovers it in full.

## Run it

```bash
cargo test --locked --test integration_simulated_reads -- --nocapture
```

The made-up genes take about 35 seconds in a debug build. With `--nocapture` the
test prints one row of scores per case and a summary:

```text
gene    truncation     seed  reference     input         reads  counted_pct  count_error_pct  true_isoforms  found  extra  unmatched  unmatched_reads  hidden  hidden_found  decoys  decoys_counted  decoy_reads  reported
plain   anywhere       1     complete      52a895d12954  1500   99.2         0.8              1              1      0      0          0                0       0             0       0               0            1
few     anywhere       2     complete      1b19e75c1629  1500   98.7         4.1              5              5      0      2          6                0       0             0       0               0            7
nested  anywhere       1     third_hidden  6b8f3a614dad  2000   98.7         73.0             9              7      0      0          0                3       1             0       0               0            7
nested  anywhere       2     with_decoys   8d735a9b8664  2000   97.8         22.1             9              9      0      1          1                0       0             9       1               3            19
...
complete reference, 16 cases: counted_pct 97.8 to 99.3, mean 98.7; count_error_pct 0.8 to 36.4, mean 6.5
third_hidden reference, 12 cases: counted_pct 92.6 to 99.3, mean 97.8; count_error_pct 1.1 to 73.0, mean 16.9
with_decoys reference, 16 cases: counted_pct 97.8 to 99.3, mean 98.7; count_error_pct 0.8 to 36.4, mean 6.6; 5 of 100 decoys counted, with 8 reads
```

The test fails when a score differs from the recorded one, and says for every
score that moved whether it got better or worse. See
[Recorded scores](#recorded-scores-and-three-fixed-limits).

## What is simulated

### Genes

Four made-up genes are in [`genes/`](genes). They run on every checkout and in
CI. Each is shaped after a real gene that was hard for clustering or counting.

| Gene | Strand | Isoforms | Shaped after | What it is there for |
| --- | --- | --- | --- | --- |
| `plain` | + | 1 | RPL4 | One transcript with a last exon of 1,640 bases. Truncated reads that lie inside that exon have no introns and must be counted with the transcript, not become isoforms of their own. |
| `few` | - | 5 | ARPC4, QSOX1 | A skipped exon (`few.skip4`), a second splice site 9 bases from the first (`few.site6`), a 3' end inside an intron (`few.end7`), and two 3' ends 300 bases apart on the same splice sites (`few.1`, `few.tail`). |
| `many` | + | 10 | CCDC82 | Twelve exons with skipped exons in several combinations, a second first exon, a second last exon and a splice site 24 bases from another. Most reads fit several isoforms. |
| `nested` | - | 9 | unc-52 | A transcript of 30 exons and 10,170 bases, and isoforms that are parts of others: `nested.late_start` is the last 10 exons of `nested.long`, `nested.late_start_early_end` the last 3 exons of `nested.early_end`, and `nested.no_introns` lies inside one exon. A read of a short isoform looks like a truncated read of the long one. |

Six real annotations are scored as well where the git-ignored `tests/genes/`
folder is present, and skipped otherwise: EEF2, RPL4, QSOX1, ARPC4, CCDC82 and
unc-52. Only the annotation is taken from that folder. The reads are simulated.

### One read

1. **Isoform.** Each isoform of a gene is 1, 2, 4, ... or 128 times as abundant
   as the rarest, drawn once per seed. A read picks its isoform by abundance.
2. **3' end.** The read ends where real reads end around an annotated 3' end:
   between 60 bases before it and 20 bases past it, most often exactly on it.
3. **5' end.** Most reads are truncated at the 5' side, under one of the two
   models below. A read that reaches the start begins where real full-length
   reads begin: most often 11 to 13 bases inside the transcript.
4. **Splice boundaries.** The read has the splice sites of its isoform, except
   that 3 boundaries in 1,000 are placed 4 to 15 bases from the true one, as an
   aligner does.

No read is cut closer than 150 bases to the 3' end of its transcript, and none
is shorter than 100 bases. The simulator uses one fixed random number generator
and whole-number arithmetic, so a seed gives the same reads on every platform.

### Two models of truncation

How reads are truncated decides how a read that fits several isoforms should be
shared among them. Every gene is simulated under two models, and the next
section says which of them real reads follow.

| Model | What happens | Consequence |
| --- | --- | --- |
| `anywhere` | 42 reads of 100 reach the start. The others start anywhere along the transcript with equal chance. | A truncated read misses the same share of a long transcript as of a short one, so the reads of long transcripts are longer. |
| `constant_rate` | Following the read from its 3' end, it breaks with the same chance in every stretch of 64 bases, so that it lasts 3,627 bases on average. | Reads have the same lengths whatever the transcript. A transcript of about 3 kb is read in full 4 to 5 times in 10, one of 10 kb 6 times in 100. |

`constant_rate` is what sharing reads by isoform abundance assumes, and what
real reads follow to a first approximation. `anywhere` is the unfavourable case
for that rule. Judge a change by the `constant_rate` cases first, and do not
count as an improvement one that only helps under `anywhere`.

### Which model real reads follow

[`measure_truncation.py`](measure_truncation.py) measures where real reads stop.
It was run on the reads at hand that no earlier run had selected: direct RNA
reads (RNA004) of eight human libraries over RPL4, QSOX1 and EEF2, and the
unc-52 reads under `tests/genes/unc52`.

| Gene | Transcript, bases | Reads | Breaks per 1,000 bases | Read to the start | One rate predicts | One share predicts |
| --- | ---: | ---: | --- | ---: | ---: | ---: |
| RPL4 | 1,431 | 23,356 | 0.24 (libraries 0.15 to 0.30) | 75.5% | 74.8% | 64.0% |
| QSOX1 | 2,538 | 2,322 | 0.22 (libraries 0.15 to 0.45) | 61.3% | 56.3% | 64.0% |
| EEF2 | 3,154 | 16,418 | 0.27 (libraries 0.16 to 0.63) | 48.1% | 48.0% | 64.0% |
| unc-52 | 7,100 to 7,900 | 164 | 0.19 (0.16 to 0.25 in each 1,000 bases out to 6,000) | | | |

A read's length is the number of exonic bases it covers: how far it was read
from the 3' end. "Breaks per 1,000 bases" is the share of the reads that reached
a stretch of the transcript and stopped in it. "One rate" is 0.257 breaks per
1,000 bases, fitted to the three human genes together. "One share" is what
`anywhere` assumes: the same share of complete reads whatever the transcript.

- **Reads follow `constant_rate`, to a first approximation.** The share of reads
  read to the start falls with the length of the transcript as one break rate
  predicts, within 5 points. One share for every transcript is off by 12 points
  for RPL4 and by 16 for EEF2.
- **The break rate does not depend on the length of the transcript.** It is 0.19
  to 0.27 per 1,000 bases for transcripts of 1.4 to 8 kb. A read of a long
  transcript is as likely to stop within a given distance of the 3' end as a
  read of a short one, which is what sharing reads by isoform abundance assumes.
- **The rate is not one number.** It differs fourfold between libraries. Along
  EEF2 it falls from 0.36 near the 3' end to 0.17 near the 5' end, and along
  RPL4 it rises from 0.18 to 0.32. For where reads stop within one transcript, a
  constant rate describes EEF2 and QSOX1 better and `anywhere` describes RPL4
  better.
- **Complete reads begin short of the annotated start.** They begin 9 to 20
  bases inside the annotated 5' end of EEF2 (median 13), and 17 to 38 bases
  inside that of RPL4 (median 22).
- **A read that begins at a transcript start is about 100 times as likely a
  complete copy as a broken one.** On EEF2, 82% of the complete reads begin
  within 15 bases of the annotated 5' end, and a stretch as wide elsewhere stops
  0.81% of the reads that reach it. On QSOX1 the ratio is 56, because fewer of
  its complete reads begin that close to the annotated start.
- **Reads do not stop equally often everywhere.** Of 80 stretches of 31 bases
  along EEF2, half stop under 0.80% of the reads that reach them, and 17 stop
  more than 1%, up to 1.64%. Sixteen of the 17 lie within 1,100 bases of the 3'
  end. On QSOX1 it is 4 of 60 stretches and on RPL4 2 of 24. No stretch stops
  more than 1 read in 30.

The limits of this measurement: the human libraries are one experiment and
their transcripts are 1.4 to 3.2 kb long; unc-52 is the only long gene and has
164 reads that end at its main 3' end; the other gene folders under
`tests/genes/` hold reads selected by earlier runs and say nothing here. Of the
1,955 ARPC4 reads that end at its 3' end, none is shorter than 700 bases.

### The weight of a complete read, and what it costs

Unique counting weighs a read that begins at the 5' end of an isoform 50 times
as much for that isoform as for a longer one it would be a fragment of
(`COMPLETE_READ_WEIGHT` in `src/count/mod.rs`). It sets how many reads must
begin at a later start before the isoform that starts there is counted with
them: more than 1 in 50 of the reads that reach that start. The weight was 30
until the measurement above, which gives about 100 on average. 100 was tried
and given up for what it costs. The table at the end of this section sets the
weights side by side.

- **What a higher weight gains.** At 30 an isoform that starts inside a longer
  one loses the reads at its start until they exceed 1 in 30 of the reads that
  reach it. With 50, the cases of `nested` and of unc-52 have a lower count
  error than with 30 under every reference (`nested constant_rate 1 complete`:
  10.0 to 8.6). `nested.late_start_early_end` is counted with 546 of its 640
  reads at 30, with 559 at 50 and with 569 at 100.
- **What a higher weight costs.** Where reads stop more often than 1 in the
  weight for another reason, an isoform that starts there is given reads
  although it is not expressed. The [decoys](#decoys) of this corpus are such
  isoforms. They are counted with 4 reads in all at a weight of 30, 18 at 50
  and 214 at 100. On real reads the cost was
  measured the same way, by adding to the reference a copy of the annotated
  transcript that keeps its 3' end and starts later, one copy at a time, and
  running `flow` on the reads of the eight libraries:

  | Gene, counted reads | The copy starts, bases from the 3' end | Reads that begin there, of those that reach it | Reads counted for the copy at a weight of 30 | 50 | 100 |
  | --- | ---: | ---: | ---: | ---: | ---: |
  | EEF2, 18,530 | 308 (no introns) | 1.53% | 0 | 0 | 115 |
  | | 773 | 1.45% | 8 | 19 | 99 |
  | | 835 | 1.21% | 5 | 5 | 6 |
  | | 1,052 | 1.27% | 15 | 24 | 78 |
  | | 1,486 | 0.52% | 0 | 0 | 0 |
  | | 2,013 | 0.59% | 0 | 0 | 0 |
  | QSOX1, 2,744 | 393 (no introns) | 0.72% | 10 | 12 | 17 |
  | | 703 | 1.26% | 4 | 4 | 5 |
  | | 1,800 | 0.31% | 1 | 1 | 2 |
  | RPL4, 24,612 | 600 | 0.50% | 4 | 4 | 4 |
  | | 858 | 0.82% | 0 | 0 | 0 |
  | | 982 | 0.84% | 0 | 0 | 0 |

  The reads a copy is given at 30 are reads that run on unspliced past its
  start, which it fits better than the transcript that splices there, and a
  few shared reads that follow them. At 100, three of the six copies on EEF2
  are given 63 to 115 reads more than at 30, up to 0.6% of the reads of the
  gene. At 50, two of them are given 11 and 9 more. On QSOX1 and RPL4 the
  weight changes 7 reads at most.
- **In a gene with few reads one read decides.** A single read that begins at a
  later start is counted for the isoform that starts there when fewer than
  about 25 reads reach that start, half the weight. At 30 it was fewer than
  about 15, and at 100 it would be about 50. A stretch of 31 bases stops about
  1 read in 125 that reach it, so where 20 reads reach the start of an
  annotated isoform that is not expressed, it is counted with one read about
  once in seven.
- **On the ten real genes the change from 30 to 50 is small.** Run without a
  cap on reads, 35 of the 18,530 counted EEF2 reads are counted with another
  isoform, and none of the 32,670 reads of the other nine genes; with SL
  evidence, 4 of the 2,888 reads of the five worm genes. No isoform gains its
  first read or loses its last. In EEF2, 6 reads net move from the annotated
  transcript to an isoform built from reads that starts 12 bases later and
  ends 74 bases earlier: they are complete reads that begin 16 to 22 bases
  inside the annotated start, further than the 15 bases at which a read counts
  as complete for it.

The two sides for several weights. The count error is that of `nested` with a
complete reference and reads breaking at a constant rate, seeds 1 and 2. The
decoys are those of all 40 cases with decoys.

| Weight | Stretches of 31 bases where an isoform that is not expressed would keep reads: EEF2, QSOX1, RPL4 | Reads counted for the six EEF2 copies above | Reads counted for decoys, this corpus | Count error of `nested` |
| ---: | --- | ---: | ---: | --- |
| 30 | 0 of 80, 0 of 60, 0 of 24 | 28 | 4 | 10.0 and 7.5 |
| 50, the weight in use | 0 of 80, 0 of 60, 0 of 24 | 48 | 18 | 8.6 and 5.8 |
| 100 | 17 of 80, 4 of 60, 2 of 24 | 298 | 214 | 7.5 and 4.8 |
| 300 | 79 of 80, 55 of 60, 24 of 24 | not run | not run | 7.0 and 4.8 |

Without decoys this corpus scored better the higher the weight, at 100 and
again at 300, and taken alone it would have set the weight too high. With
decoys it sees both sides: against 50, a weight of 30 has the higher count
error in 26 cases and the lower in 3, and a weight of 100 the lower in 23
cases and the higher in 20, each of the 20 a case with decoys. Its decoys still
see less of the cost than real reads show. Simulated reads break equally often
everywhere, so a decoy is given reads only where reads pile up by chance or a
gene has few reads, never where real reads stop more often.

### Hidden isoforms

The reads of a seed are given to `flow` with three references. With every
isoform in the reference (`complete`). With every third isoform left out
(`third_hidden`), so that it has to be built from the reads: isoforms are
ranked by abundance and the second, fifth, eighth, ... are hidden. A gene with
one isoform has none to hide.

### Decoys

The third reference holds every true isoform and a decoy for each
(`with_decoys`). A decoy is a copy of a true isoform that keeps its 3' end and
everything downstream of a later start, and no read comes from it: an
annotated isoform that is not expressed, as annotations hold many. Its start is
drawn with equal chance from 200 exonic bases past the 5' end of its isoform to
200 before the 3' end; a first exon block shorter than 20 bases is left out, so
that the decoy then starts at the next exon. A decoy that reads could not tell
from a true isoform, one with its splice sites and both ends within 50 bases,
is drawn again. Decoys are drawn from a random stream of their own, so the
reads are those of the `complete` case and the difference between the two is
what the decoys cost: reads counted for them, and reads moved among the true
isoforms because they are there.

### Cases

Every gene is simulated under both truncation models, with seeds 1 and 2, and
each set of reads is given to `flow` with the three references: 44 cases for
the made-up genes and 64 for the real annotations. A seed gives a gene the same
abundances, the same hidden isoforms and the same decoys under both models.

### Where the numbers come from

| Number | Value | Source |
| --- | --- | --- |
| End scatter | [`end_noise.tsv`](end_noise.tsv) | Measured on 18,911 long reads of human EEF2: one annotated transcript, 15 exons, 3,158 bases. |
| Reads that reach the start, `anywhere` | 42 in 100 | 7,918 of those 18,911 reads have every exon. |
| Mean bases before a break, `constant_rate` | 3,627 | Chosen so that a transcript as long as EEF2 is read to its start 42 times in 100. |
| Misplaced splice boundaries | 3 in 1,000, by 4 to 15 bases | On real reads of EEF2, RPL4 and QSOX1, stray boundaries lie 4 to 15 bases from the supported site, about 1 to 3 in 10,000 at each distance, and almost never 1 to 3 bases away. |
| Isoform abundances | 1 to 128, in powers of two | Made up. |
| Reads per gene | 1,500 to 3,000 | Made up. |

## The scores

One row per case. The first four columns name the case.

| Column | Meaning |
| --- | --- |
| `gene`, `truncation`, `seed`, `reference` | The case. `reference` is `complete`, `third_hidden` or `with_decoys`. |
| `input` | The first twelve hex digits of the SHA-256 of the simulated reads and the reference. It changes when the simulator, the gene file or the noise table changes. |
| `reads` | Simulated reads. |
| `counted_pct` | Reads counted for any isoform, as a percentage of all reads. The others were set aside or listed as unassigned. |
| `count_error_pct` | How far the counts are from the true ones, as a percentage of all reads. See below. |
| `true_isoforms` | True isoforms that have at least one read. |
| `found` | Those of them that are counted with at least one read. |
| `extra` | Reported isoforms beyond the first that stand for the same true isoform: one isoform split into several. |
| `unmatched` | Isoforms built from reads that stand for none of the true isoforms. |
| `unmatched_reads` | Reads counted for them. |
| `hidden` | Hidden isoforms that have at least one read. |
| `hidden_found` | Those of them that were built again from the reads. |
| `decoys` | Decoys in the reference. |
| `decoys_counted` | Those of them counted with at least one read. |
| `decoy_reads` | Reads counted for decoys. |
| `reported` | Isoforms in the catalog. |

**Which true isoform a reported isoform stands for.** A spliced isoform stands
for the true isoform that has exactly its splice sites. When several true
isoforms have them, it stands for the one whose 3' end is nearest. An isoform
without introns stands for a true isoform without introns when each covers at
least half of the other. Where an isoform starts is not compared. A decoy is
known by its name and stands for none of the true isoforms.

**Count error.** For every true isoform, take the difference between the reads
counted for it and the reads that came from it. Add the differences up, add the
reads on unmatched isoforms and on decoys, and divide by the number of reads. For
`few anywhere 2 complete`:

| True isoform | True reads | Counted reads | Difference |
| --- | ---: | ---: | ---: |
| `few.1` | 211 | 203 | 8 |
| `few.skip4` | 389 | 371 | 18 |
| `few.site6` | 187 | 202 | 15 |
| `few.end7` | 670 | 655 | 15 |
| `few.tail` | 43 | 43 | 0 |
| Unmatched isoforms | | 6 | 6 |

1,480 of 1,500 reads are counted, so `counted_pct` is 98.7. The differences add
up to 62, so `count_error_pct` is 4.1. A read counted for the wrong isoform is
missing from one count and surplus in another, so it counts twice, and the error
can exceed 100. A read that is not counted at all counts once.

## Recorded scores and three fixed limits

The scores of every case are recorded in
[`expected_scores.tsv`](expected_scores.tsv) for the made-up genes and in
[`expected_scores_real_genes.tsv`](expected_scores_real_genes.tsv) for the real
annotations. The test fails when any score differs, and names what moved:

```text
simulated reads no longer give the scores recorded in tests/independent/simulated_reads_v1/expected_scores.tsv:
  nested anywhere 1 complete: count_error_pct 36.4 -> 38.6 (worse), reported 10 -> 11
      isoform  exons  in_reference  true_reads  counted_reads  reported_isoforms
      ...
```

For the first two cases that got worse it also lists the true isoforms one by
one. After an intended change to clustering or counting, record the new scores
and review what moved:

```bash
TRACKCLUSTER_UPDATE_SIMULATED_READS=1 cargo test --locked --test integration_simulated_reads
git diff tests/independent/simulated_reads_v1
```

Three limits are checked whatever is recorded, so that recording cannot hide a
collapse:

- In every case at least 90% of the reads are counted.
- With every true isoform in the reference, `complete` or `with_decoys`, at
  most 1% of the reads are counted for isoforms that are none of the true ones.
- In every case at most 1% of the reads are counted for decoys.

When the test says that the simulated reads are not the ones the scores were
recorded from, the simulator, a gene file or the noise table has changed, or the
local copy of a real annotation differs. Scores recorded from other reads are
not comparable: record them again and say so in the commit.

## Compare two builds

`TRACKCLUSTER_SIMULATED_READS_BIN` names another `trackcluster` program. Its
scores on the same reads are printed, not compared:

```bash
TRACKCLUSTER_SIMULATED_READS_BIN=/path/to/other/trackcluster \
  cargo test --locked --test integration_simulated_reads -- --nocapture
```

This is how to answer whether a change made results better: build the earlier
commit elsewhere, score it, and set its rows beside the rows of the working
tree. The program has to accept the `flow` options the test passes
(`--heartbeat-seconds` among them) and write `<prefix>_isoform.bed` and
`<prefix>_isoform_count.csv`.

The last commit before this corpus (`c0a7bc1`) and the working tree it was
added to scored as follows, on the 68 cases the corpus had before decoys were
added. The working tree has the lower count error in all 68.

| Group | Reference | Score | `c0a7bc1` | Working tree |
| --- | --- | --- | --- | --- |
| Made-up genes | complete, 16 cases | Reads counted, mean | 91.7% | 98.7% |
| | | Count error, mean | 50.1% | 6.5% |
| | | Reads on unmatched isoforms | 2,292 | 10 |
| | third hidden, 12 cases | Count error, mean | 56.4% | 16.9% |
| | | Hidden isoforms found | 24 of 32 | 26 of 32 |
| Real annotations | complete, 24 cases | Reads counted, mean | 81.1% | 98.6% |
| | | Count error, mean | 45.0% | 5.7% |
| | | Reads on unmatched isoforms | 2,971 | 0 |
| | third hidden, 16 cases | Count error, mean | 57.9% | 8.6% |
| | | Hidden isoforms found | 47 of 56 | 48 of 56 |

## Look at one case

`TRACKCLUSTER_SIMULATED_READS_KEEP` names a new or empty directory in which
every case is kept:

```bash
TRACKCLUSTER_SIMULATED_READS_KEEP=/tmp/simulated \
  cargo test --locked --test integration_simulated_reads
```

Each case has a folder such as `made_up/nested.anywhere.seed1.complete/` with:

| File | Content |
| --- | --- |
| `reads.bed` | The simulated reads. |
| `truth.tsv` | The isoform every read came from. |
| `annotation.bed` | Every true isoform. |
| `reference.bed` | The isoforms `flow` was given. |
| `hidden.txt` | The isoforms left out of the reference. |
| `decoys.tsv` | The decoys in the reference, the isoform each is a copy of, and how many bases later it starts. |
| `out/` | The output root of `flow`. |
| `per_isoform.tsv` | True and counted reads of every true isoform and every decoy. |

## What the scores show now

These are the weak places the recorded scores show. They are recorded as they
are, not accepted as right.

- **A short isoform that is part of a longer one.** With a complete reference,
  `nested` has a count error of 36.4 and 21.8 when truncated reads start
  anywhere, and of 8.6 and 5.8 when reads break at a constant rate. In the
  first case `nested.late_start_early_end` is counted with 325 of its 635 reads
  and the longer isoforms take the rest. A read that lies inside a short isoform
  fits the longer ones too and is shared by abundance. That is right when reads
  break at a constant rate, as real reads do to a first approximation, and wrong
  when truncated reads start anywhere.
- **A hidden isoform that is only a later start.** `nested.late_start_early_end`
  and `nested.late_start` are never built from the reads when they are hidden:
  their reads look like truncated reads of the longer isoform and are counted
  with it. That gives the count errors of 73.0 and 68.0.
- **A hidden isoform that differs by a nearby splice site.**
  `nested.early_end_site15`, whose exon 15 begins 8 bases later, is not built
  from its 41 and 35 reads when it is hidden: its site is taken for a misplaced
  boundary of the annotated one.
- **A misplaced boundary next to a real second site.** In `few`, a boundary
  misplaced toward the second splice site 9 bases away is moved onto that site.
  This makes isoforms that combine it with a skipped exon or another 3' end: 2
  unmatched isoforms with 6 reads.
- **Isoforms left without a read.** With a complete reference, 4 of the 176
  true isoforms of the real annotations that have reads are counted with none.
  Their 6, 21, 25 and 67 reads are counted for other isoforms.
## What the check notices

The decoys found a fault as soon as they were added. With them, CCDC82 had a
count error of 59 to 80%, against 4 to 18% on the same reads without them, and
its decoys were counted with 32 to 118 reads, 2 to 8% of all. Most of the error
was reads moved among the true isoforms: in `CCDC82 constant_rate 1`,
`rna-NM_001363594.2` (71 true reads) was counted with 75 reads without decoys
and with 472 with them. The cause was the rule for reads that do not show an
isoform's retained intron
([`FORMATS.md`](../../../docs/FORMATS.md#clustered-reads-that-fit-no-isoform-prefix_unassigned_readstsv)).
It acted only when a candidate that splices the intron retained no intron of
its own, and a read that never came near the intron counted as not showing it.
Every true isoform of CCDC82 retains some intron of another, so the rule did
not act without decoys. A decoy that starts in the middle of an exon retains
none, and then every isoform that retained one of its introns lost every read
that did not show it. Here 17 of the 18 isoforms retain a 69-base intron of
`rna-NM_001363594.2`, which gained 405 reads, 203 of them wholly in the last
exon, up to 31,000 bases from that intron. The rule now looks only at retained
introns a read reaches. CCDC82 has a count error of 4.9 to 17.9% with decoys,
and no other score moved.

When the corpus was added, the code was broken on purpose in seven ways, one at
a time, and the check was run on each, on the cases it had before decoys were
added. It reported five and missed two.

| Broken on purpose | What the check reported |
| --- | --- |
| A read that reaches the 5' end of an isoform counts like any other read for it, not 50 times. | 16 cases got worse. `nested constant_rate 1 complete`: count error 8.6 to 93.9. |
| Reads that fit several isoforms are shared evenly, not by abundance. | 32 cases got worse (`unc52 constant_rate 1 complete`: count error 11.6 to 67.1), and 4 broke the limit on reads counted for isoforms that are none of the true ones. |
| Splice sites are not corrected. | 28 cases got worse, and 2 counted fewer than 90% of the reads. |
| Two 3' ends count as one end within 10 bases, not 50. | 62 cases got worse. `nested anywhere 2 complete`: count error 21.8 to 39.1. |
| A read without introns may not run past the 3' end of an isoform. | 23 cases broke the limit on reads counted for isoforms that are none of the true ones. |
| Reads are merged in the order of their genomic position. | Nothing: every score stayed as recorded. |
| A longer read outranks the reads of an end site when isoforms are merged. | Nothing: every score stayed as recorded. |

The two it missed are rules about the order in which reads are merged. They
matter when read ends are irregular, and simulated reads all end where real
reads usually end. The check on real genes covers them: merging in genomic order
is what made a gene give other isoforms on the other strand
([`tests/integration_real_genes.rs`](../../integration_real_genes.rs)).

## What this check cannot show

- **Rules that only matter for irregular reads**, as the two missed breakages
  above show. A score that does not move is no proof that a change is harmless.
- **Most kinds of isoform that is not expressed.** The decoys are copies that
  start later. There is no decoy that skips an exon, ends elsewhere or has
  another splice site, so a rule that hands reads too readily to such an
  isoform costs nothing here. And simulated reads break equally often
  everywhere, so the decoys show less of the cost of the weight of a complete
  read than real reads do
  ([measured](#the-weight-of-a-complete-read-and-what-it-costs)).
- **The simulator shares the assumptions of the code it scores.** The same
  measurements of read ends and stray junctions went into both. A good score
  shows that the code does what was intended and that no reads are lost or
  isoforms made up. It does not show that the assumptions hold for other data.
- **Only some faults of real reads are simulated.** There are no reads of
  unspliced or partly spliced RNA, no reads cut short at the 3' side, no
  chimeric reads, no reads primed inside a transcript, no SL evidence and no
  sequence, so no alignment error other than a misplaced boundary.
- **One gene at a time.** There are no overlapping genes, no genes on both
  strands of one place and no unannotated genes.
- **The abundances and the gene structures are made up**, and the end scatter
  comes from one human gene whose annotated 5' end is where its reads begin.
  Complete reads of RPL4 begin 22 bases inside its annotated 5' end, and only 3%
  begin within the 15 bases at which unique counting takes a read for complete.
  A simulated read never misses its start like that.

Spike-in reads with known isoforms, or another tool run on the same real reads,
are evidence of a kind this corpus cannot give.

## Files

| File | Content |
| --- | --- |
| [`genes/*.bed`](genes) | The four made-up genes: synthetic records, in the format `flow --reference` reads. |
| [`make_genes.py`](make_genes.py) | Writes the gene files. The structure of every gene and isoform is defined there. |
| [`end_noise.tsv`](end_noise.tsv) | Where real reads end around an annotated transcript. Counts of reads by offset, no read data. |
| [`make_end_noise.py`](make_end_noise.py) | Measures that table from the reads and the annotation of one gene. |
| [`measure_truncation.py`](measure_truncation.py) | Measures on real reads how reads are cut short at the 5' side: the measurement behind the two truncation models. |
| [`expected_scores.tsv`](expected_scores.tsv) | The recorded scores of the made-up genes. |
| [`expected_scores_real_genes.tsv`](expected_scores_real_genes.tsv) | The recorded scores of the real annotations, checked where `tests/genes/` is present. |

No real annotation and no real read is redistributed. No test runs the three
scripts. To change a gene or to measure the end scatter on other reads, run the
script, then record the scores again: the reads are then other reads, and the
scores recorded before are not comparable.

```bash
python3 tests/independent/simulated_reads_v1/make_genes.py tests/independent/simulated_reads_v1/genes
python3 tests/independent/simulated_reads_v1/make_end_noise.py gene_reads.bed gene_reference.bed "gene name" \
  > tests/independent/simulated_reads_v1/end_noise.tsv
```

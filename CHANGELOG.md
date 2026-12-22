# Changelog

## Unreleased

## 0.5.1

- This stable release includes the changes from 0.5.0-rc.5. Compared with
  0.4.1, it adds guided and BAM-based isoform refinement, filtering and
  ranking, and a standalone long-intron realignment tool.
- Shared-read counts are fitted per sample. RNA modification reports use
  local assignment evidence and record which reads were excluded. See the
  [0.5.0-rc.5 notes](https://github.com/lrslab/trackcluster-rs/releases/tag/v0.5.0-rc.5)
  for the output format changes.
- Since 0.5.0-rc.5, the analysis logic is unchanged. Contributors can run
  the grouped integration tests with `cargo test --test cli` or
  `cargo test --test isoforms`. All documented test commands still work.

## 0.5.0-rc.5

- Add [single-library refinement](docs/REFINEMENT.md) with `refine-guided`
  for BED inputs and `refine-isoforms` for BAM evidence. Each writes a
  separate catalog, assignment audit and count table. Native `flow` outputs
  remain available for ranking, modification and poly(A) analyses.
- Add optional reports for splice chains, cassette events and possible
  fragments. Cross-library confirmation requires an explicit second pass.
- Add the standalone `trackcluster-long-introns` tool in the source tree
  for selective realignment with minimap2 and samtools. The main CLI keeps
  its native Rust runtime.
- Add [experimental short-chain protection](docs/EXPERIMENTAL_SUBCHAINS.md).
  It is disabled by default. Switching the feature invalidates cached
  gene results so both builds use the correct merge policy.
- Add `filter-isoforms` to audit novel splice chains against raw BAM evidence.
- Add `rank-isoforms` with the priority-v4 model. Flag assigned chains
  without an exact raw observation and exclude them from core. Check local
  omissions, directional truncation and nearby shifted paths. Prioritize
  replicated, clean novel chains and allow extra low-support nominations
  with `--rescue-bed`. The TSV keeps the previous within-tier margin and
  reports the new contributions. See the [model card](docs/RANKING.md).
- Reuse the indexed FASTA read buffer for nearby base queries in either
  genomic direction. This avoids a separate seek per base.

- Separate expression allocation from isoform modification measurements.
  Flow records the equally good isoforms, aligned exons and gene ties of each
  assigned read. Site counts, Wilson intervals and contrasts exclude unresolved
  reads and require local support for competing retention events. New audit
  columns and a per-read report show which evidence was excluded. Marginal
  sensitivity limits quantify the effect of tied reads and missing calls.
- Fit shared-read abundances and round counts within each sample for tagged
  reads. Break ties between indistinguishable models in transcript order.
  Prefer complete ordered splice junctions on one annotated transcript when
  choosing between overlapping genes.
- Carry assignment evidence through `mod-subsample`, standalone aggregation and
  managed generations. `mod-site-summary` accepts the new 48-column site table
  and the previous 31- and 27-column formats.

## 0.4.1

- Bundle the simulation data, recorded scores, and test sources linked by the
  README, changelog, and pipeline guide so they can be read offline. This
  binary release includes the [0.4.0 clustering and counting changes](https://github.com/lrslab/trackcluster-rs/blob/v0.4.0/CHANGELOG.md#040).

## 0.4.0

- Fix `Too many open files` during preparation of large BED files and sample
  manifests. Each hash bucket opens its file only when writing buffered reads.
- Give the reads left over when shared reads are divided to equal isoforms in
  turn, and alike on either strand. Reads that fit several isoforms equally
  well are shared in proportion to isoform abundance, and each group of reads
  that fit the same isoforms is divided into whole reads: every isoform takes
  the whole reads of its share, and the reads left over go to the largest
  remainders. Two isoforms with equal shares have equal remainders in every
  group they meet in. The read left over went to the isoform more of the
  group's reads were clustered with and then to the smaller isoform ID, which
  is the same isoform in every group. An isoform made from reads has its
  coordinates in its ID, so which of two such isoforms that was depended on
  the strand the gene lies on.
  - A made-up gene has two isoforms made from reads, with one or the other of
    two second exons and six full-length reads each, and 15 fragments that fit
    both, in groups of 7, 5 and 3. One isoform was counted with 15 reads and
    the other with 12; with the gene on the other strand the other isoform had
    the 15, and each of the 15 fragments was counted for the other isoform.
    They are now counted with 14 and 13 on both strands, read for read.
  - In RPL4, run without a cap on reads, two isoforms with equal shares met in
    three groups that left a read over. They were counted with 26 and 23
    reads, and with 23 and 26 on the other strand; now with 24 and 25 on both.
  - What an isoform has received short of its share is now carried from one
    group to the next. A tie goes to the isoform that is owed more, then to
    the one more of the group's reads were clustered with, then to the one
    that begins further 5', compared exon boundary by exon boundary along the
    transcript. The groups are divided in the order of their first reads, in
    the fixed pseudo-random order of read IDs that already decides which read
    of a group goes to which isoform. Shares nearer than a millionth of a
    read, the precision to which abundances are solved, are equal
    ([rule](docs/PIPELINE.md#how-a-reads-isoform-is-chosen)).
  - On EEF2, QSOX1 and RPL4 without a cap, 552 of 45,886 counted reads were
    counted for another isoform on the other strand, and 8 counts of RPL4
    differed by up to 3 reads; now none does. Of the seven genes in
    `tests/genes`, unc52, CniI.g359 and ARPC4 had 2 to 21 such reads; now
    none. The real-gene strand test requires that from now on.
  - For a given run, the only reads that change are reads that fit several
    isoforms equally well, and what changes is which of those isoforms they
    are counted for. On the three human genes without a cap, 539 of the 16,816
    shared reads are counted for another isoform and 8 counts of RPL4 change
    by 1 or 2 reads; at the default cap, 41 shared reads move and no count
    changes. The isoforms, the reads clustered with each and the descriptions
    are the same, and so are the recorded numbers of the seven genes.
  - On simulated reads the count error moves in two of the 108 recorded
    cases: in `CCDC82 anywhere 2 third_hidden` from 19.2% to 19.1%, and in
    `CCDC82 constant_rate 2 with_decoys` from 4.9% to 4.7%. In each, two
    counts change by one read, one up and one down, and both end nearer the
    true number. Of the reads that fit several isoforms, 44 of 632 in the
    first case and 109 of 810 in the second are counted for another of them.
    The isoforms, the number of reads counted, the reads counted for decoys
    and every other score are the same. The two scores are recorded again.

- Refuse `--unique-assignment-3prime-offset` together with
  `--assign-against-catalog` in `count` and `count-multi`. Counting against a
  fixed catalog ranks every candidate isoform by
  [rules of its own](docs/COUNTING.md#how-the-nearest-isoform-is-selected) and
  compares no 3' ends within a tolerance. The option was accepted there and
  had no effect: the value was never read, and the provenance file of the
  counts did not list it. Both commands now stop with an error that names the
  two options, as they already do for `--same-junction-3prime-offset` and
  `--sw-score`. The option is new in this release, so no command line of an
  earlier release is affected. `--unique-assignment-junction-offset` is still
  taken in that mode.

- Read blocks that abut as one exon in junction-mode clustering and in `desc`.
  A BED record can give one exon as two blocks with no gap between them: a
  converter that starts a block at every insertion in the read writes reads
  that way, and an annotation can write an exon that way too. Nothing is
  spliced out where such blocks meet. Unique counting and overlap-mode
  clustering already read them as one exon. Junction-mode clustering
  (`clusterj`, `clusterj_batch` and `flow` in its default mode) took the
  meeting point for a splice junction with an intron of no length, and `desc`
  took it for a splice boundary.

  Reads written that way made an isoform of their own. A gene of three exons
  had 25 reads of its one annotated isoform: 12 full-length, 12 that lie in
  the last exon, 6 of them written as two blocks, and one full-length read
  with its first exon written as two blocks. The annotated isoform was counted
  with the 12 full-length reads and an isoform of two blocks that abut with
  the 12 in the last exon, and the read with the cut first exon was set aside.
  In a gene without introns such an isoform stood in the catalog with a count
  of 0.

  An annotated isoform written that way shared its junctions with no read. Of
  four such isoforms with 18, 18, 12 and 12 reads, each was counted with 0,
  and a copy made from its reads with all of them. The meeting point also
  stood as a splice site with the support of an annotated one, and rare sites
  of reads nearby were corrected to it: two reads with a site 6 bases away
  made an isoform with an exon that ends there.

  Every read and reference isoform is now clustered with such blocks joined
  into one exon. Both examples give the isoforms, read memberships and counts
  of the same records written with one block for each exon: 25 reads for the
  first annotated isoform, 18, 18, 12 and 12 for the other four, and the two
  reads set aside. An isoform made from reads is written with one block for
  each exon; a reference isoform is still written out with the blocks the
  annotation gives it
  ([rule](docs/behavior/cluster.md#junction-mode-exons-written-as-several-blocks)).

  `desc` misread both of its inputs. Against an annotation of four isoforms,
  three of them with one exon written as two blocks, `flow` classed each of
  the three as `new_junction` in `_class4.txt`, where an annotated isoform
  matches itself (`all_matched>=_<ref>`). Each of the three genes also had an
  isoform made from reads with one splice site of its own. The three were
  `intron_retention` in `_class12.txt` and not `new_junction`, because an exon
  across a meeting point retained an intron of no length, and `_desc.txt`
  listed a missing exon 4 for each in a gene of three exons. An isoform
  written that way was misread too: given to the `desc` command with every
  exon as two blocks, one spliced exactly like its reference was
  `new_junction` in `_class4.txt` and `3'extra` in `_class12.txt`. `desc` now
  compares isoforms and references with such blocks joined, as a command and
  in `flow`, and numbers exons and introns, not blocks. All four files are
  those of the same records written with one block for each exon
  ([rule](docs/behavior/desc.md#exons-written-as-several-blocks)).

  `bam2bigg` starts a block only at a skipped region (CIGAR `N`), so reads
  converted by it have no such blocks: EEF2, QSOX1 and RPL4 give the same
  isoforms, read memberships, counts and descriptions as before, and no
  existing test result changed.

- Sample the reads of a gene over the read cap evenly. A gene with more reads
  than `--max-reads-per-gene` (5,000 by default) is clustered from a sample of
  its reads and its counts are scaled up; standalone `clusterj` samples a locus
  over `--max-reads-per-locus` in the same way. Since 0.1.4 the sample kept the
  rows at the start of a gene's read file too often. As many rows as the cap
  fill the sample first, and the generator that chose which of them a later
  row replaces returned numbers whose low bits repeat, so the same few were
  replaced again and again. Of RPL4's 24,772 reads, the first 5,000 rows were
  kept at 28 to 30% and the others at 18%, over five seeds; of EEF2's 18,911,
  at 34 to 35% and 23 to 24%. The excess grows with depth: the first rows were
  kept 1.2 times as often as the others in a gene of 10,000 reads, 1.6 times
  at 25,000 and 2.7 times at 100,000. The file is sorted by start, so the reads
  kept too often were those that start furthest 5' in a plus-strand gene and
  those that end furthest 3' in a minus-strand gene, and after scaling their
  isoforms were counted too high. The RPL4 reads that end at or before
  66,499,318 are 12.2% of the gene's reads and were 17 to 18% of its sample.
  Its isoforms with far 3' ends hold 142 reads when every read is used, and
  were counted with 149 to 213 (177 on average).

  The generator is now SplitMix64, whose numbers can be used whole. In RPL4
  both groups of rows are kept at 19 to 21%, in EEF2 at 26 to 27%; the reads
  that end at or before 66,499,318 are 11.6 to 12.2% of the sample, and the
  isoforms with far 3' ends are counted with 89 to 144 reads (126 on average).
  RPL4's reads end in two piles of almost the same size, 5,765 at 66,499,319
  and 5,753 at 66,499,327, so which of the two its main isoform ends at still
  changes with the sample. Over five seeds it ends at the first twice and at
  the second three times; before, it ended at the first four times.

  A gene over the cap is now sampled differently for the same
  `--downsample-seed`, so its isoforms and counts differ from those of earlier
  builds. Genes under the cap and runs with `--max-reads-per-gene 0` are not
  affected: without the cap, EEF2, QSOX1 and RPL4 give the same isoforms, read
  memberships and counts as before, and no existing test result changed. The
  tests of the cap checked that a sample is repeatable, not that it is even.
  Four new tests fail with the earlier generator; two of them check that each
  tenth of the list is kept equally often.

- Keep the unique-assignment offsets of a run when it is counted again.
  `count --output-root` and `flow --count-only` used the defaults for
  `--unique-assignment-junction-offset` (15) and
  `--unique-assignment-3prime-offset` (30) unless they were repeated, so the
  counts changed without a message. With the offsets 3 and 0, a run counted 16
  reads of two isoforms as 10 and 6, and the recount as 8 and 8. An offset that
  is not given is now the one recorded for the run, so the recount gives 10 and
  6 as well, and an offset that is given is used. The provenance file states
  the offsets that were used. `flow-gene` does not record its offsets, so
  `flow-gene --count-only` still needs them repeated. `CountingConfig` gains
  `recount_keeps_junction_offset` and `recount_keeps_three_prime_offset`.

- Let `count` and `count-multi` take the two options of clustering that unique
  counting depends on, `--same-junction-3prime-offset` and `--sw-score`.
  Counting from `--reads` and `--isoform` has no record of how the isoforms
  were clustered and always used 50 and no SL score cutoff, so reads that
  clustering had placed were left out or counted with another isoform. After
  `clusterj --same-junction-3prime-offset 100`, an isoform of nine reads was
  counted with six. After `clusterj --sw-score 11`, two isoforms of 400 and 3
  reads were counted with 403 and 0. Given the same option, both commands now
  count nine, and 400 and 3, as `flow` does. The defaults are still 50 and no
  cutoff. The options are refused where they would be ignored: with
  `--output-root`, `--assign-against-catalog` and
  `--assignment-mode fractional`.

- Fix defects found in a review of the entries below. Each change to the
  code has a test that fails without it. The ten real genes, on both strands
  and with both batch sizes, and the scores on simulated reads do not move.
  - Junction-mode clustering: a read without introns that was left over could
    take the reads of an annotated isoform. A read that is a fragment of no
    finished isoform stands alone and takes in the shorter reads that lie in
    it. Most of those are fragments of a finished isoform as well, and they
    voted on the ends of the new isoform. With 30 reads on an annotated
    isoform without introns and one read that begins 30 bases before it, the
    one read was moved onto the pile of the 30 and stood as a second isoform
    inside the annotated one; unique counting gave it 31 reads and the
    annotated isoform none. Reads that an annotated or spliced isoform holds
    no longer vote on a leftover isoform: the annotated isoform counts 30 and
    the read is an isoform of one read
    ([rule](docs/behavior/cluster.md#junction-mode-reads-without-introns)).
  - Unique counting: sharing by abundance stopped after 1,000 rounds wherever
    it stood. A round closes as much of the remaining distance as the share
    of reads that tell the isoforms apart. With one such read among 2,000
    that fit two isoforms, the isoform that should have none kept 607 (184
    of 1,000, 1,558 of 4,000), so a count depended on how deep the gene was
    sequenced. With 10 and 5 reads telling two isoforms apart and 4,500
    fitting both, the split was 2,983 to 1,532 where the rounds approach
    3,010 to 1,505. When 1,000 rounds have not settled, the rounds are now
    extrapolated (Varadhan and Roland 2008), and a step is kept only when it
    explains the reads at least as well as plain rounds. A result that
    settled within 1,000 rounds is the same, bit for bit
    ([rule](docs/PIPELINE.md#how-a-reads-isoform-is-chosen)).
  - Junction-mode clustering: a rare intron between two introns with the
    same support, equally near, was rewritten to the one with the lower
    genomic coordinates, which is the other one on the other strand. With
    annotated introns at 1200-1400 and 1203-1403 and one read with the
    intron 1200-1403, the read joined one annotated isoform on the plus
    strand and the other on the mirror image. The last key is now the intron
    that lies further 5'
    ([rule](docs/behavior/cluster.md#introns-a-few-bases-apart)).
  - Junction-mode clustering: an isoform kept for an alternative start began
    on the median of its pile, because only reads that start exactly on the
    median voted. Seven reads that start at 1300, 1300, 1300, 1303, 1306,
    1306 and 1309 made an isoform that starts at 1303. With no read on the
    median the isoform kept the start of its longest read: 1285, where five
    of its six reads start at 1297. The reads that start within
    `--sl-5prime-cluster-offset` of the middle of the pile now vote, and the
    isoforms start at 1300 and 1297
    ([rule](docs/behavior/cluster.md#junction-mode-alternative-starts)).
  - Unique counting: a read without introns was not held to
    `--same-junction-3prime-offset` against an isoform without introns. A
    read at 1200-2300 that was clustered with an isoform at 1000-3000 was
    counted with one at 1000-2000, because that 3' end is nearer, though it
    runs 300 bases past it. The bases by which such a read runs further than
    the offset past the 3' end now count against the isoform, as bases in an
    intron do. They do not unassign the read: an isoform's longest read can
    end further out than the end its reads voted
    ([rule](docs/PIPELINE.md#how-a-reads-isoform-is-chosen)).
  - Unique counting: a read without introns that is written as several
    blocks that abut was judged by its first block, so the rest could run
    past the 3' end or through an intron unseen, and an isoform whose last
    exon is written as two such blocks had only the last block as its
    terminal exon. The read is judged by its whole span, and the terminal
    exon is the stretch from the last intron to the 3' end.
  - `desc`: `_class4.txt` named the first reference with the isoform's
    junctions in the order of the reference file. It changed with the order
    of the reference rows and could name another reference than
    `_desc.txt`. It now names the reference with the nearest ends, then the
    smaller ID, as `_desc.txt` does
    ([rule](docs/behavior/desc.md#preliminary-class4-and-detailed-descriptions)).
  - Junction-mode clustering: of two reads whose splice sites lie within the
    offset of each other, with as many exon bases and the same 3' end, the
    one that is kept was chosen by genomic start, so the isoform had one
    read's splice site on the plus strand and the other's on the mirror
    image. The read that starts further 3' is kept on either strand
    ([rule](docs/behavior/cluster.md#junction-mode-merge-order)).
  - Standalone `clusterj`: `--max-reads-per-locus` sampled reads by their
    position in the input, so the same rows in another order gave another
    sample, and other reads in each isoform. Reads are put in a fixed order
    first
    ([rule](docs/behavior/cluster.md#standalone-clusterj-locus-cap)). The
    per-gene cap of `flow` is not affected.
  - Junction-mode clustering: an end vote that moved an end outward gave an
    isoform a thick span when its reads had none (`thickStart` equal to
    `thickEnd`). An empty thick span stays empty.
  - Documentation of `count` and `count-multi`: `docs/PIPELINE.md` said that
    `--same-junction-3prime-offset` is the one each gene was clustered with,
    which holds for `flow` and for `count --output-root` only. Counting from
    `--reads` and `--isoform` has no record of it and takes it as an option
    (the entry above).
  - `.gitignore` covers `__pycache__/`, which the simulated-read scripts
    leave beside their sources.

- Move a read off an isoform that retains an intron only when the read
  reaches that intron
  ([rule](docs/FORMATS.md#clustered-reads-that-fit-no-isoform-prefix_unassigned_readstsv)).
  A read that does not show an isoform's retained intron goes to an isoform
  that splices it, and a read that never came near the intron counted as not
  showing it. The rule acted only when a candidate that splices the intron
  retained no intron of its own, so a single isoform without a retained intron
  switched it on for the whole gene: every isoform that retains one of its
  introns lost the reads that never reach it, however far away. Such a read
  shows neither form of the intron, and it is now shared among the isoforms it
  fits like any other read. A read that reaches the intron without running
  through it still goes to the isoform that splices it. `unshown_retention` in
  `<prefix>_unique_assignment.provenance.tsv` now reads
  `allowed_when_not_reached_or_no_fitting_isoform_splices_the_intron`.
  - Found by the decoys of the simulated reads (the entry below). In CCDC82
    the count error with decoys falls from 59 to 80% to 4.9 to 17.9%, against
    4.2 to 18.3% without them, and the decoys of the real annotations are
    counted with 10 reads in all instead of 358. No other simulated score
    moves.
  - On the ten real genes, 1,458 of 66,622 counted reads (2.2%) are counted
    with another isoform, most of them reads that fit several isoforms. There
    is no truth for real reads, so this says how much the rule moved, not
    which answer is right. In EEF2 at the default cap on reads, an isoform
    built from reads that splices a 67-base intron in the 3' UTR, which the
    annotated transcript retains, was counted with 250 reads and now with 5;
    the annotated transcript gains 182. In QSOX1, 274 of 2,744 reads move: an
    isoform built from reads that retains the last intron goes from 950 to
    1,108 reads, mostly taken from NM_001004128.3. In unc-52, 45 of 279 reads
    move among isoforms built from reads, and 4 fewer isoforms are counted
    with a single read. No isoform gains its first read or loses its last.
    The real genes still give the same isoforms on either strand and at any
    batch size.

- Weigh a read that begins at an isoform's 5' end 50 times as much for that
  isoform as for a longer one it would be a fragment of, when reads that fit
  several isoforms are shared. The weight was 30
  ([rule](docs/PIPELINE.md#how-a-reads-isoform-is-chosen)). It stands for how
  much likelier such a read is a complete copy than a broken copy of a longer
  transcript. Measured on direct RNA reads of EEF2, 82% of the complete reads
  begin within 15 bases of the start, and 0.81% of the reads that reach a
  stretch as wide elsewhere stop in it: about 100 to 1 on average, and half
  that where reads stop most often
  ([measurement](tests/independent/simulated_reads_v1/README.md#the-weight-of-a-complete-read-and-what-it-costs)).
  An isoform that starts inside a longer one now keeps the reads that begin at
  its start when they are more than 1 in 50 of the reads that reach it, not 1
  in 30. `complete_read_weight` in
  `<prefix>_unique_assignment.provenance.tsv` says which weight a result was
  counted with. Clustering and the catalog are not affected.
  - What it gains: on simulated reads 16 of 68 cases have a lower count error
    and none a higher one, every case of the made-up gene `nested` and of the
    unc-52 annotation. With reads breaking at a constant rate the count error
    of `nested` falls from 10.0% and 7.5% to 8.6% and 5.8%.
  - Why not 100: reads do not stop equally often everywhere. Along EEF2, 17
    of 80 stretches of 31 bases stop more than 1 read in 100 that reach them,
    and none more than 1 in 50. An isoform that starts in such a place and is
    not expressed would be given reads. Copies of the EEF2 transcript that
    start later, added to the reference at six places in turn, are counted
    with 28 of 18,911 reads in all at a weight of 30, with 48 at 50 and with
    298 at 100. The simulated reads showed this cost only once decoys were
    added to them (the entry below): their decoys are counted with 4, 18 and
    214 reads at weights of 30, 50 and 100.
  - In a gene with few reads one read decides: a single read that begins at a
    later start is counted for the isoform starting there when fewer than
    about 25 reads reach that start; it was fewer than about 15.
  - On the ten real genes run without a cap on reads, 35 of 18,530 counted
    EEF2 reads are counted with another isoform and none of the 32,670 reads
    of the other nine genes; with SL evidence, 4 of 2,888 reads of the five
    worm genes. No isoform gains its first read or loses its last. On the
    other strand every gene still gives the same isoforms, and the same counts
    but for 3 of the 24,612 RPL4 reads, where a tie is exact, as before (the
    entry on reads left over, at the top, settles such ties alike on both
    strands).

- Give the simulated reads a third reference: every true isoform and a decoy
  for each, a copy that starts later and that no read comes from, as an
  annotated isoform that is not expressed
  ([decoys](tests/independent/simulated_reads_v1/README.md#decoys)). Until now
  every isoform in a reference had reads, so a rule that hands reads to an
  isoform too readily cost nothing in the scores. The reads are those of the
  complete reference, so the difference between the two cases is what the
  decoys cost. Three columns count the decoys, those counted with reads and
  the reads on them, and a third fixed limit allows at most 1% of the reads on
  decoys. The made-up genes have 44 cases, the real annotations 64. The scores
  of the earlier 68 cases did not move.
  - The decoys show the cost of the weight of a complete read: against 50, a
    weight of 100 has the higher count error in 20 cases, all with decoys.
  - They also show that an unexpressed isoform can move the reads of expressed
    ones. In CCDC82 the count error is 59 to 80% with decoys and 4 to 18%
    without, on the same reads. The rule for reads that do not show an
    isoform's retained intron acts only when a candidate that splices the
    intron retains no intron of its own, and a read that never reaches the
    intron counts as not showing it. A decoy that starts inside an exon
    retains none, so every isoform that retains one of its introns loses the
    reads that do not show it, up to 31,000 bases from the intron. The entry
    above limits that rule to introns a read reaches, and with it every case
    keeps the new limit.

- Score `flow` against known answers
  ([`tests/integration_simulated_reads.rs`](tests/integration_simulated_reads.rs),
  [description](tests/independent/simulated_reads_v1/README.md)). Every check
  so far asked whether results were consistent: reads accounted for, the same
  isoforms on either strand, recorded numbers unchanged. None could tell a
  better clustering or counting rule from a worse one. Reads are now simulated
  from annotated transcripts, so the isoform of every read is known. Their ends
  scatter as the ends of 18,911 real EEF2 reads do, most are truncated at the
  5' side, under two models of truncation, and 3 splice boundaries in 1,000 are
  misplaced by 4 to 15 bases. Four made-up genes are scored on every checkout,
  and the annotations of EEF2, RPL4, QSOX1, ARPC4, CCDC82 and unc-52 where
  `tests/genes/` is present. Each gene runs with a complete reference and with
  every third isoform left out, 68 cases in all. The scores say how many reads
  are counted, how far the counts are from the true ones, how many true
  isoforms are found and how many reported isoforms are none of the true ones.
  They are compared with recorded scores, so a change shows as scores that got better or worse, and
  two limits hold whatever is recorded: at least 90% of the reads are counted,
  and with a complete reference at most 1% of the reads are counted for
  isoforms that are none of the true ones. `TRACKCLUSTER_SIMULATED_READS_BIN`
  scores another build on the same reads. This changes no result.
  - On the same reads, commit `c0a7bc1` counts 91.7% of the reads of the
    made-up genes and is off by 50.1% of the reads on average, with 2,292
    reads counted for isoforms that are none of the true ones; this tree
    counts 98.7% and is off by 6.5%, with 10 such reads. On the real
    annotations it is 81.1% and 45.0% against 98.6% and 5.7%. The count error
    is lower in all 68 cases.
  - The scores also show what is still wrong. A short isoform that is the 3'
    part of a longer one is under-counted when truncated reads start anywhere
    along the transcript (count error 36.4% on the made-up gene `nested`,
    against 8.6% when reads break at a constant rate), and when such an
    isoform is missing from the reference it is never built from its reads.
  - Measured on real reads which of the two truncation models holds
    ([`measure_truncation.py`](tests/independent/simulated_reads_v1/measure_truncation.py),
    [results](tests/independent/simulated_reads_v1/README.md#which-model-real-reads-follow)).
    On direct RNA reads of eight human libraries, 75.5% of RPL4 reads (1,431
    bases), 61.3% of QSOX1 reads (2,538) and 48.1% of EEF2 reads (3,154) are
    read to the start. One break rate for the three genes, 0.257 per 1,000
    bases, predicts 74.8%, 56.3% and 48.0%; one share for every transcript
    would be 64.0%. On unc-52 the rate is 0.19 and flat out to 6,000 bases. So
    a read of a long transcript is as likely to stop within a given distance
    of the 3' end as a read of a short one, which sharing reads by abundance
    assumes. The measurement also shows that complete reads begin 17 to 38
    bases inside the annotated 5' end of RPL4, further than the 15 bases at
    which unique counting takes a read for complete, and that a read that
    begins at the 5' end of EEF2 is about 100 times as likely a complete copy
    as a broken one, where unique counting used 30. The weight was raised to
    50 (the entry above); the 15 bases were not changed.
  - Broken on purpose in seven ways, the code was reported by the check in
    five: complete reads weighing like any other, reads shared evenly, no
    splice-site correction, 3' ends told apart at 10 bases, and reads without
    introns kept from running past a 3' end. It did not notice reads merged in
    genomic order or a longer read outranking the reads of an end site. Those
    matter for irregular read ends, which the real-gene checks cover.

- Let a read without introns run as far past an isoform's 3' end as the
  spliced reads of that end do, in junction-mode clustering and in unique
  counting. Clustering let it run `--3prime-cluster-offset` bases (10) and
  unique counting `--unique-assignment-junction-offset` (15), while the spliced
  reads of an isoform end up to `--same-junction-3prime-offset` (50) from where
  it ends. A read without introns that ended among them was another end: of
  the 20 isoforms without introns in the ten real genes, three were made by a
  read that lies in the last exon of a spliced isoform and runs 13, 39 and 48
  bases past its 3' end (`CniI.g359`, EEF2 and unc-52). Both steps now use
  `--same-junction-3prime-offset`
  ([rule](docs/behavior/cluster.md#junction-mode-reads-without-introns)).
  `flow` hands unique counting the distance each gene is clustered with, and a
  recount takes it from the per-gene record, as it takes the SL score cutoff,
  so no option has to be repeated; standalone `count` and `count-multi` take
  it as an option. The provenance file records it as
  `same_junction_three_prime_offset`, and its row
  `read_end_past_transcript_end` is replaced by
  `read_without_introns_past_three_prime_end`. Fixed-catalog counting is not
  affected. This changes results:
  - The three isoforms are gone and their reads are counted with the spliced
    isoform: `CniI.g359` has 11 isoforms, from 12, and 94 reads on its
    annotated isoform, from 91; unc-52 has 63, from 64; EEF2 141, from 142.
  - A read without introns that ends 16 to 50 bases past an isoform's 3' end
    now fits that isoform as well as the ones it lies inside, and is placed by
    its 3' end like a spliced read. The counts of 70 of EEF2's 18,530 reads
    move between isoforms (34 at the default read cap), 8 of RPL4's 24,612 and
    12 of unc-52's 279; EEF2's annotated isoform goes from 15,365 to 15,357.
  - A read that runs further than the distance is still an end of its own: a
    QSOX1 read that runs 68 bases past its isoform stays an isoform of one
    read.

- Compare reads without introns with isoforms as the isoforms end, in
  junction-mode clustering. A read without introns is a fragment of an isoform
  by where it lies. It was merged in the same pass as the spliced reads, before
  any isoform had its ends, and so was compared with the one read each isoform
  was kept as, which can end tens of bases from where the isoform ends. A read
  that ran past the isoform but not past that read was clustered with an
  isoform it does not fit: 13,215 of the 258,677 memberships of reads without
  introns in spliced isoforms of EEF2, 681 of 10,682 in QSOX1, 1,830 of 35,824
  in RPL4, 43 of 96 in `CniI.g359`. Unique counting works from the catalog and
  counted such a read with another isoform or listed it as unassigned, so the
  clustering memberships (`_read_to_isoform.tsv`, used by fractional counting
  and by the coverage field of `_isoform.bed`) disagreed with the counts. A
  read that ended where the isoform ends, but past the read it was kept as, was
  kept as an isoform of its own. Spliced reads are now merged first and their
  isoforms given their ends; reads without introns are merged after that
  ([rule](docs/behavior/cluster.md#junction-mode-reads-without-introns)). In
  the ten real genes no read without introns is clustered with a spliced
  isoform it does not fit, and the real-gene check now tests that. Results are
  the same on either strand and at any batch size. This changes results:
  - A read without introns that fits no isoform as it ends is an isoform of
    its own, where it was a member of an isoform it does not fit. QSOX1 has
    one more isoform, for a read that runs 68 bases past the 3' end of its
    isoform and was listed as unassigned. `CniI.g359` has one more, for a read
    of 1,303 bases that runs through the last intron; it counts 5 reads, and
    44 reads of the gene are shared, from 26. Two EEF2 reads that run 36 and
    39 bases past their isoform, and were listed as unassigned, are counted
    with it under the entry above.
  - The memberships lose the entries above.

- Compare read ends by where the reads pile up, in junction-mode clustering.
  Each read was judged by the reads around its own end, and compared with the
  end of the read that was kept, which is the one that reaches furthest. A
  window measured from the far edge of a pile does not cover the pile. With
  `--sw-score 11`, the main isoform of the C. nigoni gene `CniII.g3599` was
  two isoforms of 179 and 96 reads, ending 30 bases before and 27 bases after
  the coordinate around which 143 of its 180 reads end, and that of
  `CniII.g3637` was two of 1,161 and 239 reads whose starts lie 26 bases
  apart, with 1,285 of the gene's 1,769 reads fitting more than one isoform.
  ARPC4 had an isoform of 54 reads for the edge of the pile of its annotated
  isoform, and RPL4 one of 147 reads 51 bases before its main isoform. The
  reads of one splice chain are now grouped into
  end sites, strongest first. At least `--3prime-min-support` reads ending
  within `--3prime-cluster-offset` of one coordinate are a site; its centre is
  the coordinate most of them share; and every end within
  `--same-junction-3prime-offset` of the centre is an end at that site. A pile
  where the reads only thin out from a site already found is not a second
  site. A site is merged whole into an annotated isoform that ends within the
  offset of its centre, or kept as one isoform that ends on its centre. SL 5'
  sites are found the same way among the reads with SL evidence, and a read
  without it that starts at such a site can hold its reads
  ([rule](docs/behavior/cluster.md#junction-mode-end-sites)). `CniII.g3599`
  has one isoform of 266 reads there and `CniII.g3637` one of 1,430, with 91
  and 219 shared reads; ARPC4's `NM_005718.5` holds 1,820 reads, from 1,768;
  RPL4's main isoform holds 22,777, from 22,643, and its shared reads fall
  from 9,555 to 6,437 (1,793 to 772 of the reads sampled at the default cap).
  Results are still the same on either strand and at any batch size. This
  changes results:
  - An isoform kept for a site ends where most reads of the site end, not
    where the read that was kept does: RPL4's main isoform 8 bases earlier,
    an isoform of unc-52 with 50 reads 20 bases earlier.
  - A read at the edge of a pile is a read of the pile. In `clusterj` it is a
    member of the pile's isoform, where an end without support of its own went
    to any isoform with its junctions; one test of that kind was restated
    ([`tests/integration_clusterj.rs`](tests/integration_clusterj.rs)).
  - Against an annotated isoform the pile decides, not the read. A read up to
    twice `--same-junction-3prime-offset` from the annotated end is merged
    into it when most reads of its pile end within the offset, and a read
    within the offset is kept out when most of them end further away.
  - A read that ends at no site is merged into the reads with its junctions
    that end at one, whatever their lengths. The read with the most exon bases
    used to be the container, so one longer read whose end no other read
    shares stood as an isoform of its own beside the isoform of a site: five
    such isoforms with 61 reads in the ten genes. An isoform of `CniI.g359`
    that counted 11 reads and ended 556 bases after the site of 45 is counted
    with it. With the edge isoforms above, this takes seven isoforms from
    EEF2, four from RPL4 and two from QSOX1. Where no read with those
    junctions ends at a site, the read with the most exon bases is still the
    container.
  - A read without introns that only such a longer read held stands as an
    isoform of its own. In ARPC4 two such reads fitted no isoform in unique
    counting; one of them, 2,086 bases, is now an isoform that counts three
    reads.
  - With `--sw-score 11`, ten reads of `CniII.g3599` that end near the
    annotated 3' end are counted with the annotated isoform, which had none:
    the SL isoform now ends 59 bases after it, where most of its reads end.

- Merge reads in an order that does not depend on where the gene lies, in
  junction-mode clustering. Reads were examined in the order of their genomic
  start and end. A read could take in reads whose supported 3' end lies beyond
  the reach of an annotated isoform before it was examined itself, and was then
  kept from that isoform by the ends it carried; which read came first depended
  on the strand and on the batch. The same reads gave different catalogs on the
  two strands. EEF2, on the minus strand, had 15,369 of 18,530 counted reads on
  its annotated isoform; mirrored onto the plus strand the annotated isoform
  had none, beside a copy made from reads that held 15,414. ARPC4, on the plus
  strand, had 164 of 2,160 reads on `NM_005718.5` and 1,658 on a copy that
  ended 10 bases short of it, because six reads end 51 to 60 bases before the
  annotated 3' end, just beyond `--same-junction-3prime-offset`. With
  `--sw-score 11`, 1,689 of the 1,769 counted reads of the C. nigoni gene
  `CniII.g3637` went to another isoform on the other strand. And the
  memberships of EEF2 had 282,710 rows with the default `--batch-size` and
  492,821 with `--batch-size 0`. Tracks are now examined from the best
  container down: more splice junctions first, then more exon bases, then the
  further 3' end, and reads without introns last. A read is merged into
  annotated isoforms and into reads that are kept, never into a read that was
  itself merged away, and it is judged by its own ends
  ([rule](docs/behavior/cluster.md#junction-mode-merge-order)). Batches are cut
  in the same order. On the ten real genes checked, with and without SL
  evidence, the isoforms and the reads clustered with each are now the same on
  either strand, and the catalog, membership, assignment, count and description
  files are the same, byte for byte, with and without batching. `NM_005718.5`
  held 1,768 reads with the order alone. The small isoforms that this left for
  the edge of a pile, and the main isoforms that `--sw-score 11` divided
  differently, are settled by the end sites above. This changes results:
  - Reads are no longer chained through reads that were merged away. Reads
    whose imprecise splice sites lie a few bases apart, wider in all than
    `--junction-correction-offset`, make more than one isoform when junction
    correction is switched off (`--junction-correction-min-support 1`); with
    the default they are set aside as rare, as before.
  - Isoform ends that are kept as clustering found them can move by a few
    bases, because another read is the one that is kept.
  The real-gene check now runs every gene on both strands and with two batch
  sizes ([`tests/integration_real_genes.rs`](tests/integration_real_genes.rs)).

- Keep reads that start where the longer isoform has no exon as an isoform of
  their own, in junction-mode clustering. A read was merged into a longer
  isoform whenever its splice chain was the 3' part of that isoform's,
  wherever it started. A read whose first exon begins inside an intron of the
  longer isoform, or runs through that intron into the exon before it, is not
  a truncated copy, and unique counting found that it fits no isoform: such
  reads were listed as `starts_in_intron` or `retains_intron` and not counted
  (0.3.2 dropped them without a record). They are now kept apart from the
  longer isoform when at least `--junction-correction-min-support` reads (5)
  with the same splice chain start within `--sl-5prime-cluster-offset` (15) of
  one another, more than `--junction-correction-offset` (10) before the exon
  of their first splice junction. The pile is judged by the median of its
  starts, so a read at the edge of a pile that lies inside the exon does not
  split the pile off; the new isoform's 5' end is voted by the reads of the
  pile; and a read truncated inside the exon is a member of both isoforms, so
  unique counting shares it by abundance. Fewer reads are merged and reported
  as before: one read that starts in an intron is more likely an unspliced or
  broken molecule. No SL evidence is used. In the C. nigoni gene
  `CniII.g4212`, 44 of 234 reads start about 86 bases before the sixth
  annotated exon and no read joins that exon to the one before it; they now
  make an isoform with 64 reads, counted reads go from 177 to 223 and
  unassigned reads from 48 to 2. The other nine real genes checked keep their
  catalogs, counts and assignments. On EEF2 and RPL4 the clustering
  memberships (`_read_to_isoform.tsv`, used by fractional counting, and the
  coverage field of `_isoform.bed`) lose 2,004 and 1,535 entries that placed a
  read in an isoform in whose intron it starts.

- Add a standing check on real genes kept outside version control
  (`tests/integration_real_genes.rs`). When the gene folders under
  `tests/genes/` are present (`unc52`, four C. nigoni genes, `gene-ARPC4`,
  `gene-CCDC82`), the test suite runs `flow` on each, and with `--sw-score 11`
  on the ones whose reads carry SL scores. It checks that every input read is
  assigned, unused, unmatched, rejected or listed as unassigned; that each
  count is the number of assigned reads; that no read is counted with an
  isoform whose splice sites differ from its own while another isoform has
  them exactly; and that every isoform has a description and a class4 row.
  One line of numbers per gene is compared with
  `tests/golden/real_genes/summary.tsv` and recorded again with
  `TRACKCLUSTER_UPDATE_REAL_GENES=1`. A made-up gene keeps the checks under
  test where the data is absent, and `TRACKCLUSTER_REAL_GENES_ROOT` runs them
  on a further directory of gene folders. On these genes the code before the
  changes in this section left 561 of 5,535 reads neither counted nor listed,
  and counted 20%, 28% and 17% of the reads of three genes against their own
  splice sites; with the changes it does neither.

- Cover discovered genes and nearby alternative splice sites in the
  description files, and report what `_class12.txt` leaves out. Three kinds of
  catalog isoform fell outside the comparison with the annotation. (1) An
  isoform of a gene found by `--find-novel-genes` has no reference, and had no
  row in `_desc.txt`, `_class4.txt` or `_class12.txt`. It now has one in each:
  `reference_id` `none` with `No reference.` features, class4 `no_reference`,
  and the new class12 value `novel_gene`. These values are written only when
  discovery is used; standalone `desc` writes them for an isoform whose gene
  is missing from the reference BED. (2) Junction clustering keeps a splice
  site with enough reads apart even a few bases from an annotated one, but
  the description compares boundaries within 10 bases, so such an isoform was
  described as spliced like the reference: no missing or extra feature,
  `all_matched`, and no class12 row. In junction-mode `flow` and `flow-gene`
  an isoform whose splice chain equals its reference's within the offset but
  not exactly is now Figure 2L `new_junction`, with the replaced boundary in
  `_desc.txt`; and a reference with exactly the isoform's splice chain is
  preferred to one that is only near it, so two annotated transcripts
  differing by a few bases at one site are each described as themselves. In
  a simulation with acceptors 3 to 6 bases apart, the five or six such
  isoforms (about 6,000 of 46,000 reads) had no class12 row and are now
  `new_junction`. Isoforms that differ from their reference in other ways too
  are compared as before, and overlap mode and standalone `desc` are
  unchanged. (3) An isoform with a reference's splice chain whose summed exon
  length differs by under 5% has no class12 row. That is the Figure 2I rule
  and stays. The contract said clustering merges such isoforms, which is no
  longer so: one whose 3' end has its own read support is kept, and at the
  default `--max-reads-per-gene` the second-largest EEF2 isoform (356 reads,
  3' end 51 bases short) is one. `flow` now logs how many isoforms and reads
  have no class12 row, by reason. On EEF2, QSOX1 and RPL4 every output file,
  description files included, is unchanged. `DescOpts` gains
  `junctions_settled` and `DescOpts::for_settled_junctions()`, and
  `DescResult` gains `unclassified` and `unclassified_reason`. The schema
  stays `trackcluster-description-v2`: the columns are the same.

- Compare a read's splice sites before its end overhang when unique
  assignment chooses among the isoforms a read is compatible with. A read end
  a base or two inside an intron is usually where the aligner left the read's
  last bases. Such an end used to rule the isoform out, and once it was
  tolerated (below) an isoform without that intron was still preferred before
  any splice site was compared. A truncated read carrying every splice site
  of its isoform was therefore counted with whatever isoform had no intron at
  the read's end and splice sites within `--unique-assignment-junction-offset`
  of the read's. On RPL4, 432 reads (1.8% of the gene) with the main
  isoform's exact splice sites, nearly all ending one base inside its first
  intron, were counted with a fragment isoform whose two nearest sites are 12
  and 14 bases away and which one read supports. The order is now splice
  sites (fewest unmatched junctions, then nearest sites), then the shortest
  overhang, then the 3' end and the 5' end; an intron that only a read end
  reaches no longer counts as splice evidence against the isoform. On RPL4
  that fragment isoform goes from 587 reads to 1 and the isoforms with the
  main splice chain from 22,633 to 23,193; its abundance no longer draws
  shared reads either. Six EEF2 reads move the same way and QSOX1 is
  unchanged. No read moves to an isoform whose splice sites are farther from
  its own. Catalogs, description files and the unassigned report do not
  change, and at the default `--max-reads-per-gene` the three genes are
  unchanged, because the fragment isoform does not form at that depth. In the
  provenance file, `fit_ranking` gains `intron_overhang` and
  `read_end_intron_overhang` is now `tolerated_within_junction_offset`.

- Correct a low-support splice site to the nearest supported site of its own
  kind, in junction-mode clustering. Sites where introns start and sites where
  they end were counted together, and a site below
  `--junction-correction-min-support` was moved to the supported site on its
  right-hand side first, whatever the distance. A junction 3 bases from one
  annotated site and 9 from another went to the farther one when that lay to
  the right, and the same locus on the other strand got the opposite answer.
  The start of a 9-base exon seen 6 bases late was moved onto the exon's end,
  which left no exon, so the read was dropped and not counted, again on one
  strand only. A boundary could also be supported by, and moved onto, a place
  where other reads have the other end of an intron. Intron starts and intron
  ends are now counted apart; a site goes to the nearest supported site of its
  kind within `--junction-correction-offset`, then the better supported, then
  the one leaving the shorter intron; and a read whose corrected boundaries
  would meet or cross is set aside instead of having them re-ordered. Both
  strands now give the same result. On EEF2, QSOX1 and RPL4 the catalogs go
  from 163, 44 and 99 isoforms to 146, 44 and 95: 24 of about 43,700 reads in
  EEF2 and RPL4 have a splice site inside an exon that was supported only
  because the two kinds were counted together. They were counted with
  isoforms of one to four reads, and are now in `*_unused.bed` and not
  counted. Counting already preferred the isoform with the nearest splice
  sites, so counts change little: the annotated EEF2 isoform keeps its 15,369
  reads. Cluster memberships, novel isoforms and their IDs change.

- Keep a supported splice site that lies within the correction offset of
  another one, in junction-mode clustering. Tracks whose junctions were all
  within `--junction-correction-offset` were merged whatever their support,
  so eight reads with an acceptor 6 bases from an annotated one, used by
  three reads, were all merged into the annotated isoform, while their
  5'-truncated copies, which must match exactly, made isoforms of their own.
  Support is now also counted per exact intron. An intron below
  `--junction-correction-min-support`, or with less than 10% of the support
  of a better-supported intron within the offset at both ends, is corrected
  to that intron; annotated introns are not, and no intron moves further than
  the offset. An intron with at least the minimum support, and at least two
  reads, is then compared exactly when tracks are merged, so it makes its own
  isoform; introns below it are still merged within the offset. In a
  simulation with alternative acceptors 3 to 6 bases apart, reads given their
  true isoform rose from 83% to 94% and reads in isoforms that do not exist
  fell from 6% to none; an alternative used by less than a tenth of the
  molecules at its site is still merged. Correcting rare copies also removes
  the isoforms that misplaced junctions made in deep genes: with the merge of
  same-junction isoforms described below, the catalogs of EEF2, QSOX1 and RPL4
  go from 174, 50 and 114 isoforms to 163, 44 and 99, and the annotated EEF2
  isoform regains about 700 reads. A read whose junction is further than
  `--unique-assignment-junction-offset` from every remaining intron is no
  longer counted with such an isoform and is listed as `junction_mismatch` (4
  of about 45,900 reads in these genes). Isoform junctions, IDs and counts
  change.

- Compare 3' ends within 30 bases in unique counting, set by the new
  `--unique-assignment-3prime-offset` on `flow`, `flow-gene`, `count` and
  `count-multi`. Among the isoforms a clustered read fits equally well by its
  splice sites, those with the nearest 3' end are kept, and 3' ends within
  `--unique-assignment-junction-offset` (15) of the nearest counted as the
  same. Read ends scatter around a poly(A) site, and with voted ends (below)
  an isoform with few full-length reads has its 3' end where those few end.
  Compared within 15 bases, such an isoform took the reads in its last exon
  that ended near it: on QSOX1 an alternative-start isoform with three
  full-length reads, its 3' end 28 bases short of the main site, received 44
  reads, and receives 3 within 30 (4 in 0.3.2). 30 bases stays below
  the 50 by which clustering requires two 3' ends of one splice chain to
  differ (`--same-junction-3prime-offset`), so isoforms kept apart for their 3'
  ends are still told apart; at 50, such pairs tied and their reads were
  divided arbitrarily (an EEF2 poly(A) variant 51 bases from the annotated end
  received 966 reads instead of 62). 5' ends, and how far a read without
  introns may run past a 3' end, are still compared within the junction
  offset. More reads fit several isoforms equally well and are shared: with
  voted ends, 9,499, 937 and 9,104 of the reads of EEF2, QSOX1 and RPL4, against
  9,127, 882 and 6,522 within 15 bases. The provenance file records the offset as
  `unique_assignment_three_prime_offset`, and its `end_tolerance` row becomes
  `three_prime_end_tolerance` and `five_prime_end_tolerance`; per-gene
  `run.json` options and the run report record it too.
  `UniqueAssignmentOptions` gains `three_prime_offset`. Counting against a
  given catalog (`--assign-against-catalog`) is unchanged.

- Vote the ends of read-derived isoforms, as trackclusterTU sets the ends of a
  transcript unit, in junction-mode clustering. An isoform kept the ends of
  its longest read, so one read that ran on set them: on RPL4 the main isoform
  started 248 bases upstream of where 3,126 of its full-length reads start.
  After the last merge each end is now the coordinate most of the isoform's
  full-length reads share (ties go to the one nearest the median, then the
  outer one). A read votes when it has the isoform's whole intron chain with
  its ends in the first and last exons, or, for an isoform without introns,
  when its span overlaps the longest read's by at least 95%; truncated reads
  and fragments remain members but do not vote. An end kept apart by 3' (or SL
  5') support is kept as clustering found it, so alternative poly(A) isoforms
  keep their own ends and stay as far apart as clustering requires. Reference
  isoforms keep their annotated ends. Isoforms with the same splice junctions
  that neither end tells apart after the vote (3' ends within
  `--same-junction-3prime-offset`) become one, which takes the reads of both;
  merging left such pairs when the longest read of a chain ended a little off
  the supported site. Otherwise the reads of an isoform in
  `read_to_isoform.tsv` are unchanged. Without their annotation, the isoforms
  of EEF2, QSOX1
  and RPL4 with annotated splice chains now start 13 to 22 bases inside the
  annotated start instead of 31 to 226 bases outside it. Novel isoform IDs,
  coordinates and descriptions change, and since unique counting compares
  read ends with isoform ends, some reads change isoform. Overlap mode
  (`--cluster-mode cluster`) is unchanged.

- Merge reads without introns by the rule trackclusterTU uses for bacterial
  transcript units, in junction-mode clustering. A read without introns is
  now a fragment of a longer track when it stops anywhere inside it and runs
  past its 3' end by no more than `--3prime-cluster-offset` (and before its 5'
  end by no more than `--sl-partial-5prime-offset`); in a spliced isoform it
  must lie in the 3' terminal exon, where its 5' end may reach
  `--junction-correction-offset` into the last intron. The longer track is
  kept, and a read joins an isoform only as that isoform's own fragment, never
  through a read that is itself merged away. The rule is stated in transcript
  orientation, so the result no longer depends on strand or input order.
  Before, containment was strict at both ends and reads with nearby 5' ends
  merged in input order: a truncated read with exactly the same 3' end as a
  longer read stayed a separate isoform, and 51 reads sharing a 3' end
  collapsed onto the shortest on the plus strand and the longest on the minus
  strand. Catalogs lose the single-exon isoforms that were fragments ending a
  few bases past an annotated end or sharing a 3' end with a longer unspliced
  read; their reads are counted with the isoforms they are fragments of.

- Change how unique assignment chooses among the isoforms a clustered read is
  compatible with. The rule ranked isoforms by the summed distance between
  read ends and isoform ends. Most reads are truncated at the 5' end, so that
  sent each read to the shortest compatible isoform, and a difference of a
  few bases often decided: on EEF2 (18,552 reads) the annotated transcript
  received 9 reads while read-derived variants of it received the rest. A
  read is now compared with an isoform by its splice sites (fewest unmatched
  junctions, then nearest sites), its 3' end, and whether it runs past the
  isoform's 5' end; ends within `--unique-assignment-junction-offset` count as
  equal, and a read shorter than an isoform at the 5' end is not held against
  it. Reads that still fit several isoforms equally well are shared among
  them in proportion to isoform abundance, estimated by
  expectation-maximisation from the reads that do tell isoforms apart. A read
  reaching an isoform's 5' end counts 30 times as much for that isoform (50
  since the entry on that weight above), so a
  pile-up of read starts supports an isoform that starts there; with
  `--sw-score` set, a read with SL evidence stays with an isoform starting at
  its 5' end. Isoforms that fit exactly the same reads are not divided
  between. Every read still gets one isoform; which of several
  interchangeable reads goes to which isoform is fixed by a hash of the read
  ID. Most isoform-level counts change. Also in this change: a read without
  junctions may end up to the junction offset past a transcript's 3' end or
  inside its last intron, which was reported as `not_in_terminal_exon`; and a
  read that does not show a retained intron is moved off the retaining
  isoform only when a fitting isoform splices that intron, so reads in the
  far part of a long 3' UTR stay with the long-UTR isoform. The log reports
  how many reads were shared, the new `<prefix>_shared_reads.tsv` lists them
  with the isoform each was given, and the provenance file records the
  policy. Shared reads belong in counts; for per-read comparisons between
  isoforms (poly(A) length, modification) they can be removed from the mapping
  passed to `polya-aggregate` or `mod-aggregate`.
  Counting against a given catalog (`--assign-against-catalog`) is unchanged.
  `UniqueAssignmentOptions` gains `sw_score`, `UniqueSelection` gains
  `shared_reads` and `applied_options`, and
  `write_clustered_assignment_provenance_to_writer` takes the applied options.

- Stop dropping short reads that lie in the exons of a long gene. A gene was a
  candidate for a read only when their genomic spans overlapped by
  `--prepare-fraction-ref` (5%) of the transcript span, a rule inherited from
  the original TrackCluster. Introns count toward that span, so a 3' fragment
  in the last exon of a 40 kb gene needed a 2 kb span; shorter ones were left
  in `_novel.bed`, were not counted, and `--find-novel-genes` could report
  them as a gene inside the annotated exon. A gene is now also a candidate
  when at least half of the read's exonic bases lie in the exons of one of
  its transcripts. The same test keeps a region inside an exon of a supported
  discovered isoform from becoming a novel gene. Reads with less than half of
  their bases in a gene's exons are matched as before, by the span fractions
  alone, as are the reads selected for a novel region. `flow`, `flow-gene`,
  `preparedir` and `addgene` share the rule; fusion detection in `desc` keeps
  the span fractions. Counts of long genes rise, since their short reads are
  now included. Within a gene these reads are placed by the unchanged
  unique-assignment rule, which gives a read that fits several isoforms to the
  one with the nearest ends, so short isoforms gain most of them.
  `flow-gene` selections record the new `selection_policy`
  `global_longest_first_span_or_exon_overlap_v2`; snapshots selected under the
  old policy must be redone from complete reads. In the library, `AddGeneOpts`
  gains the field `exon_fraction_read`; `AddGeneOpts::span_only` gives the old
  behaviour.

- Stop losing clustered reads silently at unique assignment. Junction
  clustering merges a read into any isoform whose splice chain it shares from
  the 3' end, but unique counting rejected the read if its 5' exon touched that
  isoform's intron by a single base, and dropped it without a record. A read
  end reaching at most `--unique-assignment-junction-offset` bases into an
  intron now counts as ending at the exon boundary; among isoforms whose
  splice sites fit the read equally well, one it fits without overhang is
  preferred. The retained-intron filter no longer removes a read's only
  compatible isoform. Every clustered read that still fits no isoform is listed
  in the new `<prefix>_unassigned_reads.tsv` with a reason, and the log gives
  the totals; standalone `count` and `count-multi` print the same summary.
  A few reads that start deep inside an intron are reported as
  `starts_in_intron`; enough of them make an isoform (above).

- Prepare each molecule into exactly one gene. A read whose span overlaps
  several same-strand genes (nested or overlapping genes) was copied into every
  gene folder, then clustered and counted separately in each. That divided the
  true isoform's count and could report the read's structure as a novel isoform
  of the neighbouring gene. Such a read now goes to the gene sharing the most
  splice sites with it; genes whose exons cover clearly less of the read are
  dropped, then the nearest annotated 3' end, 5' end, exonic overlap and gene
  ID decide. As a result the `.unique.tsv` mapping has one row per molecule, so
  poly(A) and modification aggregation no longer abort on shared reads;
  `--max-reads-per-gene` no longer aborts after clustering for overlapping
  genes; `_unused.bed` no longer lists reads counted in another gene; and a
  gene whose only reads matched a neighbour better gets no folder. Reads that
  fit several genes equally are no longer divided between them: identical
  annotations under two gene IDs used to split each read 0.5/0.5 and now give
  it whole to the smaller gene ID, and truncated reads confined to exons shared
  by two genes all go to the gene with the nearer annotated start. Preparation
  logs `multi_gene_reads` and `gene_id_ties`. `addgene` output is unchanged.

- Add opt-in `flow --find-novel-genes`, following original TrackCluster's
  strand-aware region merging, five-molecule support cutoff and supported
  isoform exclusion. Cluster region-marked loci without treating the markers
  as transcript evidence. Include novel genes in catalogs, sample counts,
  optional assays and verified recounts; publish candidate and unused-read
  audits. Support all-novel inputs and both clustering algorithms.

- Fix Dorado provenance recovery for real basecaller/aligner chains and models
  recorded in used read groups. Bind version/model/emission evidence to actual
  primary read sources, preserve conflicts, and record auditable source details.
  Recognize the audited Dorado 1.3.0 RNA004 sup v5.2.0 m6A_DRACH v1 encoder's
  unfiltered motif policy without inventing a numeric threshold or converting
  missing probabilities to unmodified calls. Existing assay JSON remains readable.

- Add `flow-gene`: select one reference gene from complete reads, then reuse
  flow discovery, assignment, counting, annotation, poly(A) and modification
  stages. Normalize missing gene labels, preserve global deduplication, publish
  hashed per-sample snapshots and validate snapshot/count-only reuse.
- Bound single-gene modification retention by selected-read spans and final
  assignments; preserve site QC denominators and distinguish zero-assignment
  samples. Publish the scope and filtering audit with the modification generation.

## 0.3.2

_Prepared for release: 2026-10-04._

- Support Nanopolish `polya` TSVs with `polya-aggregate --nanopolish`,
  `flow --polya-nanopolish`, and the manifest's `nanopolish` column. Preserve
  fractional and zero PASS lengths, audit failed QC and missing reads, and
  reconcile duplicate alignment rows once per molecule. Append caller/source
  audit columns while preserving the original Dorado column positions.
- Add Dorado poly(A) tail-length summaries with `polya-aggregate` and optional
  `flow --polya-bam` / `--polya-manifest`. Join primary BAM `pt:i` estimates to
  globally unique final read assignments, deduplicate repeated primary records,
  and report per-sample isoform means, medians, quartiles, ranges and sample
  standard deviations. Audit failed/missing estimates and read joins separately;
  Dorado's `-1` and `0` sentinels never enter tail-length statistics.
- Add `count` / `count-multi --assign-against-catalog` for direct counting
  against supplied isoforms without discovery, downsampling or prior mappings.
  Assign each input molecule to one nearest same-locus isoform by splice
  differences and terminal distance, preserve zero-count catalog records, and
  emit selected mappings, unassigned reasons, totals and assignment provenance.
  A separate `--reference` is optional in this mode.
- Fix `bam2bigg` writing MAPQ into BED score: converted reads now use score `0`
  because the converter does not import SL evidence. `--score`/`--min-mapq`
  still filter by MAPQ. High MAPQ alone no longer protects alternative 5' ends
  when clustering these reads with `--sw-score 11`. Regenerate older
  MAPQ-scored converter output from BAM, or use `--sw-score -1` for those files.
- Fix batched `clusterj` terminal retention by freezing SL 5' and same-junction
  3' support over the complete corrected locus before splitting read batches.
  Later merges preserve the original endpoint evidence rather than recounting
  accumulated memberships.
- Extend overlap-mode SL representative merging to different-length reads
  whose biological 5' ends are within `--sl-partial-5prime-offset` (default
  15 bp), after structural similarity checks. Read containers must themselves
  meet the SL score cutoff and remain live; ordinary or already-dropped
  containers cannot erase SL evidence in a later round. Preserve existing
  equal-length representative selection and gene-local unique counting semantics.
- Coalesce exact same-structure `clusterj` reads before batching, after freezing
  support, with a deterministic SL-aware representative. Mixed SL/non-SL
  duplicates no longer change the retained isoform or mapping with input order;
  ordinary members cannot inflate SL support.
- Prevent supported same-junction 3' endpoints from being replaced by weakly
  supported read containers. Preserve original protected 5'/3' coordinate bounds
  through merges so successive small shifts cannot bypass terminal tolerance.
- Defer `clusterj` membership expansion until representatives are retained,
  avoiding repeated large-set copies through intermediate containers while
  preserving immediate terminal checks and all compatible mapping destinations.
- Replace the moving-junction high-diversity and random-chain single-locus
  benchmarks with a fixed four-isoform exon-skipping catalog and a separate
  fixed-junction terminal-variation workload. Scale each from 2,000 to 20,000
  reads, with assertions for retained structures and complete read mapping.
- Exclude local analysis outputs and historical figure archives from the crate.
  Ship a synthetic Nanopolish input and smoke-test fixed-catalog counting and
  poly(A) aggregation in both the crate install and binary release workflows.
- Fix the public ONT validation script's model declaration to match the exact
  Dorado `@PG` model name, allowing the pinned controls to pass provenance checks.
- Invalidate old flow poly(A) tables before core outputs change, so failed
  reruns cannot leave tail summaries attached to replaced read assignments.

Upgrade notes: existing count CSV schemas are unchanged. Poly(A) tables append
caller-specific audit columns; consume columns by header name. Clustering fixes
can change retained terminal isoforms and read assignments, so rerun discovery
when comparing results with v0.3.1. The `bam2bigg` score migration is described
above. The minimum supported Rust version remains 1.90.

## 0.3.1

_Release date: 2026-08-30._

- Make `bam2bigg` resilient by default to decoded, record-local alignment
  defects. Invalid records are skipped with stable reason counts and bounded
  diagnostics; `--invalid-record-policy fail` restores strict behavior, while
  BAM header/framing/decompression errors and all-invalid inputs remain fatal.
- Add safe model-level recovery to `gff2bigg`. Identifiable invalid transcript
  models are quarantined as a unit and written to `<out>.rejected.tsv` by
  default; unowned malformed rows, stream errors, and all-invalid catalogs
  remain fatal, and `--invalid-record-policy fail` retains strict conversion.
- Lower the default `flow`/`clusterj_batch` per-gene reservoir cap from 50,000
  to 5,000 reads so extreme-expression loci such as mitochondrial `cox1`
  remain tractable; centralize the default, emit explicit per-gene sampling
  diagnostics, and remove modulo bias from deterministic reservoir draws.
- Speed up high-abundance `clusterj` merge: index single-exon containment,
  same-5′, and terminal-exon candidates; replace equal-length fuzzy
  same-junction DP with a first-junction window plus zip; and finish batched
  merge with one true `merge_one_batch` of the remaining tracks.
- Give standalone `clusterj` the same 5,000-read default cap, now applied per
  overlapping locus, plus `--downsample-seed`, `--heartbeat-seconds`, and
  `--heartbeat-top`. Dropped reads go to `unused.bed` without count scaling.
  `--max-reads-per-locus 0` warns that large loci can take a long time.
  `flow`/`clusterj_batch` still downsample per gene and leave the library
  locus cap disabled.
- Compute modification `read_join_rate` over unique-mapping `assigned_reads`
  rather than caller observation reads, so downsampled-out molecules stay in
  `unknown_read` and no longer trip `--min-read-join-rate`. Join QC gains an
  `assigned_reads` column. Observation and site-local rates remain raw
  assignment audits over validated caller rows; the site-local rate is no
  longer an eligibility gate because caller files can retain intentionally
  downsampled reads.
- Restrict Dorado provenance discovery to exact Dorado program identities and
  require version, model, and source threshold to come from one coherent
  model-matching `@PG` record before reporting `verified_from_pg`. Downstream
  commands such as `samtools sort dorado.bam` no longer create false Dorado
  version conflicts.
- Prevent standalone `mod-contrast` from replacing a flow-managed flat output
  without publishing a new generation. Preserve the original public
  `try_clusterj_with_options_and_summary` signature while exposing explicit
  runtime bounds through `try_clusterj_with_runtime_options_and_summary`.
- Keep `mod-site-summary` compatible with exact v0.3.0 27-column site tables,
  treating them as `exploratory`, while retaining strict validation for the
  current 31-column schema.
- Add explicit `exploratory` and `strict` modification eligibility profiles.
  Strict mode requires exact BAM coverage, FASTA validation, configurable
  covering/callable minima, and configurable candidate/covering and
  callable/covering representation rates. Site rows now expose
  `eligibility_profile`, `n_not_candidate`, `candidate_rate`, and
  `callable_rate` with dedicated fail-closed reasons.
- Fix explicit-only sites being incorrectly assigned `unknown_denominator`
  solely because sample metadata used `implicit_skip_policy=unknown`, and make
  the skip policy part of assay compatibility.
- Make flow-integrated modification outputs generation-transactional. Each
  successful run writes a hash-verified
  `<prefix>.mod.generations/<run_id>/manifest.json`, synchronizes compatibility
  files, and publishes `<prefix>.mod.current.json` last; failed reruns
  invalidate the pointer before core outputs change. Site summaries and
  contrasts reject stale flow-managed flat files.
- Keep descriptive fractions in the complete audit table while forcing
  `mod_fraction=NA` for every ineligible design row. Expand site summaries with
  dedicated columns for site-local join, unknown denominator, missing
  coverage/reference validation, low covering/representation rates, and
  unverified provenance.
- Audit Dorado `@PG` program name, version, command line, explicit modified-base
  model, and source threshold. Recovered values replace `unknown` declarations,
  conflicts fail before outputs are written, and metadata records
  `verified_from_pg`, `user_declared`, or `unavailable` provenance.
- Add strict-denominator, explicit-only-policy, stale-generation, Dorado
  provenance-conflict, and packaged-binary modification-flow regressions.

## 0.3.0

- Add the isoform-level RNA-modification V1 commands: `mod-import-dorado` for strict MM/ML/MN decoding from primary genome-aligned modBAM, `mod-import-m6anet` for RNA002 read-probability projection, `mod-aggregate` for unique read-to-isoform aggregation, `mod-site-summary` for deterministic site QC inventories, `mod-contrast` for explicit effect-only comparisons, and `mod-subsample` for synchronized technical coverage partitions. `flow --mod-manifest` can run aggregation, and optional contrasts, after final unique assignment.
- Standardize caller-import sidecars as `<prefix>.observations.tsv`, `<prefix>.assay.json`, and `<prefix>.import_qc.tsv`. Aggregation publishes `<prefix>.mod_join_qc.tsv`, `<prefix>.mod_site_join_qc.tsv`, `<prefix>.isoform_mod_sites.tsv`, and `<prefix>.isoform_mod_design.tsv`; site summaries and contrasts publish `<prefix>.mod_site_summary.tsv` and `<prefix>.isoform_mod_contrasts.tsv`. Subsampling emits ready-to-run sample/modification manifests, synchronized reads, assignments, observations, optional coverage BAMs, QC, checksums, and provenance in one output directory.
- Keep V1 modification fractions fail-closed: missing or unknown calls are not treated as unmodified, source and analysis thresholds remain distinct, incomplete candidate universes and low global/site join rates make rows ineligible, and optional exact BAM coverage plus strand-oriented FASTA checks audit denominators and canonical bases.
- Limit V1 to exact unique read-to-isoform assignments and compatible caller/model/chemistry assay strata. Contrasts are descriptive only (`p_value` and `q_value` are `NA`), technical pseudo-samples are not biological replicates, splice-junction motif contexts remain ineligible, the Dorado importer and normalized observation reader currently materialize data in memory, and related output sets are atomic per file rather than one multi-file transaction.

## 0.2.0

This is a breaking pre-1.0 release. Before upgrading an existing workflow,
review the [0.2.0 output migration](docs/FORMATS.md#020-output-migration),
especially the versioned novel-isoform/name2 identities and count/description
schemas.

- Add `bam2bigg` (`bam-to-bigg` alias) for streaming pure-Rust conversion of genome-aligned BAM records to TrackCluster bigGenePred-compatible BED12+8, with a default MAPQ cutoff of `30`, BAM-stem sample grouping, and opt-in secondary/supplementary retention.
- Add `gff2bigg` (`gff-to-bigg` alias) for deterministic conversion of GFF3 or GTF exon annotations to validated reference BED12+8 catalogs, with quote-aware syntax auto-detection, strict GFF3 parent identity checks, and configurable GFF3 gene-label attributes.
- Add `export` for GTF 2.2, GFF3, and SQANTI3 input-audit TSV generation from a BED transcript catalog.
- Expand `validate-bed` with an explicit `--lenient` legacy-repair subset and a schema-versioned `--report` summary while retaining strict validation by default.
- Define the converter output contract: BAM CIGAR `N` and annotation exons form BED blocks; converter outputs carry all eight TrackCluster metadata fields and intentionally do not project CDS, UTR, or annotation phase.
- Publish converter outputs atomically so malformed BAM/GFF/GTF input cannot replace a previous successful destination.
- Version ambiguous output contracts: count CSV is RFC 4180 with `gene,isoform_id,count`, description tables use `trackcluster-description-v2` headers, novel isoforms use lossless `tc_novel_v1:` structural IDs, and full `name2` payloads use percent-encoded `tc_name2_v1:` values.
- Enforce catalog and molecule identity at merge/count boundaries, including duplicate/reserved reference-ID rejection, globally unique structural novel IDs, idempotent duplicate mapping rows, and rejection of conflicting alignments for one molecule ID during unique assignment.
- Encode validated biological gene IDs into deterministic filesystem keys, publish versioned biological-ID/key maps and per-directory identity markers, keep `--gene-list`/`--downsample-gene` in the biological-ID namespace, and reject keys reserved by top-level preparation, flow, or batch artifacts before mutation.
- Add versioned per-gene completion manifests with request, input, tool, seed, and output-integrity fingerprints; reuse only exact verified results, publish the manifest last, and make count-only verification all-or-nothing.
- Add record-local invalid-read recovery with auditable rejected-read TSVs, plus recoverable gene-local batch failures that exclude stale artifacts under the default continue policy; strict read and gene-error modes remain available, and batch error reports are emitted only when errors occur.
- Make binary release archives self-contained with the changelog, core offline documentation, and synthetic runnable examples; release builds now depend on the reusable full CI workflow and smoke-test only unpacked archive contents.
- Keep mode-specific count artifacts exact across reruns: unique modes publish auditable mapping/provenance files, while successful fractional reruns remove stale unique-only outputs.
- Make count-only reuse fail closed on empty or conflicting prefix-scoped gene metadata, use a versioned cluster-batch gene map instead of directory discovery when prefix metadata is absent, rebuild scale factors from manifest-verified per-gene downsampling records, and refuse independently downsampled multi-gene molecules rather than publish biased abundance estimates.
- Preserve structurally distinct alignments that share a read ID across junction-batching boundaries, reject junction snaps that would create an empty exon, and make standalone multi-sample counting tag delimiter-bearing raw read IDs exactly as manifest flow does.
- Preserve leading/trailing whitespace in read-to-isoform TSV identities and use overflow-safe terminal-distance comparisons across the full BED coordinate domain.
- Reject input/output and pairwise output aliases before standalone commands publish files, stage prepared generations behind an authoritative gene-list commit marker, require explicit batch gene selection outside inline preparation, and reject symlink-substituted cache manifests, artifacts, or atomic temporary files.
- Treat `flow`, `preparedir`, and output-root recount directories as pipeline-owned trees: external inputs must stay outside them, and pre-existing symlink or hard-link aliases are rejected before any mutation; bucket scratch directories are uniquely reserved and cleaned on failure.
- Preserve the source commit from Cargo's packaged VCS metadata, keep clean Git builds identifiable, and hash the actual tree for Cargo-package or dirty-checkout builds so edited sources cannot share cached per-gene results.
- Remove the non-portable internal 488 walkthrough from public documentation and keep maintainer/design documents out of the crates.io source package.

## 0.1.18
- Change the junction-mode default `--sw-score` for `clusterj`, `flow`, and `clusterj_batch` from `11` to `-1`, so no-SL/no-valid-5'-score datasets use ordinary truncation merging by default instead of treating BED scores as SL/SW 5' evidence.
- Keep SL/SW-supported 5' protection available for scored datasets by passing an explicit non-negative cutoff such as `--sw-score 11`; platform presets still control junction, SL 5', and 3' offsets but no longer opt into score-based 5' protection implicitly.
- Fix terminal single-exon containment in junction-mode merging, including exact single-exon matches, terminal exon boundary cases, and minus-strand genomic containment checks.
- Add regression coverage showing that high-score terminal single-exon reads merge under the no-SL default, while explicit `--sw-score 11` can still retain supported terminal SL clusters.
- Update README, CLI, pipeline, and behavior docs for the new no-SL default and explicit `--sw-score 11` guidance.
- Refine the m6A/modification analysis plan with call-state/provenance fields, negative-call completeness handling, read-id audit requirements, site eligibility/QC outputs, and transcript-to-genomic projection constraints.

## 0.1.17
- Interpret `--sw-score -1` as "no SW-supported 5' signal" for junction and overlap clustering instead of disabling ordinary truncation merging; non-SL-supported reads still merge through the normal cluster rules, including batched runs.
- Speed up catalog-aware unique assignment by indexing isoforms by gene/chromosome/strand span bins and scanning retained-intron regions with sorted intron bounds.
- Keep unique assignment inside the inferred gene domain: reads with an available gene no longer fall back to same-locus isoforms from other genes when no overlapping in-gene catalog candidate exists.
- Prefer an original read-to-isoform mapping over a catalog-expanded isoform when unique assignment scores are exactly tied, avoiding lexical tie switches.
- Clarify manual `preparedir` -> `clusterj_batch` docs: use the prepared gene root as the batch output root when the result will be consumed by `trackcluster count --output-root`.
- Add regression coverage for negative `--sw-score` behavior, catalog tie handling, gene-domain fallback, and `-1` CLI parsing.

## 0.1.16
- Preserve supported same-junction 3' terminal clusters in junction-mode clustering, so high-support 3' early-stop isoforms are not collapsed into longer/reference isoforms solely because the splice chain matches.
- Expose 3' terminal protection controls in `clusterj`, `flow`, and `clusterj_batch`: `--same-junction-3prime-offset`, `--3prime-cluster-offset`, and `--3prime-min-support`.
- Change same-junction 3' terminal defaults to require at least `5` nearby supported reads and a biological 3' end more than `50` bp from the merge target; the nearby 3' support window defaults to the active junction correction offset.
- Apply the 3' terminal support rule strand-aware, including minus-strand genes where the biological 3' end is the lower genomic coordinate.
- Keep unique counting aligned with retained 3' early-stop isoforms: catalog-aware unique assignment chooses the closest compatible terminal structure instead of assigning those reads back to a longer/reference same-junction isoform.
- Add regression coverage for retained same-junction 3' clusters and minus-strand 3' early-stop unique counting.

## 0.1.15
- Change `flow` unique counting to select reads directly inside each per-gene output folder, using `{gene}_nano.bed`, `{gene}_simple_coverage[j].bed`, and `{gene}_read_to_isoform.tsv` instead of falling back to manifest or original read inputs.
- Add `flow --count-only` to reuse completed per-gene cluster outputs and rerun only merge, count, multi-sample count, and desc outputs.
- Emit `<prefix>_read_to_isoform.unique.tsv` in unique assignment mode so the exact mapping used for final counts is available for audit/reproduction.
- Skip genes with incomplete per-gene count inputs during unique assignment, rather than failing the whole final count step.
- Fix unique assignment so catalog expansion does not resurrect unused reads or reads excluded by per-gene downsampling.
- Add regression coverage for count-only reruns, unique audit mapping output, missing per-gene inputs, and downsample-scaled final counts.

## 0.1.14
- Derive `count-multi` aggregate counts from the emitted per-sample matrix and write them to `<prefix>.isoform_count.csv`.
- Synchronize `flow --manifest` `<prefix>_isoform_count.csv` from the same multi-sample aggregate count, so the total count table, sample matrix, long usage table, and group usage table share one assignment result.
- Keep `unique` assignment as the default for `count-multi` and `flow`, including catalog-expanded candidate selection for reads that should assign to a closer isoform than the original mapping candidate.
- Document the new aggregate count output and its invariant: each `*.isoform_count.csv` value is exactly the sum of the corresponding row in `*.isoform_counts.matrix.tsv`.
- Add regression coverage that checks `count-multi` aggregate counts and `flow --manifest` main count outputs against the per-sample matrix.

## 0.1.12
- Make `unique` the default assignment mode for `count`, `count-multi`, and `flow`; pass `--assignment-mode fractional` to keep legacy split-count behavior.
- Expand unique counting against the isoform catalog before choosing the closest compatible isoform, so reads are not trapped by an incomplete `read_to_isoform.tsv` candidate set.
- Use structure-aware unique assignment across mapping-backed and embedded-subread counting paths, including multi-sample manifest reads and pooled `flow` outputs.
- Add fuzzy same-junction merging in `clusterj` using the active junction correction offset, with a same-length junction-chain index to keep candidate scans bounded.
- Raise the default weighted junction correction minimum support to `5`; the `rna002` preset now uses junction correction offset `15` with SL 5' offsets `20/25/20`.
- Update CLI and behavior documentation for catalog-aware unique counting, weighted junction support, RNA002 defaults, and the distinction between junction correction and SL/5' terminal offsets.
- Add regression coverage for fuzzy same-junction merging, catalog-expanded unique assignment, default unique counting, and explicit fractional compatibility.

## 0.1.11
- Add configurable junction correction controls for `clusterj`, `flow`, and `clusterj_batch`: `--junction-correction-offset` and `--junction-correction-min-support`.
- Add `--platform-preset generic|rna002|rna004`; `generic` preserves current defaults, `rna002` widens junction correction and SL 5' offsets for RNA002/DEI-style workflows, and `rna004` keeps conservative/default RNA004 cutoffs.
- Let explicit junction correction and SL 5' options override preset values across single-file, flow, and batched clustering.
- Record the active platform preset and junction correction settings in batch summary files for reproducibility.
- Document the distinction between internal junction correction offsets and SL/5' terminal merge/protection offsets.
- Add regression coverage for junction correction offset/min-support behavior, preset expansion, preset override precedence, and summary output.

## 0.1.10
- Speed up SW-aware `clusterj` merging by grouping SL 5' support by junction chain and avoiding redundant merge-target scans.
- Add exact-duplicate representative pruning for non-reference reads with identical corrected transcript structure.
- Add `unc52` regression fixtures for SW-aware junction clustering.

## 0.1.9
- Add SL-aware junction merge controls for `clusterj`, `flow`, and `clusterj_batch`: `--sl-partial-5prime-offset`, `--sl-same-junction-5prime-offset`, `--sl-5prime-cluster-offset`, and `--sl-5prime-min-support`.
- Keep supported alternative SL 5' clusters as candidate isoforms while still merging singleton likely-degradation reads.
- Honor `--sw-score -1` during batched junction merging so truncation collapsing is fully disabled when requested.
- Record SL merge settings in batch summary files and add regression coverage for the new merge boundaries.
- Add an ignored large overlap speed probe for manual 100k+ read performance checks.

## 0.1.8
- Fix overlap `cluster` reference handling so plain BED12 references are protected by input source instead of requiring `ttype=isoform_anno`.
- Report overlap-mode reads with no matching reference chromosome, strand, or locus in `unused.bed` instead of silently dropping them.
- Speed up large overlap loci with sparse exon-overlap candidate generation while preserving exact all-pairs behavior for small or high-cutoff cases.
- Fix `flow --cluster-mode cluster` reruns so per-gene outputs are regenerated unless isoform BED, unused BED, and read-to-isoform TSV are all present.
- Add overlap-mode goldens, unused-read regressions, deterministic threading coverage, and batch-size benchmarks.

## 0.1.7
- Add legacy overlap/intersection clustering to `flow` via `--cluster-mode cluster`.
- Add overlap-mode CLI controls for `cluster`/`flow`: `--batch-size`, `--batch-rounds`, `--sw-score`, cutoff tuning, and `--name2-mode`.
- Keep second-round `SL` reads as their own track when `score == --sw-score`, matching the original TrackCluster boundary behavior.
- Release hygiene: add checked-in license texts, pin CI/release builds to Rust `1.90.0`, and keep release tarballs out of the main branch.

## 0.1.6
- Performance: speed up `clusterj` 5' truncation collapsing on large loci by indexing junction suffixes (avoids quadratic scans).
- Bench: add a large single-locus `clusterj` benchmark to track this workload.

## 0.1.5
- Default `--name2-mode` is now `coverage` (smaller isoform BEDs; rely on mapping TSVs for counting).
- Default `--max-reads-per-gene` is now `50000` for `flow`/`clusterj_batch` (memory-friendly; set `0` to disable). Counts/usage tables are scaled when downsampling occurs.
- Add `--heartbeat-seconds` / `--heartbeat-top` to periodically report progress and in-flight genes during `flow`/`clusterj_batch`.
- `count` and `count-multi` auto-discover `*_read_to_isoform.tsv` next to the isoform BED when present.

## 0.1.4
- Add `--name2-mode` (full/coverage/none) to control isoform `name2` payload size while keeping a read-to-isoform mapping.
- Add `--read-to-isoform` fast path for `count` and `count-multi` to reuse mapping TSVs from `flow`/`clusterj`.
- Add per-gene downsampling for `flow`/`clusterj-batch` (`--max-reads-per-gene`, `--downsample-gene`, `--downsample-seed`) and scale counts/usage tables via `clusterj_batch_downsample.tsv`.
- Change manifest mode: `<prefix>_pooled_reads.bed` is now written only when `flow --emit-pooled-reads` is set.
- Performance: bucketed two-pass `preparedir` for large inputs + faster BED12 reading.
- Default `--sw-score` is now `11` (TrackCluster Python default); use `-1` to disable collapsing.

## 0.1.3
- Add `count-multi` subcommand for per-sample isoform usage from pooled isoforms
- Add `flow --manifest` mode:
  - pool reads from a sample manifest (`<prefix>_pooled_reads.bed`)
  - cluster once into shared isoforms
  - emit multi-sample usage tables (`<prefix>.isoform_usage.long.tsv`, `<prefix>.isoform_counts.matrix.tsv`, optional group table)
- Add manifest TSV parser (`sample`, `reads`, optional `group`) with strict validation and tests
- Add integration fixtures/tests for multi-sample counting and flow manifest mode
- Release: build Linux x86_64 artifact as `x86_64-unknown-linux-musl` to avoid host glibc version mismatch errors

## 0.1.0
- Initial Rust CLI: `validate-bed`, `clusterj`, `cluster`, `count`, `addgene`, `desc`, `preparedir`
- `flow` subcommand: one-command end-to-end pipeline (preparedir + clusterj batch + count + desc)
- Native interval utilities (no runtime shell-out)
- Small fixtures + golden-based integration tests for `clusterj` and `count`
- Pin Rust 1.90.0 via `rust-toolchain.toml`
- CI: lint/test workflow + automated release with pre-built binaries for Linux and macOS

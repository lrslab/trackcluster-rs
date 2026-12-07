# `cluster` behavior (overlap/intersection mode)

Legacy Python overlap-mode clustering is implemented in `trackcluster/cluster.py` and relies on exon/intron intersections (via `bedtools intersect`) to build distance matrices.

## High-level flow (Python)
1) Build per-read exon/intron BED intervals.
2) Compute pairwise overlap bp for exon and intron intervals.
3) Convert overlaps into distances:
   - `ratio`: `1 - overlap / union_len`
   - `ratio_short`: `1 - overlap / min_len`
4) Combine exon and intron distances with `intronweight`:
   - `(D_exon + intronweight * D_intron) / (1 + intronweight)`
5) Run two passes of filtering/merging:
   - pass 1: `ratio` cutoff (`cutoff1`, default `0.05`)
   - pass 2: `ratio_short` cutoff (`cutoff2`, default `0.01`)
6) Merge reads into the retained representative by exon length, with the special-case SL score cutoff (`scorecutoff`, default `11`) controlling some short-read merges.
   - In the Python behavior, second-pass short-read collapse is gated by `score < scorecutoff`, not `<=`.

## Rust status
Rust provides overlap-mode clustering in `src/cluster/cluster_overlap.rs`, exposed through:
- `trackcluster cluster`
- `trackcluster flow --cluster-mode cluster`

Behavior:
- It performs locus splitting first (span-based), then applies the same two-pass distance/merge idea using native overlap calculations (no external tools).
- For large loci, flow/CLI can optionally pre-merge reads in batches before the final full two-pass overlap clustering (`--batch-size`, `--batch-rounds`).
- The distance defaults are `cutoff1=0.05`, `cutoff2=0.01`, and
  `intronweight=0.5` on both surfaces. The score cutoff differs by entry point:
  direct `trackcluster cluster` defaults `--sw-score` to `11`, while
  `trackcluster flow --cluster-mode cluster` defaults it to `-1`, consistent
  with the flow-wide no-SL default. Pass `--sw-score 11` to flow explicitly
  when BED score is valid SL/SW 5' evidence.
- With a non-negative `scorecutoff`, the second pass treats `score >= scorecutoff` as SL-supported. After the pair passes the exon/intron distance cutoff, an SL-supported read of a different length may collapse into a longer read or reference when their biological 5' ends differ by at most `--sl-partial-5prime-offset` (default `15` bp). A read container must itself meet the SL score cutoff and must not already be dropped; an ordinary read cannot replace the SL representative through this exception. This compares `tx_start` on plus and `tx_end` on minus; unknown strand does not enable this exception. Similar equal-length read pairs still choose one representative under the existing rule, even outside the 5' window. First-pass behavior is unchanged. With `--sw-score -1`, ordinary short-read merging runs without SL protection.
- In batched `flow --cluster-mode cluster` runs, per-gene overlap outputs use the `*_simple_coverage.bed` suffix and batch summary files use the `cluster_batch_*` prefix.

Current CLI exposure:
- `trackcluster cluster` runs overlap mode directly on one reads/reference pair.
- `trackcluster flow --cluster-mode cluster` runs the same overlap mode per gene after `preparedir`.
- There is no separate `cluster_batch` binary; the dedicated batch binary remains `clusterj_batch` for junction mode.

Compatibility is guarded by frozen legacy and scientific-truth goldens. Changes
to these merge boundaries or defaults require corresponding behavior-document
and regression-fixture updates.

## Junction-mode exons written as several blocks

A BED record can give one exon as blocks that abut: a block starts where the
block before it ends. Nothing is spliced out there. Junction-mode clustering
(`clusterj`, `flow` default mode, and `clusterj_batch`) joins such blocks into
one exon before it compares anything, in reads and in reference isoforms:

- The point where two such blocks meet is not a splice junction of the read
  or isoform. A read written as `[100,150)`, `[150,200)`, `[300,400)` has one
  intron, `[200,300)`, and clusters as the same read written as `[100,200)`,
  `[300,400)` does. A read whose blocks all abut has no intron and follows the
  [rules for reads without introns](#junction-mode-reads-without-introns).
- The meeting point is not a splice site either. In a reference isoform it
  adds no support to a site, so no boundary of a read is corrected to it.
- An isoform made from reads is written with one block for each exon. Where
  the record lists one exon frame for each block, the exon keeps the frame of
  its first block.
- A reference isoform is clustered with its blocks joined and is written out
  with the blocks the annotation gives it.

The catalog, the read memberships and the counts are therefore those of the
same records written with one block for each exon. Unique counting and
overlap mode compare introns that have a length and the bases that exons
cover, so neither depends on how an exon is cut into blocks.

`bam2bigg` starts a block only at a skipped region (CIGAR `N`), so the reads it
converts have no blocks that abut. `desc` joins such blocks as well
([rule](desc.md#exons-written-as-several-blocks)).

## Junction-mode correction controls

Junction-mode clustering (`clusterj`, `flow` default mode, and `clusterj_batch`) first corrects low-support splice-junction sites before the SL-aware merge pass:
- `--junction-correction-offset` (default `10`; `rna002` preset `15`; `rna004` preset `10`)
- `--junction-correction-min-support` (default `5`)

The minimum support is weighted site support: a read junction site contributes `1`, and a reference junction site contributes `5`. The correction offset controls internal splice-junction coordinate snapping. It is distinct from the SL/5' and 3' terminal offsets below, which protect or merge transcript ends after junction correction. Widening junction correction can reduce rare/unused reads, but it can also erase real nearby splice sites.

### Which site a boundary is corrected to

A splice site with less than the minimum support is moved to a supported site
within the offset. Two rules decide which one:

- **A site of its own kind.** The places where introns start and the places
  where they end are counted apart, and a boundary is corrected only to a site
  of its own kind. Five reads that end an exon at a position give no support to
  a read that starts an exon there.
- **The nearest.** Of the supported sites within the offset the nearest is
  taken; of two equally near, the better supported, then the one that leaves
  the shorter intron. Read counting also prefers the isoform whose splice
  sites are nearest the read's, so clustering and counting agree about the
  site a read belongs to.

A read with a site that has no supported site of its kind within the offset is
set aside as rare (`*_unused.bed`) and is not counted. So is a read whose
corrected boundaries would meet or cross, which can happen where an exon or an
intron is shorter than twice the offset: boundaries are never re-ordered to
make exons.

The mirror image of a locus on the other strand gets the mirror image of its
corrections.

Releases up to 0.3.2 counted the two kinds together and tried the supported
site on the right-hand side first, whatever its distance:

- A junction 3 bases from one annotated site and 9 from another was moved to
  the farther one when that lay to the right. The same locus on the other
  strand got the opposite answer.
- The start of a 9-base exon, seen 6 bases late, was moved onto the exon's
  end 3 bases to its right. No exon was left, so the read was set aside and
  not counted; on the other strand the same reads were kept.
- The two kinds of site lent each other support. In EEF2 and RPL4, 24 of
  about 43,700 reads have a splice site inside an annotated exon that fewer
  than five reads share, and were kept only because intron starts and intron
  ends near it were counted together. They were counted with isoforms of one
  to four reads, which are gone, and are now set aside.

On the three test genes the catalogs of EEF2 and RPL4 went from 163 and 99
isoforms to 146 and 95 and QSOX1 kept its 44; the annotated EEF2 isoform kept
its 15,369 reads.

### Introns a few bases apart

Two introns whose ends are each within the correction offset are either one
intron that alignment placed imprecisely, or two introns from splice sites a
few bases apart. What tells them apart is how many reads carry exactly the same
intron: a misplaced copy is rare next to the intron it is a copy of, and where
no intron is real (gaps in a 3' UTR) nearly every read has its own, while an
alternative splice site puts one exact intron in many reads. Support is counted
per exact intron with the weights above.

- **A weak intron is corrected.** After the single sites are corrected, an
  intron in a read is rewritten to a better-supported intron within the offset
  at both ends when it has less than the minimum support, or less than 10% of
  that intron's support. The best-supported such intron that is not weak itself
  is taken, then the nearest, then the one that lies further 5'. The last key
  only settles an exact tie, such as a read with the donor of one annotated
  intron and the acceptor of another; it follows the transcript, so a locus
  and its mirror image on the other strand get mirror-image corrections.
  Annotated introns are never rewritten, no intron is moved further than the
  offset, and a read is left alone when the rewrite would not leave valid
  exons.
- **A supported intron is compared exactly.** When tracks are merged, an intron
  with at least the minimum support (and never fewer than two reads) is the
  same as another only when both ends are identical. An isoform with it is not
  merged into an isoform with a different intron, however close. Introns below
  the minimum support are still the same within the offset, so one event seen
  imprecisely by a few reads still becomes one isoform.

Releases up to 0.3.2 merged every pair of tracks whose junctions were all
within the offset, whatever their support. Eight reads with an acceptor 6 bases
from an annotated one, used by three reads, were all merged into the annotated
isoform. Their 5'-truncated copies could not be, since truncation is matched
exactly, and made isoforms of their own. In a simulation with alternative
acceptors 3 to 6 bases apart at several usage levels, reads given their true
isoform rose from 83% to 94%, reads in isoforms that do not exist fell from 6%
to none, and read-derived isoforms from 33 to 6. An alternative used by less
than a tenth of the molecules at its site is still merged into the other one.

Correcting weak introns also removes the isoforms that misplaced junctions
made in deep genes, where a wrong site a few bases off easily collects the
minimum support. Together with the merge of same-junction isoforms described
under [isoform ends](#junction-mode-isoform-ends), the catalogs of EEF2, QSOX1
and RPL4 went from 174, 50 and 114 isoforms to 163, 44 and 99, and the
annotated EEF2 isoform took back about 700 reads. A read whose junction is
further from every remaining intron than `--unique-assignment-junction-offset`
is no longer counted with such an isoform; it is listed as `junction_mismatch`
in `<prefix>_unassigned_reads.tsv` (4 of about 45,900 reads in these genes).

`--platform-preset generic|rna002|rna004` seeds junction correction, SL, and same-junction 3' defaults. `rna002` sets junction correction offset to `15`, SL partial 5' offset to `20`, SL same-junction 5' offset to `25`, SL 5' cluster offset to `20`, SL 5' minimum support to `2`, and 3' cluster offset to `15`. `rna004` intentionally uses the conservative default cutoffs: junction correction offset `10`, SL partial 5' offset `15`, SL same-junction 5' offset `25`, SL 5' cluster offset `15`, SL 5' minimum support `2`, and 3' cluster offset `10`. Explicit CLI values override the preset.

| Preset | Junction correction offset | Junction min support | SL partial 5' offset | SL same-junction 5' offset | SL 5' cluster offset | SL min support | 3' same-junction offset | 3' cluster offset | 3' min support |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `generic` | `10` | `5` | `15` | `25` | `15` | `2` | `50` | `10` | `5` |
| `rna002` | `15` | `5` | `20` | `25` | `20` | `2` | `50` | `15` | `5` |
| `rna004` | `10` | `5` | `15` | `25` | `15` | `2` | `50` | `10` | `5` |

## Junction-mode merge order

After correction, reads are merged into one another and into annotated isoforms. A
merge goes one way: from a 5'-truncated splice chain to a longer one; between two
tracks with the same junctions to the one that ends at a
[site](#junction-mode-end-sites), then to the one with more exon bases (of two with
as many, the one that reaches further 3', and a tie that is still left is settled
along the transcript, the same way on both strands); and from a read without introns
to a spliced track or to a longer read without introns.

**Tracks are examined from the best container down**: more splice junctions first,
then the tracks that end at a site, then more exon bases, then the further 3' end;
reads without introns last, the longest first. A read is therefore examined after every track that could take it in, when the
fate of each of those is settled. It follows that:

- **A read is merged into annotated isoforms and into reads that are kept, and into
  nothing else.** A read that was itself merged away takes in no other read.
- **A read is judged by where it ends itself.** When it is examined it has taken in
  nothing, so the terminal rules below compare the [site](#junction-mode-end-sites)
  at which it ends, found before any merging, with the track it would join.
- **The result does not depend on the strand, the batch size or the order of the
  input.** The order is defined by the transcripts, not by genomic position. Batches
  (`--batch-size`) are cut in the same order, so that a read finds every track it
  could merge into in its own batch or among those kept from earlier ones; batching
  bounds memory and nothing else.

Releases up to 0.3.2 examined reads in the order of their genomic start and end. A
read could then take in reads whose supported 3' end lies beyond the reach of an
annotated isoform before it was examined itself, and was kept from that isoform by
the ends it carried. Which read came first depended on the strand:

- EEF2 lies on the minus strand, and its annotated isoform held 15,369 of 18,530
  counted reads. The same reads mirrored onto the plus strand left it with none,
  beside a copy made from reads that held 15,414.
- ARPC4 lies on the plus strand. Its annotated isoform `NM_005718.5` held 164 of
  2,160 reads, beside a copy with 1,658 that ended 10 bases short of it. Six reads
  end 51 to 60 bases before the annotated 3' end, just beyond
  `--same-junction-3prime-offset` (50); every read that took one of them in was kept
  from the annotated isoform. With the order alone it held 1,768 reads, beside an
  isoform of 54 for that tail; with [end sites](#junction-mode-end-sites) it holds
  1,820 and the tail is part of its pile.
- With SL evidence (`--sw-score 11`), 1,689 of the 1,769 counted reads of the C.
  nigoni gene `CniII.g3637` were placed with another isoform on the other strand.
- The memberships of EEF2 had 282,710 rows with the default batch size and 492,821
  without batching. Both now give the same 502,427 rows, byte for byte.

One thing is given up for this: **reads are not chained.** A read used to reach a
kept track through a read that was merged away. Seven reads whose imprecise splice
sites lie 3 bases apart, 18 bases from the first to the last, were chained into one
isoform; they now make two, each around a read that is kept, within
`--junction-correction-offset` of it. This shows only when junction correction is
switched off: with its default support such reads are set aside as rare before
merging.

## Junction-mode end sites

The reads of one transcript end do not stop on one base: they pile up around it.
Clustering therefore compares piles, not single reads. Among the reads with one
splice chain it finds the **sites** at which they end, strongest first:

1. Of the 3' ends not yet dealt with, take the coordinate with the most reads ending
   within `--3prime-cluster-offset` (10) of it. Those reads are a pile. Between
   equal piles the one with more reads within `--same-junction-3prime-offset` wins,
   then the coordinate with more reads on it, then the one further 3'.
2. A pile of fewer than `--3prime-min-support` (5) reads is not a site, and the
   search ends.
3. A pile on the slope of a site found earlier is not a site either. When a
   coordinate that is already dealt with, within `--3prime-cluster-offset` of this
   one, has more reads already dealt with ending around it than the pile holds,
   the reads only thin out here from that site. The reads on this coordinate end
   at no site.
4. Otherwise the pile is a site. Its **centre** is the coordinate most reads of the
   pile share, chosen as in the [vote on isoform ends](#junction-mode-isoform-ends),
   and every end not yet dealt with within `--same-junction-3prime-offset` (50) of
   the centre is an end at this site.

A read counts for one site only, so the edge of a large pile does not lend its reads
to a second site beside it, and two centres are always more than the offset apart.
A read that ends at no site has an end that too few reads share. Sites are found
once, over the complete corrected locus, before any merging or batching, and they
are the same for a gene and for its mirror image on the other strand.

Sites decide which reads with the same splice junctions make one isoform:

- **A site goes to an annotated isoform whole, or stays apart whole.** Its reads
  are merged into an annotated isoform when the centre is within
  `--same-junction-3prime-offset` of the annotated 3' end. A read at the edge of the
  pile goes with it, up to twice the offset from the annotated end; a read near the
  annotated end stays out when most reads of its pile end further away.
- **The reads of a site are merged into one of them**, the one with the most exon
  bases, and into no read of another site. A read that ends at no site takes in no
  read that ends at one: one read does not say where an isoform ends.
- **A read that ends at no site is merged into the reads that end at one**, when
  they have its junctions, whatever their lengths: into the read kept for each site
  of its splice chain. A longer read whose end no other read shares does not show
  another isoform where a pile ends. Unique counting then places it by its 3' end.
  Where no read with its junctions ends at a site, the read with the most exon bases
  is the container, as before.
- **The isoform ends on the centre**: where most reads of its site end, whichever
  of them was kept.

**SL 5' sites** are found the same way among the reads with SL evidence
(`--sw-score`), with `--sl-5prime-cluster-offset` (15), `--sl-5prime-min-support`
(2) and `--sl-same-junction-5prime-offset` (25). A read with SL evidence that starts
at a site is merged into a track that starts where the site is: an annotated isoform
with its 5' end within the offset of the centre, or a read that starts at the same
site. A read without SL evidence starts at a site when its 5' end is within the
offset of the centre; it can then take in the SL reads of that site, and the isoform
starts on the centre. Only SL evidence keeps a read from being merged elsewhere.

Until this rule each read was judged by the reads around its own end, and compared
with the end of the read that was kept, which is the one with the most exon bases
and so one that reaches furthest. A window measured from the far edge of a pile does
not cover the pile:

- With `--sw-score 11`, 143 of the 180 reads of the main splice chain of the C.
  nigoni gene `CniII.g3599` end within 10 bases of one coordinate. Five end 25 to
  29 bases further on, and the read that was kept was one of them; the reads ending
  30 bases before that coordinate were then 57 bases from it. The pile made two
  isoforms of 179 and 96 reads, ending 30 bases before and 27 bases after the
  coordinate most reads share, and 263 of the gene's 383 reads fitted more than one
  isoform. It is one isoform of 266 that ends there, and 91 reads are shared.
- In `CniII.g3637`, 263 of 383 SL reads of the main chain start at one coordinate.
  The read that was kept starts 11 bases before it, and the reads that start 15
  bases after it were 26 bases from that read, one more than the SL offset. The
  pile made two isoforms of 1,161 and 239 reads, and two more of 19 and 11 for the
  edge of its 3' pile; 1,285 of the gene's 1,769 reads fitted more than one
  isoform. It is one isoform of 1,430, and 219 reads are shared.
- ARPC4's annotated isoform `NM_005718.5` ends 3 bases after the coordinate where
  most reads end. The reads at the edge of that pile, 51 to 60 bases before the
  annotated end, made an isoform that counted 54 reads. They are reads of the pile:
  the annotated isoform holds 1,820 reads, from 1,768.
- The main isoform of RPL4 ended 8 bases after the coordinate where most of its
  reads end, and a second isoform 51 bases before it drew 147 of the gene's 24,612
  reads (312 at the default read cap, where counts are scaled up from the 5,000
  reads sampled). The reads beyond the window thin out steadily from the pile, so
  they are its edge: the main isoform ends where most reads end and holds 22,777
  reads, from 22,643, and the reads that fit two isoforms fall from 9,555 to 6,437
  (1,793 to 772 of the reads sampled at the default cap).

Three things follow that are worth knowing.

- **A site near a stronger one can still stand.** In EEF2 a few reads pile up 74
  bases before the main site, more than end around them, and make an isoform.
  [Unique counting](#junction-mode-isoform-ends) divides the reads between the two
  ends with it, and it counts 151 of the gene's 18,530 reads.
- **A lone longer read is a read of the pile.** A read that ends at no site and
  holds more exon bases than every read of a site used to be the container, and
  stood as an isoform of its own beside the site's whenever its voted end stayed
  away from the site. Five such isoforms with 61 reads stood in the ten genes, and
  grouping the reads into sites would have left eight more, which had been merged
  only through reads at the edge of a pile that were pooled with them. One was an
  isoform of `CniI.g359` that counted 11 reads and ended 556 bases after the site
  where 45 reads end. Fewer than five of those reads end within 10 bases of one
  another, so they show no second end by the rule above, and are counted with the
  isoform of the site, which holds 54. The thirteen are merged: six in EEF2, three
  in RPL4, and one each in QSOX1, ARPC4, `CniI.g359` and `CniII.g3599`.
- **A read without introns that fits no isoform as it ends stands alone.**
  [Reads without introns](#junction-mode-reads-without-introns) are fragments
  of the isoforms as they end, so one that only a lone longer read held, or
  that runs past the centre of a site by more than the tolerance, is an isoform
  of its own. In ARPC4 two reads without introns were held only by such a
  longer read, and fitted no isoform in unique counting; the longer of them,
  2,086 bases, now stands as an isoform that counts three reads.

## Junction-mode SL 5' merge controls

Junction-mode clustering (`clusterj`, `flow` default mode, and `clusterj_batch`) exposes SL-aware 5' merge controls:
- `--sl-partial-5prime-offset` (default `15`)
- `--sl-same-junction-5prime-offset` (default `25`)
- `--sl-5prime-cluster-offset` (default `15`)
- `--sl-5prime-min-support` (default `2`)

When `--sw-score` is non-negative, reads with score greater than `--sw-score` are treated as SL-supported. The SL-supported reads of one splice chain are grouped into [SL 5' sites](#junction-mode-end-sites): at least `--sl-5prime-min-support` of them starting within `--sl-5prime-cluster-offset` of one coordinate make a site, and every such read starting within `--sl-same-junction-5prime-offset` of its centre starts there. A read at a site is protected from merging when the centre is outside the relevant offset from where the longer/reference track starts: `--sl-same-junction-5prime-offset` for a track with the same junctions, `--sl-partial-5prime-offset` for a longer splice chain or for a read without introns inside a longer track. Singleton supported reads can still merge as likely degradation.

SL information is optional and many datasets do not have it for every read. With the junction-mode default `--sw-score -1`, all reads are handled as non-SL-supported reads: they still participate in junction correction and normal 5' truncation collapsing, but they do not receive SL-cluster protection as alternative 5' isoforms. Use a non-negative cutoff such as `--sw-score 11` only when the BED score should be used as valid SL/SW 5' evidence.

## Junction-mode alternative starts

A read is merged into a longer isoform when its splice chain is the 3' part of
that isoform's. Most long reads are truncated at the 5' end, and a truncated
read is a copy of the longer transcript. That is true only of a read that
starts inside the exon holding its first splice junction. A read that starts
before that exon starts where the longer isoform has an intron, or runs
through that intron into the exon before it. It is not a truncated copy.

Where the reads start decides:

- **Inside the exon, or up to `--junction-correction-offset` (10) before it:**
  a truncated copy, merged as before. Aligners often leave the first bases of
  a truncated read in the intron.
- **Further out, and enough reads start together:** an isoform of its own.
  Enough is `--junction-correction-min-support` reads (5, and never fewer than
  two) with the same splice chain that start within
  `--sl-5prime-cluster-offset` (15) of one another. They show a transcript
  start inside the intron, or a retained intron.
- **Further out, and too few:** merged as before. One read that starts in an
  intron is more likely an unspliced or broken molecule than a transcript
  start. Unique counting cannot place it with the longer isoform and lists it
  in `<prefix>_unassigned_reads.tsv` as `starts_in_intron` or `retains_intron`.

How this is applied:

- **The pile is judged by its middle.** Where a pile of reads lies is the
  median of their 5' ends, not the start of any one read. A read at the edge
  of a pile that lies inside the exon has the support of the whole pile, and
  would otherwise split the pile off from its isoform.
- **The isoform begins where those reads begin.** Its 5' end is
  [voted](#junction-mode-isoform-ends) only by the reads of the piles it was
  kept apart for: its reads that start within `--sl-5prime-cluster-offset` of
  the middle of such a pile. It is the coordinate most of them share, which
  need not be the middle. Reads with the same splice chain that are truncated
  inside the exon are pooled with it; they do not move its start.
- **A read truncated inside the exon is a copy of either isoform.** It is a
  member of both, and unique counting shares such reads in proportion to
  isoform abundance.
- **No SL evidence is needed**, and the SL score plays no part. The pile and
  its position are the evidence. With `--sw-score`, SL-supported 5' ends are
  protected as well, by the [SL rules](#junction-mode-sl-5-merge-controls).
- The rule is stated in transcript direction, so a locus and its mirror image
  on the other strand give mirror-image results.

In the C. nigoni gene `CniII.g4212`, 44 of 234 reads start before the sixth
annotated exon, most often 86 bases before it and 35 of them within 16 bases
of one another, and carry the five introns after it. No read carries the
intron that joins that exon to the one before it. The reads now make an
isoform that begins there, with 64 reads; they were merged into the annotated
transcript and listed as `starts_in_intron`. On EEF2,
QSOX1 and RPL4 the reads that start in an intron are scattered single reads
(24, 4 and 6); catalogs, counts and assignments do not change, and the
clustering memberships lose 2,004 and 1,535 entries for EEF2 and RPL4 that
placed a read in an isoform in whose intron it starts.

0.3.2 merged such reads into the longer isoform whatever their number, and
unique counting then dropped them without a record.

## Junction-mode 3' terminal support

Same-junction reads that end together at a [3' site](#junction-mode-end-sites) are retained as an isoform when the centre of that site is outside the same-junction terminal tolerance from a compatible longer/reference track. This protects high-expression 3' early-stop isoforms that share the same splice chain as a longer isoform.

SL 5' and same-junction 3' sites are found once over the complete corrected
locus before any read batching. Each representative retains the site of its
original endpoints through every batch and the final merge. Splitting a
supported terminal cluster across batches cannot erase its support, and reads
absorbed from other endpoints do not become new terminal evidence.

After support is frozen, exact same-structure reads are coalesced before batching.
The representative prefers an independently protected SL read and then stable
original metadata, not input position. Reference identity and gene/strand/structure
boundaries are preserved by this coalescing step, and every read instance remains
in its membership. Ordinary duplicate members do not become SL observations.

A read that ends at a 3' site cannot be taken in by a read that ends at no
site, even if the endpoints are close. A read is examined before it takes in
any other ([merge order](#junction-mode-merge-order)), so it is compared by the
site at which it ends itself, and it is never placed in an isoform that ends
further than the offset from the centre of that site. A read-derived isoform
ends on the centre, so its reads end within the offset of it; an annotated
isoform ends within the offset of the centre, so its reads end within twice the
offset of it. Between batches the tracks that were kept carry the centres of
the sites of their reads: a later target must be within tolerance of all of
them, so several individually small shifts cannot add up to a large
displacement. SL 5' protection follows the relevant merge-kind offset; 3'
protection applies to same-junction merging and is not transferred from a
truncated chain as support for a different chain.

The CLI controls are:

- `--same-junction-3prime-offset` (default `50`): 3' ends within this distance of the centre of a site are ends at that site, and a site is merged into an annotated isoform whose 3' end is within this distance of its centre. Two sites of one splice chain are always further apart. A [read without introns](#junction-mode-reads-without-introns) may run this far past an isoform's 3' end, in clustering and in unique counting.
- `--3prime-cluster-offset` (default: active `--junction-correction-offset`): reads ending within this distance of a coordinate are the pile around it.
- `--3prime-min-support` (default `5`): the fewest non-reference reads a pile needs to be a site.

The rule is strand-aware. On plus-strand transcripts, the biological 3' end is
`tx_end`; on minus-strand transcripts, it is `tx_start`. The minus-strand 3'
end lies on the lower-coordinate side, but an early stop truncates that side
and therefore appears as a **higher** `tx_start` (a higher genomic terminal
boundary) than the full-length isoform.

## Junction-mode reads without introns

A read without introns has no splice junction to compare, so it is merged by
where it lies. The rule is the one
[trackclusterTU](https://github.com/lrslab/trackclusterTU) uses for bacterial
transcript units, stated in transcript orientation:

- **A read is a fragment of a longer track when it stops anywhere inside it.**
  Most reads are truncated, so ending short of either end is expected.
- **The 3' end is one-sided.** The read may run past the track's 3' end by at
  most `--same-junction-3prime-offset` (default `50`): the distance within
  which the spliced reads of an isoform end around where it ends
  ([end sites](#junction-mode-end-sites)). A read that runs further ends
  somewhere else and is kept.
- **The 5' end has its own tolerance.** The read may start before the track's 5'
  end by at most `--sl-partial-5prime-offset` (default `15`).
- **In a spliced track the read must lie in the 3' terminal exon.** Its 5' end
  may reach `--junction-correction-offset` bases into the last intron, where
  aligners often leave the first bases of a truncated read.
- **The longer track is the container.** Of two tracks of equal length that
  are fragments of each other within the tolerances, the one reaching further
  3' is kept. A reference transcript is always a container and never merged.
- **A read is compared with an isoform as the isoform ends.** Spliced reads
  are merged first, and the isoforms they make are given their ends: the centre
  of their [site](#junction-mode-end-sites), or the
  [vote](#junction-mode-isoform-ends) of their reads. Only then are reads
  without introns merged. The read an isoform was kept as can end tens of bases
  from where the isoform ends, and it is the isoform that unique counting
  places a read with.
- **A read joins an isoform only as that isoform's own fragment.** Reads
  without introns are taken from the best container down, so each is compared
  only with isoforms that are finished and with reads without introns that
  have already survived. Membership is never passed on through a read that is
  itself merged away, so a chain of small steps cannot move a read into an
  isoform it does not fit.
- **A read left over gets its ends from the reads that only it holds.** A read
  that is a fragment of no finished isoform stands alone, and takes in the
  shorter reads that lie in it. Many of those are fragments of a finished
  isoform as well, and show where that isoform ends. They stay members, but
  the [vote](#junction-mode-isoform-ends) on the ends of the new isoform is
  taken among the reads that no annotated or spliced isoform holds. With all
  members voting, one read that began 30 bases before an annotated isoform
  without introns was moved onto the pile of that isoform's 30 reads: a second
  isoform inside the annotated one, which unique counting then gave all 31
  reads.

The result does not depend on strand or on input order. SL 5' protection
applies as before: a read with enough SL support at its 5' end is merged only
into a track that starts within `--sl-partial-5prime-offset` of that end. On an
unknown strand the two ends cannot be told apart, and only identical spans
merge.

Releases up to 0.3.2 required a read to lie strictly inside the other track at
both ends, and separately merged reads whose 5' ends were within the 5' offset.
A truncated read with exactly the same 3' end as a longer read was therefore
not merged, while one ending a base earlier was. And among reads sharing a 3'
end, neighbours within the 5' offset merged in input order, so a run of them
collapsed onto the shortest read on the plus strand and the longest on the
minus strand.

Reads without introns used to be merged in the same pass as spliced reads,
before any isoform had its ends, and so were compared with the one read each
isoform was kept as. A read that ran past where the isoform ends, but not past
that read, was clustered with an isoform it does not fit; a read that ended
where the isoform ends, but past that read, was kept as an isoform of its own.
In EEF2 13,215 of the 258,677 memberships of reads without introns in spliced
isoforms were of the first kind, in QSOX1 681 of 10,682, in RPL4 1,830 of
35,824 and in `CniI.g359` 43 of 96. Unique counting works from the catalog and
counted such a read with another isoform, or listed it as unassigned, so the
memberships (`_read_to_isoform.tsv`) and the counts disagreed. None is left,
and a read without introns that fits no isoform as it ends is an isoform of
its own: a QSOX1 read that runs 68 bases past the 3' end of its isoform, which
was unassigned before, and in `CniI.g359` a read of 1,303 bases that runs
through the last intron, which was clustered with an isoform that ends
upstream of it.

The 3' tolerance used to be `--3prime-cluster-offset` (10) in clustering and
`--unique-assignment-junction-offset` (15) in unique counting, although the
spliced reads of an isoform end up to 50 bases from where it ends. A read
without introns that ended among them was then another end. Of the 20
isoforms without introns in the ten genes, three were made by a read that
lies in the last exon of a spliced isoform and runs 13, 39 and 48 bases past
its 3' end (`CniI.g359`, EEF2 and unc-52, with 3, 2 and 2 reads). Clustering
and unique counting now both use `--same-junction-3prime-offset`, and those
reads are counted with the isoform. Unique counting takes the distance from
the clustering of each gene, as it takes the SL score cutoff, so a recount
needs no option.

The other tolerances are fixed, not scaled with read length as in
trackclusterTU, and the one for the last intron is smaller in clustering (10)
than in unique counting (`--unique-assignment-junction-offset`, 15). Within
one read batch membership is direct; across batches of a very deep gene, a
container that is merged later still hands its members to the longer track.
The ends of an isoform made from reads without introns are voted on by its
reads, as described next.

## Junction-mode isoform ends

An isoform made from reads gets its ends by a vote of its member reads, taken
once after the last merge. The rule is trackclusterTU's:

- **Only full-length reads vote.** A read votes when it is a complete copy of
  the isoform. For a spliced isoform that is a read with the isoform's whole
  intron chain (every splice-junction boundary within
  `--junction-correction-offset`) whose ends lie in the first and last exons.
  For an isoform without introns it is a read whose span overlaps the longest
  read's by at least 95% (intersection over union, trackclusterTU's default
  `--span-jaccard-threshold`). Truncated reads and fragments stay members and
  are counted with the isoform, but they do not move its ends: where a
  truncated read starts says nothing about where its transcript starts.
- **Each end is the coordinate most voters share.** Among equally frequent
  coordinates the one nearest the median wins, so scattered ends cannot pull
  an end to an extreme; with an even number of voters that is the lower median
  in transcription direction. A remaining tie goes to the outer coordinate.
- **An end at a site lies on its centre.** An isoform kept for its own 3' end
  (see [end sites](#junction-mode-end-sites)) ends on the centre of its site:
  the coordinate most reads of the pile share, not the end of the read that
  was kept. With `--sw-score`, an isoform that holds the reads of an SL site
  starts on the centre of that site. The centres of two sites are more than
  the offset apart, so such an end stays as far from the end it was kept
  apart from as clustering requires, which is what lets unique counting tell
  the two isoforms apart. A vote among all member reads could move it toward a
  busier end nearby.
- **An alternative start is voted by its own reads.** An isoform kept apart
  because its reads start where the longer isoform has no exon (see
  [alternative starts](#junction-mode-alternative-starts)) has its 5' end
  voted only by the reads of those piles: the members that start within
  `--sl-5prime-cluster-offset` of the middle of a pile. The truncated reads of
  the same splice chain that are pooled with it would otherwise outvote them
  whenever several stop at one position.
- **A read that a finished isoform holds does not vote on a leftover
  isoform.** An isoform made from a
  [read without introns that stands alone](#junction-mode-reads-without-introns)
  is voted by the members that no annotated or spliced isoform holds.
- **Reference isoforms keep their annotated ends.**

Merging still compares the reads themselves; only finished isoforms are moved.
An unknown strand is ordered like the plus strand.

**Isoforms that no end tells apart become one.** Merging can leave two tracks
with the same splice junctions: a read that ends at no site takes in no read
that ends at one, so the longest read of a chain, ending off the site, stays a
track of its own. Once its ends are voted they can fall beside the site. Two isoforms with the same
junctions are therefore made one when their 3' ends are within
`--same-junction-3prime-offset` (and, with SL evidence, their 5' ends within
`--sl-same-junction-5prime-offset`). The one with a protected 3' end is kept,
then the one with more reads; it takes the reads of the other and its
unprotected ends are voted again. trackclusterTU coalesces families with the
same consensus for the same reason. Without this step the three genes above
held 9, 2 and 2 such pairs, most with no reads on one side.

A read that runs past a voted end still fits the isoform: unique counting does
not hold the ends of a spliced read against an isoform, and a read without
introns may run up to `--same-junction-3prime-offset` (50) past its 3' end,
as far as the reads of one end scatter.
When counting compares 3' ends, ends within `--unique-assignment-3prime-offset`
(30) of the nearest count as the same end, so an isoform whose 3' end was
voted by a few reads, a little off a poly(A) site, does not draw away the
reads that end there.

Releases up to 0.3.2 gave an isoform the ends of its longest read, so a single
read that ran on set them. On RPL4 the main isoform started 248 bases upstream
of where 3,126 of its 16,784 full-length reads start. Clustering the reads of
EEF2, QSOX1 and RPL4 without their annotation, the isoforms with an annotated
splice chain now start 13 to 22 bases inside the annotated start (direct RNA
reads lose their last bases at the cap), where the longest read put them 31 to
226 bases outside it; their 3' ends lie on the annotated end, or one base
from it, wherever the reads end there.

Two choices differ from trackclusterTU. The 3' end is voted only by
full-length reads, as there, although a eukaryotic read truncated at its 5'
end still ends at the poly(A) site: letting truncated reads vote pulled the
ends of alternative poly(A) isoforms onto a busier site nearby. And an isoform
without introns is judged against its longest read rather than its most
frequent exact span, because its members are the reads contained in that
longest read.

Unique counting remains catalog-aware after these isoforms are retained: among the isoforms with the same splicing, a read is assigned to the one with the nearest 3' end, so retained 3' early-stop reads count to the shorter terminal isoform instead of being reassigned to a longer same-junction reference. 3' ends within `--unique-assignment-3prime-offset` (30) of the nearest count as equally near; keep it below `--same-junction-3prime-offset` so that ends clustering keeps apart are still told apart.

5' truncation collapsing compares splice chains. A read whose chain is a 5' suffix of a longer isoform is merged into it even when the read's 5' exon begins inside that isoform's intron, unless enough reads start there together to make an isoform of their own ([alternative starts](#junction-mode-alternative-starts)). Unique counting then checks the geometry: a start at most `--unique-assignment-junction-offset` bases into the intron is an alignment-end artifact and the read is counted; a deeper start is not a truncation of that isoform, so the read is listed in `<prefix>_unassigned_reads.tsv` as `starts_in_intron` rather than counted.

## Standalone `clusterj` locus cap

`trackcluster clusterj` (the single-file command) reservoir-samples each overlapping locus to `--max-reads-per-locus` (default `5000`). The seed is `--downsample-seed` mixed with chrom, strand, locus span, and locus size. Every read of the locus is equally likely to be kept, and which reads are kept does not depend on the order of the input rows. Dropped reads are unused; unlike `flow`/`clusterj_batch` per-gene sampling, standalone clustering does not emit a downsample TSV or scale later counts. Library callers such as `flow` pass a zero locus cap because they already downsample per gene. Setting `--max-reads-per-locus 0` is a time warning: high-diversity loci can still be expensive after the candidate-index and final-merge fixes.

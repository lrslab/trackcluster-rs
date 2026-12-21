# CLI reference

This is a reference for the Rust binaries shipped in this repo:
- `trackcluster` (main CLI)
- `clusterj_batch` (gene-batched runner)

## Common conventions
- Core clustering/counting inputs are BED12 / bigGenePred-like. `bam2bigg` and
  `gff2bigg` create that persisted representation from BAM or GFF3/GTF inputs.
- Coordinates are 0-based, half-open.
- Most commands are strand-aware (the legacy TrackCluster behavior).
- **Gene name field**: stored in extra field index `5` (value like `GENE1` or `GENE1||GENE2`; `none` means unassigned).
- **Gene IDs versus path keys**: reports, `<prefix>_gene.txt`,
  `clusterj_batch --gene-list`, and every `--downsample-gene` value use the
  biological gene ID. Per-gene directories and filenames instead use its
  encoded `<gene-path-key>` from `<prefix>_gene_paths.tsv`; do not pass a
  folder name or encoded key where a biological ID is requested. See
  [Biological gene IDs and filesystem keys](FORMATS.md#biological-gene-ids-and-filesystem-keys).
- **Subread payload (`name2`)**: stored in extra field index `0` for isoforms produced by `clusterj`/`cluster`.
  - Default (`--name2-mode coverage`): `|3.5` (no read IDs)
  - `--name2-mode full`: `tc_name2_v1:read1,read2,|3.5` (read IDs are percent encoded)
  - `--name2-mode none`: `none` (no payload)
  - Use the `*_read_to_isoform.tsv` mapping for counting when read IDs are not embedded (and it is auto-discovered by `count` / `count-multi` when present next to the isoform BED).
- Converters, exports, validation reports, `addgene`, `desc`, single-gene
  clustering, and standalone count outputs reject destinations that alias an
  input or one another (including existing hard links) before writing. Each
  destination is replaced atomically after its complete output has been
  written and synced.
- `flow`, `preparedir`, and `count --output-root` own the complete
  `--output-root` tree. Keep the reference, reads, sample manifest, and every
  manifest reads file outside that tree. Before creating or replacing any
  artifact, these commands reject an external input beneath the tree, any
  existing alias to an input, and all symlink or multiply-linked file entries
  in the tree. Use ordinary files/directories in a dedicated output root.

## `trackcluster`

### `trackcluster validate-bed`

Validate a BED12/bigGenePred file and print tab-delimited summary counts.
Strict validation is the default.

Example:

```bash
trackcluster validate-bed --input reads.bed
```

Flags:

- `--input/-i` (required): input BED12/bigGenePred file.
- `--lenient`: accept only the documented legacy repairs below. Every changed
  field is reported; this option does not write a normalized BED.
- `--report <PATH>`: write a tab-delimited
  `trackcluster-bed-validation-v1` summary containing `mode`, `records`,
  `exons`, `repairs`, `normalized_records`, and `errors`. The report is also
  written when record-level validation errors make the command exit nonzero.

Both modes scan the complete file. Standard output contains `records`,
`exons`, `repairs`, `normalized_records`, and `errors`. Record errors are
printed to standard error as `validation_error` rows; any such error makes the
command fail after scanning. In lenient mode, each accepted change is also
printed to standard error as a `repair` row with source path, one-based line,
field, original value, replacement value, and reason.

Lenient mode repairs exactly this subset:

- a non-integer BED score becomes `0`;
- an integer BED score above the BED maximum of `1000` becomes `1000`;
- empty **interior** values in `blockSizes` or `blockStarts` are removed (a
  conventional single trailing comma is already accepted in either mode);
- a block whose start is still before `chromEnd` but whose end exceeds it is
  shortened to end at `chromEnd`.

All other parse and geometry violations remain errors, including malformed
coordinates or strand, invalid thick spans, block-count/list-length mismatch,
out-of-order, overlapping, zero-length, or wholly out-of-span blocks, and a
transcript span that does not match its outer exon bounds.

### `trackcluster bam2bigg`

Convert genome-aligned BAM records to TrackCluster bigGenePred-compatible
BED12+8 text. This command reads BAM, not SAM or CRAM.
See [upstream alignment](INTERCHANGE.md#align-reads-to-the-genome) for
minimap2/Dorado commands and reference/strand requirements. The BAM is read
sequentially; coordinate sorting and indexing are not required by this converter.

Example:

```bash
trackcluster bam2bigg \
  --bamfile alignments.bam \
  --out reads.bed \
  --score 30 \
  --group sample_A
```

Flags and defaults:

- `--bamfile/-b` (required; alias `--input`): input BAM.
- `--out/-o` (alias `--output`, default `bigg.bed`): output BED12+8 text.
- `--score/-s` (alias `--min-mapq`, default `30`): minimum retained MAPQ;
  this filters alignments and does not set the output BED score.
- `--group/-g`: sample/group value written to extra field index `6`. If
  omitted, the BAM filename stem is used; an empty label becomes `none`.
- `--include-secondary`: retain records carrying flag `0x100` (excluded by
  default).
- `--include-supplementary`: retain records carrying flag `0x800` (excluded by
  default).
- `--invalid-record-policy` (default `skip`): `skip` excludes an independently
  decoded record that cannot be converted and continues; `fail` restores
  all-or-nothing record conversion.

Unmapped records are always skipped. Missing MAPQ is treated as zero for
filtering. For each retained alignment, only CIGAR `N`
starts a new exon: reference-consuming matches, mismatches, and deletions stay
inside the current block, while insertions and clipping do not consume the
reference. Every emitted block must contain at least one `M`, `=`, or `X`;
deletion-only blocks, zero-length CIGAR operations, non-UTF-8 or unsafe query
names, and alignments beyond the BAM header reference length are invalid. In
the default `skip` mode these decoded records are excluded without stopping
later records. Reverse-complement flag `0x10` sets the minus strand; `ts:A` and
`XS:A` transcript-strand tags do not override it. The converter assumes this
strand matches the biological transcript, which needs upstream review for
cDNA libraries with both transcript orientations. Multiple
retained records with the same query name remain separate BED alignment
instances; downstream counting applies the molecule-ID policy.

The BED score is `0` because the converter has no SL evidence. MAPQ is used
only for filtering and remains in the source BAM. The converter writes `name2=none`,
`type=nanopore_read`, `geneName=none`, the selected sample/group, no CDS, and
one `-1` exon frame per block. See [Converter-produced BED12+8](FORMATS.md#converter-produced-bed128)
for the complete field contract.

This conversion neither computes SW scores nor imports SLRanger `SL_score`.
Enabling `--sw-score 11` does not detect SL sequences; converted reads with
score `0` remain without SL protection at that cutoff. Original softclip and
endpoint sequence evidence is not retained in BED. See the
[prediction SL evidence contract](https://github.com/lrslab/trackcluster-rs/blob/main/docs/design/prediction_sl_evidence_contract.md).

Older converter output used MAPQ as the BED score. Regenerate those BED files
from BAM to obtain score `0`; if reusing that old output, disable its score-based
SL interpretation with `--sw-score -1`.

On success, stderr reports total decoded records, emitted records, filtering
counts, and the invalid-record count. Each invalid-reason class prints only its
first record as a bounded diagnostic. BAM header, BGZF/framing, record-decode,
truncation, and output-write errors always fail because the reader cannot
safely resynchronize. A scan that encounters invalid candidate records but
emits no valid record also fails; an input containing only policy-filtered
unmapped/secondary/supplementary/low-MAPQ records may legitimately emit an
empty file. Conversion is streamed, and a failure leaves the previous BED
destination untouched.

### `trackcluster gff2bigg`

Convert GFF3 or GTF transcript annotations to a validated, deterministically
sorted TrackCluster reference BED12+8 catalog.

Example:

```bash
trackcluster gff2bigg \
  --gff annotation.gff3 \
  --out reference.bed \
  --input-format gff3 \
  --key ID
```

Flags and defaults:

- `--gff/-i` (required; alias `--input`): input GFF3 or GTF annotation.
- `--out/-o` (alias `--output`, default `bigg.bed`): output BED12+8 text.
- `--key/-k` (alias `--gene-key`, default `ID`): attribute on GFF3 `gene`
  rows used as the output gene label. Graph relationships continue to use
  canonical `ID`/`Parent`; if the requested attribute is absent, `ID` or
  `gene_id` is used.
- `--input-format` (default `auto`): `auto`, `gff3`, or `gtf`. Auto mode
  detects `key=value` versus `key "value"` attribute syntax per data row.
- `--invalid-record-policy` (default `skip`): quarantine safely attributable
  malformed rows or invalid transcript models; `fail` restores strict
  all-or-nothing parsing.
- `--rejected-records` (default `<out>.rejected.tsv`): escaped TSV audit of
  rejected source rows/models, including unambiguous JSON transcript-ID lists.

Model-bearing data rows use exactly nine tab-separated columns and valid
positive, one-based inclusive coordinates; the recovery exceptions for
identifiable models and unused features are described below. Blank/comment
lines are ignored, and parsing stops at `##FASTA`. GFF3 attributes are
percent-decoded; GTF quoted attributes are unescaped. `?` and `.` strands map
to unknown.

Only `exon` rows define BED blocks. GFF3 groups them by comma-separated
`Parent`, and every parent must resolve to a declared non-gene feature with a
unique `ID`; GTF groups exon-only or full models by `transcript_id`.
Transcript rows and exon-level `gene_id` attributes provide gene hints.
Multiple distinct hints are sorted and joined with `||`; missing gene
annotation is written as `none`. Duplicate exon intervals are collapsed. In
the default recovery mode, an invalid exon or graph/model violation is accepted
for recovery only when its transcript identity is known; the complete affected
model is then quarantined, so a bad exon can never silently shorten an emitted
transcript. Malformed non-model features that the converter does not use are
audited and ignored. A malformed model row with unknown ownership, an invalid
feature type, line/decompression I/O failure, an annotation without exons, or a
catalog in which every model is quarantined remains fatal. BED transcript spans
are derived from the outer exon bounds, independent of input order.

CDS, UTR, phase, feature score, and declared transcript span are not projected
into the current output. Each model therefore has score `100`, `itemRgb=0`,
`thickStart=thickEnd=0`, `name2=none`, `cdsStartStat=cdsEndStat=none`,
all exon frames `-1`, `type=isoform_anno`, and no sample/group. Output
transcript IDs are validated as reference IDs and sorted by structure before
writing. The audit TSV and BED are each published atomically, with the BED
published last as the conversion commit point; they are not a single
multi-file transaction. On success, stderr reports written transcripts,
rejected source records, and quarantined transcript models.

### `trackcluster rank-isoforms`

Rank multi-exon chains absent from the original guide for one
direct RNA library. Provide `--isoform`, `--counts`, `--reference`, `--genome`,
`--bam`, `--profile incomplete|complete` and `--out`. Optional `--review-bed`
exports one representative per chain in the high-recall tier. Use `--top-k K`
with that option for a fixed budget. `--features` exports all numeric inputs.
Use `--core-bed FILE` for the smaller shortlist calibrated for support by both
assays. Its scope is independent of `--top-k`. The default candidates come
from positive-count models. Adding `--rescue-bed FILE` also nominates
previously unreported whole chains directly from eligible BAM records.
The TSV flags their origin. The recovery BED contains every such nomination
and the original counts remain unchanged.

The ranked TSV always includes the full candidate set. Priority-v3 reports
the order within a tier separately from the retention criterion. It appends
nine fields after `core`, including `caution` and `terminal3`, and extends `--features` from
51 to 60 columns. Read by header name. A call such as `--review-bed top.bed
--top-k 1000` selects the first 1,000 rows if available, even when the review
tier is a different size. For the profile choices, evidence rules and model
limitations, see [Ranking](RANKING.md).

### `trackcluster export`

Export a strict BED12/bigGenePred transcript catalog to one or more
standards-oriented text formats. At least one output flag is required, and all
requested outputs are generated from the same parsed catalog.

```bash
trackcluster export \
  --input catalog.bed \
  --gtf catalog.gtf \
  --gff3 catalog.gff3 \
  --sqanti-input catalog.sqanti.tsv
```

Flags:

- `--input/-i` (required): input transcript catalog.
- `--gtf <PATH>`: GTF 2.2 transcript and exon features with `gene_id` and
  `transcript_id` attributes.
- `--gff3 <PATH>`: GFF3 `mRNA` and exon features with percent-encoded IDs.
- `--sqanti-input <PATH>`: `trackcluster-sqanti-input-v1` audit TSV with
  `isoform_id`, `gene_id`, chromosome, strand, summed exon length, and exon
  count.

GTF and GFF3 coordinates are converted from BED's zero-based, half-open form
to one-based, closed coordinates. `--sqanti-input` is an identity/geometry
audit table, not a SQANTI3 structural-classification result; the exported GTF
is the file to supply to SQANTI3 for that external analysis. See
[`INTERCHANGE.md`](INTERCHANGE.md#transcript-export) for the interchange
contract.

### `trackcluster flow`
Run the full pipeline as a single command:
1) `preparedir` (dedup + gene assignment into per-gene folders)
2) internal per-gene clustering (`clusterj` by default, or overlap-mode `cluster` with `--cluster-mode cluster`)
3) merge per-gene outputs into `<prefix>_isoform.bed` and `<prefix>_unused.bed`
4) `count` and `desc` on the merged isoforms
5) when `--manifest` is used: run per-sample `count-multi` outputs from the pooled isoforms
6) optionally aggregate Dorado/Nanopolish poly(A) tail estimates and normalized modification observations using the final unique mapping

Key flags:
- `--cluster-mode`: `clusterj` (default) or `cluster` (overlap/intersection mode)
- `--reads/-s`: reads BED (single-sample mode; mutually exclusive with `--manifest`)
- `--manifest`: sample manifest TSV for pooled clustering + per-sample usage
- `--reference/-r`: reference BED
- `--output-root/-o`: output directory (created if missing)
- `--prefix`: output prefix (used for merged outputs like `<prefix>_isoform.bed`)
- `--threads/-t`: number of worker threads (parallel across genes)
- `--sw-score`: Smith-Waterman cutoff for SL-supported 5' protection (flow
  default: `-1`, no SW/SL 5' signal in either cluster mode). Pass a
  non-negative cutoff such as `11` only when BED score is valid SL/SW 5'
  evidence. In overlap mode, the second pass protects a short read only when
  its score is at or above the cutoff, subject to the same-5' and equal-length
  representative merge rules below; with `-1`, ordinary short-read merging
  still runs. The separate direct `trackcluster cluster` command defaults to
  `11` for legacy compatibility. Unique assignment uses the same evidence: a
  read scoring above the cutoff stays with an isoform that starts at its 5'
  end. A recount reads the cutoff from the per-gene discovery records, so it
  need not be repeated.
- `--batch-size`, `--batch-rounds`: bounds for very large genes; in overlap mode these control iterative pre-merging rounds before the final two-pass overlap clustering
- `--name2-mode`: `coverage` (default), `full`, or `none` (controls isoform `name2` payload size; mapping TSVs are used for counting)
- `--platform-preset`: `generic` (default), `rna002`, or `rna004`. Presets seed junction correction, SL 5', and same-junction 3' defaults; explicit option values override the preset.
- `--junction-correction-offset` (default: `10`; `rna002`: `15`; `rna004`: `10`), `--junction-correction-min-support` (default: `5`): internal junction-site correction controls used by junction-mode clustering. Within the offset, a site below the minimum support is corrected to the nearest supported site of its own kind, intron start or intron end ([rule](behavior/cluster.md#which-site-a-boundary-is-corrected-to)); a whole intron below it is corrected to a better-supported one, and an intron with at least the minimum support is kept apart from other introns ([rule](behavior/cluster.md#introns-a-few-bases-apart)).
- `--sl-partial-5prime-offset` (default: `15`), `--sl-same-junction-5prime-offset` (default: `25`), `--sl-5prime-cluster-offset` (default: `15`), `--sl-5prime-min-support` (default: `2`): junction-mode SL 5' merge controls. `--sl-5prime-cluster-offset` is also the distance within which reads without SL evidence count as starting together when they start where the longer isoform has no exon; `--junction-correction-min-support` of them make an [alternative start](behavior/cluster.md#junction-mode-alternative-starts), and a start up to `--junction-correction-offset` before an exon still counts as inside it
- In overlap mode, `--sl-partial-5prime-offset` also allows structurally similar SL-supported reads of different lengths to merge within this biological 5' distance. Read containers must themselves meet the SL score cutoff and must not already be dropped; reference containers need no SL score. Similar equal-length reads retain their existing representative-selection rule. The resolved offset is recorded in per-gene manifests, including preset overrides.
- `--same-junction-3prime-offset` (default: `50`), `--3prime-cluster-offset` (default: active junction correction offset), `--3prime-min-support` (default: `5`): junction-mode same-junction 3' terminal retention controls. The reads of one splice chain are grouped into [3' end sites](behavior/cluster.md#junction-mode-end-sites): at least `--3prime-min-support` reads ending within `--3prime-cluster-offset` of one coordinate are a site, and every 3' end within `--same-junction-3prime-offset` of the coordinate most of them share ends there. A site is merged into an annotated isoform that ends within that offset of it, or kept as an isoform that ends where most of its reads end. A read that ends at no site joins the isoforms of the sites of its splice chain, even when it is longer than their reads. The SL 5' controls above group the reads with SL evidence the same way.
- Reads without introns use three of these offsets as end tolerances when they are merged as fragments: `--same-junction-3prime-offset` past a 3' end, as far as the spliced reads of an isoform end from where it ends, `--sl-partial-5prime-offset` before a 5' end, and `--junction-correction-offset` into the last intron of a spliced isoform. Unique counting lets a read without introns run as far past a 3' end, and takes the distance from the clustering of each gene. See [reads without introns](behavior/cluster.md#junction-mode-reads-without-introns).
- Junction-mode clustering retains supported same-junction 3' terminal
  clusters as isoforms. The minus-strand 3' end is on the lower-coordinate
  side, but an early stop has a higher `tx_start` than the full-length isoform.
- `--overlap-cutoff1`, `--overlap-cutoff2`, `--overlap-intron-weight`: overlap-mode controls used when `--cluster-mode cluster`
- `--prepare-fraction-read`, `--prepare-fraction-ref`: span-overlap thresholds that make a gene a candidate for a read. A read with at least half of its exonic bases in a transcript's exons is a candidate whatever these fractions are, so a short read inside an exon of a long gene is not lost. A read with several candidate genes is assigned to the one it matches best; see [`preparedir`](#trackcluster-preparedir).
- `--find-novel-genes`: opt-in second discovery pass for unmatched reads. Default: off.
  Available for whole-input `flow`, using either clustering algorithm. Requires
  both passes to complete without gene errors, so incomplete exclusion evidence
  cannot create false novel genes. Conflicts with `--count-only`; `flow-gene`
  rejects this option.
- `--novel-gene-min-reads N`: positive integer, default `5` when discovery is
  enabled; requires `--find-novel-genes`. The threshold applies to distinct
  deduplicated molecules in a merged locus and to discovered isoforms used for
  same-strand exclusion. Junction correction has its own support threshold.
- `--assignment-mode`: final counting mode, `unique` (default) or `fractional`; flow unique mode expands candidates within each gene folder, keeps the isoforms a read fits best by splice sites and 3' end (including retained 3' early-stop isoforms), and shares reads that fit several isoforms equally well in proportion to isoform abundance; see [how a read's isoform is chosen](PIPELINE.md#how-a-reads-isoform-is-chosen). Preparation gives each molecule to exactly one gene, so `.unique.tsv` holds one row per molecule. For tagged reads each sample has its own abundance fit and rounding. Modification aggregation also uses `<prefix>_assignment_evidence.tsv` to filter unresolved molecules. Gene folders assembled by hand that place one read under two genes are rejected in unique mode. A clustered read that is compatible with no isoform is not counted; it is listed with a reason in `<prefix>_unassigned_reads.tsv`.
- `--unique-assignment-junction-offset` (default: `15`, or with `--count-only` the value recorded for the run): maximum per-boundary difference for the ordered one-to-one intron matcher used by unique assignment. It is also the tolerance for read ends when clustered reads are assigned: an end may reach this far into an intron, and 5' ends this close together count as the same end. An overhang into an intron is weighed after the read's splice sites ([order](PIPELINE.md#how-a-reads-isoform-is-chosen)). `0` requires exact boundaries, no overhang, and the single nearest 5' end.
- `--unique-assignment-3prime-offset` (default: `30`, or with `--count-only` the value recorded for the run): when clustered reads are assigned, 3' ends within this distance of the nearest one count as the same end. Keep it below `--same-junction-3prime-offset` (`50`), the distance by which clustering requires two 3' ends of one splice chain to differ, so isoforms kept apart for their 3' ends are still told apart. Fixed-catalog counting (`--assign-against-catalog`) does not use it.
- `--polya-bam`: Dorado BAM carrying `pt:i` tags for single-sample flow.
- `--polya-nanopolish`: Nanopolish `polya` TSV for single-sample flow; lengths
  require `qc_tag=PASS`. This is mutually exclusive with `--polya-bam`.
  `--polya-sample` supplies the output sample label for either source
  (default: input filename stem).
- `--polya-manifest`: TSV with `sample` and `bam` or `nanopolish`, plus optional
  `group`, for pooled flow. Each sample supplies exactly one source path.
  It must contain exactly the samples in `--manifest`; groups come from that
  reads manifest. Poly(A) summaries require unique assignment and reject
  reads assigned to multiple distinct isoforms. See [poly(A) workflow](POLYA.md).
- `--mod-manifest`: optional normalized modification manifest. It requires
  manifest mode and `--assignment-mode unique`; modification aggregation runs
  after clustering/count artifacts have been published. Both eligibility profiles
  filter ambiguous or weak assignments before counting site coverage and calls.
- `--mod-analysis-threshold ASSAY=VALUE`: required once per assay when
  `--mod-manifest` is set. `--mod-eligibility-profile`,
  `--mod-min-covering`, `--mod-min-callable`,
  `--mod-min-candidate-rate`, `--mod-min-callable-rate`, and
  `--mod-min-read-join-rate` mirror `mod-aggregate`.
- `--mod-allow-low-global-join`: retain a sample/assay that fails the global
  read-join gate as ineligible rows instead of aborting. The former
  `--mod-allow-low-join` spelling remains an alias. Site-local observation
  assignment rates are emitted as audit-only QC.
- `--mod-contrasts`: optional explicit contrast specification processed after
  the modification design table is written.
- `--emit-pooled-reads`: when using `--manifest`, also write `<prefix>_pooled_reads.bed`
- `--max-reads-per-gene` (default: `5000`; set `0` to disable),
  `--downsample-gene <BIOLOGICAL_GENE_ID>` (repeatable),
  `--downsample-seed`: per-gene downsampling (writes
  `clusterj_batch_downsample.tsv` or `cluster_batch_downsample.tsv` and scales
  counts). Preparation gives each molecule to one gene, so sampling one gene
  does not affect another. As a safeguard for gene folders assembled by hand,
  final flow/count-only processing still rejects a molecule found in more than
  one selected gene when any of those genes was actually downsampled.
- `--force`: rebuild every per-gene result (otherwise only exact, hash-verified `run.json` results are reused); cannot be combined with `--count-only`
- `--invalid-read-policy`: `skip` (default) excludes only an individual malformed read track or a read track with an empty ID and records it in a rejected-read TSV; `fail` restores strict read parsing and fails the enclosing stage on the first invalid read track.
- `--strict-gene-errors`: restore all-or-nothing behavior. By default, gene-local failures are written to the batch error report, excluded from downstream inputs, and verified genes continue through merge/count/description.
- `--count-only`: reuse existing per-gene outputs and run only merge, unique/fractional count, multi-sample count, and desc outputs. `--unique-assignment-junction-offset` and `--unique-assignment-3prime-offset` keep the values the run was made with, unless they are given.
- `--heartbeat-seconds`, `--heartbeat-top`: periodic status line (and which gene(s) are currently in-flight when progress is not moving)

Outputs (under `--output-root`):
- `<prefix>_gene.txt` (biological gene IDs selected during preparation)
- `<prefix>_dedup.bed`
- `<prefix>_novel.bed`
- `<prefix>_gene_paths.tsv` (versioned biological gene ID to filesystem-key mapping)
- `<prefix>_isoform.bed`
- `<prefix>_unused.bed`
- `<prefix>_read_to_isoform.tsv`
- `<prefix>_read_to_isoform.unique.tsv` (unique assignment mode only; exact selected mapping used for final counts)
- `<prefix>_unassigned_reads.tsv` (unique mode; clustered reads that fit no isoform, each with a reason, so they are not counted; see [FORMATS](FORMATS.md#clustered-reads-that-fit-no-isoform-prefix_unassigned_readstsv))
- `<prefix>_shared_reads.tsv` (unique mode; assigned reads that fit several isoforms equally well and were shared among them; see [FORMATS](FORMATS.md#reads-shared-among-isoforms-prefix_shared_readstsv))
- `<prefix>_gene_id_ties.tsv` (each read resolved by gene ID and the tied genes)
- `<prefix>_assignment_evidence.tsv` (unique mode, one row per assigned read)
- `<prefix>_unique_assignment.provenance.tsv` (unique mode, effective matching options, abundance scope and assignment evidence hash)
- `<prefix>_isoform_count.csv`
- `<prefix>_desc.txt`, `<prefix>_class4.txt`, `<prefix>_class12.txt`, `<prefix>_fusion.txt` (isoforms compared with the annotation of their gene; in junction mode an isoform kept for a splice site a few bases from an annotated one is an alternative splice site, and `_class12.txt` leaves out isoforms that are no Figure 2 event, which the log reports; see [`behavior/desc.md`](behavior/desc.md))
- `clusterj_batch_summary.txt` / `cluster_batch_summary.txt`; the matching
  `*_errors.txt` exists only when the run records errors
- `clusterj_batch_gene_paths.tsv` / `cluster_batch_gene_paths.tsv`
- `clusterj_batch_downsample.tsv` / `cluster_batch_downsample.tsv` (only when downsampling occurs)
- `<gene-path-key>/run.json` (versioned per-gene request, tool, seed, and output-integrity manifest)
- `<gene-path-key>/rejected_reads.tsv` (read tracks rejected while loading that gene; header-only when none are rejected)
- `<prefix>_rejected_reads.tsv` (read tracks rejected during preparation, before gene assignment)
- `<prefix>_pooled_reads.bed` (manifest mode + `--emit-pooled-reads`)
- `<prefix>.isoform_count.csv` (manifest mode only; aggregate counts derived from the per-sample matrix)
- `<prefix>.isoform_usage.long.tsv` (manifest mode only)
- `<prefix>.isoform_counts.matrix.tsv` (manifest mode only)
- `<prefix>.isoform_usage.group.tsv` (manifest mode only; when at least one sample has a non-empty `group`)
- `<prefix>.isoform_polya.tsv`, `<prefix>.read_polya.tsv`, and
  `<prefix>.polya_qc.tsv` (when poly(A) input is supplied)
- `<prefix>.mod_join_qc.tsv`, `<prefix>.mod_site_join_qc.tsv`, `<prefix>.mod_excluded_reads.tsv`,
  `<prefix>.isoform_mod_sites.tsv`, and `<prefix>.isoform_mod_design.tsv`
  (manifest mode + `--mod-manifest`)
- `<prefix>.isoform_mod_contrasts.tsv` (`--mod-contrasts`)

With `--find-novel-genes`, additional outputs are:

- `<prefix>_novel_loci.tsv`: candidate spans, molecule support, selected-read
  counts and filtering reasons (`retained`, `low_support`, `unknown_strand`,
  `supported_isoform_overlap`, `no_selected_reads`).
- `<prefix>_novel_regions.bed`: retained `region_mark` records, used only to
  delimit clustering. They are not real transcripts and never enter counts.
- `<prefix>_novel_unused.bed`: unmatched reads excluded before clustering;
  also included in the merged `_unused.bed`. Reads rejected by clustering
  itself are in their per-gene and merged unused outputs.
- `<prefix>_novel_discovery.json` records selection settings, selected gene IDs,
  tool identity, artifact hashes and the completed run hash of every selected gene.
  Recount verifies these against the current gene directories and retained region marks.
  Run discovery again to upgrade a version 1 selection.
- `<prefix>_isoform_novel.bed`: read-derived isoforms from the retained novel
  genes; these also appear in the main `_isoform.bed` and all final counts.
  In the description files they have `reference_id` `none`, class4
  `no_reference` and class12 `novel_gene`
  ([details](behavior/desc.md#isoforms-of-a-gene-without-a-reference)).

`_novel.bed` remains the original unmatched-read snapshot. `_gene.txt` and
`_gene_paths.tsv` include both annotated and discovered genes. Recount with
`--count-only` without the discovery flag; it reuses the recorded selection.
A fresh run without the flag removes previous novel-discovery reports and
selects only the current annotated genes, even if old novel folders remain.

#### Platform presets and SL/no-SL data

`--platform-preset` changes only the junction correction, SL 5', and same-junction 3' merge/protection defaults. The junction-mode `--sw-score` default remains `-1` for all presets; pass `--sw-score 11` when the BED score should be used as valid SL/SW 5' evidence.
Junction min support is weighted site support: read sites contribute `1`, reference sites contribute `5`.

| Preset | Recommended use | Junction correction offset | Junction min support | SL partial 5' offset | SL same-junction 5' offset | SL 5' cluster offset | SL min support | 3' same-junction offset | 3' cluster offset | 3' min support |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `generic` | Default; conservative setting for mixed or unknown platforms | `10` | `5` | `15` | `25` | `15` | `2` | `50` | `10` | `5` |
| `rna002` | RNA002 direct RNA reads; more tolerant of junction and 5' end wobble | `15` | `5` | `20` | `25` | `20` | `2` | `50` | `15` | `5` |
| `rna004` | RNA004 direct RNA reads; use the conservative/default cutoffs | `10` | `5` | `15` | `25` | `15` | `2` | `50` | `10` | `5` |

SL information is optional. With the default `--sw-score -1`, all reads are treated as non-SL-supported and ordinary junction correction/truncation merging still runs. When `--sw-score` is non-negative, only reads whose BED score is greater than the cutoff receive SL-cluster protection as alternative 5' isoforms. For no-SL datasets, including human data where BED score is MAPQ or another non-SL value, keep `--sw-score -1`. For SL/SW-scored datasets, pass an explicit cutoff such as `--sw-score 11` together with the appropriate platform preset.

Same-junction 3' terminal clusters with nearby read support are retained as
isoforms independently of SL evidence. By default, at least `5` reads within
the active junction correction offset protect an original 3' endpoint from
targets more than `50` bp away, and from read targets without their own minimum
3' support. Merged evidence keeps its original coordinates, so intermediate
representatives cannot bypass this limit. The rule is strand-aware: on minus-strand
transcripts the 3' end is the lower-coordinate side, but a 3' early stop
truncates that side and therefore has a higher `tx_start` (a higher genomic
terminal boundary) than the full-length isoform.

Example:
```bash
trackcluster flow \
  --reads reads.bed \
  --reference ref.bed \
  --output-root out \
  --prefix sample \
  --threads 8
```

Overlap-mode example:
```bash
trackcluster flow \
  --cluster-mode cluster \
  --reads reads.bed \
  --reference ref.bed \
  --output-root out \
  --prefix sample \
  --sw-score 11 \
  --batch-size 500 \
  --batch-rounds 100
```

Manifest example:
```tsv
sample	group	reads
S1	control	S1.reads.bed
S2	treated	S2.reads.bed
```

Manifest-mode example:
```bash
trackcluster flow \
  --manifest samples.tsv \
  --reference ref.bed \
  --output-root out \
  --prefix pooled
```

Manifest mode with normalized modification observations:
```bash
trackcluster flow \
  --manifest samples.tsv \
  --reference ref.bed \
  --output-root out \
  --prefix pooled \
  --mod-manifest mod_samples.tsv \
  --mod-analysis-threshold dorado_rna004_m6a=0.5
```

If modification aggregation or contrast calculation fails, `flow` returns an
error but leaves the already completed clustering and count artifacts intact.

Count-only rerun example:
```bash
trackcluster flow \
  --count-only \
  --reference ref.bed \
  --output-root out \
  --prefix sample
```

`--count-only` expects completed per-gene output folders under `--output-root`. It uses the prefix-scoped `<prefix>_gene.txt` and `<prefix>_gene_paths.tsv` metadata when present. For a standalone `clusterj_batch` tree that has no prefix-scoped metadata, it uses the versioned `clusterj_batch_gene_paths.tsv` (or `cluster_batch_gene_paths.tsv` for overlap mode); it never infers the active gene set from stale directories. Per-gene directories and filenames use encoded path keys, while reports retain the biological gene ID. Gene IDs are limited to 4096 UTF-8 bytes and reject path separators, absolute paths, `.`/`..`, and control characters. Before publishing any merged output, count-only verifies every selected gene's `run.json`, prepared-input hashes, cluster mode and tool identity, and all output hashes, sizes, and record counts. Missing, legacy, modified, or incomplete per-gene results fail the command; rerun the producing flow or batch command to rebuild them. In unique assignment mode, it selects reads directly from each verified gene folder using the key-based nano BED, per-gene isoform BED, and read-to-isoform TSV. Add `--manifest samples.tsv` to a count-only rerun when you need manifest-mode `*.isoform_usage.*` outputs regenerated.

### `trackcluster flow-gene`

Run the shared flow for one gene defined by `--reference gene.bigg`. The file
must contain nonempty BED12/bigGenePred text, unique transcript IDs, and a
single chromosome and known strand. Binary bigBed and BED3/BED6 are not inputs.
Missing gene metadata is normalized to one stable local label; conflicting
gene IDs require an explicit `--gene-label`. This flag sets a label and does
not perform a name lookup. All downstream stages use the normalized copy.

The command shares `flow` scientific options and defaults, with these changes:

| Option | Single-gene behavior |
| --- | --- |
| `--gene-label <LABEL>` | Optional single analysis label; no `A\|\|B` values. |
| `--selection-provenance <PATH>` | Validate reads/manifest snapshots against a completed selection JSON from an earlier run; incompatible with count-only. |
| `--threads` | Accepted and recorded; effective clustering workers remain 1. |
| `--strict-gene-errors` | Normal single-gene execution already fails on gene errors; explicitly combining this flag with count-only is rejected. |
| `--downsample-gene`, `--emit-pooled-reads` | Rejected. Use the read cap and selected-read snapshots. |
| `--max-reads-per-gene` | Same 5,000 default as flow; use `0` for comparisons without sampling. |
| `--unique-assignment-junction-offset`, `--unique-assignment-3prime-offset` | Not recorded for the run. With `--count-only`, one that is not given is `15` or `30`; `count --output-root` on the folder does the same. |

Selection scans each complete read input twice. For candidate read IDs it
retains the alignment with the longest summed exon length across the entire
sample, including other chromosomes; ties keep the first source alignment.
Only the winner is tested against individual reference transcripts using the
shared `0.01` read and `0.05` reference span-overlap defaults, or the exon test
of [`preparedir`](#trackcluster-preparedir): at least half of the read's exonic
bases in the transcript's exons. Unknown-strand reads do not
match. Selected structures are never cropped, and multiple reference hits do
not multiply counts. The two scans must have identical SHA-256 fingerprints.

Outputs include `<prefix>_selection.tsv`, `<prefix>_selection.json`, and the
usual normalized per-gene `_gff.bed` and pre-sampling `_nano.bed`. Manifest mode
also writes `<prefix>_selected_reads/<ordinal>-<sample-key>.bed` with original read IDs
and `<prefix>_selected_samples.tsv`; empty samples retain empty files. There
are no whole-input `_dedup.bed`, `_novel.bed` or `_pooled_reads.bed` copies.

Snapshots with `--selection-provenance` require the recorded sample/group
identities, file hashes, individual reference spans and parsing policy.
Each overlap threshold must stay the same or increase. Changing reference
spans or loosening a threshold requires complete reads. So does a selection
written before the exon test existed (`selection_policy`
`global_longest_first_span_overlap_v1`): its snapshot lacks the short reads
that test admits. Use an output root
outside the previous output tree. Equivalence is to the recorded historical
source, whose current contents are not rescanned. Without provenance, reads
are simply the supplied dataset, with no historical equivalence claim.

`--count-only` verifies completed selection and discovery artifacts and
replays saved discovery settings. Omitted CLI defaults do not replace the
saved preset. Explicit conflicting discovery options fail; assignment and
modification options can change downstream. Keep the reference and, for
manifest runs, a matching sample manifest. Source read contents are not read
or hashed. All-zero selection writes diagnostics and fails before clustering.

Modification inputs still require `--manifest`, unique assignment and one
explicit threshold per assay. Observations are streamed and retained within
the union of all pre-sampling selected-read spans. Every observation at a
retained site remains in site QC, including reads without assignments.
Coverage BAMs retain every final assigned molecule, including reads without
calls; sources still undergo sequential scans. QC makes its local input scope
explicit. Zero-assignment samples report `no_assigned_reads` and `NA` read join
rate. Samples with only excluded reads report `no_retained_reads`.
A single-gene reference cannot reveal ambiguity with genes outside that
reference. The assignment check is local to the supplied models. Scope,
selection hashes and `<prefix>.mod_region_filter.tsv` belong to the published
modification generation. See [schemas](FORMATS.md#single-gene-selection-and-modification-scope)
and the [tutorial](PIPELINE.md#single-gene-analysis-flow-gene).

### `trackcluster polya-aggregate`

Summarize Dorado's per-read `pt:i` tail lengths or Nanopolish `polya` TSV
results against an existing isoform catalog and a globally unique final
read-to-isoform mapping:

```bash
trackcluster polya-aggregate \
  --bam sample.dorado.bam --sample S1 \
  --isoforms out/sample_isoform.bed \
  --read-to-isoform out/sample_read_to_isoform.unique.tsv \
  --out out/sample
```

For Nanopolish, replace `--bam sample.dorado.bam` with
`--nanopolish polya_results.tsv`. Single-sample mode requires `--sample`,
uses exact source read names and accepts an optional `--group`.
Alternatively, `--polya-manifest polya.tsv` reads `sample`, a `bam` or
`nanopolish` source column, and optional `group`. Both source columns can be
present, with exactly one nonempty/non-`NA` path per sample. Pooled mapping
IDs must be `sample::original_read_id`. Source paths are relative to the
manifest. `--out` (alias `--out-prefix`) emits
`.isoform_polya.tsv`, `.read_polya.tsv`, and `.polya_qc.tsv`.

Positive `pt:i` estimates contribute once per assigned molecule. Dorado `-1`
and `0`, missing tags, and assigned reads absent from the BAM are audited
separately and excluded from length statistics. The isoform table contains
valid-read counts, mean, median, quartiles, range and sample standard deviation;
zero-read catalog isoforms have `NA` lengths. Primary unmapped records are
allowed; secondary and supplementary alignments are ignored. Conflicting
primary estimates, noninteger tags and ambiguous mappings fail validation.

Nanopolish requires header columns `readname,polya_length,qc_tag`, in any
order, or headerless standard ten-column output. Only `qc_tag=PASS` supplies
finite, non-negative lengths; fractional and zero values are retained.
Other QC results and absent reads have separate failure/missing counters.
Agreeing PASS rows count once per read, PASS takes precedence over failed-QC
rows, and conflicting PASS lengths fail validation. Output tables append
caller and Nanopolish audit fields after the original Dorado columns.

See [poly(A) workflow](POLYA.md) for pooled and flow examples and
[formats](FORMATS.md#isoform-level-polya-formats) for column definitions.

### `trackcluster mod-import-m6anet`
Normalize m6Anet RNA002 read probabilities and project exact transcript
coordinates through a matching GTF/GFF annotation:

```bash
trackcluster mod-import-m6anet \
  --sample S1 \
  --assay-id m6anet_hct116_rna002 \
  --model-id HCT116_RNA002 \
  --indiv data.indiv_proba.csv.gz \
  --data-info data.info \
  --site-proba data.site_proba.csv.gz \
  --read-map read_index_to_read_id.tsv \
  --reference matching_annotation.gtf \
  --min-reads 20 \
  --out S1.mod
```

`--read-map` has the exact header `read_index<TAB>read_id`. `read_index` is an
opaque source token rather than an integer; this preserves m6Anet multi-input
identifiers such as `966210_0`. Raw read IDs are prefixed as
`<sample>::<read_id>`; already prefixed IDs must match `--sample`.
Transcript IDs, including versions, must match the annotation exactly.
`data.site_proba` is optional QC only and never supplies read observations.
`--candidate-rule` is a 3–31 base odd-length IUPAC motif (default `DRACH`), is
case-normalized, and must contain `A` at its center. When `data.site_proba` is
present, each reported concrete k-mer must match this motif.
Before parsing a genome-wide GTF/GFF, the importer scans the m6Anet tables for
the required transcript IDs and materializes only those transcripts (plus
same-stable-ID versions needed for a precise mismatch diagnostic).
`projection_transcripts_loaded` records the resulting catalog size in import
QC.
Known read-threshold presets are `0.033379376` for `HCT116_RNA002` and
`0.0032978046219796` for `arabidopsis_RNA002`; override the source cross-check
with `--read-probability-threshold`. The final hard-call threshold is still an
explicit `mod-aggregate --analysis-threshold` setting.

### `trackcluster mod-import-dorado`
Decode one modification code from a primary genome-aligned Dorado/modBAM:

```bash
trackcluster mod-import-dorado \
  --sample S1 \
  --assay-id dorado_rna004_m6a \
  --bam calls.aligned.bam \
  --mod-code A+a \
  --model-id rna004_m6a_model \
  --chemistry RNA004 \
  --caller-version 2.0.0 \
  --candidate-rule all-target-canonical-bases \
  --source-emission-threshold 0.05 \
  --out S1.mod
```

The importer validates `MM`/`ML`/`MN`, consumes every ML value before target
filtering, projects `M/=/X/I/D/N/S/H/P`, and excludes secondary,
supplementary, and unmapped records. The candidate rule may be
`all-target-canonical-bases` or an odd-length centered IUPAC DNA motif of 3–31
bases, such as `DRACH`; the motif center must be the target canonical base.
Motifs are matched on the as-sequenced read orientation (including reverse BAM
records), ambiguity in a read base does not create a candidate, and an explicit
target call outside the declared motif is rejected. Motif observations carry
the normalized motif in `context`.

Before decoding observations, the importer scans the mapped primary records
passing `--min-mapq` to identify their actual `RG`/`PG` sources. It follows read
or read-group program links through `PP`, or uses the sole unambiguous Dorado
caller when no program link exists. Dorado `basecaller`/`duplex` records provide
caller versions; aligner, trim, and demux versions do not. The model is checked
against explicit `--modified-bases-models` (or singular model) arguments and
`modbase_models` in each used read group's `DS`. Unused read groups cannot supply
or contradict evidence. Broken program chains, unknown read groups, source
conflicts, and malformed source tags fail before outputs are written. Source
identity errors remain fatal with `--invalid-record-policy skip`.

Metadata and import QC retain the `verified_from_pg` status token for verified
caller/model/emission semantics, including linked read-group evidence. Every
used source must support verification; unrelated records cannot supply missing
fields. Incomplete evidence remains `user_declared` or `unavailable`, and strict
aggregation keeps those rows ineligible. Optional `dorado_provenance` metadata
records the canonical header hash, checked record and read-group counts, caller
program IDs, model evidence locations, and emission policy. The importer reads
the BAM twice and rejects a size or modification-time change between passes.

An explicit source threshold is normally recovered from the calling `CL`.
One narrowly audited exception is Dorado `1.3.0` (including build suffixes),
`rna004_130bps_sup@v5.2.0_m6A_DRACH@v1`, RNA004, `A+a`, and `DRACH`:
[Dorado's motif encoder](https://github.com/nanoporetech/dorado/blob/6ea40018974f30d436122f17e422bdc55d8d7945/dorado/modbase/ModBaseContext.cpp#L115)
emits motif candidates without probability filtering. Verified sources with
this tuple receive `emission_policy=not_applicable_motif` and a null effective
`source_emission_threshold`; any command threshold is retained only as evidence.
Do not supply a numeric threshold or `below-emission-threshold` override for
this case. Other versions/models do not inherit the exception merely from a
`DRACH` declaration. Missing probabilities remain unknown.

`.` or omitted skip flags become `implicit_below_emission_threshold`; `?`
becomes `unknown`. An emission threshold is required before low-probability
implicit rows can be represented by valid assay metadata.

The safe default `--question-mark-policy unknown` follows the SAM
specification. For a known threshold-sparse Dorado source that uses `?` for
threshold omissions, the user may explicitly pass:

```bash
--candidate-rule all-target-canonical-bases \
--source-emission-threshold 0.05 \
--question-mark-policy below-emission-threshold
```

That override requires a positive source threshold. With a motif rule, only
read bases matching that motif are expanded as omitted candidates; other
canonical bases are outside the declared universe. `--invalid-record-policy
skip` records malformed primary records (including candidate-rule mismatches)
and marks the candidate universe incomplete; fail is default.

Both importers atomically write `<out>.observations.tsv`, `<out>.assay.json`,
and `<out>.import_qc.tsv`. The current modBAM importer materializes and sorts
observations in memory; use a representative aligned subset for initial
genome-wide validation rather than a multi-million-read BAM.
See [MODIFICATION_VALIDATION.md](MODIFICATION_VALIDATION.md) for pinned m6Anet
and ONT public-data checks.

### `trackcluster mod-subsample`
Create synchronized low-coverage pseudo-sample inputs from one high-coverage
sample after final unique assignment:

```bash
trackcluster mod-subsample \
  --manifest samples.tsv \
  --read-to-isoform out/pooled_read_to_isoform.unique.tsv \
  --mod-manifest mod_samples.tsv \
  --source-sample UHRR \
  --sample-prefix UHRR_low \
  --replicates 4 \
  --reads-per-sample 5000 \
  --mode disjoint \
  --seed 17 \
  --out-dir UHRR_low_inputs
```

The sampling unit is a source read molecule from the source sample's reads BED,
not an observation row or an already assigned/read-observation intersection.
Selected reads are synchronously materialized in reads BED, unique assignment,
normalized observations, and coverage BAM outputs. The command also carries
forward the source assignment evidence or legacy shared list with rewritten
sample IDs. It finds the same companions as `mod-aggregate` and accepts
`--assignment-evidence` (alias `--shared-reads`) for a custom filename. Selected observations
without an assignment are retained, so pseudo-sample join QC is not
artificially raised to 1. BAM records preserve their original order and
auxiliary tags, including `MM`/`ML`/`MN`.

`disjoint` is the default and assigns a source molecule to at most one
pseudo-sample. `independent` draws each pseudo-sample without replacement but
allows overlap between pseudo-samples. Both use versioned SHA-256 ranking and
are independent of BED and assignment input order. Normalized observations
must be in the canonical order emitted by the importers so they can be split
in one streaming pass.

The command publishes a complete new directory atomically. Its `samples.tsv`,
`mod_samples.tsv`, and `read_to_isoform.unique.tsv` can be passed directly to
`mod-aggregate`. Generated sample groups are intentionally empty; the original
group is retained only in `sample_provenance.tsv` and
`subsample_provenance.json`. These samples measure technical coverage
stability. They are not biological replicates, must not be used to increase
condition/interaction sample size, and modification counts are never
multiplied by a downsampling scale factor.

### `trackcluster mod-aggregate`
Join normalized observations to a final unique mapping:

```bash
trackcluster mod-aggregate \
  --manifest samples.tsv \
  --isoforms out/pooled_isoform.bed \
  --read-to-isoform out/pooled_read_to_isoform.unique.tsv \
  --mod-manifest mod_samples.tsv \
  --reference-fasta GRCh38.fa \
  --analysis-threshold dorado_rna004_m6a=0.5 \
  --eligibility-profile strict \
  --out out/modification
```

Keep `<prefix>_assignment_evidence.tsv` and the unique-assignment provenance
beside the flow mapping. The matching file in a pseudo-sample bundle is
`assignment_evidence.tsv`. Use `--assignment-evidence PATH` (alias
`--shared-reads`) for another location. Older runs with only a sibling
`<prefix>_shared_reads.tsv` are recognized. A recorded evidence hash must
match. With a bare two-column mapping, both profiles recheck fits from the
coverage BAM with default tolerances. Without either evidence or a BAM,
exploratory mode trusts a bare mapping.
See [assignment checks](FORMATS.md#assignment-evidence-for-modifications)
for the limits of each `assignment_basis`.

The command emits sample-level and genomic-site-level join QC, a per-read
exclusion list (`<out>.mod_excluded_reads.tsv`), a complete
sample/isoform/site audit table, and a comparison-ready integer-count design
table. It rejects fractional or conflicting assignments, incompatible assay
metadata, low read-ID join rates, and analysis thresholds below a source
emission threshold. `--reference-fasta` requires an adjacent samtools-compatible
`.fai`; strand-oriented canonical-base mismatches remain in audit output as
`reference_base_mismatch` but are not callable. When a modification
manifest row supplies `coverage_bam`, mapped primary alignments are joined by
sample-tagged query name and CIGAR `M`/`=`/`X` blocks provide exact genomic-base
coverage. Every uniquely assigned molecule for that sample must be present;
duplicate primary names or mismatched chromosome/strand assignments fail.
Without a coverage BAM, `n_covering=NA` and `coverage_basis=unavailable`.
The default `--eligibility-profile exploratory` requires at least one
retained callable observation by default. In either profile the primary
fraction, intervals and design table use retained molecules only.
`all_assigned_mod_fraction` is a descriptive sensitivity check.
`n_tied_*` counts all compatible shared reads regardless of expression
allocation when the alternatives are known. With exact BAM coverage,
`sensitivity_low` and `sensitivity_high` give the extreme contributions
of those reads and missing observations. For
comparison-ready evidence, `strict` additionally requires exact coverage,
FASTA validation, verified Dorado caller/model/emission semantics from the
actual read sources (including the audited motif exception), `n_covering >= 20`,
`n_callable >= 10`, `candidate_rate >= 0.8`, and `callable_rate >= 0.8` by
default. All four numeric guardrails are configurable and should be calibrated
for the caller, model, chemistry, and benchmark data rather than treated as
universal biological cutoffs. The global join gate applies `--min-read-join-rate` to the original
assigned set and again to the retained set if nonempty. Observation reads that never received an assignment remain in
`unknown_read` and do not fail that gate. Raw global and site-local observation
assignment rates still include those rows for audit, but the site-local rate is
not an eligibility gate because caller files can retain reads intentionally
removed by clustering downsampling. `--allow-low-global-join` retains a failing
global sample/assay as ineligible rows. The old `--allow-low-join` spelling
remains an alias.

Standalone aggregation publishes the five flat TSVs atomically per file. When
invoked by `flow`, outputs are first completed and hash-verified in
`<prefix>.mod.generations/<run_id>/`; `<prefix>.mod.current.json` is published
last as the authoritative generation pointer. A failed rerun invalidates that
pointer, so any surviving flat compatibility files are stale and are rejected
by `mod-site-summary` and `mod-contrast`. Standalone `mod-aggregate` rejects an
`--out` prefix already marked as flow-managed; choose a different prefix or
rerun `flow` so the current pointer cannot disagree with replaced flat files.

### `trackcluster mod-site-summary`
Reduce one or more complete site tables to a deterministic genomic-site
inventory:

```bash
trackcluster mod-site-summary \
  --sites GAPDH.isoform_mod_sites.tsv \
  --sites ACTB.isoform_mod_sites.tsv \
  --out out/all_genes
```

The command streams the current 48-column site table, the previous
31-column table and the v0.3.0 27-column table. Only 27-column rows
default to `eligibility_profile=exploratory`. Older rows retain their
original eligibility. The summary has a dedicated
`n_isoforms_unresolved_assignment` column. It writes
`<out>.mod_site_summary.tsv` and reports how many catalog isoforms are present,
eligible, absent, context dependent, reference-base mismatched, or ineligible
for each dedicated eligibility reason at
`(assay, sample, gene, site, mod_code)`. `n_isoforms_other_ineligible` is
reserved for future or unknown reasons. A
`shared_eligible` state requires at least two eligible isoforms. Input row keys
must be unique across all supplied files.

### `trackcluster mod-contrast`
Calculate effect-only shared-site contrasts from an explicit nine-column
contrast specification:

```bash
trackcluster mod-contrast \
  --design out/modification.isoform_mod_design.tsv \
  --contrasts contrasts.tsv \
  --out out/effects
```

Supported types are `isoform_effect`, `condition_effect`, and
`isoform_condition_interaction`. V1 does not claim replicate-level inference:
`p_value` and `q_value` are always `NA`. Exact schemas and denominator rules
are in [FORMATS.md](FORMATS.md#isoform-level-modification-formats).

### `trackcluster preparedir`
Split one reads BED + one reference BED into per-gene folders.

`<prefix>_gene.txt` is published last as the prepared-generation commit marker.
If a late output error leaves it empty, rerun preparation; do not cluster or
count the incomplete tree.

When to use:
- For manual gene-batched mode before running `clusterj_batch`.
- Overlap-mode batching is not exposed as a separate `cluster_batch` binary; use `trackcluster flow --cluster-mode cluster` for that path.

Key flags:
- `--reads/-s`: reads BED
- `--reference/-r`: reference BED
- `--output-root/-o`: directory to create (gene folders written here)
- `--prefix`: prefix for summary outputs
- `--fraction-read`, `--fraction-ref`: span-overlap thresholds that make a gene a candidate for a read. A read with at least half of its exonic bases in a transcript's exons is a candidate whatever these fractions are.
- `--invalid-read-policy`: `skip` (default) omits only malformed/empty-ID read tracks and writes `<prefix>_rejected_reads.tsv`; `fail` stops preparation on the first such track.

Each read is written to one gene folder. When it is a candidate for
several same-strand genes, it goes to the gene sharing the most splice sites
with it (10 bp tolerance). Genes whose exons cover clearly less of the read are
dropped next; then the nearest annotated 3' end, the nearest 5' end, the most
exonic overlap and the smaller gene ID decide. The summary line reports
`multi_gene_reads` and `gene_id_ties`; see
[how a read's gene is chosen](PIPELINE.md#how-a-reads-gene-is-chosen).

Example:
```bash
trackcluster preparedir \
  --reads reads.bed \
  --reference ref.bed \
  --output-root tracktest \
  --prefix sample
```

### `trackcluster addgene`
Assign gene names to reads by overlap with reference and write `reads_gene.bed`.

Notes:
- Uses the default span thresholds and the exon test (same as `preparedir` defaults).
- Labels a read with every candidate gene, joined by `||`; `preparedir` and `flow` then keep one.
- If you need custom thresholds, use `preparedir` (it exposes them via flags).

Example:
```bash
trackcluster addgene \
  --reads reads.bed \
  --reference ref.bed \
  --out reads_gene.bed
```

### `trackcluster clusterj`
Junction-chain clustering (fast mode).

Outputs:
If `--out isoform.bed`, this command writes:
- `isoform.bed`: isoform BED
- `isoform.read_to_isoform.tsv`: read -> isoform mapping
- `isoform.unused.bed`: rare/filtered reads, including reads with a splice site that has no supported site of its kind within `--junction-correction-offset`
- `isoform.rejected_reads.tsv`: malformed/empty-ID read tracks excluded before clustering (header-only when none)

Key flags:
- `--reads/-s`, `--reference/-r`, `--out/-o`
- `--threads/-t`: number of worker threads
- `--sw-score`: Smith-Waterman cutoff for SL-supported 5' protection (default: `-1`, no SW/SL 5' signal; pass a non-negative cutoff such as `11` only when BED score is valid SL/SW 5' evidence)
- `--batch-size`, `--batch-rounds`: bounds for very large genes
- `--name2-mode`: `coverage` (default), `full`, or `none` (controls isoform `name2` payload size)
- `--platform-preset`: `generic` (default), `rna002`, or `rna004`. Presets seed junction correction, SL 5', and same-junction 3' defaults; explicit option values override the preset.
- `--junction-correction-offset` (default: `10`; `rna002`: `15`; `rna004`: `10`), `--junction-correction-min-support` (default: `5`): internal junction-site correction controls. This offset is separate from the SL/5' and 3' terminal merge/protection offsets. Within it, a site below the minimum support is corrected to the nearest supported site of its own kind, intron start or intron end ([rule](behavior/cluster.md#which-site-a-boundary-is-corrected-to)); a whole intron below it is corrected to a better-supported one, and an intron with at least the minimum support is kept apart from other introns ([rule](behavior/cluster.md#introns-a-few-bases-apart)).
- `--sl-partial-5prime-offset` (default: `15`), `--sl-same-junction-5prime-offset` (default: `25`), `--sl-5prime-cluster-offset` (default: `15`), `--sl-5prime-min-support` (default: `2`): SL 5' merge controls; the cluster offset, with `--junction-correction-min-support` and `--junction-correction-offset`, also decides [alternative starts](behavior/cluster.md#junction-mode-alternative-starts) without SL evidence
- `--same-junction-3prime-offset` (default: `50`), `--3prime-cluster-offset` (default: active junction correction offset), `--3prime-min-support` (default: `5`): same-junction 3' terminal retention controls
- `--invalid-read-policy`: `skip` (default) excludes only the invalid read track; `fail` restores strict parsing
- `--max-reads-per-locus` (default: `5000`; set `0` to disable): reservoir-sample each overlapping locus. Dropped reads are written to `unused.bed` and are **not** scaled back into counts. `flow`/`clusterj_batch` already cap per gene and do not apply this locus cap again.
- `--downsample-seed`: mixed with chrom, strand, and locus span for deterministic per-locus sampling
- `--heartbeat-seconds` (default: `60`; `0` disables), `--heartbeat-top`: periodic status while a chrom/strand partition is in flight

Performance note:
- 5' truncation collapsing uses a junction-suffix index. Reads without introns are merged after the spliced isoforms have their ends, as fragments of a longer read or of a spliced isoform's last exon ([rule](behavior/cluster.md#junction-mode-reads-without-introns)); a candidate index replaces all-pairs scans. Equal-length fuzzy same-junction compares zip within a first-junction window rather than a DP over every same-length pair; it applies to introns below the minimum support, while supported introns must match exactly. `--batch-size`/`--batch-rounds` still bound intermediate work; remaining tracks always receive one final full merge.
- `--max-reads-per-locus 0` disables the standalone cap for time, not only memory: a diverse single-exon locus can still run for a long time.
- SL-supported reads with enough nearby 5' support can be protected as alternative isoforms; singleton likely-degradation reads can still merge into compatible longer/reference tracks.
- Supported same-junction 3' terminal clusters are retained as isoforms and remain compatible with unique counting, which assigns a read to the isoform with the nearest 3' end among those with the same splicing (3' ends within `--unique-assignment-3prime-offset` count as equally near).
- SL/3' support is computed over the complete corrected locus before batching and remains fixed through all merge rounds, so a terminal cluster cannot lose support just because it crosses a batch boundary.
- Reads are merged from the best container down, an order defined by the transcripts and not by genomic position ([rule](behavior/cluster.md#junction-mode-merge-order)). The isoforms and the reads clustered with each do not depend on the strand of the gene, on `--batch-size` or on the order of the input. `--batch-size` and `--batch-rounds` bound memory only; `--batch-size 0` gives the same files.
- Exact same-structure reads are then coalesced with a stable SL-aware representative. Ordinary members do not add SL support. Protected 3' ends cannot be replaced by read containers without independent 3' support, and original protected 5'/3' coordinates constrain later merges to prevent gradual endpoint drift. See [terminal behavior](behavior/cluster.md#junction-mode-3-terminal-support).
- After the last merge, each read-derived isoform's ends are set to the coordinates most of its full-length reads share, except an end kept apart by SL or 3' support, which stays as clustering found it ([isoform ends](behavior/cluster.md#junction-mode-isoform-ends)); the reads in `read_to_isoform.tsv` are unchanged.

Example:
```bash
trackcluster clusterj \
  --reads reads.bed \
  --reference ref.bed \
  --out isoform.bed \
  --threads 16
```

### `trackcluster cluster`
Overlap-based clustering (slower, more permissive; intended to mimic the legacy two-round TrackCluster overlap/intersection path).

Outputs are the same as `clusterj`:
- isoform BED, mapping TSV, unused BED, and rejected-read TSV (derived from the `--out` prefix).

Key flags:
- `--reads/-s`, `--reference/-r`, `--out/-o`
- `--threads/-t`: number of worker threads
- `--batch-size`, `--batch-rounds`: optional overlap batching for large loci (`--batch-size 0` disables intermediate batching)
- `--sw-score`: Smith-Waterman cutoff for SL-supported 5' protection in pass 2 (default: `11`; set to `-1` to treat reads as having no SW 5' signal). Scores at or above the cutoff receive protection, subject to the representative merge rules below; with `-1`, ordinary short-read merging still runs.
- `--sl-partial-5prime-offset` (default: `15` bp): after passing the structural distance cutoff, SL-supported reads of different lengths may merge when biological 5' ends are within this distance (`tx_start` on plus, `tx_end` on minus). A read container must itself meet the SL score cutoff and remain live; a reference container needs no SL score. Similar equal-length read pairs retain the existing representative-selection rule even outside this window. `0` restricts the new exception to exact 5' ends.
- `--cutoff1`, `--cutoff2`: overlap pass 1 / pass 2 cutoffs (default: `0.05`, `0.01`)
- `--intron-weight`: intron contribution to the combined overlap distance (default: `0.5`)
- `--name2-mode`: `coverage` (default), `full`, or `none`
- `--invalid-read-policy`: `skip` (default) excludes only the invalid read track; `fail` restores strict parsing

Reads without SL evidence have BED score `0`, including current `bam2bigg`
output, so the default cutoff of `11` does not grant them SL protection.
For older converter output or other BED files that store MAPQ as score,
explicitly pass `--sw-score -1`; `cluster` cannot validate the score's source.

Behavior summary:
- Pass 1 uses the `ratio` distance (`1 - overlap / union_len`) with `--cutoff1`.
- Pass 2 uses the `ratio_short` distance (`1 - overlap / min_len`) with `--cutoff2`.
- Exon and intron distances are combined with `--intron-weight`.

Example:
```bash
trackcluster cluster \
  --reads reads.bed \
  --reference ref.bed \
  --out isoform.bed \
  --threads 8
```

### `trackcluster filter-isoforms`

Use the original transcript-oriented BAM to check **new intron chains** in a
single-library catalog. This optional step writes a selected BED and a TSV
with a decision for each input model. It leaves `flow` counts, memberships
and the original catalog unchanged. Use separate output paths outside the
managed flow directory.

```bash
trackcluster filter-isoforms --isoform run/sample_isoform.bed \
  --reference guide.bed --bam sample.bam --genome genome.fa \
  --out selected.bed --report decisions.tsv
```

Use the same genome, with a samtools-compatible `.fai`, and the same guide
as for discovery. Include read sequences in the BAM. FLAG 0x10 must give the
transcript strand. Each query may support only one primary alignment in the
tested chains. Duplicate-marked, QC-failed, unmapped, secondary,
supplementary and unknown-MAPQ records do not contribute. The default
`--min-mapq` is 30.

Unspliced models and exact annotated intron chains pass through, including
new endpoints on known chains. Their end accuracy is **not assessed** here.
For a spliced chain absent from the guide, the following rules apply.

| Reason for exclusion | Evidence required to pass |
| --- | --- |
| `low_chain_support` | At least `--min-chain-reads` (5) raw reads with the exact chromosome, strand and entire ordered intron chain, before correction |
| `low_end_support` | At least `--min-end-reads` (3) of those reads ending within 25 nt of this model's 3′ boundary |
| `noncanonical_junction` | Every intron absent from the guide must have GT–AG, GC–AG or AT–AC in transcript orientation |
| `weak_junction_flanks` | For each new intron, at least `--min-flank-reads` (2) and `--min-flank-fraction` (0.2) of exact-chain reads must match four consecutive genomic bases on each exonic side with no intervening gap or clipping |
| `end_near_next_donor` | If the chain is a proper prefix of a longer annotated chain or a catalog chain meeting the raw support threshold, its 3′ end must be more than 20 nt from the next donor |
| `annotated_suffix_same_end` | A proper suffix of an annotated chain must end more than 25 nt from that longer transcript's 3′ end |
| `recurrent_splice_like_deletion` | A majority of exact-chain reads support a recurrent, internally flanked deletion at a strand-consistent splice motif |

The last rule requires at least four consecutive aligned bases on both
sides of the deletion. Deletions of at least 10 nt trigger a warning at
three or more identical observations constituting a strict majority.
For a 10–60 nt seed the audit also considers both boundaries within 3 nt.
The seed itself needs a canonical motif, at least two exact observations
and at least one third of the entire chain's reads. The group needs at least
three observations and a strict majority. Each qualifying observation is
a deletion of at least 10 nt. The report gives the zero-based half-open
seed interval and exact count in `suspect_deletions_0based`. The ranked TSV
also reports the neighborhood count. Either a genomic variant or a missed
intron can produce this warning. The filter leaves CIGAR and counts intact.

Prefix and suffix follow transcription on both strands. A chain made solely
of known introns still needs complete-chain and end support. Different reads
can support the flanks of different novel introns. A read can support the
end windows of multiple models. These numbers are evidence, not expression
counts.

The report preserves input order and lists all applicable reasons. A value
of `NA` means the check did not apply. Each selected BED row keeps its
existing metadata. For new abundance estimates, use `count` against the
selected catalog with `--assign-against-catalog`. Do not reuse a membership
table from the unfiltered catalog as a new assignment.

This conservative profile can exclude genuine alternative starts, retained
introns, noncanonical splicing and low-coverage structures. Inspect the
original catalog and the reasons before treating a missing model as a
biological absence. The evidence uses the input reads, so it is not
independent validation.

### `trackcluster refine-isoforms`

Use one library's native `--models` BED, unique `--assignments` TSV, original
`--bam`, indexed `--genome` and visible `--reference`. Write the derived
catalog and counts to a new `--out-dir`. Read `audit.json`, `changes.tsv`
and `decisions.tsv` to see which molecules or models changed. Optional
`--reassign-dropped 5` tests a 5 nt boundary tolerance. Local abundance
filtering is disabled by default.

### `trackcluster refine-guided`

Provide the original BED `--reads`, native `--models`, `--assignments` and a
new `--out-dir`. This alternative uses exact whole-chain support, with a
default minimum of two assigned molecules. Shared memberships are reported
separately. See [single-library refinement](REFINEMENT.md) for both workflows
and the limits on using derived counts with downstream assays.

### `trackcluster count`
Compute isoform counts directly against a fixed catalog, or recount an existing
`flow`/`clusterj-batch` output directory.

See the [direct-counting tutorial](COUNTING.md) for runnable bundled examples,
input preparation and expected results, and the
[output schemas](FORMATS.md#fixed-catalog-counting-outputs) for report fields.

To skip isoform discovery entirely, supply reads and the catalog:

```bash
trackcluster count \
  --reads reads.bed \
  --isoform catalog.bed \
  --assign-against-catalog \
  --out out/count.csv
```

`--assign-against-catalog` reads every molecule directly from `--reads`.
`--isoform` may be a reference catalog, an external BED12/bigGenePred file or a
previously discovered/filtered catalog. `--reference` is optional and is not
used for assignment in this mode. No new isoforms are discovered, no reads are
downsampled, and all catalog IDs are retained in the count CSV, including zeros.
Existing neighboring mappings and embedded `name2` memberships are ignored.
This mode requires `--assignment-mode unique` (the default) and cannot be
combined with `--read-to-isoform`, `--output-root` or `--prefix`. Of the
assignment options it takes `--unique-assignment-junction-offset` alone:
`--unique-assignment-3prime-offset`, `--same-junction-3prime-offset` and
`--sw-score` set how clustered reads are compared, which this mode does not
do, and are refused.

`--out` is the standalone count CSV filename (default `isoform_count.csv`).
Use its full spelling: `-o` means `--output-root` for `count` and cannot be used
as a shorthand for this output file. For single-sample reports, only the last
extension is replaced: `--out quant.v1.csv` writes
`quant.v1.read_to_isoform.tsv`, `quant.v1.assignment_stats.tsv`, and the other
reports with the same `quant.v1` stem.

For `--out out/count.csv`, it writes:

- `out/count.csv`: `gene,isoform_id,count`.
- `out/count.read_to_isoform.tsv`: selected pairs, without a header, usable by existing mapping consumers.
- `out/count.unassigned_reads.tsv`: `read_id`, `gene`, `reason`.
- `out/count.assignment_stats.tsv`: `metric`, `count`; input records, distinct reads, assigned reads and unassigned reads.
- `out/count.provenance.tsv`: effective junction tolerance and fixed-catalog policy.

#### Fixed-catalog assignment rules

1. Candidates overlap the read's genomic span on the same chromosome and
   strand, including exact matching of unknown strand (`.`). At least one
   exonic base must overlap. When both read and isoform have gene metadata,
   their gene sets must intersect (`GENEA||GENEB` is supported). Missing gene
   metadata leaves the search restricted by locus, strand and exon overlap.
2. Rank candidates lexicographically by fewer unmatched read introns, fewer
   unmatched catalog introns covered by the read, smaller sum of absolute
   start/end distances, smaller exonic symmetric difference within the read's
   span, and smaller exon-count difference within that span. Intron matching
   uses `--unique-assignment-junction-offset` (default `15` bp at each boundary)
   and ordered one-to-one matching; input coordinates are not modified.
3. Break remaining ties by lexicographically smallest isoform ID. Reference
   status, catalog support and old read memberships confer no preference.

Splice differences are penalties, not rejection criteria: every read with a
candidate gets exactly one assignment globally, including reads with extra
junctions and single-exon fragments of internal exons. This is nearest-catalog
quantification; a selected pair does not assert a perfect structural match.
Reads without candidates are reported with `no_candidate_locus`,
`strand_mismatch`, `gene_mismatch` or `no_exon_overlap`, according to the first
candidate filter that removes all candidates. Thus assigned plus unassigned
reads equals the number of distinct input read IDs.

Identical duplicate read alignments count once; conflicting alignments with
the same ID fail before outputs are published. Catalog IDs must be non-empty
and globally unique, and an empty catalog is rejected. Empty read files are
allowed and produce zero counts. Plain BED12 catalogs without gene metadata
use `none` in the gene column; use annotated bigGenePred catalogs for meaningful
within-gene usage tables.

#### Recount completed discovery outputs

For an existing discovery run, `--output-root` reruns unique assignment inside each
`<gene-path-key>/` folder using `<gene-path-key>_nano.bed`, the key-named
per-gene isoform BED, and `<gene-path-key>_read_to_isoform.tsv` before merged
counts are written.
When using manual `preparedir` -> `clusterj_batch`, use the same directory for
`clusterj_batch --input-root` and `--output-root` if you want to recount with
`trackcluster count --output-root`; a separate cluster output directory does not
contain `<gene-path-key>_nano.bed` unless you copy the prepared inputs there.

Input:
- `--output-root/-o`: existing output directory containing per-gene folders
- `--prefix`: prefix for merged outputs
- `--reference/-r`: reference BED
- `--cluster-mode`: `clusterj` (default) or `cluster`
- `--assignment-mode`: `unique` (default) or `fractional`
- `--unique-assignment-junction-offset` (default: the value recorded for the run): unique-assignment intron tolerance in bp
- `--unique-assignment-3prime-offset` (default: the value recorded for the run): distance within which 3' ends count as the same end when clustered reads are assigned
- How far a read without introns may run past a 3' end, and the SL score cutoff, come from the clustering recorded for each gene (`run.json`). `--same-junction-3prime-offset` and `--sw-score` cannot be combined with `--output-root`.

Output:
- `<prefix>_isoform.bed`
- `<prefix>_read_to_isoform.tsv`
- `<prefix>_read_to_isoform.unique.tsv` in unique mode
- `<prefix>_unassigned_reads.tsv` in unique mode
- `<prefix>_shared_reads.tsv` and `<prefix>_assignment_evidence.tsv` in unique mode
- `<prefix>_unique_assignment.provenance.tsv` in unique mode
- `<prefix>_isoform_count.csv`
- description files under `<prefix>_*`

Example:
```bash
trackcluster count \
  --reference ref.bed \
  --output-root out \
  --prefix sample
```

Legacy low-level mode can still count a standalone isoform BED. In this mode,
the selector sees the supplied BED/mapping as its full scope, so prefer
`--output-root` when continuing a per-gene cluster run. Unique mode also writes
`<out-stem>.provenance.tsv` next to `--out`; for example,
`--out isoform_count.csv` writes `isoform_count.provenance.tsv`. Fractional mode
does not emit that file and removes a stale unique-mode provenance file on a
successful rerun with the same `--out`.

This mode has no record of how the isoforms were clustered. Give these two
values in unique mode: otherwise reads that clustering placed can be left out
or counted with another isoform.

- `--same-junction-3prime-offset` (default: `50`): how far in bp a read without
  introns may run past an isoform's 3' end. Repeat the value the isoforms were
  clustered with.
- Pass the discovery cutoff with `--sw-score` (default `-1`, SL evidence disabled).
  The default `--cluster-mode clusterj` uses scores above the cutoff.
  Use `--cluster-mode cluster` with an overlap catalog to include scores equal to the cutoff.

`--unique-assignment-junction-offset` and `--unique-assignment-3prime-offset`
default to `15` and `30` here.

```bash
trackcluster count \
  --reads reads.bed \
  --reference ref.bed \
  --isoform isoform.bed \
  --read-to-isoform isoform.read_to_isoform.tsv \
  --out isoform_count.csv
```

Single-sample and aggregate count files are standards-compliant CSV with
columns `gene,isoform_id,count`. Novel catalog records use deterministic
`tc_novel_v1:` structural IDs. A repeated read label is one abundance molecule;
duplicate mapping rows are idempotent, while unique assignment rejects
conflicting structures bearing the same label.

### `trackcluster count-multi`
Compute per-sample isoform counts/proportions from a fixed or pooled isoform catalog using a sample manifest.

The [multi-sample tutorial](COUNTING.md#multiple-samples) includes a complete
manifest example and expected count matrix. In this command `--out/-o` is a
prefix; suffixes are appended without removing extensions or dots.

Input:
- `--manifest`: TSV with required columns `sample`, `reads`; optional `group`
- `--reference/-r`: reference BED (optional and unused with `--assign-against-catalog`)
- `--isoform/-i`: fixed catalog or pooled isoform BED (typically from `flow --manifest` or pooled `clusterj`)
- `--assign-against-catalog`: assign every manifest read directly against `--isoform`, without discovery or an old mapping; requires `unique` and conflicts with `--read-to-isoform`
- `--read-to-isoform`: mapping TSV for recount mode (recommended; required when isoform `name2` does not embed read IDs; auto-discovered when next to the isoform BED); not used with `--assign-against-catalog`
- `--assignment-mode`: `unique` (default) or `fractional`; recount mode assigns each read as discovery runs do for unique counting ([rules](PIPELINE.md#how-a-reads-isoform-is-chosen)) and splits mapped candidates for fractional counting. Fixed-catalog mode requires `unique` and uses the rules above.
- `--unique-assignment-junction-offset` (default: `15`): unique-assignment intron tolerance in bp
- `--unique-assignment-3prime-offset` (default: `30`): distance within which 3' ends count as the same end when clustered reads are assigned; cannot be combined with `--assign-against-catalog`, which does not compare 3' ends that way
- `--same-junction-3prime-offset` (default `50`) sets how far in bp a read without introns may run past an isoform's 3' end. `--sw-score` (default `-1`, SL evidence disabled) sets the SL score cutoff. Repeat the discovery values for unique assignment of clustered reads. Use `--cluster-mode cluster` for overlap clustering to include scores equal to the cutoff. The default `clusterj` uses scores above it.
- `--out/-o`: output prefix

Outputs (`--out <prefix>`):
- `<prefix>.isoform_count.csv` (aggregate counts derived from the per-sample matrix)
- `<prefix>.isoform_usage.long.tsv`
- `<prefix>.isoform_counts.matrix.tsv`
- `<prefix>.isoform_usage.group.tsv` (when at least one sample has a non-empty `group`)
- `<prefix>.unique_assignment.provenance.tsv` (unique mode)
- `<prefix>.read_to_isoform.tsv`, `<prefix>.unassigned_reads.tsv`, `<prefix>.assignment_stats.tsv` (with `--assign-against-catalog`)

Direct counting without discovery:

```bash
trackcluster count-multi \
  --manifest samples.tsv \
  --isoform catalog.bed \
  --assign-against-catalog \
  --out out/quant
```

The [fixed-catalog rules](#fixed-catalog-assignment-rules) apply to every sample.
Reads are identified as `sample::read` in mapping and unassigned outputs, so
identical read names in different samples remain distinct molecules. Empty
samples retain their zero-valued matrix columns. Reports cover all samples;
`input_records` includes identical duplicates while `total_reads` counts each
distinct tagged molecule once.

Aggregate count semantics:
- `count` is exactly the sum of the sample columns in `<prefix>.isoform_counts.matrix.tsv` for the same isoform.
- Columns are `gene,isoform_id,count` and identifiers are CSV escaped.

Long-table semantics:
- One row per `(gene, isoform, sample)` with non-zero count.
- `proportion` is within-gene usage for that `(gene, sample)`:
  `proportion = count / sum(count of all isoforms for the gene+sample)`.

Matrix-table semantics:
- Rows are `(gene, isoform)`.
- Columns are samples in manifest order.
- Missing isoforms in a sample appear as `0`.

Example:
```bash
trackcluster count-multi \
  --manifest samples.tsv \
  --reference ref.bed \
  --isoform pooled_isoform.bed \
  --read-to-isoform pooled_read_to_isoform.tsv \
  --out out/pooled
```

### `trackcluster desc`
Describe/classify isoforms vs reference, and detect fusions.

Outputs (`--out <prefix>`):
- `<prefix>_desc.txt`
- `<prefix>_class4.txt`
- `<prefix>_class12.txt`
- `<prefix>_fusion.txt`

Important:
- `desc` groups isoforms by gene name field. If your isoforms do not have gene names, run `addgene` (or use `flow` / the `preparedir` -> `clusterj_batch` workflow).
- `_class12.txt` follows the paper's Figure 2 contract: 11 novel-event labels plus `reference`, with a 5% summed-exon threshold for Extra/Missing UTR. The exact labels and the “later match overwrites earlier match” priority are documented in [`behavior/desc.md`](behavior/desc.md).
- An isoform whose gene has no record in the reference BED is written as `novel_gene` (class4 `no_reference`, `reference_id` `none`). An isoform that is no Figure 2 event has no `_class12.txt` row.
- `desc` compares splice boundaries within `--offset-bp`. `flow` in junction mode additionally treats a splice site a few bases from an annotated one as an alternative splice site, because clustering has already corrected stray sites; standalone `desc` does not.
- `--end-shift-bp` controls optional strand-aware text in `_desc.txt` only; it does not add or change Figure 2 `class12` categories.

Example:
```bash
trackcluster desc \
  --isoform isoform.bed \
  --reference ref.bed \
  --out sample
```

## `clusterj_batch`
Run `clusterj` per gene folder in parallel (optionally run `preparedir` first).

Scope:
- This binary is junction-mode only.
- For overlap-mode batched clustering, use `trackcluster flow --cluster-mode cluster` or `trackcluster cluster` directly on a single reads/reference pair.

Useful flags:
- `--gene-list <PATH>`: file containing one biological gene ID per line. It is
  required unless `--prepare-reads`, `--prepare-reference`, and
  `--prepare-prefix` are supplied in the same invocation. Blank lines and
  comments are ignored; entries are not directory names or encoded path keys.
  Batch mode never discovers arbitrary directories, so stale folders from an
  earlier preparation cannot silently enter a run.
- `--sw-score`: Smith-Waterman cutoff for SL-supported 5' protection (default: `-1`, no SW/SL 5' signal; pass a non-negative cutoff such as `11` only when BED score is valid SL/SW 5' evidence)
- `--batch-size`, `--batch-rounds`: bounds for very large genes
- `--name2-mode`: `coverage` (default), `full`, or `none` (controls isoform `name2` payload size)
- `--platform-preset`: `generic` (default), `rna002`, or `rna004`. Presets seed junction correction, SL 5', and same-junction 3' defaults; explicit option values override the preset.
- `--junction-correction-offset` (default: `10`; `rna002`: `15`; `rna004`: `10`), `--junction-correction-min-support` (default: `5`): internal junction-site correction controls. This offset is separate from the SL/5' and 3' terminal merge/protection offsets. Within it, a site below the minimum support is corrected to the nearest supported site of its own kind, intron start or intron end ([rule](behavior/cluster.md#which-site-a-boundary-is-corrected-to)); a whole intron below it is corrected to a better-supported one, and an intron with at least the minimum support is kept apart from other introns ([rule](behavior/cluster.md#introns-a-few-bases-apart)).
- `--sl-partial-5prime-offset` (default: `15`), `--sl-same-junction-5prime-offset` (default: `25`), `--sl-5prime-cluster-offset` (default: `15`), `--sl-5prime-min-support` (default: `2`): SL 5' merge controls; the cluster offset, with `--junction-correction-min-support` and `--junction-correction-offset`, also decides [alternative starts](behavior/cluster.md#junction-mode-alternative-starts) without SL evidence
- `--same-junction-3prime-offset` (default: `50`), `--3prime-cluster-offset` (default: active junction correction offset), `--3prime-min-support` (default: `5`): same-junction 3' terminal retention controls
- `--heartbeat-seconds`, `--heartbeat-top`: periodic status line (and which gene(s) are currently in-flight when progress is not moving)
- `--invalid-read-policy`: `skip` (default) excludes only malformed/empty-ID read tracks within each gene and writes `<gene-path-key>/rejected_reads.tsv`; `fail` restores strict per-gene read parsing.
- `--strict-gene-errors`: return nonzero after all genes finish if any gene failed. Without it, failures are reported and successful/verified genes remain available to downstream callers.
- `--max-reads-per-gene` (default: `5000`; set `0` to disable),
  `--downsample-gene <BIOLOGICAL_GENE_ID>` (repeatable),
  `--downsample-seed`: per-gene downsampling (writes
  `clusterj_batch_downsample.tsv`). `preparedir` never places a molecule in
  two genes. For gene folders assembled another way, a later
  `flow --count-only` or `count --output-root` refuses independently
  downsampled molecules that occur in more than one selected gene; disable
  downsampling for every affected gene.

Typical usage (after `preparedir`):
```bash
clusterj_batch \
  --input-root tracktest \
  --gene-list tracktest/sample_gene.txt \
  --output-root tracktest \
  --threads 8 \
  --force
```

`clusterj_batch` writes the active platform preset, junction correction settings, SL settings, and same-junction 3' settings into `clusterj_batch_summary.txt` for reproducibility.

Gene-local errors do not stop the default run. The summary uses `status\tpartial`, the detailed
diagnostics remain in `clusterj_batch_errors.txt`, and only genes with complete verified artifacts
are considered mergeable. `--strict-gene-errors` keeps the previous all-or-nothing exit behavior.
If every gene fails, or worker/output infrastructure fails, the command still exits nonzero because
no safe result exists. A downstream `trackcluster flow --count-only` rerun
remains strict and does not accept stale or missing manifests; `clusterj_batch`
itself has no `--count-only` option.

The invalid-read policy is narrower than the gene-error policy. In `skip` mode, only a BED parse
failure attributable to one read record or an empty read ID is downgraded to a rejected-read row.
Read-file I/O failures, malformed references, invalid options, and clustering/counting errors still
fail their enclosing stage; they are never relabeled as rejected reads. In `fail` mode, an invalid
read makes that gene fail, and `--strict-gene-errors` additionally makes any such gene failure stop
batch-level downstream publication.

One-command convenience (prepare + batch):
```bash
clusterj_batch \
  --prepare-reads reads.bed \
  --prepare-reference ref.bed \
  --prepare-prefix sample \
  --input-root tracktest \
  --output-root tracktest \
  --threads 8 \
  --force
```

Use a distinct `--output-root` only when you intend to consume the per-gene
cluster outputs directly or concatenate them manually. For
`trackcluster count --output-root` unique assignment, the count root must also
contain the prepared `<gene-path-key>_nano.bed` files.

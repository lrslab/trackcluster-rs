# File formats

See [`INTERCHANGE.md`](INTERCHANGE.md) for BAM/GFF3/GTF conversion and transcript exports.

## 0.2.0 output migration

Version 0.2.0 deliberately changes several
previously ambiguous output contracts. Count CSV is now RFC 4180 with the
header `gene,isoform_id,count`; novel transcript IDs use the `tc_novel_v1:`
structural namespace; and full `name2` payloads use the percent-encoded
`tc_name2_v1:` codec. Description files move from the legacy headerless layout
to `trackcluster-description-v2`. Consumers that assumed two-column count CSV,
representative-read novel IDs, raw comma-split `name2`, or headerless
description files must migrate using the contracts below. Readers retain
support for legacy unescaped `name2` payloads.

Description files use schema `trackcluster-description-v2`. Each starts with a
`#schema` line followed by an explicit column header, replacing the legacy
headerless files. The Figure 2 category values, UTR threshold, and class overlap
priority are defined in [`behavior/desc.md`](behavior/desc.md).

- `_desc.txt`: `isoform_id`, `reference_id`, `gene_id`, `missing_features`,
  `extra_features`
- `_class4.txt`: `isoform_id`, `class`
- `_fusion.txt`: `isoform_id`, `gene_ids`
- `_class12.txt`: `isoform_id`, `class`

An isoform of a gene found by `flow --find-novel-genes` has no reference to be
compared with. It is written with `reference_id` `none`, class4 `no_reference`
and class12 `novel_gene`; these values appear only when that option is used.
`_class12.txt` does not hold every catalog isoform: one that is no Figure 2
event is left out, and `flow` logs how many isoforms and reads that concerns
([details](behavior/desc.md#isoforms-without-a-class12-row)).

The Rust rewrite primarily works with BED12 and bigGenePred-like files.

## BED coordinate conventions
- Coordinates are **0-based, half-open**: `[start, end)`.
- Two intervals overlap iff `a.start < b.end && b.start < a.end`.

## Required fields
At minimum, inputs should include BED12 columns:
- `chrom`, `chromStart`, `chromEnd`, `name`, `score`, `strand`
- `thickStart`, `thickEnd`, `itemRgb`
- `blockCount`, `blockSizes`, `blockStarts`

## bigGenePred extras
Many TrackCluster datasets use bigGenePred extra columns (e.g., gene name / annotation metadata).
The Rust parser preserves extra trailing fields and writes them back out when present.

### Converter-produced BED12+8

`bam2bigg` and `gff2bigg` write tab-separated, bigGenePred-compatible
**BED12+8 text**. They do not create the indexed binary `.bb` representation.
Both use BED's zero-based, half-open coordinates and emit all eight TrackCluster
extension columns in this order:

| Extra index | bigGenePred name | `bam2bigg` | `gff2bigg` |
| ---: | --- | --- | --- |
| 0 | `name2` | `none` | `none` |
| 1 | `cdsStartStat` | `none` | `none` |
| 2 | `cdsEndStat` | `none` | `none` |
| 3 | `exonFrames` | one `-1` per block | one `-1` per block |
| 4 | `type` | `nanopore_read` | `isoform_anno` |
| 5 | `geneName` / TrackCluster gene ID | `none` | resolved annotation gene(s), otherwise `none` |
| 6 | `geneName2` / TrackCluster sample group | `--group` or BAM filename stem | `none` |
| 7 | `geneType` / TrackCluster reserved | `none` | `none` |

The standard BED fields differ as follows:

- `bam2bigg` uses the BAM query name, BED score `0` (no SL evidence), flag-derived strand,
  strand color (`250,128,114` for `+`, `64,224,208` for `-`), and CIGAR-derived
  blocks. CIGAR `N` alone splits blocks. `thickStart` and `thickEnd` are both
  zero. MAPQ is used only for filtering and is not written to BED score.
  Transcript-strand tags (`ts:A`, `XS:A`) do not override the BAM flag-derived
  strand; cDNA read orientation must be resolved upstream when it differs
  from transcript orientation. See [alignment requirements](INTERCHANGE.md#bam-alignment-import).
- `gff2bigg` uses the annotation transcript identity, score `100`, resolved
  exon strand, `itemRgb=0`, and exon-derived blocks. GFF/GTF coordinates
  `[start,end]` become BED `[start-1,end)`. CDS/UTR/phase are not transferred,
  so `thickStart` and `thickEnd` are both zero.

`gff2bigg` sorts output deterministically by transcript structure. `bam2bigg`
preserves retained BAM record order and preserves separate alignment instances,
including repeated query names.

### Gene name field (TrackCluster convention)
This Rust rewrite follows the legacy TrackCluster convention of storing a gene name in an extra field:
- Gene name lives at **extra field index 5** (0-based within `extra_fields`).
- Unassigned is `none`.
- Multi-gene values are joined with `||` (example: `GENE1||GENE2`). They occur in
  reference annotations and in `addgene` output; reads prepared into a gene
  folder always carry that single gene.

### Biological gene IDs and filesystem keys

Per-gene paths never interpolate an unchecked biological gene ID. Gene IDs must be non-empty,
single path components and cannot be absolute paths, `.`/`..`, contain `/` or `\\`, or contain
NUL/control characters. The maximum accepted length is **4096 UTF-8 bytes**; longer IDs fail
validation before any per-gene path is constructed.

TrackCluster derives a deterministic filesystem key for each valid ID. ASCII letters, digits, `_`,
`-`, and `.` keep their historical spelling (for example, `GENE-1`); Unicode and other punctuation
are percent-encoded when the result fits, and oversized path keys use a fixed-size stable hash.
Per-gene directory and artifact filenames use this key. `<prefix>_gene_paths.tsv` and the batch-level
`clusterj_batch_gene_paths.tsv`/`cluster_batch_gene_paths.tsv` are versioned mappings from the
biological ID to its key. Each gene directory also contains `.trackcluster_gene_id`, so metadata
validation can round-trip hashed IDs without treating arbitrary directories as selected genes.
Before any preparation or batch publication, TrackCluster rejects a key that
equals one of its prefix-scoped merged/preparation filenames or fixed batch
report filenames. This keeps gene directories structurally disjoint from every
top-level pipeline artifact; changing the output prefix resolves a
prefix-derived collision, while a collision with a fixed
`clusterj_batch_*`/`cluster_batch_*` name requires a different biological gene
ID. These run-scoped namespace restrictions are checked in addition to the
context-free `GeneId` syntax and path-key rules above.

Gene lists and selectors stay in the biological namespace:
`<prefix>_gene.txt`, `clusterj_batch --gene-list`, and `--downsample-gene`
contain or accept biological gene IDs, not encoded keys or directory names.
The prefix-scoped gene list is also the preparation commit marker: preparation
publishes it last. An empty list means a replacement failed after publication
began, so the prepared generation is incomplete and must not be clustered or
counted until preparation succeeds again.

### Subread list / `name2` field (TrackCluster convention)
Isoforms produced by `clusterj`/`cluster` use extra field index `0` for the TrackCluster-style `name2` payload.

By default (`--name2-mode coverage`), this stores only a coverage value:
- `extra_fields[0] = "|<coverage>"` (no read IDs)
- `--name2-mode none`: `extra_fields[0] = "none"` (no payload)
- `--name2-mode full`: `extra_fields[0] = "tc_name2_v1:<encoded-read1>,<encoded-read2>,...,|<coverage>"`
  - Example: `tc_name2_v1:readA,readB,readC,|2.5`
  - Read IDs are UTF-8 percent encoded. Commas, pipes, percent signs, whitespace,
    and other reserved bytes therefore round-trip without being mistaken for
    payload delimiters.

Readers still accept the pre-v1 unescaped comma-separated payload for backward
compatibility. That legacy form cannot represent a comma inside a read ID;
re-emit the catalog or use the mapping TSV to migrate such data. All newly
written full payloads use `tc_name2_v1`.

For recounting discovery results when read IDs are omitted from `name2`, use
the `*_read_to_isoform.tsv` mapping written by `clusterj`/`cluster`/`flow`.
Prefer `trackcluster count --output-root <out> --prefix <prefix>` for per-gene
outputs; it keeps unique assignment and retained-intron checks gene-local.
The legacy standalone BED mode can take `--read-to-isoform` or auto-discover a
neighboring mapping, with the supplied merged input as its scope. These recount
modes default to one isoform per read, chosen as described under
[how a read's isoform is chosen](PIPELINE.md#how-a-reads-isoform-is-chosen); use
`--assignment-mode fractional` to split a molecule across mapped candidates.

For a supplied catalog and fresh read assignment, use `count` or `count-multi`
with `--assign-against-catalog`. That mode reads all input molecules, ignores
`name2` and old mappings, and writes a new selected mapping. See
[direct counting](COUNTING.md) and the output contracts below.

Mapping files contain exactly two raw TSV fields, `read_id` and `isoform_id`,
without a header. Leading and trailing spaces are significant identity bytes and
round-trip unchanged; empty fields, tabs within a field, and embedded line
breaks are invalid.

In `flow` unique assignment mode, `<prefix>_read_to_isoform.tsv` remains the raw merged mapping from per-gene clustering. The selected mapping actually used for final counts is written separately as `<prefix>_read_to_isoform.unique.tsv`; use that file when auditing or reproducing unique-mode counts. `<prefix>_unique_assignment.provenance.tsv` records the effective junction tolerance, ordered one-to-one matcher, and explicit no-collapse policy for microfeatures.

A read in the unique mapping either fits its isoform better than any other, or
fits several equally well and was given one of them by share; see
[how a read's isoform is chosen](PIPELINE.md#how-a-reads-isoform-is-chosen). The
mapping does not distinguish the two cases;
[`<prefix>_shared_reads.tsv`](#reads-shared-among-isoforms-prefix_shared_readstsv)
lists the second kind.

### Clustered reads that fit no isoform (`<prefix>_unassigned_reads.tsv`)

Unique assignment counts a read only for an isoform it is compatible with:
every read junction must be one of the isoform's, and no read exon may cover an
intron the read does not splice. Clustering is more permissive, so a clustered
read can fit none of its gene's isoforms. Such a read gets no count and is
listed here, once, instead of disappearing between `<prefix>_read_to_isoform.tsv`
and `<prefix>_read_to_isoform.unique.tsv`. The two unique-mode files together
cover every clustered read.

The report is a headered TSV with the columns of the
[fixed-catalog report](#selected-mapping-and-unassigned-reads):

```tsv
read_id	gene	reason
```

Rows follow the gene order of the unique mapping and are sorted by read ID
within a gene. A header-only file means every clustered read was assigned. The
file is written in unique mode only; fractional mode removes it.

| `reason` | Conflict with the isoforms the read was clustered with |
| --- | --- |
| `starts_in_intron` | The read's 5' exon begins inside an intron, farther from the exon than the junction offset, and too few reads start there with it to be a [start of their own](behavior/cluster.md#junction-mode-alternative-starts): most likely an unspliced or broken molecule |
| `exon_in_intron` | A read exon covers part of an intron elsewhere, for example at the 3' end |
| `retains_intron` | A read exon spans a whole intron and no isoform retains that intron. Enough reads that run through the intron of their first splice junction together make an isoform; see the link above |
| `not_in_terminal_exon` | A single-exon read is not inside the 3' terminal exon of a spliced isoform, or runs past the transcript's 3' end by more than the distance within which clustering takes 3' ends to be the same end (`--same-junction-3prime-offset`). An isoform without introns is not refused for that: the read goes to another isoform when one fits it better |
| `junction_mismatch` | A read junction is farther than the junction offset from the isoform's. Clustering can move a splice site by up to the correction offset plus the same-junction offset (20 bp by default), more than the default assignment offset of 15 |
| `no_exon_overlap` | The read shares no exonic base, chromosome, strand or gene with the isoform |

A read clustered with several isoforms reports its mildest conflict, in the
order of the table. These rules keep ordinary reads out of this report:

- A read end reaching at most `--unique-assignment-junction-offset` bases into
  an intron counts as ending at the exon boundary. Aligners often place the
  last few bases of a truncated read in the neighbouring intron instead of
  across the splice junction. The overhang does not choose the isoform ahead
  of the read's splice sites: among isoforms whose splice sites fit the read
  equally well, one the read fits without such an overhang is preferred, then
  the one with the shortest overhang
  ([order](PIPELINE.md#how-a-reads-isoform-is-chosen)).
- A read without junctions may also end up to the same number of bases past
  the transcript's 3' end. Read ends scatter around a poly(A) site, so about
  half of the reads at an annotated end run a few bases past it.
- A read that reaches an isoform's retained intron without showing it is
  assigned to an isoform that splices that intron, when one fits. When no
  fitting isoform splices it, the read stays with the retaining isoform. A read
  that never reaches the intron shows neither form of it, so it is shared
  among the isoforms it fits, retaining or not; this is the case for a read in
  a shared last exon, and for a read in the part of a long 3' UTR that lies
  past the intron.

### Reads shared among isoforms (`<prefix>_shared_reads.tsv`)

Many reads fit several isoforms of their gene equally well: a fragment of the
last two exons fits every isoform that ends with them. Unique assignment
shares those reads among the isoforms in proportion to isoform abundance (see
[how a read's isoform is chosen](PIPELINE.md#how-a-reads-isoform-is-chosen)).
Each still gets one isoform and one count, but the read itself carries no
evidence for that isoform over the others. This file lists every such read, so
that an analysis of single reads can leave them out:

```tsv
read_id	gene	isoform_id	isoforms_fit
```

| Column | Meaning |
| --- | --- |
| `read_id` | The read, as in `<prefix>_read_to_isoform.unique.tsv` |
| `gene` | The gene the read was prepared into |
| `isoform_id` | The isoform the read was given; the same as in the unique mapping |
| `isoforms_fit` | How many isoforms the read fits equally well, including that one (2 or more) |

Absence from this file means there was a single best fit in the
tested catalog. Other sources of uncertainty can still apply. Rows follow the gene order of the unique mapping and are
sorted by read ID within a gene. A header-only file means no read was shared.
The file is written in unique mode only; fractional mode removes it.

Expression counts include shared reads. Including them in a per-read
comparison can mix isoforms and alter either the size or the direction of
an effect. For a separate poly(A) sensitivity analysis, filter the mapping
with this command.

```bash
awk -F'\t' 'NR == FNR { if (FNR > 1) shared[$1]; next } !($1 in shared)' \
  out/sample_shared_reads.tsv out/sample_read_to_isoform.unique.tsv \
  > out/sample_read_to_isoform.identified.tsv
```

Pass the result as `--read-to-isoform` to `polya-aggregate`. The poly(A)
stage inside `flow` uses every assigned read. Modification aggregation uses
the original mapping together with the evidence below. Removing rows from
the mapping would also remove them from its exclusion audit.

### Gene and isoform assignment evidence

Preparation writes `<prefix>_gene_id_ties.tsv` with one row per molecule
that needed a final gene ID tie-break. `other_tied_genes` lists the remaining
IDs in sorted order, separated by `||`. Molecules can still be dropped during
discovery. A single-gene analysis has no competing genes and writes only the
header. A recount reuses the preparation record.

```tsv
read_id	gene	other_tied_genes
```

Unique-mode flow and count-root runs write `<prefix>_assignment_evidence.tsv`
with exactly one row per assigned molecule in the mapping. Fractional mode
removes this output. Parse the tab-separated fields with standard CSV quoting
before parsing the two JSON fields.

```tsv
read_id	isoform_id	other_best_isoforms	gene_id_tie	aligned_exons
```

- The first two fields must agree with the final unique mapping.
- `other_best_isoforms` is a sorted JSON array of the other best-fitting IDs
  before abundance allocation and representative selection. Its length plus
  one is `isoforms_fit`. An empty array indicates a single best fit.
- `gene_id_tie` is `true` when gene ID broke the tie, `false` otherwise and
  `NA` when the preparation record was unavailable.
- `aligned_exons` is a JSON array of ascending, nonoverlapping, zero-based
  half-open genomic intervals after joining abutting BED blocks. An empty
  array records an unavailable structure.

## Fixed-catalog counting outputs

These files are written when `--assign-against-catalog` is passed to `count`
or `count-multi`. The catalog remains an input; no new isoform BED or discovery
memberships are produced.

| Output | `count --out sample.csv` | `count-multi --out sample` |
| --- | --- | --- |
| Counts | `sample.csv` | `sample.isoform_count.csv` |
| Selected mapping | `sample.read_to_isoform.tsv` | `sample.read_to_isoform.tsv` |
| Unassigned reads | `sample.unassigned_reads.tsv` | `sample.unassigned_reads.tsv` |
| Accounting | `sample.assignment_stats.tsv` | `sample.assignment_stats.tsv` |
| Assignment policy | `sample.provenance.tsv` | `sample.unique_assignment.provenance.tsv` |
| Sample count matrix | — | `sample.isoform_counts.matrix.tsv` |
| Sample usage | — | `sample.isoform_usage.long.tsv` |
| Group usage | — | `sample.isoform_usage.group.tsv` (if any group is specified) |

Single-sample reports replace the last extension of `--out`; multi-sample
reports append suffixes to the complete prefix. Use distinct destinations for
separate runs. Input/output file aliases are rejected.

### Counts and usage tables

Count CSV has the header `gene,isoform_id,count`. Each catalog isoform has one
row, including zero counts. `gene` comes from the catalog's gene metadata or
is `none` if absent. Direct assignment counts distinct molecules without
fractional splitting or downsampling scaling. Aggregate counts equal the sum
of sample matrix columns for each isoform.

The matrix header is `gene`, `isoform_id`, then sample names in manifest
order. It retains zero-count isoforms and empty-sample columns. Rows are
sorted by gene and isoform ID.

The long usage table has columns `gene`, `isoform_id`, `sample`, optional
`group`, `count`, `proportion`, `gene_total`. The `group` column is present
when any manifest row specifies a group; ungrouped samples have an empty
value. Only nonzero counts are emitted. `gene_total` sums assigned counts
within the sample and gene, and `proportion = count / gene_total`.

The group table has columns `gene`, `isoform_id`, `group`, `count`,
`proportion`, `gene_total`. It sums sample counts within each non-empty group
and recomputes proportions from the group totals. Samples without a group
are excluded from this table. Only nonzero group counts are emitted.

### Selected mapping and unassigned reads

The selected mapping has two raw TSV fields, `read_id` and `isoform_id`, with
**no header**. There is exactly one row per assigned molecule, sorted by read
ID. In fixed-catalog mode, `*.read_to_isoform.tsv` is already the unique mapping
used for counts; there is no separate `*.unique.tsv` mapping.

The unassigned report is a headered TSV:

```tsv
read_id	gene	reason
```

Its `gene` is the read's existing annotation, or `none`; it is not an inferred
catalog gene. Each unassigned molecule appears once, sorted by read ID. Both
reports use `sample::original_read_id` in manifest mode. Header-only unassigned
reports mean all input molecules were assigned (or the read inputs were empty).

| `reason` | First candidate filter that leaves no candidates |
| --- | --- |
| `no_candidate_locus` | No catalog span overlaps on the read's chromosome |
| `strand_mismatch` | Span-overlapping catalog records all have a different strand |
| `gene_mismatch` | Same-strand, span-overlapping records all have incompatible annotated gene sets |
| `no_exon_overlap` | Eligible spans overlap, but no read exon overlaps a candidate exon |

Splice differences alone are not an unassigned reason in this mode; they are
ranked to choose a nearest candidate. Parsing/identity errors fail the run and
are not recorded as unassigned molecules.

### Assignment statistics

`*.assignment_stats.tsv` has columns `metric` and `count`:

| `metric` | Meaning |
| --- | --- |
| `input_records` | Parsed read BED records, including identical duplicates |
| `total_reads` | Distinct molecule IDs; sample-prefixed in manifest mode |
| `assigned_reads` | Molecules with one selected isoform |
| `unassigned_reads` | Molecules without a candidate |

`assigned_reads + unassigned_reads = total_reads`, and `input_records` can
exceed `total_reads` when identical alignments repeat. Summing the count CSV,
or all sample cells in the matrix, gives `assigned_reads`.

### Assignment provenance

The provenance TSV is a headerless key/value table. With the default junction
tolerance it contains:

```tsv
format_version	1
assignment_mode	unique
unique_assignment_junction_offset	15
intron_matcher	ordered_one_to_one_max_cardinality_min_delta
microfeature_collapse	false
assignment_source	fixed_catalog
read_scope	all_input_reads
candidate_policy	same_chrom_strand_gene_exon_overlap
splice_conflicts	rank_not_reject
tie_break	isoform_id
```

`unique_assignment_junction_offset` records the effective value supplied on
the command line. See the [assignment rules](CLI.md#fixed-catalog-assignment-rules)
for scoring and candidate eligibility.

## Stable identity contract

- Reference isoform IDs are preserved. Empty IDs, duplicate reference IDs, and
  references that claim the reserved `tc_novel_v1:` namespace are rejected.
- Novel isoforms use `tc_novel_v1:<gene-hex>:<chromosome-hex>:<strand>:<exons>`.
  This is a lossless structural namespace, not a representative read name or a
  truncated hash, so distinct `(gene, chromosome, strand, exon-chain)` tuples
  cannot silently collide. In junction mode the first and last exon boundaries
  are the isoform's [voted ends](behavior/cluster.md#junction-mode-isoform-ends).
- Catalog IDs are validated globally before a merged catalog is atomically
  published and again at counting boundaries.
- A read ID is an abundance **molecule ID**. Multiple BED rows with that ID are
  alignment instances during clustering, but repeated identical mapping rows
  are idempotent during counting. Fractional counting splits one molecule over
  its distinct candidate isoforms. Unique assignment accepts identical duplicate
  structures but rejects conflicting alignments for one molecule ID because
  there is no unambiguous structure to score.
- A read ID equal to a reference transcript ID remains a read; source provenance
  is structural and is never inferred from matching strings.

### Rejected-read diagnostics

`flow`, `preparedir`, `clusterj_batch`, `clusterj`, and `cluster` use `--invalid-read-policy skip` by default. This recovery
is deliberately record-local: a malformed read BED row or a parsed read row whose ID is empty is
excluded, while the remaining valid read tracks continue. Preparation publishes
`<prefix>_rejected_reads.tsv`; per-gene clustering publishes `rejected_reads.tsv` in each gene
directory for read tracks rejected while that gene is loaded. Header-only files mean that no read
was rejected at that boundary.

The direct single-gene commands derive the same diagnostic from `--out`: for example,
`--out isoform.bed` writes `isoform.rejected_reads.tsv`.

Both files have this stable header:

```tsv
source_path	line	read_id	kind	reason
```

- `source_path` and the 1-based physical `line` locate the input record.
- `read_id` is populated when an identifier is available; it is empty when parsing failed before a
  usable ID could be recovered.
- `kind` is `parse` for malformed BED and `identity` for an empty read ID.
- `reason` contains the parser or identity diagnostic. Backslashes, tabs, carriage returns, and
  newlines inside text fields are escaped as `\\`, `\t`, `\r`, and `\n`.

`--invalid-read-policy fail` restores strict read-track parsing: the first malformed or empty-ID
read fails the enclosing preparation/gene stage. Read-file I/O errors, reference parse/identity
errors, invalid configuration, and algorithm/integrity failures are fatal at their existing
boundary under both policies and never appear in these TSVs.

The rejected-read TSV is an additive audit artifact. Existing input BED, isoform BED, mapping,
count, and description/classification schemas are unchanged, as are the clustering and isoform
classification rules. However, rejected reads provide no junction, terminal, coverage, mapping, or
counting evidence, so filtering them can change which isoforms are called and consequently the
contents (but not the schema or category definitions) of classification outputs.

### Per-gene `run.json`

`flow` and `clusterj_batch` publish schema-versioned JSON completion manifests in each gene
directory. Source-aware tool identity uses manifest schema version 3; older per-gene manifests are
rebuilt rather than reused. The manifest has `status: "complete"`, a request fingerprint, input SHA-256 hashes,
effective options (including invalid-read policy, assignment mode, and the unique-assignment
junction and 3' offsets), package version, Git commit, deterministic source fingerprint, the per-gene seed, and
output SHA-256 hashes, byte sizes, and record counts. Clean Git checkouts use
`clean`. Cargo package builds and dirty source checkouts use a SHA-256
fingerprint of the actual build-source snapshot; rebuilding after editing an
unpacked package therefore cannot retain the official package's cache
identity. The
manifest is a completion marker rather than a user-editable configuration file: changing it or any
recorded output makes that gene stale on the next normal run. `flow --count-only` and
`count --output-root` require this marker for every selected gene and revalidate its self-fingerprint,
gene/mode/tool identity, current prepared-input contents, and every output hash, size, and record
count before publishing merged results. Legacy folders without a valid manifest must first be
rebuilt by a normal flow run.

Artifact publication is atomic per file, using a synced temporary sibling and rename. The
per-gene manifest is invalidated before replacement and published last, so it is the only reusable
completion marker. A set of flat merged/count/description files is not a cross-file filesystem
transaction; after an interruption during their publish phase, rerun the final stage. Those derived
files are outputs only and are never accepted as evidence that per-gene work completed.

### Batch summary status and recoverable gene errors

Batch summaries use `status=complete` when every gene succeeds, `status=partial` when the default
continue policy excludes one or more failed genes but retains at least one verified result, and
`status=failed` for strict mode, infrastructure failure, or an all-gene failure. The fields
`gene_error_policy`, `mergeable_genes`, `excluded_failed_genes`, and `infrastructure_errors` make
that distinction machine-readable. Detailed gene diagnostics are written to
`*_errors.txt` only when errors are recorded; a clean run removes any stale
error report.

Only processed genes, hash-verified cache hits, and semantic-empty genes with a valid empty
completion manifest are mergeable. Failed genes, their old artifacts, and their old downsampling
scale factors are excluded. This recovery policy applies to normal per-gene execution; count-only
manifest/hash verification remains all-or-nothing.

## Multi-sample manifest TSV
`count-multi` and `flow --manifest` expect a tab-separated manifest with:

- Required columns:
  - `sample`: unique sample name
  - `reads`: BED path (absolute or relative to manifest file)
- Optional columns:
  - `group`: condition/group label for pseudo-bulk summaries

Example:
```tsv
sample	group	reads
S1	control	S1.reads.bed
S2	treated	S2.reads.bed
```

Constraints:
- `sample` must be unique.
- `sample` cannot contain `::` (reserved delimiter for pooled read IDs).
- Missing files fail fast with an error.

## Pooled read IDs
When pooling manifest reads, trackcluster rewrites read IDs as:
`<sample>::<orig_read_id>`

This guarantees sample identity for downstream per-sample counting.

## `count-multi` outputs

### Aggregate count table (`*.isoform_count.csv`)
Columns:
- `gene`
- `isoform_id`
- `count`

Semantics:
- The file is RFC 4180-compatible CSV written with field escaping; commas and
  quotes in identifiers do not create extra columns.
- `count` is exactly the sum of the sample columns in the matching
  `*.isoform_counts.matrix.tsv`.
- In `flow --manifest`, the main `<prefix>_isoform_count.csv` is synchronized
  from the same aggregate table, so total counts and sample counts share one
  assignment result.

### Long table (`*.isoform_usage.long.tsv`)
Columns:
- `gene`
- `isoform_id`
- `sample`
- `group` (present when any sample has a group)
- `count`
- `proportion`
- `gene_total`

Semantics:
- One row per `(gene, isoform_id, sample)` with non-zero count.
- `proportion` is within-gene usage:
  `count / sum(counts for all isoforms in the same gene and sample)`.

### Matrix table (`*.isoform_counts.matrix.tsv`)
Columns:
- `gene`
- `isoform_id`
- one column per sample (manifest order)

Semantics:
- Missing isoforms in a sample are represented as `0`.

### Group table (`*.isoform_usage.group.tsv`)
Only emitted when at least one sample has a non-empty `group` value.

Columns:
- `gene`
- `isoform_id`
- `group`
- `count`
- `proportion`
- `gene_total`

### Unique-assignment provenance (`*.unique_assignment.provenance.tsv`)

Emitted only in unique assignment mode. The table records the effective
`unique_assignment_junction_offset` and the one-molecule/one-isoform matching
policy used to generate the count tables. Fractional mode removes a stale
unique-mode provenance file when the same output prefix is rerun successfully.

When clustered reads are assigned (`flow`, `count --output-root`, and
standalone `count` / `count-multi` with a mapping), further rows record the
compatibility policy described under
[clustered reads that fit no isoform](#clustered-reads-that-fit-no-isoform-prefix_unassigned_readstsv)
and the choice among compatible isoforms described under
[how a read's isoform is chosen](PIPELINE.md#how-a-reads-isoform-is-chosen):

```tsv
read_end_intron_overhang	tolerated_within_junction_offset
read_without_introns_past_three_prime_end	tolerated_within_same_junction_three_prime_offset
same_junction_three_prime_offset	50
unshown_retention	allowed_when_not_reached_or_no_fitting_isoform_splices_the_intron
reads_fitting_no_isoform	reported_not_counted
fit_ranking	splice_evidence,splice_site_distance,intron_overhang,three_prime_end,five_prime_overhang
unique_assignment_three_prime_offset	30
three_prime_end_tolerance	unique_assignment_three_prime_offset
five_prime_end_tolerance	unique_assignment_junction_offset
reads_fitting_several_isoforms	shared_in_proportion_to_isoform_abundance
abundance_scope	per_sample_for_tagged_reads
complete_read_weight	50
sl_evidence_sw_score	none
```

For a gene with all read IDs tagged as `sample::read`, each sample has its
own fit, choice of representatives and whole-read quotas. Other genes are
fit as one set. Flow and count-root output also records
`assignment_evidence_sha256` as `sha256:<hex>`. Standalone aggregation and
subsampling check this digest when resolving the original mapping.
If the preparation record exists, `gene_id_ties_sha256` protects it on a
unique recount. A bundle with recorded evidence uses its own `SHA256SUMS`
to validate that evidence before aggregation or further subsampling.

`unique_assignment_three_prime_offset` is the effective
`--unique-assignment-3prime-offset`: 3' ends within it of the nearest one count
as the same end. 5' ends are compared within
`unique_assignment_junction_offset`. A recount takes both offsets from the
per-gene discovery records unless they are given, and lists several values when
genes were recorded with different ones.

`complete_read_weight` is how many times as much a read that begins at an
isoform's 5' end counts for that isoform as for a longer one it would be a
fragment of, when reads that fit several isoforms are shared. It is fixed in
the program and is 50; results counted before that change say 30.

`same_junction_three_prime_offset` is how far a read without introns may run
past an isoform's 3' end: the `--same-junction-3prime-offset` the gene was
clustered with. A recount takes it from the per-gene discovery records, like
the SL score cutoff below, and lists several values when genes were clustered
with different ones. A spliced read is not held to it.

`sl_evidence_sw_score` records the discovery cutoff. The
`sl_evidence_comparison` row gives `greater_than` for junction clustering and
`greater_than_or_equal` for overlap clustering. `none` means no
read does. A recount takes it from the
per-gene discovery records, so it need not be repeated on the command line;
several values are listed, separated by commas, when genes were clustered with
different cutoffs.

Fixed-catalog provenance does not contain these rows, because that mode ranks
every candidate by its own rules instead of requiring compatibility.

## Isoform-level poly(A) formats

`polya-aggregate` and optional flow poly(A) processing consume Dorado BAM
`pt:i` tags or Nanopolish `polya` TSV results, plus a two-column, headerless,
globally unique read-to-isoform mapping. Dorado positive integers are lengths
in nucleotides; `-1` (anchor not found) and `0` (estimation failed) are missing
lengths. Nanopolish uses `readname,polya_length,qc_tag` header columns in any
order, or the standard ten-column headerless format. Only `qc_tag=PASS`
supplies lengths, which must be finite, non-negative floats, including zero.
Other QC tags are failed estimates. Empty Nanopolish files supply no rows.

The poly(A) manifest is TSV with `sample`, at least one source column (`bam`
or `nanopolish`), and optional `group`. Each sample appears once and supplies
exactly one source path; blank or `NA` means no path. Paths are relative to
the manifest. Manifest-mode mapping IDs are `sample::original_read_id`;
single-sample mode uses exact source read names. `caller` is `dorado` or
`nanopolish`; each sample's statistics use its selected caller separately.

`*.isoform_polya.tsv` has one row for each sample/catalog isoform, including
unexpressed isoforms, with columns in this order:

```text
sample group gene isoform_id
assigned_reads observed_reads polya_reads missing_bam_reads missing_pt_reads
anchor_not_found_reads estimation_failed_reads polya_fraction
polya_mean_nt polya_median_nt polya_q25_nt polya_q75_nt
polya_min_nt polya_max_nt polya_stddev_nt
caller missing_nanopolish_reads qc_failed_reads
```

`polya_reads` counts accepted estimates under the caller's rules.
`observed_reads` counts assigned reads present among primary BAM records or
Nanopolish rows, regardless of estimate success. The six failure/missing
counts plus `polya_reads` sum to `assigned_reads`; caller-inapplicable molecule
counters are zero. The final three columns are appended to the original
Dorado schema.
`polya_fraction` is `polya_reads / assigned_reads`. Length summaries exclude
all failed/missing estimates. Quantiles interpolate at `(n - 1) * p`; standard
deviation uses `n - 1`. Missing statistics and zero-denominator fractions are
`NA`; standard deviation is also `NA` with one accepted estimate.

`*.read_polya.tsv` columns are
`sample,group,gene,isoform_id,read_id,dorado_pt,polya_length_nt,status,caller,nanopolish_polya_length_nt,nanopolish_qc_tag`.
`dorado_pt` preserves the raw positive, `-1`, or `0` value, or `NA` when
unavailable, including every Nanopolish row. `polya_length_nt` contains only
accepted lengths; otherwise it is `NA`. The Nanopolish source fields preserve
the selected raw length text and QC tag, including failed-QC sentinels, or
`NA` for missing reads and Dorado input. Status is one of `estimated`,
`anchor_not_found`, `estimation_failed`, `missing_pt_tag`, `missing_bam_read`,
`missing_nanopolish_read`, or `qc_failed`.

`*.polya_qc.tsv` starts with
`sample,group,bam,dorado_versions,bam_records,primary_records,skipped_secondary,skipped_supplementary,unassigned_primary_records,duplicate_assigned_primary_records,primary_records_with_pt`,
then the eight count/fraction columns above, and `read_join_rate`.
It appends these columns in order:

```text
caller input missing_nanopolish_reads qc_failed_reads
nanopolish_rows nanopolish_pass_rows nanopolish_qc_failed_rows
unassigned_nanopolish_rows duplicate_assigned_nanopolish_rows
nanopolish_qc_tag_counts
```

`input` is the source path for either caller. For Dorado, `bam` is that same
path; versions are taken from available Dorado `@PG` records, or `NA`.
For Nanopolish, `bam`, `dorado_versions`, and the seven BAM record counters
are `NA`. The five Nanopolish row counters and its QC-tag inventory are `NA`
for Dorado. `nanopolish_qc_tag_counts` is a JSON object mapping every supplied
QC tag to its raw row count. Row counters include unassigned reads and
duplicates; molecule counters describe unique assigned reads.

`read_join_rate = observed_reads / assigned_reads`; unassigned records/rows
do not enter its denominator. Dorado secondary/supplementary records are
excluded, and agreeing repeated assigned primary records count once.
For Nanopolish, agreeing PASS lengths count once and PASS takes precedence
over failed-QC rows for the same read. Conflicting accepted estimates fail
validation. The representative Nanopolish source row is chosen by lexical
`(qc_tag, raw length)` order among agreeing PASS rows, or among failed-QC rows
when no PASS exists. Thus input row order does not affect output. Counts are
actual molecules, without downsampling scaling. See
[the poly(A) guide](POLYA.md) for commands and interpretation.

## Isoform-level modification formats

The modification boundary is a normalized genomic read/site observation table.
`mod-import-m6anet` and `mod-import-dorado` produce that table;
`mod-aggregate` consumes it and produces five TSVs (sample join QC, site join
QC, read exclusions, site audit, and design table); `mod-contrast` consumes the
design TSV and an explicit contrast specification.

All TSV schemas below have an exact header and column order. Fields are separated
by one tab. Where a field is nullable, the missing token is the literal `NA`, not
an empty field. A numeric `0` is a measured count, probability, fraction, or
effect and is never a missing-value token. JSON nullable values use JSON `null`,
not the TSV token `NA`.

### Caller import outputs

Both native importers atomically write these three files for output prefix
`<out>`:

- `<out>.observations.tsv`, using the normalized schema below;
- `<out>.assay.json`, using the assay metadata schema below; and
- `<out>.import_qc.tsv`, with exact header `metric<TAB>value` and one
  deterministic caller-specific metric per row.

The m6Anet RNA002 importer requires `data.indiv_proba.csv` and an explicit
two-column `read_index<TAB>read_id` map. `read_index` is compared as an opaque
token so upstream multi-input suffixes such as `_0` are preserved. It projects zero-based
`transcript_position` through an exact-version-matching GTF/GFF transcript.
The importer first derives the required source transcript set and retains only
those annotation records (and same-stable-ID version alternatives), avoiding a
whole-annotation in-memory transcript catalog. QC reports
`projection_transcripts_loaded`.
Optional `data.info` verifies retained sites and read counts; optional
`data.site_proba.csv` cross-checks the same retained sites, `n_reads`, and
`mod_ratio`, but never creates read-level observations. `candidate_rule` is
normalized to an odd-length IUPAC motif of 3–31 bases with a literal `A` at its
center; when `data.site_proba.csv` is supplied, every concrete k-mer must match
that motif. Its QC includes input,
deduplication, read-map, transcript/site, data-info, and site-probability
counters. Known source read-threshold presets are `0.033379376` for
`HCT116_RNA002` and `0.0032978046219796` for `arabidopsis_RNA002`. These are
source `mod_ratio` cross-checks, not site-probability cutoffs and not a hidden
replacement for the aggregation analysis threshold.

The Dorado importer accepts one target modification code from a primary
genome-aligned BAM. `candidate_rule` may be
`all-target-canonical-bases` or an odd-length centered IUPAC DNA motif of 3–31
bases. Motifs are case-normalized (`U` becomes `T`), must have the target
canonical base at the center, and are matched on the as-sequenced read
orientation. Only matching bases belong to the implicit candidate universe;
explicit target calls outside it are invalid. It requires one each of `MM:Z`,
`ML:B:C`, and integer `MN`,
consumes ML in group/position/code order before target filtering, and validates
all CIGAR operations. The SAM canonical base `N` in an MM group matches every
query base rather than a literal `N` sequence character. An ML byte `N`
represents `[N/256,(N+1)/256)` and the
normalized point estimate is `(N+0.5)/256`. Explicit calls on insertions or soft
clips have no genomic observation and are counted in QC. For projectable
canonical bases omitted by `.` or an omitted MM skip marker, it emits
`implicit_below_emission_threshold`; for `?`, it emits `unknown` by default.
The explicit `question_mark_policy=below_emission_threshold` override requires
a positive source emission threshold and records the raw `?` group count while
emitting omitted candidates as below-threshold. Import QC
separately reports record filters, invalid reasons, MM group semantics,
raw target canonical bases, rule-matching candidate bases, explicit/implicit
candidates, unprojectable calls, and emitted observations.
`candidate_observations_complete` describes the retained, projectable genomic
candidate universe; skipped invalid records or a missing target group on a read
that contains at least one rule-matching target base make it false.

### Normalized observation TSV

The required header is:

```tsv
assay_id	sample	read_id	chrom	pos0	strand	mod_code	probability	observation_state	context	source_transcript_id	source_pos0
```

| Column | Type | Contract |
| --- | --- | --- |
| `assay_id` | string | Assay compatibility stratum. Required, not `NA`, and free of control characters. |
| `sample` | string | Biological sample ID. Required and subject to the same identifier rules. |
| `read_id` | string | Final TrackCluster molecule ID in `<sample>::<source_read_id>` form. Both parts must be non-empty and the prefix must equal `sample`. |
| `chrom` | string | Reference sequence name. Required, not `NA`, and free of control characters. |
| `pos0` | unsigned 32-bit integer | Zero-based coordinate of the genomic base, not a half-open interval start for a multi-base feature. |
| `strand` | enum | Exactly `+` or `-`; `.` is rejected. |
| `mod_code` | string | SAM-style canonical-base/strand/modification identity, for example `A+a` or `C+76792`. The canonical base is one of uppercase `A`, `C`, `G`, `T`, `U`, or `N`; the sign is `+` or `-`; the suffix is one or more ASCII alphanumeric characters. |
| `probability` | finite float in `[0,1]` or `NA` | Required for `explicit_probability`; required to be `NA` for the other observation states. `0` and `1` are valid probabilities. |
| `observation_state` | enum | `explicit_probability`, `implicit_below_emission_threshold`, or `unknown`. |
| `context` | string or `NA` | Caller sequence context or candidate-rule label. A present value follows the identifier rules; an empty field is invalid. |
| `source_transcript_id` | string or `NA` | Optional source transcript provenance. A present value follows the identifier rules, and it must be present exactly when `source_pos0` is present. |
| `source_pos0` | unsigned 64-bit integer or `NA` | Zero-based source-transcript offset retained only as provenance. It must be present exactly when `source_transcript_id` is present. |

The observation uniqueness key is
`(assay_id, sample, read_id, chrom, pos0, strand, mod_code)`. Input is sorted by
that key after parsing. Repeated rows with the same key and identical values in
every field are folded and counted as `duplicate_exact`. Reusing a key with a
different probability, state, context, or source-coordinate payload is a fatal
conflicting duplicate; no aggregate output is produced.

`observation_state` records caller semantics, not an aggregate hard call:

| `observation_state` | `probability` | Meaning before aggregation |
| --- | --- | --- |
| `explicit_probability` | numeric, including `0` | The caller emitted a read-level probability. The analysis threshold later determines modified versus unmodified. |
| `implicit_below_emission_threshold` | `NA` | The caller omitted or encoded the candidate implicitly as below its source emission threshold. It is callable only under the metadata and threshold rule below. |
| `unknown` | `NA` | The candidate is represented, but its modification state is not interpretable. It never enters `n_callable`. |

### Assay metadata JSON

Each normalized observation file is paired with one schema-versioned provenance
object. The complete JSON shape is:

```json
{
  "schema_version": 1,
  "assay_id": "rna004_m6a_model_1",
  "caller": "dorado",
  "caller_version": "0.9.1",
  "model_id": "rna004_model_name",
  "chemistry": "RNA004",
  "candidate_rule": "all-target-canonical-bases",
  "source_emission_threshold": 0.1,
  "source_site_filter": "none",
  "candidate_observations_complete": true,
  "provenance_status": "verified_from_pg",
  "implicit_skip_policy": "low_probability",
  "coordinate_source": "genome_aligned_input",
  "read_id_mapping": "sample_prefixed_source_read_id",
  "source_files": ["normalized-source-identifier"]
}
```

Unknown JSON fields are rejected. On input, `source_emission_threshold` may be
omitted and is then treated as `null`; `source_files` may be omitted and defaults
to an empty array. Legacy metadata may omit `provenance_status`, which defaults
to `user_declared`. The writer emits all three optional/defaulted fields
explicitly and terminates pretty-printed JSON with a newline. The optional
`dorado_provenance` object is omitted when absent; legacy metadata remains
readable without it.

| Field | Type | Contract |
| --- | --- | --- |
| `schema_version` | integer | Must be `1`. |
| `assay_id` | string | Must equal the manifest row and every observation row for that input. It defines a compatibility stratum, not merely a display label. |
| `caller` | string | Caller identity. |
| `caller_version` | string | Caller version; use a meaningful non-`NA` value such as `unknown` if it cannot be recovered. |
| `model_id` | string | Exact model identifier. |
| `chemistry` | string | Sequencing chemistry. |
| `candidate_rule` | string | Candidate-universe rule or context label. |
| `source_emission_threshold` | finite float in `[0,1]` or `null` | Threshold below which the source omitted candidates. It is mandatory when `implicit_skip_policy` is `low_probability`. |
| `source_site_filter` | string | Site/candidate filtering provenance. |
| `candidate_observations_complete` | boolean | Whether every observation in the retained candidate universe is represented in the normalized TSV. This is an assertion; aggregation does not synthesize rows for absent candidates. |
| `provenance_status` | enum | `verified_from_pg`, `user_declared`, or `unavailable`. For Dorado, `verified_from_pg` requires coherent caller/model/emission evidence for every actual read source, using caller `@PG` records and their associated used `@RG` model evidence. Unrelated records cannot supply missing fields. `conflicting` is reserved for importer diagnostics and is rejected as analysis input. |
| `dorado_provenance` | optional object | Source evidence generated by the Dorado importer; see below. |
| `implicit_skip_policy` | enum | `low_probability`, `unknown`, or `not_applicable`. |
| `coordinate_source` | string | How source coordinates became genomic coordinates. |
| `read_id_mapping` | string | How source IDs became final TrackCluster read IDs. |
| `source_files` | array of strings | Source paths or immutable source identifiers; each entry must be non-empty, not `NA`, and free of control characters. |

All scalar string fields are required to be non-whitespace, not the literal
`NA`, and free of control characters. Inputs sharing an `assay_id` must match
exactly in caller, caller version, model, chemistry, candidate rule, source
emission threshold and its not-applicable-motif semantics, site filter, implicit skip policy, coordinate source, and
read-ID mapping. `candidate_observations_complete`, `provenance_status`, and
`source_files` may differ between samples as sample-level QC. Each sample's skip
policy is applied independently when deciding whether observations that actually
exist are callable; a dataset-level `unknown` policy does not invalidate a site
containing only explicit observations. An incomplete sample
is retained for audit but made ineligible. Dorado's configured question-mark
policy is embedded in `source_site_filter`, so different overrides remain
incompatible even if no omitted candidate happened to occur in one sample.
Thus caller, model, chemistry, or configured probability semantics cannot be
pooled merely by assigning them the same label.

`dorado_provenance` records `canonical_header_sha256`,
`primary_records_checked`, `used_read_groups` (ID to record count),
`ungrouped_primary_records`, `caller_program_ids`, `model_sources` (`PG:<id>`
or `RG:<id>`), `mod_code`, `emission_policy`, `emission_policy_basis`, and
`command_thresholds`. Header hashes and record counts describe the imported BAM,
including a regional BAM when that is the input; they do not certify excluded
reads or establish the parent file's identity. Per-sample evidence details do
not define assay compatibility, but the emission semantics do.

`emission_policy` is `explicit_threshold`, `not_applicable_motif`, or
`unavailable`. The first requires a numeric effective threshold. The second
requires a null threshold and the exact audited basis for Dorado `1.3.0`,
`rna004_130bps_sup@v5.2.0_m6A_DRACH@v1`, RNA004, `A+a`, and `DRACH`; it cannot
be combined with `implicit_skip_policy=low_probability`. Its basis is
`dorado-v1.3.0:6ea40018974f30d436122f17e422bdc55d8d7945:ModBaseContext::update_mask:motif_unfiltered`.
This policy means motif probabilities were not emission-threshold filtered;
it does not turn absent probabilities into unmodified observations. An
unavailable null threshold has different semantics and cannot share an assay
stratum with a verified not-applicable threshold.

### Modification manifest TSV

`mod-aggregate --mod-manifest` accepts this exact five-column header:

```tsv
sample	assay_id	observations	assay_metadata	coverage_bam
```

| Column | Contract |
| --- | --- |
| `sample` | Must match a sample in the ordinary TrackCluster sample manifest. It cannot be empty, `NA`, contain a control character, or contain the reserved delimiter `::`. |
| `assay_id` | Must match the paired metadata and observation rows. It cannot be empty, `NA`, or contain a control character. |
| `observations` | Required normalized observation TSV path. |
| `assay_metadata` | Required assay metadata JSON path. |
| `coverage_bam` | Optional genome-aligned BAM for exact assigned-molecule coverage, or `NA`. Raw query names are tagged with the manifest sample; an existing matching `<sample>::` prefix is preserved and a conflicting prefix is rejected. Every uniquely assigned read for the sample must be present, and duplicate primary names are rejected. |

The first non-empty, non-comment line must be the exact header. A comment line
starts with `#` in column one. Every data row has exactly five fields, and at
least one data row is required. Relative paths are resolved relative to the
manifest. Input paths must identify regular files; symbolic links and missing
files are rejected. Each `(sample, assay_id)` pair must be unique.

### Modification pseudo-sample bundle

`mod-subsample` writes a self-contained directory with these stable top-level
artifacts:

- `samples.tsv`: generated samples with empty groups and per-sample reads BEDs.
- `mod_samples.tsv`: generated observation, metadata, and optional BAM inputs.
- `read_to_isoform.unique.tsv`: selected source assignments with rewritten
  pseudo-sample prefixes. Selected unassigned reads have no fabricated row.
- `assignment_evidence.tsv` or `shared_reads.tsv` accompanies the mapping when
  the source had that evidence. Read IDs are rewritten and the original fit
  decisions are preserved. `source_assignment_evidence` records the source path.
- `subsample_read_ids.tsv`: exact selected molecule membership and source
  isoform assignment, or `NA` when the selected source read was unassigned.
- `subsample_qc.tsv`: source/selected/assigned/observation/BAM counts per
  pseudo-sample and assay.
- `sample_provenance.tsv`: `technical_pseudo` status and parent sample/group.
- `overlap_qc.tsv`: pairwise read intersection, union, and Jaccard values.
- `subsample_provenance.json`: algorithm version, mode, seed, depth, source
  paths, and an explicit `biological_replicates=false` declaration.
- `SHA256SUMS`: deterministic checksums for every other published bundle file.
- `samples/*.reads.bed`, `observations/*.observations.tsv`,
  `assays/*.json`, and, when supplied by the source manifest,
  `coverage/*.bam`.

The source reads BED defines the sampling universe. The same read membership is
then applied to all assays without including `assay_id` in the sampling hash.
All read-site rows and modification codes for a molecule therefore move
together. `disjoint` output sets have zero pairwise overlap; `independent`
sets contain no within-sample duplicate but can overlap each other. Coverage
BAMs are complete sequential BAMs for the selected query names and do not
require an index for `mod-aggregate`.

Pseudo-sample groups are empty by contract. Parent group and pseudo status live
in provenance rather than the analysis group column so condition and
interaction contrasts cannot silently treat split molecules as independent
biological samples.

### Assignment evidence for modifications

Flow uses `unique_best_fit_and_local_retention_v1` in both profiles.
Standalone `mod-aggregate` and `mod-subsample` automatically find the evidence
beside `<prefix>_read_to_isoform.unique.tsv` or a pseudo-sample
`read_to_isoform.unique.tsv`. With no recorded digest or full table, they
look for the matching shared list. A custom path may be supplied with
`--assignment-evidence` (alias `--shared-reads`). A recorded full table
cannot be replaced by a sparse list. Missing rows, duplicates, inconsistent
chosen IDs and invalid alternatives in a full table fail aggregation.

| `assignment_basis` | Evidence used for a sample and assay |
| --- | --- |
| `flow_bam` | Full assignment evidence with aligned exons checked against the primary BAM. Local checks use exact match blocks. |
| `flow_bed` | Full evidence with BED blocks approximating the local checks. Exact base coverage remains unavailable. |
| `shared_list_bam` | Exclude listed shared reads and recheck fits in the supplied catalog from BAM alignments. |
| `shared_list` | Legacy list alone. Only listed shared reads can be excluded. |
| `bam_rechecked` | Bare mapping with BAM coverage in either profile. Recheck the assigned isoform against the supplied catalog. |
| `provided` | Bare mapping without BAM coverage. Trust the supplied mapping. Strict mode cannot pass without BAM coverage. |

BAM rechecks use the default clustered-read tolerances without SL evidence
and never transfer an observation to another model. They cannot reconstruct
the original gene choice or missing catalog entries. A sparse list alone
cannot establish its own completeness. Keep the full flow evidence for
comparisons. A gene-local catalog cannot rule out genes outside that catalog.

Within a sample and assay the first applicable reason excludes a molecule
from every site, including coverage at sites with no call on that molecule.

1. `gene_tie` indicates a final gene ID tie-break.
2. `shared` identifies multiple equally good isoform fits before expression
   allocation.
3. `unverified` indicates unavailable gene evidence or structure in a full
   record, conflicting BED and BAM exon chains, or a failed recheck.
4. `weak_structure` indicates insufficient evidence to distinguish a retained
   intron from a competing splice.

A retention comparison requires one catalog model to splice the interval
and another model on the same gene, chromosome and strand to have one exon
spanning both boundaries. For each such event reached by the molecule's
alignment span, direct splice support requires an exact reference skip
(`N`) and at least 10 aligned bases in the adjacent 12 bases on each side.
Direct retention support requires a continuous exon across both boundaries,
the same outside anchors, at least 10 aligned bases in the first and last 12
intron bases (all bases for an intron shorter than 10), and alignment across
at least 90% of the intron. BAM alignment support counts only `M`, `=` and
`X`. A deletion supplies no aligned bases. A weak event can be rescued
only if each opposing model is independently distinguished by a supported
junction absent from that model or by a supported retention that it splices.
These thresholds are engineering defaults. The evidence is relative to the
catalog and can favor longer molecules.

### Assignment, assay, and threshold rules

Modification aggregation requires final unique read-to-isoform assignments.
Read IDs in both the assignment TSV and observation TSV use the same
`<sample>::<source_read_id>` namespace. The assignment sample prefix must exist
in the sample manifest, and every assigned isoform must exist in the catalog.
An identical repeated `(read_id, isoform_id)` mapping is idempotent. Mapping one
read ID to two different isoforms is fatal.

An observation whose read ID has no assignment contributes to join QC as
`unknown_read` but contributes no site universe or modification counts.
Observation sample/assay values that disagree with their modification-manifest
row are fatal. Within an assay and gene, the context for a given
`(chrom, pos0, strand, mod_code)` must be identical, including agreement on
whether it is `NA`; conflicting contexts are fatal.

`--analysis-threshold ASSAY_ID=PROBABILITY` is required exactly once for every
distinct assay in the modification manifest. Missing assays, extra assays, and
duplicate threshold arguments are rejected. Each threshold is finite and in
`[0,1]`. An explicit probability is modified when
`probability >= analysis_threshold` and unmodified when it is lower.
When metadata provides a numeric `source_emission_threshold`, the analysis
threshold must be greater than or equal to it. A lower value is fatal for the
whole aggregation because omitted source candidates would make the requested
hard-call counts incomplete, regardless of the implicit-skip policy.

An `implicit_below_emission_threshold` observation is counted as unmodified only
when all of the following hold:

- the site state is `present` or `context_dependent`;
- `implicit_skip_policy` is `low_probability`;
- `source_emission_threshold` is numeric; and
- `analysis_threshold >= source_emission_threshold`.

Otherwise that observation is counted in `n_unknown`. This prevents a sparse
source encoding from silently turning missing or uninterpretable evidence into
unmodified calls.

The default `--eligibility-profile exploratory` uses `min_callable=1`
after assignment checks. `--eligibility-profile strict` defaults
to `min_covering=20`, `min_callable=10`, `min_candidate_rate=0.8`, and
`min_callable_rate=0.8`, and also requires exact BAM coverage and FASTA
validation. Dorado inputs must additionally have `verified_from_pg` provenance
from coherent caller/model/emission evidence for the actual read sources.
These guardrails are conservative starting values for calibration, not
universal biological cutoffs. The global join default is `0.9` for both the original
assigned population and the nonempty retained population. A failing
sample/assay aborts unless `--allow-low-global-join` is supplied (the former
`--allow-low-join` spelling remains an alias), in which case affected rows are
retained as ineligible.

### `mod-aggregate` outputs

For output prefix `<out>`, the command writes:

- `<out>.mod_join_qc.tsv`
- `<out>.mod_site_join_qc.tsv`
- `<out>.mod_excluded_reads.tsv`
- `<out>.isoform_mod_sites.tsv`
- `<out>.isoform_mod_design.tsv`

When aggregation is invoked by `flow`, these files are first written under
`<prefix>.mod.generations/<run_id>/`. A complete `manifest.json` records tool,
input, option, and output SHA-256 provenance, including the evidence input
and assignment policy. Compatibility files are synchronized
only after the generation is complete, and `<prefix>.mod.current.json` is the
authoritative pointer published last. The pointer is invalidated before a rerun
can replace core outputs. A failed run can therefore leave historical or flat
files on disk, but they are not current; `mod-site-summary` and `mod-contrast`
reject such stale flow-managed flat inputs. Standalone `mod-aggregate` rejects
an output prefix that already has flow generation state, preventing a flat-file
replacement from disagreeing with the current pointer.
Standalone `mod-contrast` likewise rejects a flow-managed `--out` prefix so it
cannot replace the flat contrast file without publishing a new generation.

The site universe contains joined observations keyed by
`(assay_id, gene, chrom, pos0, strand, mod_code)`. Each universe site is expanded
to every sample participating in that assay and every catalog isoform in that
gene. This expansion makes structural absence and genuine zero-observation rows
explicit. Sites observed only on excluded assigned reads stay in the universe.
Sites observed only on unassigned reads do not enter the universe.
They are nevertheless retained in `mod_site_join_qc.tsv`, including zero-join
sites.

`site_id` is the string `chrom:pos0:strand`, for example `chr1:1042:+`. It
deliberately excludes `mod_code`; the stable comparison identity is therefore
`(site_id, mod_code)`. The full sites table, design table, contrast spec, and
contrast output all retain `mod_code` as a separate column.

Rows are deterministic. Join QC is ordered by assay then sample. Site-local join
QC is ordered by assay, sample, chromosome, position, strand, and modification
code. Site rows are ordered by assay, sample, gene, isoform, chromosome,
position, strand, and modification code; design rows inherit that order.

#### Join QC (`*.mod_join_qc.tsv`)

The exact header is:

```tsv
assay_id	analysis_threshold	sample	input_rows	valid_rows	projected_rows	joined_rows	joined_reads	assigned_reads	read_join_rate	observation_join_rate	unknown_read	unknown_sample	unknown_isoform	duplicate_exact	duplicate_conflict	unprojectable	invalid_probability	candidate_observations_complete	assignment_basis	retained_reads	retained_joined_reads	retained_read_join_rate	excluded_shared_reads	excluded_gene_tie_reads	excluded_unverified_reads	excluded_weak_structure_reads
```

| Column | Meaning |
| --- | --- |
| `assay_id` | Assay compatibility stratum. |
| `analysis_threshold` | Hard-call threshold applied to that assay. |
| `sample` | Biological sample ID. |
| `input_rows` | Physical observation data rows, including exact duplicates. |
| `valid_rows` | Unique validated rows after exact deduplication. |
| `projected_rows` | Rows in genomic coordinates. It currently equals `valid_rows` because normalized input is already genomic. |
| `joined_rows` | Unique observation rows whose read ID joined a unique isoform assignment. |
| `joined_reads` | Distinct joined molecule IDs. |
| `assigned_reads` | Distinct unique-mapping molecules for this sample. This is the `read_join_rate` denominator. |
| `read_join_rate` | Distinct joined reads divided by `assigned_reads`; `0` when there are no assigned reads. This is the first of the two global join checks. Observation reads that never received an assignment (for example reads dropped by per-gene downsampling) stay in `unknown_read` and do not enter the denominator. |
| `observation_join_rate` | `joined_rows / valid_rows`; `0` when there are no valid rows. This is a raw assignment audit and is not the global gate. |
| `unknown_read` | Unique observation rows with no assignment. |
| `unknown_sample` | `0` in successful current output; sample mismatches fail earlier. |
| `unknown_isoform` | `0` in successful current output; unknown assignment isoforms fail earlier. |
| `duplicate_exact` | Physical rows folded because every field matched an earlier row with the same observation key. |
| `duplicate_conflict` | `0` in successful current output; conflicting duplicates are fatal. |
| `unprojectable` | `0` for the current normalized-genomic input boundary. |
| `invalid_probability` | `0` in successful current output; invalid probabilities are fatal. |
| `candidate_observations_complete` | Metadata assertion copied for audit. |
| `assignment_basis` | Evidence used for this sample and assay, as listed above. |
| `retained_reads` | Assigned reads remaining after the four mutually exclusive exclusion counts are subtracted. |
| `retained_joined_reads` | Retained molecules joined to at least one observation. |
| `retained_read_join_rate` | `retained_joined_reads / retained_reads`, or `NA` if none were retained. The same global minimum applies when defined. |
| `excluded_shared_reads`, `excluded_gene_tie_reads`, `excluded_unverified_reads`, `excluded_weak_structure_reads` | Assigned molecules removed by reason, including molecules with no observations. |

#### Excluded molecules (`*.mod_excluded_reads.tsv`)

```tsv
assay_id	sample	read_id	reason
```

One row per excluded molecule per assay, ordered by assay, sample and read
ID. The four reasons follow the priority above. The chosen abundance model
is available by joining on `read_id` in the original mapping.

#### Single-gene selection and modification scope

`flow-gene` adds `<prefix>_selection.json` (schema version 1) and
`<prefix>_selection.tsv`. The JSON records normalized/reference/source hashes,
per-reference span signatures, sample/group identities, snapshot file hashes,
selection/discovery settings, requested/effective clustering threads and any
parent provenance. `output_root` records the canonical producing directory,
even if the provenance file is later copied. Only `status=complete` with matching inputs is reusable.
`selection_policy` names the read selection rule. It is
`global_longest_first_span_or_exon_overlap_v2` since reads lying in the exons of
a target transcript are selected whatever share of its span they cover; a
selection recorded as `global_longest_first_span_overlap_v1` is not reusable.
`gene_label_source` distinguishes `reference_gene_id`, `generated_locus` and
`explicit_override` labels.
Per-sample snapshot filenames include the manifest row ordinal and an encoded
sample key, so case-distinct sample IDs remain separate on case-insensitive
filesystems. Use the emitted sample manifest to resolve their paths.
The generated manifest puts `reads` first with `./`-prefixed relative paths,
preserving leading whitespace in output prefixes and `#`-prefixed sample IDs.
`publishing` and `no_selected_reads` are not successful selections.

Selection TSV columns distinguish source/valid/rejected/unknown-strand/target-
chromosome **alignment rows** from candidate/rejected/selected **molecules**.
Rejected candidates are molecules whose globally preferred alignment fails
target selection. 5'/3' overhang counts and maximum lengths use biological
strand orientation. Unselected whole-genome unique-molecule totals are not
computed. Counts are not doubled by the two scans.

In single-gene modification output, join QC inserts `input_scope`,
`join_status`, and `qc_schema_version` (currently 2) before `assignment_basis`. `input_scope` is
`selected_read_span_union_v1`; the exact pre-sampling span union is recorded in
the generation manifest. `input_rows` is the number of retained physical rows
before deduplication; `valid_rows` is after deduplication. `join_status` is
`ok`, `low_join`, `no_retained_reads` or `no_assigned_reads`. The last state uses `NA` for
`read_join_rate` and skips only the zero-denominator global join gate.
Ordinary flow and standalone aggregation retain the header and zero-denominator
behavior documented above.

`<prefix>.mod_region_filter.tsv` contains one row per sample/assay: `source_rows`,
`in_scope_rows`, `out_of_scope_rows`, `valid_rows`, `duplicate_exact`, and the
scope identifier. The first three count physical rows, with source = in + out.
`coverage_total_records`, `coverage_requested_reads`, and `coverage_retained_reads`
are `NA` without coverage input. Duplicate conflicts are checked within retained
observations and requested primary alignments; this audit does not certify
uniqueness outside the analysis scope. Site QC retains every observation at a
kept site, even when its read is unassigned.

The filter audit, scope and selection fingerprints are managed by the same
modification generation as site/design/contrast outputs. A current-pointer
consumer rejects a modified scoped audit or changed selection inputs.

#### Site-local join QC (`*.mod_site_join_qc.tsv`)

The exact header is:

```tsv
assay_id	sample	site_id	chrom	pos0	strand	mod_code	input_rows	joined_rows	observation_join_rate	passes_min_join_rate
```

Each normalized observation key contains one read and one genomic site, so
`input_rows` and `joined_rows` are distinct read-site counts after exact
deduplication. The rate is `joined_rows / input_rows`, so rows whose read was
never assigned remain visible in this audit. `passes_min_join_rate` compares
that raw rate with `--min-read-join-rate`, but it is not an eligibility gate:
caller files can legitimately retain reads removed by clustering downsampling.
The global `read_join_rate` and `retained_read_join_rate` checks determine join eligibility. The
`site_join_rate_low` token remains accepted when summarizing older site tables,
but current aggregation does not emit it.

#### Complete site table (`*.isoform_mod_sites.tsv`)

The exact header is:

```tsv
assay_id	analysis_threshold	sample	group	gene	isoform_id	site_id	chrom	pos0	strand	mod_code	context	site_state	coverage_basis	eligibility_profile	n_assigned	n_covering	n_not_candidate	n_candidate	candidate_rate	n_callable	callable_rate	n_modified	n_unmodified	n_unknown	mod_fraction	mean_probability	ci_low	ci_high	eligibility	eligibility_reason	assignment_basis	n_excluded_assigned	n_excluded_covering	n_excluded_candidate	n_excluded_callable	n_excluded_modified	n_shared_callable	n_gene_tie_callable	n_unverified_callable	n_weak_structure_callable	all_assigned_mod_fraction	n_tied_covering	n_tied_candidate	n_tied_callable	n_tied_modified	sensitivity_low	sensitivity_high
```

| Column | Meaning |
| --- | --- |
| `assay_id` | Assay compatibility stratum. |
| `analysis_threshold` | Applied hard-call threshold. |
| `sample` | Biological sample ID. |
| `group` | Sample-manifest group, or `NA`. |
| `gene` | Single gene ID from isoform metadata; missing or multi-gene (`||`) metadata is rejected. |
| `isoform_id` | Catalog isoform ID. |
| `site_id` | Genomic `chrom:pos0:strand` identity, excluding modification code. |
| `chrom` | Reference sequence name. |
| `pos0` | Zero-based genomic base coordinate. |
| `strand` | `+` or `-`. |
| `mod_code` | SAM-style modification identity retained separately from `site_id`. |
| `context` | Shared caller context/rule label, or `NA`. |
| `site_state` | `present`, `structurally_absent`, `context_dependent`, `reference_base_mismatch`, or `unprojectable`. |
| `coverage_basis` | Coverage provenance token: `bam_exact` when a coverage BAM was supplied, otherwise `unavailable`. `bed_approximate` remains reserved. |
| `eligibility_profile` | `exploratory` or `strict`; this makes the meaning of `eligible` explicit in every row. |
| `n_assigned` | Retained molecules assigned to this sample/isoform, independent of whether they have a candidate observation at this site. |
| `n_covering` | Retained molecules whose primary alignment covers the genomic base with a CIGAR `M`, `=`, or `X` operation. Deletions, reference skips, insertions, and clips do not cover a genomic base. It is numeric, including zero, for `bam_exact` and `NA` for `unavailable`. |
| `n_not_candidate` | `n_covering - n_candidate` when exact coverage is available; otherwise `NA`. |
| `n_candidate` | Retained candidate observations represented for this sample/isoform/site. |
| `candidate_rate` | `n_candidate / n_covering` for positive exact coverage; otherwise `NA`. |
| `n_callable` | Candidate observations with an interpretable thresholded state. |
| `callable_rate` | `n_callable / n_covering` for positive exact coverage; otherwise `NA`. |
| `n_modified` | Callable observations with explicit probability at or above the analysis threshold. |
| `n_unmodified` | Explicit probabilities below threshold plus any implicit-below-threshold observations that satisfy the implicit-call rule. |
| `n_unknown` | Represented candidates excluded from the callable denominator. Always `n_candidate - n_callable`. |
| `mod_fraction` | `n_modified / n_callable` when the denominator is defined; otherwise `NA`. |
| `mean_probability` | Arithmetic mean of explicit probabilities only. Implicit unmodified observations are not inserted as zeroes. |
| `ci_low` | Lower bound of the Wilson 95% interval when `mod_fraction` is defined; otherwise `NA`. |
| `ci_high` | Upper bound of the Wilson 95% interval when `mod_fraction` is defined; otherwise `NA`. |
| `eligibility` | Derived token `eligible` only when `eligibility_reason=ok`; otherwise `ineligible`. |
| `eligibility_reason` | Stable reason described under eligibility below. |
| `assignment_basis` | Evidence used, as in join QC. |
| `n_excluded_assigned` | Excluded molecules allocated to this sample and isoform across all sites. |
| `n_excluded_covering` | Excluded molecules with exact coverage here, or `NA` without a BAM. |
| `n_excluded_candidate` | Excluded molecules with a candidate observation here. |
| `n_excluded_callable` | Excluded molecules with interpretable calls here. |
| `n_excluded_modified` | Excluded callable molecules above or at the threshold. |
| `n_shared_callable`, `n_gene_tie_callable`, `n_unverified_callable`, `n_weak_structure_callable` | Mutually exclusive counts that sum to `n_excluded_callable`. |
| `all_assigned_mod_fraction` | `(n_modified + n_excluded_modified) / (n_callable + n_excluded_callable)` when the combined denominator is defined. Descriptive only. |
| `n_tied_covering` | Shared reads covering this site for which the model is any best fit, including reads allocated to other models. |
| `n_tied_candidate`, `n_tied_callable`, `n_tied_modified` | Candidate, callable and modified counts for that same set, evaluated in this model's site context. |
| `sensitivity_low`, `sensitivity_high` | Marginal extreme fractions after considering missing calls and all tied molecules. Defined when the retained fraction, exact BAM coverage and complete lists of alternatives are available. |

Only retained molecules contribute to the primary counts, rates, mean,
Wilson interval, design and contrasts. An unknown excluded observation can
invalidate the all-assigned fraction without invalidating the retained one.
The interval is conditional on the retained callable set and does not model
assignment uncertainty.

`n_shared_callable` counts only shared reads allocated to this model.
`n_tied_callable` includes each shared read in every equally good model.
These model sets overlap and must never be summed to report molecule counts.
A model can have no expression assignments yet still be a possible source of
a fragment. In this case `unresolved_assignment` can apply even with
`n_excluded_assigned=0`. The `n_tied_*` fields require full evidence or a BAM
recheck of a bare mapping. A legacy sparse list does not record every original
alternative. Without BAM coverage `n_tied_covering` and both extremes are `NA`.

For a defined retained fraction, let `M`, `N`, `C` be retained modified,
callable and covering counts. Let `m`, `n`, `c` be the corresponding
`n_tied_*` counts. The low scenario counts all missing retained calls as
negative and adds every possible negative tied molecule. The high scenario
counts all missing retained calls as positive and adds every possible
positive tied molecule.

```text
sensitivity_low  = M / (C + c - m)
sensitivity_high = (M + C - N + c - n + m) / (C + c - n + m)
```

These extremes describe the retained reads and the reads excluded as
`shared`. They omit other exclusion reasons, caller errors, missing catalog
models and unsampled reads. They impose no abundance quotas. They are
sensitivity checks, separate from the Wilson interval, and have no effect
on eligibility. For a same-sample difference A minus B, conservative
extremes are `low_A - high_B` and `high_A - low_B`. The two marginal
extremes may require incompatible allocations of the same read.

Site state is calculated after joining abutting blocks in each catalog
isoform. The chromosome and strand
must match and `pos0` must lie inside an exon. Flank inference uses `context`, or
falls back to metadata `candidate_rule` when `context=NA`. The required flank is
two bases for `DRACH` (case-insensitive); for an odd-length string longer than one
containing only IUPAC DNA/RNA symbols (case-insensitive), it is half the string
length; other labels require no flank. A base inside an exon but too close
to that exon's boundary for the flank is `context_dependent`. A
chromosome/strand mismatch or a base outside all exons is `structurally_absent`.
An isoform with unknown strand is `unprojectable`. When `--reference-fasta` is
supplied, the genomic base is oriented to the site strand and compared with the
canonical base at the start of `mod_code` (`U` is compared as genomic `T`).
A mismatch is `reference_base_mismatch` and is not callable.

#### Site summary (`*.mod_site_summary.tsv`)

`mod-site-summary` streams current 48-column site tables, previous 31-column
tables and v0.3.0 27-column tables. Only the last format defaults to
`eligibility_profile=exploratory`. Older tables retain their original
eligibility decisions. The output header follows.

```tsv
assay_id	analysis_threshold	sample	group	gene	site_id	chrom	pos0	strand	mod_code	context	coverage_basis	eligibility_profile	n_isoforms_total	n_isoforms_assigned	n_isoforms_present	n_isoforms_eligible	n_isoforms_site_absent	n_isoforms_context_dependent	n_isoforms_reference_base_mismatch	n_isoforms_unprojectable	n_isoforms_incomplete_candidate_universe	n_isoforms_join_rate_low	n_isoforms_site_join_rate_low	n_isoforms_unknown_denominator	n_isoforms_coverage_unavailable	n_isoforms_reference_unvalidated	n_isoforms_low_covering	n_isoforms_low_callable	n_isoforms_low_candidate_rate	n_isoforms_low_callable_rate	n_isoforms_provenance_unverified	n_isoforms_other_ineligible	min_eligible_n_covering	min_eligible_n_callable	summary_state	n_isoforms_unresolved_assignment
```

`summary_state` is `shared_eligible`, `single_eligible`, or
`no_eligible_isoform` according to whether 2+, 1, or 0 isoforms are eligible.
In current inputs `n_isoforms_assigned` counts models with retained assignments.
`n_isoforms_unresolved_assignment` counts present models with only excluded
coverage or candidates when that reason takes priority.
Every current present-site eligibility reason has a dedicated count column.
`n_isoforms_other_ineligible` is reserved for unknown future extensions.
Eligible minima are `NA` when no isoform is eligible;
the covering minimum is also `NA` when coverage is unavailable.

#### Comparison design (`*.isoform_mod_design.tsv`)

The exact header is:

```tsv
assay_id	analysis_threshold	sample	group	gene	site_id	mod_code	isoform_id	n_modified	n_unmodified	mod_fraction	eligibility	eligibility_reason
```

This projects comparison counts from the complete site table and includes both
eligible and ineligible rows. `group` may be `NA`; `mod_fraction` is numeric only
for an eligible row and is forced to `NA` for every ineligible row, even when the
audit table retains a descriptive fraction. Counts are always non-negative
integers, including zero. The other
columns have the meanings above. In particular, `mod_code` remains part of the
comparison key even though it is not embedded in `site_id`.

`mod-contrast` accepts a design file only when this exact header is present and
at least one row exists. Its row uniqueness key is
`(assay_id, sample, gene, site_id, mod_code, isoform_id)`. Thresholds must be
finite, in `[0,1]`, and identical for every row in an assay. A numeric
`mod_fraction` must equal `n_modified / (n_modified + n_unmodified)` within
floating-point tolerance and therefore requires a nonzero denominator.
`eligibility=eligible` requires `eligibility_reason=ok` and a numeric fraction;
`eligibility=ineligible` requires a reason other than `ok`.

### Denominator and eligibility truth tables

For a retained candidate, accounting follows this table. Here “callable site
state” means `present` or `context_dependent`, `T` is the analysis threshold, and
`E` is the source emission threshold.

| Input condition | `n_candidate` | `n_modified` | `n_unmodified` | `n_unknown` | Explicit-probability mean |
| --- | ---: | ---: | ---: | ---: | --- |
| Explicit probability, callable site state, `p >= T` | +1 | +1 | +0 | +0 | Include `p` |
| Explicit probability, callable site state, `p < T` | +1 | +0 | +1 | +0 | Include `p` |
| Implicit below threshold, callable site state, policy `low_probability`, and `T >= E` | +1 | +0 | +1 | +0 | No contribution |
| Implicit below threshold at a callable site state with a policy other than `low_probability` | +1 | +0 | +0 | +1 | No contribution |
| `unknown` observation | +1 | +0 | +0 | +1 | No contribution |
| Any represented observation at a `structurally_absent` or `unprojectable` site | +1 | +0 | +0 | +1 | Explicit probabilities are not summarized |
| No represented observation in an expanded sample/isoform/site row | 0 | 0 | 0 | 0 | `NA` |

For every row, `n_callable = n_modified + n_unmodified` and
`n_candidate = n_callable + n_unknown`. The output meaning of zero versus `NA`
is:

| Condition | Counts | `mod_fraction` and Wilson CI | Interpretation |
| --- | --- | --- | --- |
| Complete candidate universe, callable site state, `n_callable > 0` | Numeric, possibly zero | Numeric; `mod_fraction` may be exactly `0` | A denominator exists. Zero modified calls is an observed zero. |
| Same as above with `n_unknown > 0` | Numeric | `NA` | The represented denominator is partly unknown and is fail-closed. |
| `n_callable = 0` | Counts are `0` or represented as unknown | `NA` | No callable denominator exists. |
| `candidate_observations_complete=false` | Thresholded counts and explicit mean may still be numeric | `NA` | The retained candidate universe is incomplete, so a fraction is not estimated. |
| `structurally_absent` or `unprojectable` | Counts remain explicit audit integers | `NA` | Modification fraction is not biologically defined for that isoform/site. |
| `context_dependent`, complete universe, `n_callable > 0` | Numeric | Numeric | The descriptive denominator exists, but the row remains ineligible for contrast. |
| No coverage BAM supplied | `n_covering=NA`, coverage-derived fields `NA` | Not applicable | `coverage_basis=unavailable`; zero must not be substituted for missing coverage. |

Eligibility is independent of whether a descriptive fraction happens to be
numeric. The first applicable rule below determines `eligibility_reason`:

| Priority | Condition | `eligibility_reason` | `eligibility` |
| ---: | --- | --- | --- |
| 1 | `site_state=structurally_absent` | `site_absent` | `ineligible` |
| 2 | `site_state=context_dependent` | `context_dependent` | `ineligible` |
| 3 | `site_state=reference_base_mismatch` | `reference_base_mismatch` | `ineligible` |
| 4 | `site_state=unprojectable` | `unprojectable` | `ineligible` |
| 5 | Present site with incomplete candidate universe | `incomplete_candidate_universe` | `ineligible` |
| 6 | Present site in a sample/assay retained with `--allow-low-global-join` after failing the global read-join threshold | `join_rate_low` | `ineligible` |
| 7 | Present site with a retained unknown observation or a retained implicit observation that is not callable | `unknown_denominator` | `ineligible` |
| 8 | Strict profile without exact BAM coverage | `coverage_unavailable` | `ineligible` |
| 9 | Strict profile without FASTA validation | `reference_unvalidated` | `ineligible` |
| 10 | Strict Dorado row without verified caller/model/emission provenance | `provenance_unverified` | `ineligible` |
| 11 | Only excluded or tied reads cover the site, or only their candidate calls exist without a BAM | `unresolved_assignment` | `ineligible` |
| 12 | Strict profile with `n_covering < min_covering` | `low_covering` | `ineligible` |
| 13 | Any profile with `n_callable < min_callable` | `low_callable` | `ineligible` |
| 14 | Strict profile with `candidate_rate < min_candidate_rate` | `low_candidate_rate` | `ineligible` |
| 15 | Strict profile with `callable_rate < min_callable_rate` | `low_callable_rate` | `ineligible` |
| 16 | All preceding conditions pass | `ok` | `eligible` |

Consequently, an isoform or interaction contrast uses a site only when both
isoform rows are independently `eligible` in the same sample. Structural exon
differences and splice-dependent contexts are not converted into modification
differences.

### Explicit contrast specification

`mod-contrast --contrasts` requires this exact header:

```tsv
contrast_type	assay_id	gene	site_id	mod_code	isoform_a	isoform_b	group_a	group_b
```

Required strings cannot be empty, `NA`, or contain control characters. Optional
values use literal `NA`, not an empty field. `site_id` and `mod_code` are exact,
separate selectors. The three contrast forms are:

| `contrast_type` | `isoform_a` | `isoform_b` | `group_a` | `group_b` |
| --- | --- | --- | --- | --- |
| `isoform_effect` | required | required | optional filter or `NA` | must be `NA` |
| `condition_effect` | required | must be `NA` | required baseline group | required comparator group |
| `isoform_condition_interaction` | required | required | required baseline group | required comparator group |

At least one specification row is required. Each specification row generates
one result; duplicate specification rows are not folded. For isoform and
interaction effects, `isoform_a` and `isoform_b` must differ. For condition and
interaction effects, `group_a` and `group_b` must differ. Referencing an assay
absent from the design is fatal. Other selectors with no eligible match produce
an ineligible output row rather than an error.

### Effect-only contrast output

For output prefix `<out>`, `mod-contrast` writes
`<out>.isoform_mod_contrasts.tsv` with this exact header:

```tsv
contrast_type	assay_id	analysis_threshold	gene	site_id	mod_code	isoform_a	isoform_b	group_a	group_b	n_eligible_samples	delta_fraction	odds_ratio	interaction_delta	p_value	q_value	method	eligibility_reason
```

Only design rows with `eligibility=eligible` participate. Matching is exact on
`assay_id`, `gene`, `site_id`, and `mod_code`. No contrast pools different assay
strata. Results are sorted by contrast type, then assay, gene, site, modification
code, isoforms, and groups; specification-file order is not preserved. The
output columns are:

| Column | Meaning |
| --- | --- |
| `contrast_type` | Requested contrast family. |
| `assay_id` | Single assay stratum used for the calculation. |
| `analysis_threshold` | Assay threshold copied from the validated design. |
| `gene`, `site_id`, `mod_code` | Exact requested genomic/modification identity. `mod_code` is retained and never collapsed into or dropped from the comparison key. |
| `isoform_a`, `isoform_b` | Requested isoform identities; non-applicable `isoform_b` is `NA`. |
| `group_a`, `group_b` | Requested filters/comparison groups; non-applicable values are `NA`. |
| `n_eligible_samples` | Number of contributing eligible sample rows or within-sample isoform pairs, as defined below. |
| `delta_fraction` | Mean descriptive fraction difference for isoform or condition effects; otherwise `NA`. |
| `odds_ratio` | Descriptive pooled-count odds ratio with a `0.5` correction in all four cells; available only for estimable isoform and condition effects. |
| `interaction_delta` | Difference-in-differences for an interaction; otherwise `NA`. |
| `p_value` | Always `NA` in the current effect-only implementation. |
| `q_value` | Always `NA` in the current effect-only implementation. |
| `method` | Always `effect_only`. |
| `eligibility_reason` | `ok`, `no_shared_eligible_samples`, `missing_eligible_group`, or `missing_paired_group`. |

The implemented effect definitions are:

| Contrast | Effect | `n_eligible_samples` | Eligibility requirement |
| --- | --- | ---: | --- |
| `isoform_effect` | Mean across samples of `fraction(isoform_a) - fraction(isoform_b)` | Number of same-sample eligible isoform pairs | At least one pair. If `group_a` is supplied, it filters the pairs; both rows in a pair must have the same group. |
| `condition_effect` | `mean(group_b) - mean(group_a)` for `isoform_a` | Number of eligible rows in both groups combined | Both groups must contain at least one eligible row. |
| `isoform_condition_interaction` | `mean_group_b[fraction(a)-fraction(b)] - mean_group_a[fraction(a)-fraction(b)]` | Number of same-sample eligible isoform pairs in both groups combined | Both groups must contain at least one eligible pair, and paired rows must have the same group. |

For isoform effects, the odds ratio compares pooled counts for isoform A against
isoform B. For condition effects, it compares group B against group A. The
formula for left versus right is
`((modified_left + 0.5) * (unmodified_right + 0.5)) /
((unmodified_left + 0.5) * (modified_right + 0.5))`. It is a descriptive effect
size only: reads are not treated as biological replicates, and no inferential
test or multiple-testing adjustment is performed.

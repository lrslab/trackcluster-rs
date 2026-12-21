# Pipeline tutorial (Rust)

This document walks through the **end-to-end** Rust workflow, step by step, with examples.

If the isoforms are already given, run `count` or `count-multi` with
`--assign-against-catalog` directly. The [direct-counting tutorial](COUNTING.md)
provides the inputs, commands and expected outputs; preparation and discovery
are not required for that workflow.

Use a dedicated output directory whose complete tree is owned by TrackCluster.
The reads, reference, sample manifest, and every reads path named by a manifest
must remain outside `--output-root`. `flow`, `preparedir`, and output-root
recounting verify this boundary before mutation and reject pre-existing
symlink or hard-link aliases in the managed tree.

You can run the whole pipeline in three ways:

1. **One-command mode (recommended)**: run `trackcluster flow` (does `preparedir` + per-gene clustering + merge + `count` + `desc`).
2. **Single-file mode**: run `trackcluster clusterj|cluster` directly on `reads.bed` + `ref.bed` (good for small inputs).
3. **Manual gene-batched mode**: run `preparedir` -> `clusterj_batch` -> combine outputs -> `count` + `desc` (junction-mode batch runner).

If per-gene clustering already completed, `trackcluster flow --count-only` can rerun just the final merge/count/description stage.

For multi-sample/condition studies, `flow --manifest` discovers pooled isoforms
and writes per-sample usage. `count-multi` quantifies an existing catalog from
either discovery mappings or direct read assignment.

## Novel-gene discovery

This optional stage follows the original TrackCluster's
[region construction and subtraction](https://github.com/Runsheng/trackcluster/blob/04042cf7d2da046424c82e1d2e5abdf5b2d56d9c/trackcluster/pre.py#L51)
and [second discovery pass](https://github.com/Runsheng/trackcluster/blob/04042cf7d2da046424c82e1d2e5abdf5b2d56d9c/trackcluster/flow.py#L343).
It is disabled by default. Rust performs the interval operations internally;
bedtools is not required.

```bash
trackcluster flow \
  --reads examples/novel.reads.bed --reference examples/ref.bed \
  --output-root out/novel --prefix sample \
  --find-novel-genes --novel-gene-min-reads 5

# Reuse the discovered catalog and selected genes without rerunning discovery.
trackcluster flow --count-only \
  --reference examples/ref.bed --output-root out/novel --prefix sample
```

The example contains one annotated-gene read and five reads from a new locus.
The enabled run counts all six. The steps are:

1. Complete annotated-gene discovery and retain the original unmatched-read
   snapshot in `_novel.bed`.
2. Merge overlapping or directly adjacent spans separately for each chromosome
   and strand, including transitive overlaps. Count molecules after global
   per-sample deduplication. Unstranded reads remain unused.
3. Retain regions with at least `--novel-gene-min-reads` molecules. Exclude an
   entire region if it overlaps a same-strand discovered isoform meeting that
   support threshold. Either both span fractions pass (region fraction uses
   `--prepare-fraction-read`, isoform fraction uses `--prepare-fraction-ref`),
   or at least half of the region lies in the isoform's exons. The second
   test keeps a short region inside an exon of a long isoform, such as an
   extended 3' end, from being reported as a gene. Its reads stay in
   `_novel_unused.bed`.
   Support here is distinct discovery read membership before final unique or
   fractional assignment and before count scaling; it does not depend on
   `--name2-mode`.
4. Name each region `NOVEL_<chrom>_<start>_<end>_f` or `_r` using half-open BED
   coordinates. Select its unmatched reads using the two span fractions, then
   run the configured clustering algorithm. A region mark has no exons, so
   the exon test does not apply here. The locus support
   threshold is applied before this read selection. Region marks are removed
   before correction/merging and provide no junction, terminal or count evidence.
5. Include read-derived novel isoforms in the main catalog and counts, as well
   as `_isoform_novel.bed`. The normal sampling, per-sample counting, poly(A),
   modification and description stages use the combined outputs. Description
   compares against the supplied biological annotation, never the region marks.

Candidate decisions are recorded in `_novel_loci.tsv`; retained region marks
are in `_novel_regions.bed`. Excluded unmatched reads are in `_novel_unused.bed`
and the merged `_unused.bed`. The selection JSON binds these artifacts by hash
for recounting. A run with only novel reads works; if no region qualifies, an
enabled run succeeds with empty count/catalog outputs and audited unused reads.
The unflagged no-gene behavior remains unchanged.

Both passes must complete without gene errors. Novel discovery supports both
`--reads` and `--manifest`, and both `--cluster-mode clusterj` and `cluster`.
It is unavailable in `flow-gene`, whose input selection covers one supplied
reference gene. In pooled runs, a read label in two samples represents two
separate molecules. Novel preparation streams full reads and holds merged
intervals in memory; open gene writers are bounded. Very large individual
loci still follow the existing per-gene memory and sampling limits.

## Prerequisites

Build the binaries:

```bash
cargo build --release
```

You should have:

- `./target/release/trackcluster`
- `./target/release/clusterj_batch`

## Inputs

- **Reads**: BED12 / bigGenePred-like (0-based, half-open).
- **Reference**: BED12 / bigGenePred-like, ideally with gene names populated in the extra fields.

For FASTQ or unaligned basecalls, follow
[upstream alignment and BAM import](INTERCHANGE.md#align-reads-to-the-genome)
first. Align to the genome assembly used by the annotation and preserve source
read names and poly(A)/modification tags. `flow --reads` accepts converted BED;
it does not run an aligner. The BAM converter derives strand from flag `0x10`,
so cDNA libraries with both transcript orientations need orientation review
before import.

Notes:

- Most commands say "sorted recommended". The current implementation will work on unsorted inputs, but performance and determinism are best on sorted inputs.
- Gene names in this rewrite are stored in extra field index `5` (the 6th "extra" column beyond BED12). Multiple genes can be joined with `||`. Unassigned is `none`.
- Gene-selection inputs such as `clusterj_batch --gene-list` and
  `--downsample-gene` use biological gene IDs. Per-gene directories and files
  use encoded `<gene-path-key>` values recorded in `<prefix>_gene_paths.tsv`;
  never substitute a folder name for a biological ID.

## Option A (recommended) - One-command mode (`trackcluster flow`)

### What this does

`trackcluster flow` runs the legacy-style end-to-end pipeline in one command:

1. prepare per-gene folders (dedup + gene assignment)
2. run per-gene clustering internally (`clusterj` by default, or overlap-mode `cluster` with `--cluster-mode cluster`)
3. optionally discover unannotated loci with `--find-novel-genes`, then merge all selected per-gene isoforms/unused reads into `<prefix>_isoform.bed` and `<prefix>_unused.bed`
4. run `count` and `desc` on the merged isoforms

### Command

```bash
trackcluster flow \
  --reads reads.bed \
  --reference ref.bed \
  --output-root out \
  --prefix sample \
  --threads 8
```

Defaults:
- `--cluster-mode clusterj` (junction mode). Use `--cluster-mode cluster` for the legacy overlap/intersection path.
- `--sw-score -1` (the `flow` default in both cluster modes; treat reads as
  having no SW/SL 5' signal while keeping ordinary merging). Pass
  `--sw-score 11` only when BED score is valid SL/SW 5' evidence. The direct
  `trackcluster cluster` command separately defaults to `11` for legacy
  overlap-mode compatibility.
- `--name2-mode coverage` (memory-friendly). Use `--name2-mode full` to embed read IDs in the isoform BED (larger outputs); otherwise rely on `*_read_to_isoform.tsv` for counting.
- SL-supported junction-mode 5' merge controls default to `--sl-partial-5prime-offset 15`, `--sl-same-junction-5prime-offset 25`, `--sl-5prime-cluster-offset 15`, and `--sl-5prime-min-support 2`.
- Supported same-junction 3' terminal clusters are retained as isoforms with `--same-junction-3prime-offset 50`, `--3prime-min-support 5`, and a default `--3prime-cluster-offset` equal to the active junction correction offset. A cluster is a pile of reads, compared by where most of them end ([end sites](behavior/cluster.md#junction-mode-end-sites)), and its isoform ends there.
- `--max-reads-per-gene 5000` (runtime- and memory-bounded cap; set `0` to disable). This lower default protects high-expression, single-exon loci such as mitochondrial `cox1`, whose diverse read endpoints can otherwise drive near-quadratic merge work. With the default 500-read merge batch it admits at most ten input batches per gene. Every read of a gene over the cap is equally likely to be sampled, wherever it lies in the gene, and `--downsample-seed` changes which reads are. Counts/usage tables are scaled when downsampling occurs. If an actually downsampled gene shares a molecule ID with another selected gene, final flow/count-only processing fails before publishing merged abundance outputs because independent per-gene reservoirs cannot preserve cross-gene candidate probabilities. Disable the cap or exclude every affected gene from downsampling.
- `--invalid-read-policy skip`: exclude only an individual malformed read track or a track with an empty read ID and continue with the valid tracks. Use `--invalid-read-policy fail` for strict read parsing.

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

Notes for overlap mode:
- `flow` writes per-gene overlap isoforms as `*_simple_coverage.bed` under the gene folders, then merges them into `<prefix>_isoform.bed`.
- The run summary switches to `cluster_batch_summary.txt`.
  `cluster_batch_errors.txt` is present only when errors are recorded, and
  `cluster_batch_downsample.tsv` only when downsampling occurs.
- In the second overlap pass, a short read is protected only when its score is at or above `--sw-score`; with `--sw-score -1`, ordinary short-read merging still runs.

Count-only rerun:

```bash
trackcluster flow \
  --count-only \
  --reference ref.bed \
  --output-root out \
  --prefix sample
```

Use this when the per-gene folders already contain completed clustering outputs and you only need to regenerate merged isoforms, counts, multi-sample usage, or desc tables. `--count-only` uses `<prefix>_gene.txt` and `<prefix>_gene_paths.tsv` when they exist. A standalone batch tree without prefix-scoped metadata falls back to its versioned `clusterj_batch_gene_paths.tsv` or `cluster_batch_gene_paths.tsv`; arbitrary directories are never treated as the active gene set. It verifies every selected gene's completion manifest, current prepared-input hashes, cluster mode/tool identity, and every recorded output hash/count before publishing a merged file. A missing or stale artifact fails the entire rerun with a request to rebuild the producing flow or batch run; genes are never silently skipped. In unique assignment mode, the selected mapping used for counts is written to `<prefix>_read_to_isoform.unique.tsv`.

### Multi-sample pooled command

Manifest TSV (`samples.tsv`):

```tsv
sample	group	reads
S1	control	S1.reads.bed
S2	treated	S2.reads.bed
```

Run pooled clustering once, then compute per-sample usage:

```bash
trackcluster flow \
  --manifest samples.tsv \
  --reference ref.bed \
  --output-root out \
  --prefix pooled
```

### Outputs

Under `--output-root`:

- `sample_gene.txt`, `sample_dedup.bed`, `sample_novel.bed`
- `sample_gene_paths.tsv` (biological gene ID to filesystem-key mapping)
- `sample_rejected_reads.tsv` (read tracks rejected during preparation)
- per-gene folders with per-gene clustering outputs
- `<gene-path-key>/rejected_reads.tsv` (read tracks rejected while loading that gene)
- `sample_isoform.bed`, `sample_unused.bed`
- `sample_read_to_isoform.tsv`
- `sample_read_to_isoform.unique.tsv` (unique assignment mode; selected mapping used for final counts)
- `sample_unassigned_reads.tsv` (unique assignment mode; clustered reads that fit no isoform, with the reason for each)
- `sample_shared_reads.tsv` (unique assignment mode; assigned reads that fit several isoforms equally well and were shared among them)
- `sample_gene_id_ties.tsv` (molecules that needed a gene ID tie-break)
- `sample_assignment_evidence.tsv` (one row per uniquely assigned read, including all equally good alternatives)
- `sample_unique_assignment.provenance.tsv` (unique mode; effective junction tolerance and one-to-one/no-collapse matching policy)
- `sample_isoform_count.csv`
- `sample_desc.txt`, `sample_class4.txt`, `sample_class12.txt`, `sample_fusion.txt`

In manifest mode:

- `pooled_pooled_reads.bed` (only if `--emit-pooled-reads`; sample-tagged IDs like `S1::read123`)
- `pooled.isoform_count.csv` (aggregate counts derived from the per-sample matrix)
- `pooled.isoform_usage.long.tsv`
- `pooled.isoform_counts.matrix.tsv`
- `pooled.isoform_usage.group.tsv` (when at least one sample has a non-empty `group`)

In manifest mode, `pooled_isoform_count.csv` is synchronized from `pooled.isoform_count.csv`. This keeps the main total-count output consistent with the per-sample matrix and usage tables.

The batch runner also writes:

- `clusterj_batch_summary.txt` / `cluster_batch_summary.txt`
- `clusterj_batch_errors.txt` / `cluster_batch_errors.txt` (only when errors
  are recorded)
- `clusterj_batch_downsample.tsv` / `cluster_batch_downsample.tsv` (only when downsampling occurs)

By default, an error isolated to one gene is recorded in the matching `*_errors.txt`, that gene is
excluded, and the flow continues through merge/count/description using only complete verified gene
artifacts. The summary status is `partial`. Use `--strict-gene-errors` when any gene failure must
stop the flow before downstream publication. Invalid global inputs/options, output failures,
infrastructure failures, an all-gene failure, and count-only integrity failures remain fatal.

Read-track recovery happens one level below this gene policy. With the default
`--invalid-read-policy skip`, only the bad row is excluded when a read BED record is malformed or
has an empty ID; the gene continues with its usable reads, and the rejection is auditable in the
TSVs above. If every read in a gene is rejected, the gene publishes valid empty artifacts rather
than poisoning unrelated genes. Read-file I/O failures, malformed references, invalid options, and
algorithm/integrity failures still fail their enclosing stage and are not converted into rejected
reads. `--invalid-read-policy fail` restores strict read parsing; combine it with
`--strict-gene-errors` when any resulting gene failure must prevent downstream publication.

This feature adds diagnostic TSVs but does not change the BED, isoform, mapping, count, or
description/classification schemas, nor the clustering/classification algorithms. Because excluded
reads no longer contribute splice-junction, terminal, support, mapping, or abundance evidence, the
resulting isoform calls and classification rows can still differ from a run whose input reads are
all valid.

The direct single-gene `clusterj` and `cluster` commands use the same policy. With
`--out isoform.bed`, their diagnostic is `isoform.rejected_reads.tsv`.

### Optional isoform-level poly(A) summaries

For reads basecalled with Dorado `--estimate-poly-a`, add
`--polya-bam sample.dorado.bam --polya-sample S1` to single-sample flow. For
Nanopolish `polya` output, use `--polya-nanopolish polya_results.tsv` instead.
Add `--polya-manifest polya.tsv` to manifest flow. The poly(A) manifest requires
`sample` and a `bam` or `nanopolish` source column, with optional `group`;
each sample supplies exactly one source path, relative to the manifest.
It must cover exactly the samples in the reads manifest, whose group labels
are inherited. Final assignments must be globally unambiguous.

The optional stage writes `<prefix>.isoform_polya.tsv` with per-sample valid
tail counts, mean, median, quartiles, range and sample standard deviation,
plus `.read_polya.tsv` and `.polya_qc.tsv` audit tables. Dorado `pt:i:-1` and
`pt:i:0` are failures and never enter length statistics. Nanopolish lengths
require `qc_tag=PASS`, retaining fractional and zero estimates. Other QC
results remain missing lengths. Every row records the caller. These statistics use
actual assigned molecules without downsampling count scaling.

Use `polya-aggregate` to summarize an existing discovery or fixed-catalog
assignment independently. The [poly(A) guide](POLYA.md) includes full commands
and missing-data rules.

### Optional isoform-level modification post-processing

Modification import is intentionally separate from isoform discovery. First
normalize each caller output. For a primary genome-aligned Dorado/modBAM, for
example:

```bash
trackcluster mod-import-dorado \
  --sample S1 \
  --assay-id dorado_rna004_m6a \
  --bam S1.aligned.bam \
  --mod-code A+a \
  --model-id rna004_m6a_model \
  --candidate-rule all-target-canonical-bases \
  --source-emission-threshold 0.05 \
  --out S1.mod
```

This writes `S1.mod.observations.tsv`, `S1.mod.assay.json`, and
`S1.mod.import_qc.tsv`. Build one modification manifest row per sample and
compatible assay; `coverage_bam` can be `NA` when exact base-level coverage is
not required:

```tsv
sample	assay_id	observations	assay_metadata	coverage_bam
S1	dorado_rna004_m6a	S1.mod.observations.tsv	S1.mod.assay.json	S1.aligned.bam
S2	dorado_rna004_m6a	S2.mod.observations.tsv	S2.mod.assay.json	S2.aligned.bam
```

Then attach modification aggregation to the manifest-mode flow. It runs only
after the final unique read-to-isoform assignment has been published:

```bash
trackcluster flow \
  --manifest samples.tsv \
  --reference ref.bed \
  --output-root out \
  --prefix pooled \
  --assignment-mode unique \
  --mod-manifest mod_samples.tsv \
  --mod-reference-fasta genome.fa \
  --mod-analysis-threshold dorado_rna004_m6a=0.5 \
  --mod-eligibility-profile strict
```

The optional stage completes a hash-verified generation under
`<prefix>.mod.generations/<run_id>/`, synchronizes the flat compatibility files
`<prefix>.mod_join_qc.tsv`, `<prefix>.mod_site_join_qc.tsv`, `<prefix>.mod_excluded_reads.tsv`,
`<prefix>.isoform_mod_sites.tsv`, and `<prefix>.isoform_mod_design.tsv`, then
publishes `<prefix>.mod.current.json` last. Pass `--mod-contrasts contrasts.tsv`
to also write `<prefix>.isoform_mod_contrasts.tsv`. A rerun invalidates the
current pointer before core outputs can change; if the modification stage then
fails, surviving flat files are stale and downstream site-summary/contrast
commands reject them. Historical generation directories remain for audit.
The same aggregation can be run standalone with `trackcluster mod-aggregate`
when clustering/counting is already complete. Keep the mapping, assignment
evidence and unique-assignment provenance together. Use a new output prefix
for a standalone run.

The expression step may allocate an ambiguous fragment to an isoform.
Both modification profiles exclude that fragment from site coverage,
candidate counts, callable depth, modified counts and intervals. They also
exclude gene ID ties, unverified assignments and reads whose only evidence
against a competing retained or spliced model is too weak. A read extending
one base into an intron cannot establish retention by itself. The
[assignment checks](FORMATS.md#assignment-evidence-for-modifications) use
the aligned exons and, when available, the exact BAM match blocks.

Review `mod_excluded_reads.tsv` and `n_excluded_callable` before interpreting
an effect. `all_assigned_mod_fraction` shows how much the result would change
if all assigned reads were used. Only the retained counts enter the design
and contrasts. With complete assignment evidence and BAM coverage,
`sensitivity_low` and `sensitivity_high` also consider every compatible
shared read, including those assigned elsewhere, and missing observations.
If every covering read was excluded, the retained fraction is
`NA`. The eligible subset can favor longer reads or reads with cleaner
alignments. It estimates the fraction among those molecules in this catalog.

V1 requires exact unique assignment and keeps caller/model/chemistry strata
separate. Missing or unknown observations are not silently classified as
unmodified, and effect-only contrasts report `p_value` and `q_value` as `NA`.
The default `exploratory` eligibility profile is intended for QC and method
development. The `strict` profile additionally requires exact BAM coverage,
FASTA validation, Dorado version/model/threshold provenance verified from one
coherent source `@PG` record, and configurable covering, callable,
candidate-rate, and callable-rate guardrails; its default minima are
20, 10, 0.8, and 0.8 respectively and require caller/model-specific
calibration.
See the [CLI reference](CLI.md#trackcluster-mod-import-dorado), the exact
[modification formats and denominator rules](FORMATS.md#isoform-level-modification-formats),
and the [validation strategy and scientific limitations](MODIFICATION_VALIDATION.md).

### Safe resume and per-gene manifests

Every successfully clustered gene directory contains `run.json`. This versioned completion
manifest records SHA-256 hashes of the prepared reads and reference, all effective clustering and
assignment options, the deterministic per-gene seed, package version, Git commit, source
fingerprint, and hashes, byte sizes, and record counts for each per-gene output. Clean Git builds
use the `clean` marker; Cargo-packaged and dirty-checkout builds hash their actual source tree, so
each edited snapshot has its own SHA-256 identity. A normal rerun reuses a gene only when the
request fingerprint matches exactly and every recorded output still verifies. Existing filenames
without a valid manifest, changed inputs/options/tool versions, and missing or modified outputs are
treated as stale and rebuilt. `--force` always rebuilds and cannot be combined
with `--count-only`, which never executes the per-gene rebuild stage.

Per-gene output files are written and synced under temporary sibling names, then atomically
renamed. `run.json` is invalidated before rebuilding and published last, so an interrupted run
cannot advertise partially replaced files as complete. The three merged flow outputs use the same
temporary-write and atomic-rename protocol. Count/description and multi-sample files are all staged
successfully before their publish phase. Atomicity is per destination file: ordinary filesystems do
not provide a single transaction spanning the full flat output set. If interruption occurs during a
multi-file publish, rerun the command; only a valid per-gene `run.json` is a reusable completion
marker, and derived merged/count/description files are never treated as resumable state. Batch
summaries include one
`resume_decision\t<biological-gene-id>\t<action>\t<reason>` row per gene for
auditability.
The summary also records `gene_error_policy`, `mergeable_genes`,
`excluded_failed_genes`, and `infrastructure_errors`. Failed genes are never read during merging,
even if an older artifact remains in their directory; aggregate downsampling state is rebuilt only
from the mergeable subset.

## Single-gene analysis (`flow-gene`)

Supply all reference transcripts for one gene in a BED12/bigg file. They must
share a chromosome and known strand; gene IDs may be missing. Supply complete
reads or a sample manifest. The program selects the target reads while keeping
the same global longest-alignment deduplication rule as `flow`.

```bash
trackcluster flow-gene \
  --reference examples/ref.bed \
  --manifest examples/single_gene.samples.tsv \
  --output-root out/gene --prefix gene \
  --max-reads-per-gene 0 \
  --mod-manifest examples/single_gene.mod_samples.tsv \
  --mod-analysis-threshold a1=0.5
```

This synthetic example assigns one molecule to `ref_a` for expression.
It fits both models equally well. At `chr1:125:+` the all-assigned fraction
is 1, while the retained fraction is `NA` with reason `unresolved_assignment`.
An unrelated source
observation is counted in the region-filter audit. No biological performance
claim is implied by these tiny inputs. Omit the modification options for core
discovery/counting; use a one-row sample manifest even for single-sample
modification analysis. Existing poly(A), strict-profile and contrast options
work through the shared downstream stages.

Reuse selected reads to compare discovery settings without rescanning complete
reads, using a new output directory:

```bash
trackcluster flow-gene \
  --reference examples/ref.bed \
  --manifest out/gene/gene_selected_samples.tsv \
  --selection-provenance out/gene/gene_selection.json \
  --output-root out/gene_rna004 --prefix gene \
  --max-reads-per-gene 0 --platform-preset rna004
```

Keep the per-reference spans and sample/group identities unchanged, and do not
loosen either preparation overlap threshold. Snapshot hashes and these
conditions are checked. Add the modification options again if this comparison
also needs modification results. For recounting existing discovery, use
`flow-gene --count-only` with the same reference, output root, prefix and sample
manifest; discovery defaults are restored from selection provenance. The two
unique-assignment offsets are not: repeat them if the run was given any.

Clustering has one effective worker. The default 5,000-read cap still applies
unless explicitly disabled. A single-gene reference selects every read that
passes the span or exon test for the target, including reads that
full-reference flow gives to an
overlapping or nested gene they match better, so counts can differ from
full-reference flow. It also cannot diagnose cross-gene fusion. The reported
5'/3' overhangs are geometric diagnostics, not contamination rates. Reads from nested genes can remain entirely within the target span.
For isolated genes, comparisons to full flow should use the same gene label
and disable sampling; reservoir sampling also depends on input ordering.

## Step 0 - Validate inputs (optional but recommended)

Before running the pipeline, sanity-check your files parse cleanly:

```bash
trackcluster validate-bed --input reads.bed
trackcluster validate-bed --input ref.bed
```

If parsing fails, fix the BED12/bigGenePred formatting first (see
[`FORMATS.md`](FORMATS.md)). Use `--lenient` only for the explicitly documented
legacy-repair subset; `trackcluster validate-bed --help` and the
[CLI reference](CLI.md#trackcluster-validate-bed) describe the repair and
report contracts.

## Option B - Manual gene-batched mode (`clusterj_batch`, junction mode)

This manual batched workflow is for `clusterj`. There is currently no separate `cluster_batch` binary; use `trackcluster flow --cluster-mode cluster` when you want the overlap-mode batched path.

### Step 1 - Prepare per-gene folders (`preparedir`)

#### What this step does

`preparedir` creates a "run folder" that mirrors the legacy Python pipeline's layout:

- Deduplicate reads by read name (keeps the read with the longest total exon length).
- Assign each read to one gene (strand-aware; see below).
- Split reads and reference records into one folder per gene.

This bounds the clustering problem to gene-sized chunks (huge speed/memory win).

#### How a read's gene is chosen

A gene is a candidate for a read when one of its reference transcripts, on the
same strand, passes either test:

- **Span test.** The genomic spans overlap by at least `--fraction-read` of the
  read span and `--fraction-ref` of the transcript span.
- **Exon test.** At least half of the read's exonic bases lie in the
  transcript's exons.

The span test counts introns, so on its own it rejects any read that is short
next to a long gene: with the default `--fraction-ref 0.05`, a read in the last
exon of a 40 kb gene needs a 2 kb span. Such reads are mostly 3' fragments, which
are common in direct RNA data. Releases up to 0.3.2 used the span test alone, so
these reads were left in `_novel.bed`, were not counted, and could be reported
by `--find-novel-genes` as a gene inside the annotated exon. The exon test
admits them whatever the gene's length. It has no option; the span fractions
keep their meaning for reads that lie mostly outside annotated exons. A read
with no exonic base in the gene, such as a read inside an intron, passes
neither test in a long gene and remains unmatched.

Matching a short read to a gene does not say which isoform it came from. A
fragment inside the last exon fits every isoform that has that exon. Such
reads are shared among those isoforms; see
[how a read's isoform is chosen](#how-a-reads-isoform-is-chosen).

Neither test can separate a gene nested in a host gene, or two overlapping
same-strand genes, so a read with several candidates goes to the gene whose
annotation it matches best. The candidates are narrowed in this order:

1. For each transcript, count whole introns in order with both boundaries
   within 10 bp, using each intron once. Compare the best transcript per gene
   by this count, then by the number of exact pairs on that transcript.
   Break remaining ties by the number of individual read splice sites within
   10 bp of an annotated site of the same kind in the gene.
2. Drop a gene whose annotated exons cover clearly less of the read than the
   best remaining gene: less by more than one fifth of the read's exonic
   length. Smaller differences are ignored, because annotated transcript ends
   are approximate and a read of a small gene inside a larger gene's exon
   usually overhangs the small gene by a few bases.
3. Keep the gene with the nearest annotated transcript 3' end, then the
   nearest 5' end. Reads are anchored at the poly(A) site, so the 3' end is
   the stronger evidence. Unstranded records use the sum of both distances.
4. Keep the gene with the most exonic overlap.
5. Take the smaller gene ID, for genes whose annotation is indistinguishable.

Every molecule is therefore clustered and counted in exactly one gene folder.
Releases up to 0.3.2 copied such a read into every overlapping gene, which
divided its count and could report its structure as a novel isoform of the
neighbour. The preparation log reports `multi_gene_reads` (reads that had
several candidates) and `gene_id_ties` (those decided by rule 5). The latter
are listed in `<prefix>_gene_id_ties.tsv` and excluded from modification
measurements. A gene that
receives no read gets no folder. `trackcluster addgene` is unchanged and still
labels a read with every overlapping gene.

Some molecules cannot be attributed from structure. A 5'-truncated read that
lies only in exons shared by two genes fits both, and rule 3 gives every such
read to the gene whose annotated start is nearer. The choice is reproducible,
but it is not an estimate of how the two genes share those reads.

#### Command

```bash
trackcluster preparedir \
  --reads reads.bed \
  --reference ref.bed \
  --output-root tracktest \
  --prefix sample \
  --fraction-read 0.01 \
  --fraction-ref 0.05
```

#### Outputs

After running, `tracktest/` contains:

- `tracktest/sample_dedup.bed`
- `tracktest/sample_gene.txt`
- `tracktest/sample_gene_paths.tsv`
- `tracktest/sample_gene_id_ties.tsv`
- `tracktest/sample_novel.bed`
- `tracktest/sample_rejected_reads.tsv`
- `tracktest/<gene-path-key>/<gene-path-key>_nano.bed`
- `tracktest/<gene-path-key>/<gene-path-key>_gff.bed`

`sample_gene.txt` contains biological gene IDs. Use
`sample_gene_paths.tsv` to map them to the encoded keys used in these paths.
Preparation stages bucketed and pooled work before publishing, replaces each
artifact atomically, and publishes `sample_gene.txt` last as the generation
commit marker. If a late filesystem error leaves that file empty, rerun
`preparedir`; batch and count-only paths reject the incomplete generation.

### Step 2 - Cluster per gene in parallel (`clusterj_batch`)

#### What this step does

`clusterj_batch` runs junction-mode clustering for an authoritative gene selection. When preparation is inline, that selection is the just-prepared generation; otherwise `--gene-list` is required and contains one biological gene ID per line. Repeatable `--downsample-gene` values are biological IDs too; neither option accepts encoded directory keys. Arbitrary directory discovery is intentionally disabled so stale gene folders from an earlier preparation are never selected silently.
If you plan to run `trackcluster count --output-root` afterwards, write the batch outputs back into the prepared root so each `<gene-path-key>/` folder still contains `<gene-path-key>_nano.bed`, the key-named per-gene isoform BED, and `<gene-path-key>_read_to_isoform.tsv`. A separate output root is fine for manual concatenation, but it is not a complete per-gene count root unless you also copy the prepared gene inputs.

Blocks of a read or reference isoform that abut are read as one exon: the point where they meet is not a splice junction ([rule](behavior/cluster.md#junction-mode-exons-written-as-several-blocks)).
Internally, 5' truncation collapsing uses a junction-suffix index to avoid quadratic scans on large loci.
A read is a 5'-truncated copy only when it starts inside the exon of its first splice junction; enough reads that start together before that exon are an isoform of their own ([rule](behavior/cluster.md#junction-mode-alternative-starts)).
Low-support splice-junction sites are corrected before merging with `--junction-correction-offset` and `--junction-correction-min-support`, each to the nearest supported site of its own kind, intron start or intron end ([rule](behavior/cluster.md#which-site-a-boundary-is-corrected-to)); a read with a site that has none within the offset goes to `*_unused.bed` and is not counted. An intron that is rare next to a better-supported one within the offset is corrected to it as well, and an intron carried by at least the minimum support of reads makes its own isoform even a few bases from another ([rule](behavior/cluster.md#introns-a-few-bases-apart)).
Supported alternative SL 5' clusters can be protected from merging with the separate `--sl-*` terminal controls exposed by `trackcluster clusterj`, `trackcluster flow`, and `clusterj_batch`; pass a non-negative `--sw-score` such as `11` when BED score should be used as valid SL/SW 5' evidence.
Supported same-junction 3' terminal clusters can be protected with `--same-junction-3prime-offset`, `--3prime-cluster-offset`, and `--3prime-min-support`.
Use `--platform-preset rna002` for RNA002 reads (junction offset `15`; SL 5' offsets `20/25/20`; 3' cluster offset `15`) and `--platform-preset rna004` for RNA004 reads (conservative defaults: junction offset `10`; SL 5' offsets `15/25/15`; 3' cluster offset `10`). Explicit junction correction, SL, and 3' options override the preset.
SL evidence is optional; reads without SL information still use junction correction and normal 5' truncation collapsing, but they are not protected by the SL-cluster rules. For no-SL human data, keep the junction-mode default `--sw-score -1`.
Same-junction 3' retention is independent of SL evidence and is strand-aware. On the minus strand the biological 3' end lies on the lower-coordinate side, but an early stop truncates that side and therefore has a higher `tx_start` than the full-length isoform. Counting defaults to `--assignment-mode unique`, so each read contributes to only the closest compatible catalog isoform; retained 3' early-stop reads therefore count to the closer terminal isoform instead of a longer same-junction reference. Pass `--assignment-mode fractional` for compatibility with split multi-mapped counts from the mapping file.
After merging, each isoform made from reads takes the 5' and 3' ends most of its full-length reads share, not the ends of its longest read; reference isoforms keep their annotated ends, an end kept apart by SL or 3' support lies where most reads of its [site](behavior/cluster.md#junction-mode-end-sites) end, and isoforms with the same junctions that neither end tells apart become one ([rule](behavior/cluster.md#junction-mode-isoform-ends)).

For each gene, it writes:

- `*_simple_coveragej.bed` (isoforms)
- `*_unused.bed` (rare/filtered reads)
- `*_read_to_isoform.tsv` (mapping)
- `rejected_reads.tsv` (malformed/empty-ID input read tracks excluded for this gene)

It also writes run summaries in the output root (e.g. `clusterj_batch_summary.txt`).

#### Command (gene-batched)

```bash
clusterj_batch \
  --input-root tracktest \
  --gene-list tracktest/sample_gene.txt \
  --output-root tracktest \
  --threads 8 \
  --force
```

### Step 3 - Combine per-gene outputs into a single isoform file

`clusterj_batch` produces one isoform BED per gene. Many downstream tools expect a single isoform file, so you usually concatenate them:

```bash
find tracktest -mindepth 2 -maxdepth 2 -name '*_simple_coveragej.bed' -print0 \
  | sort -z \
  | xargs -0 cat > sample_isoform.bed
```

Optional: combine unused reads too:

```bash
find tracktest -mindepth 2 -maxdepth 2 -name '*_unused.bed' -print0 \
  | sort -z \
  | xargs -0 cat > sample_unused.bed
```

The recommended count path reads the completed per-gene output folders directly, so manual
concatenation is not needed for counting:

```bash
trackcluster count \
  --reference ref.bed \
  --output-root tracktest \
  --prefix sample
```

## Step 4 - Count isoforms (`count`)

If the isoforms are already given, start directly here and skip preparation
and discovery:

```bash
trackcluster count \
  --reads reads.bed --isoform catalog.bed \
  --assign-against-catalog --out out/count.csv

trackcluster count-multi \
  --manifest samples.tsv --isoform catalog.bed \
  --assign-against-catalog --out out/quant
```

The catalog is fixed; each read with an overlapping same-strand candidate
contributes one count to the nearest isoform by splice structure and then end
distance. Annotated gene IDs constrain candidates when available on both
sides. All input reads are considered without downsampling or a discovery
mapping. The commands also write the selected mapping, unassigned reasons and
assignment totals; zero-count catalog isoforms remain in the CSV/matrix.
See the [worked example](COUNTING.md#run-the-bundled-example) for inputs and
expected results, and [fixed-catalog assignment rules](CLI.md#fixed-catalog-assignment-rules)
for scoring and tie-breaking. `--reference` is optional in this mode.

`trackcluster count --output-root` reuses the same per-gene count boundary as `flow --count-only`.
Both use the `--unique-assignment-junction-offset` and
`--unique-assignment-3prime-offset` recorded for the run, unless they are given.
In unique assignment mode, each `<gene-path-key>/` folder is counted using its
own `<gene-path-key>_nano.bed`, key-named per-gene isoform BED, and
`<gene-path-key>_read_to_isoform.tsv`; retained-intron searches do not cross
between gene folders.

### How a read's isoform is chosen

This applies to discovery runs (`flow`, `flow-gene`, `count --output-root`,
and `count`/`count-multi` with a read-to-isoform mapping) in unique mode. A
given catalog counted with `--assign-against-catalog` uses the
[fixed-catalog rules](CLI.md#fixed-catalog-assignment-rules) instead.

A clustered read is first limited to the isoforms of its gene that it is
compatible with: every splice junction of the read is one of the isoform's,
and no read exon covers an intron the read does not splice. A read without
junctions must lie in the isoform's last exon. Read ends are not exact, so an
end may run up to `--unique-assignment-junction-offset` bases (15) into an
intron. A read without junctions may run past the transcript's 3' end by
`--same-junction-3prime-offset` bases (50): an isoform ends where most of its
reads end, and clustering takes the reads of one end to scatter that far. The
distance is the one each gene was clustered with, so a recount needs no
option. Standalone `count` and `count-multi` have no record of how the
isoforms were clustered: give them the `--same-junction-3prime-offset` and
`--sw-score` that clustering used, unless those are 50 and no SL cutoff. After
overlap-mode `cluster`, also pass `--cluster-mode cluster` to include scores
equal to the cutoff. Junction mode uses scores above the cutoff.
For duplicate records of a molecule with identical alignment and gene, unique
counting uses its highest observed score. Abutting blocks form one biological exon.
Against an isoform without introns, running further is not a conflict: such an
isoform has its ends from a vote of its reads, and its longest read can end
further out. The bases beyond the distance count against the isoform like an
overhang into an intron (step 2 below), so the read goes to another isoform
that it fits without them. A read written as several blocks that abut has no
junction and is judged by its whole span. A read compatible with no isoform is
listed in `<prefix>_unassigned_reads.tsv`.

Where one compatible isoform retains an intron that another splices, a read
that reaches the intron and does not run through either of its boundaries
goes to the isoform that splices it. A read that never reaches the intron
shows neither form of it and keeps both
([rule](FORMATS.md#clustered-reads-that-fit-no-isoform-prefix_unassigned_readstsv)).

The compatible isoforms are then narrowed by what the read shows:

1. Fewest unmatched splice junctions, then the smallest total distance
   between the read's splice sites and the isoform's. A read spliced exactly
   like one isoform does not go to another whose site is a few bases away.
2. The shortest overhang into an intron: an isoform the read fits without
   any overhang, then the one its ends reach least far into. This is weighed
   after the splice sites. A read end a base or two inside an intron is
   usually where the aligner left the read's last bases, and says less than a
   splice site the read shows. A read that carries every splice site of one
   isoform therefore stays with it, and does not go to an isoform that merely
   has no intron where the read ends.
3. The nearest 3' end. 3' ends within `--unique-assignment-3prime-offset`
   bases (30) of the nearest count as the same end. Read ends scatter around a
   poly(A) site, and an isoform whose 3' end was set by a few reads would
   otherwise draw the reads that end near it away from the other isoforms
   ending at that site. The offset stays below the 50 bases by which
   clustering requires two 3' ends of one splice chain to differ
   (`--same-junction-3prime-offset`), so isoforms kept apart for their 3' ends
   are still told apart.
4. The read must not run past the isoform's 5' end, with
   `--unique-assignment-junction-offset` as the tolerance.

A read shorter than an isoform at the 5' end is not held against that isoform.
Most long reads are truncated there, so where a read stops says little about
where its transcript started.

When all assigned read IDs have the form `sample::read`, the following
abundance fit, choice of representatives and rounding run separately for
each sample. This includes manifest runs and pre-tagged BEDs. A mixture of
tagged and untagged IDs is treated as a single set of reads.

Many reads still fit several isoforms equally well: a fragment of the last
two exons fits every isoform that ends with them. Those reads are **shared in
proportion to isoform abundance**. Abundance is the number of reads an isoform
receives, so the two are solved together, by expectation-maximisation from
equal starting abundances, carried on until the abundances no longer change.
In effect the reads that can tell isoforms apart decide how the reads that
cannot are divided. When no read separates a set of isoforms, the
representative rule below applies.

Two more rules complete this:

- **Complete reads.** A read that reaches an isoform's 5' end (within
  `--unique-assignment-junction-offset`) counts 50 times as much for that
  isoform as for a longer one it would be a fragment of. The isoform therefore
  keeps the reads that begin at its start when they are more than 1 in 50 of
  the reads that reach that start. A pile-up of read starts supports an isoform
  starting there. A single read that happens to stop near an annotated start
  does so only when fewer than about 25 reads reach it. The weight comes from a
  measurement: on direct RNA reads of EEF2, 82% of the complete reads begin
  within 15 bases of the start, and about 1 read in 125 that reach a stretch of
  31 bases elsewhere stops in it, which is 100 to 1. Some stretches stop twice
  as many, so the weight is half that
  ([measurement](../tests/independent/simulated_reads_v1/README.md#the-weight-of-a-complete-read-and-what-it-costs)).
  With `--sw-score` set, a read whose BED score is
  above the cutoff carries SL evidence, as in clustering, and is kept with an
  isoform starting at its 5' end outright.
- **Isoforms no read tells apart** fit exactly the same reads. Dividing reads
  between them would scatter single reads over isoforms without evidence for
  more than one, so one receives them all: the one the reads were clustered
  with most often, then the one with the nearest ends, then the one whose
  exon boundaries come first in transcript order. Identical structures use
  the smaller ID.

Each read still receives exactly one isoform, so the reads that fit one set of
isoforms are divided into whole reads: every isoform takes the whole reads of
its share, and the reads left over go to the largest remainders. Isoforms with
equal shares have equal remainders, and they can meet in several such groups
of reads. The read left over between them goes to the isoform that has so far
received less than its share, so the odd reads go to them in turn: two
isoforms that share 7, 5 and 3 reads alike take 8 and 7 of the 15, not 9 and
6. A tie that is still left goes to the isoform more of the group's reads
were clustered with, then to the one that begins further 5'.

Among reads that fit the same set of isoforms, which read goes to which
isoform is arbitrary but fixed: the reads are taken in a pseudo-random order
derived from the read ID within each sample, so reruns give the
same file. The division goes neither by genomic position nor by isoform ID,
which holds the coordinates of an isoform made from reads, so a gene and its
mirror image on the other strand are divided alike. The log reports how many
reads were shared, and `<prefix>_shared_reads.tsv` lists them. Before this
rule, such a read went to the isoform with the smallest summed end distance,
which is the shortest compatible isoform, and differences of a few bases
decided.

Limits to keep in mind:

- Samples still share a discovered catalog. Changing the sample set can
  change that catalog or the reads retained under a per-gene cap. Within a
  fixed catalog, the abundance fit uses only the sample's own assignments.
- An isoform that differs from a longer one only by starting later receives
  reads only when reads pile up at its start: more than 1 in 50 of the reads
  that reach it. This fails in both directions. An expressed isoform with
  fewer reads than that at its start is counted with none. And an annotated
  isoform that is not expressed can be counted with a few reads: copies of the
  EEF2 transcript that start later, added to the reference one at a time, were
  given 0 to 24 of 18,911 reads. Where fewer than about 25 reads reach the
  start of such an isoform, it is counted with a single read that happens to
  stop there, which a stretch of 31 bases does to about 1 read in 125. A few
  reads on an isoform that only starts later do not show that it is expressed.
- Sharing by abundance assumes that a read of a long isoform is as likely to
  stop within a given distance of the 3' end as a read of a short one. On
  direct RNA reads of three human genes and of unc-52 this holds to a first
  approximation: reads break 0.19 to 0.27 times per 1,000 bases whether the
  transcript is 1.4 or 8 kb long, and the share of reads read to the start
  falls with transcript length as one rate predicts
  ([measurement](../tests/independent/simulated_reads_v1/README.md#which-model-real-reads-follow)).
  If truncated reads instead started anywhere along the transcript with equal
  chance, a short isoform that is part of a longer one would be under-counted:
  on [simulated reads](../tests/independent/simulated_reads_v1/README.md#what-the-scores-show-now)
  one such isoform is counted with 325 of its 635 reads in that case, and with
  559 of 640 under the assumed model.
- A read counts as complete for an isoform when it begins within
  `--unique-assignment-junction-offset` bases (15) of the isoform's 5' end.
  Direct RNA reads begin short of the true start: complete reads begin 9 to 20
  bases inside the annotated 5' end of EEF2 and 17 to 38 bases inside that of
  RPL4. An annotated isoform whose reads begin further inside than the offset
  gets no extra weight for them. An isoform built from reads starts where its
  reads begin and is not affected.
- A shared read cannot identify which of its best matches produced it.
  Flow excludes these reads from modification measurements. For other
  per-read measurements such as poly(A) length,
  [`<prefix>_shared_reads.tsv`](FORMATS.md#reads-shared-among-isoforms-prefix_shared_readstsv)
  lists them and shows how.

```bash
trackcluster count \
  --reference ref.bed \
  --output-root tracktest \
  --prefix sample
```

The legacy standalone BED mode remains available with `--isoform` and `--read-to-isoform`, but its
unique assignment scope is the supplied merged input rather than individual gene folders.

## Step 4b - Multi-sample usage (`count-multi`)

Use when isoforms were called from pooled reads and you need per-sample usage.

```bash
trackcluster count-multi \
  --manifest samples.tsv \
  --reference ref.bed \
  --isoform sample_isoform.bed \
  --read-to-isoform sample_read_to_isoform.tsv \
  --out sample
```

This writes:

- `sample.isoform_count.csv` (aggregate counts derived from the per-sample matrix)
- `sample.isoform_usage.long.tsv`
- `sample.isoform_counts.matrix.tsv`
- `sample.isoform_usage.group.tsv` (when at least one sample has a non-empty `group`)
- `sample.unique_assignment.provenance.tsv` (unique assignment mode only)

The aggregate count for each isoform is the sum of the corresponding row in `sample.isoform_counts.matrix.tsv`.

## Step 5 - Describe/classify isoforms (`desc`)

Critical requirement: isoforms must have gene names for per-gene comparisons.

If you used `preparedir` + `clusterj_batch`, gene names are naturally assigned within the per-gene workflow.

Blocks of an isoform or reference that abut are read as one exon ([rule](behavior/desc.md#exons-written-as-several-blocks)).

```bash
trackcluster desc \
  --isoform sample_isoform.bed \
  --reference ref.bed \
  --out sample
```

## Option C - Single-file mode (no `preparedir`)

If your dataset is small, you can cluster without the gene-batched folder structure:

```bash
trackcluster clusterj --reads reads.bed --reference ref.bed --out isoform.bed --threads 8
trackcluster cluster --reads reads.bed --reference ref.bed --out isoform.bed --threads 8
trackcluster count --reads reads.bed --reference ref.bed --isoform isoform.bed --read-to-isoform isoform.read_to_isoform.tsv --out isoform_count.csv
```

If you also want `desc`, make sure isoforms have gene names first:

```bash
trackcluster addgene --reads reads.bed --reference ref.bed --out reads_gene.bed
trackcluster clusterj --reads reads_gene.bed --reference ref.bed --out isoform.bed
trackcluster cluster --reads reads_gene.bed --reference ref.bed --out isoform.bed
trackcluster desc --isoform isoform.bed --reference ref.bed --out sample
```

## Reference script

See [`../scripts/run_full_flow_rust.sh`](../scripts/run_full_flow_rust.sh) for
an example end-to-end driver.

# Optional single-library refinement

This experimental port follows the TrackCluster-RS Patch 11 series, patches 01 and
03 through 08. Start with unfiltered outputs from one native `flow` run. Use a
new directory for every recipe. The commands validate inputs and output digests
before reusing a finished directory.

| Goal | Command | Result |
| --- | --- | --- |
| Keep the native catalog and prioritize novel chains | `rank-isoforms` | A ranked list with optional BED exports |
| Select models by the existing RC evidence policy | `filter-isoforms` | A BED and a reasons table |
| Estimate counts from guided BED reads and exact chains | `refine-guided` | A separate catalog, counts, assignments and evidence |
| Audit and optionally revise assignments using primary BAM reads | `refine-isoforms` | A separate catalog, counts, assignments and decision tables |

Run only one refinement method per output directory. Both methods can remove
assignments. Keep the original BED, count CSV, unique mapping, assignment evidence
and provenance together. Use the native files for ranking, modification and poly(A)
analyses. Neither refinement method regenerates native assignment evidence.
Mixing refined membership with native evidence can give incorrect molecule counts.

## Example

Use the same guide, uncompressed FASTA with a .fai index, and transcript-oriented
single-library BAM as the original discovery run. Supply the native unique TSV.
Before pooling libraries with a manifest, split the inputs by sample. Tagged and
untagged reads cannot be mixed. Names alone cannot establish biological independence.

```bash
trackcluster refine-isoforms \
  --models native/sample_isoform.bed \
  --assignments native/sample_read_to_isoform.unique.tsv \
  --reference reference.bed --bam reads.bam --genome genome.fa \
  --preset balanced --library-type drna \
  --report-cassette-events --review-min-reads 10 --review-min-new-junctions 3 \
  --out-dir refined/first
```

This command filters the catalog even when every rescue option is omitted.
Check `audit.json`, `decisions.tsv`, `changes.tsv` and the file digests in
`run.json`. The optional library, cassette and review reports do not change the
decision by themselves. Review counts come from alignments and can include
chains missing from the native catalog. A cassette event requires local splice
evidence and does not establish a full-length isoform.

For a paired sensitivity analysis, rerun on the original inputs in fresh
directories. Compare the baseline with `--rescue --reject-deletion
--min-local-percent 1 --terminal`, then add `--reassign-dropped 5`.
Only a unique best match to an already expressed model can recover a discarded
read through this last option. The percentage is relative to competing raw
chains sharing an intron. Report newly assigned, lost and moved reads separately.

For BED-only guided discovery, use the independent alternative below. Shared
memberships are reported separately and may contribute fractional counts.

```bash
trackcluster refine-guided --reads reads.bed \
  --models native/sample_isoform.bed \
  --assignments native/sample_read_to_isoform.unique.tsv \
  --out-dir refined/guided
```

## Cross-library experiments

Keep these separate from single-library benchmarks. Use matched protocols and
visible references only. Keep held-out libraries and annotations out of every
first-pass export. A file hash cannot distinguish technical from biological
replicates. Group technical runs under one biological ID and keep all runs of a
held-out sample out of the panel. Never feed a second-pass result back as a peer.

* `--write-chain-ends` exports direct RNA end evidence. `--confirm-chain-ends`
  needs at least two independent first-pass libraries.
* `--write-recurrence` and `--recurrence-peer` use explicit biological
  `--recurrence-id` identifiers. The optional low-depth rule is experimental.
* `--replicate-evidence` requires matched first-pass settings. Supply an explicit
  library type on every pass. Use the same binary for a panel.

Use `trackcluster refine-isoforms --help` for argument constraints. The
`pcr-cdna` fragment screen and direct RNA reports have different purposes.
Neither report is a validated PacBio-specific model.

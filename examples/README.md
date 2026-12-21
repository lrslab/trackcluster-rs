# Packaged examples

These tiny inputs are shipped with the pre-built release archive so the
commands in the top-level README can be run immediately after extraction.

- `minimal.bed`: two plain BED12 transcripts for `validate-bed`.
- `annotation.gff3`: one two-exon GFF3 transcript for `gff2bigg`.
- `reads.bed` and `ref.bed`: one small read/reference pair for clustering,
  flow, counting, and description examples.
- `novel.reads.bed`: the same annotated-gene read plus five spliced reads at
  an unannotated locus. With `ref.bed` and `flow --find-novel-genes`, the final
  catalog contains gene `NOVEL_chr1_1000_1100_f` with count 5 and total count 6.
- `samples.tsv`, `S1.reads.bed`, and `S2.reads.bed`: a two-sample manifest for
  pooled discovery and `count-multi` examples. Manifest paths are relative to
  the directory containing `samples.tsv`.
- `polya.nanopolish.tsv`: a synthetic PASS tail estimate for `read_trunc` in
  `reads.bed`, using the standard Nanopolish ten-column layout.
- `single_gene.*`: a one-sample manifest, normalized synthetic modification
  observations and assay metadata for the single-gene example below. The
  existing `ref.bed` already contains one gene with two reference transcripts.

All files are synthetic and intentionally small; they demonstrate file layout
and command wiring, not biological performance.

## Discover, count and aggregate modifications for one gene

```bash
trackcluster flow-gene \
  --reference examples/ref.bed \
  --manifest examples/single_gene.samples.tsv \
  --output-root out/gene --prefix gene --max-reads-per-gene 0 \
  --mod-manifest examples/single_gene.mod_samples.tsv \
  --mod-analysis-threshold a1=0.5
```

Expression assigns `read_trunc` to `ref_a` for a count of 1. Both models fit
its aligned exons equally well. At `chr1:125:+`, `ref_a` therefore has
`n_shared_callable=1`, `all_assigned_mod_fraction=1`, `n_callable=0`,
`mod_fraction=NA` and `eligibility_reason=unresolved_assignment`. The read
appears in `gene.mod_excluded_reads.tsv`. Both models report
`n_tied_callable=1` for the same molecule, even though expression assigns
it only to `ref_a`. The unrelated chr1:500:+ record
appears in `gene.mod_region_filter.tsv` as an out-of-scope observation. This is
a synthetic exploratory example, without coverage BAM or a strict-profile
claim. `gene.mod.current.json` identifies the complete modification generation.

For parameter comparisons, use `out/gene/gene_selected_samples.tsv` as the
manifest and `--selection-provenance out/gene/gene_selection.json`, with a new
output root outside `out/gene`. Keep the reference spans and sample identities
fixed and retain or strengthen selection thresholds.

## Count given isoforms without discovery

Run these commands from the repository root or unpacked release directory,
using a build whose `count --help` includes `--assign-against-catalog`:

```bash
trackcluster count \
  --reads examples/reads.bed --isoform examples/ref.bed \
  --assign-against-catalog --out out/catalog-count/single/count.csv

trackcluster count-multi \
  --manifest examples/samples.tsv --isoform examples/ref.bed \
  --assign-against-catalog --out out/catalog-count/multi/count
```

The catalog contains `ref_a` and `ref_b` in gene `GENEA`. The single input read
selects `ref_a`, giving `count.csv`:

```csv
gene,isoform_id,count
GENEA,ref_a,1
GENEA,ref_b,0
```

Each manifest sample has one read, giving `count.isoform_counts.matrix.tsv`:

```tsv
gene	isoform_id	S1	S2
GENEA	ref_a	1	1
GENEA	ref_b	0	0
```

Both commands also emit selected mappings, unassigned-read reports and
assignment statistics. Multi-sample counting adds aggregate counts and
sample/group usage. These examples have no unassigned reads. In the source
checkout, see [`docs/COUNTING.md`](../docs/COUNTING.md) for the complete walkthrough
and [`docs/FORMATS.md`](../docs/FORMATS.md#fixed-catalog-counting-outputs) for schemas.

## Join poly(A) lengths to the selected assignments

After the single-sample count above:

```bash
trackcluster polya-aggregate \
  --nanopolish examples/polya.nanopolish.tsv --sample S1 \
  --isoforms examples/ref.bed \
  --read-to-isoform out/catalog-count/single/count.read_to_isoform.tsv \
  --out out/catalog-count/single/count
```

`count.isoform_polya.tsv` contains `polya_reads=1` and
`polya_median_nt=80.250000` for `ref_a`. The zero-read `ref_b` stays in the table
with `NA` length statistics. These are synthetic lengths, not measurements.

To include the same summary after discovery:

```bash
trackcluster flow \
  --reads examples/reads.bed --reference examples/ref.bed \
  --output-root out/polya --prefix sample \
  --polya-nanopolish examples/polya.nanopolish.tsv --polya-sample S1
```

See the [poly(A) guide](../docs/POLYA.md) for Dorado input, multiple samples,
deduplication and failure audits.

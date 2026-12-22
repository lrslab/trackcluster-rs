# TrackCluster-RS

**Discover, quantify and interpret transcript isoforms from long reads.**

TrackCluster-RS is a reference-guided, pure-Rust pipeline that turns aligned
long RNA/cDNA reads into a shared isoform catalog, per-sample expression and
isoform usage, and optional RNA modification and poly(A) tail summaries. It connects transcript
structure, abundance, modification and tail-length evidence through traceable read-to-isoform
assignments.

[Quickstart](#quickstart) · [Install](#install) · [Direct counting](docs/COUNTING.md) · [RNA modifications](#isoform-level-rna-modifications) · [Poly(A) tails](docs/POLYA.md) · [CLI reference](docs/CLI.md) · [Pipeline tutorial](docs/PIPELINE.md)

## Method highlights

- **Correct splice junctions before clustering.** Junction mode combines read
  and reference support to correct each low-support splice site to the nearest
  supported site of its kind and rare misplaced copies of an intron to that
  intron, retain supported non-reference sites through correction and merging,
  even a few bases from another site, and validate reconstructed exon
  structures. Support thresholds and correction distances are configurable.
- **Use terminal evidence to resolve isoforms.** Compatible truncated reads can
  collapse into longer representatives while independently supported terminal
  variants are retained. Optional spliced-leader (SL) evidence protects 5′ starts;
  same-junction 3′ support protects alternative ends. Reads are compared by
  where they pile up, not by where one of them happens to end. Terminal support
  is fixed before batching so splitting reads across batches does not erase it.
  An isoform's ends are where most of its full-length reads start and end, not
  where its longest read does.
- **Discover together, quantify by sample.** Pool reads once to build a shared
  catalog, then quantify each sample against that catalog. The default unique
  assignment selects one compatible isoform per assigned molecule and records
  the exact mapping used for counts and within-gene usage.
- **Connect RNA modifications to transcript structure.** Normalize external
  Dorado or m6Anet read-level calls and join them to the same final assignments
  used for expression. Keep unknown calls and structurally absent sites distinct
  from unmodified observations, with explicit callable denominators and QC.
- **Compare poly(A) tails across isoforms.** Join Dorado `pt:i` read estimates
  or Nanopolish `polya` TSV results to final unique assignments and report
  per-sample means, medians, quartiles and the number of valid tails.
  Failed estimates remain missing data; Nanopolish lengths require `qc_tag=PASS`.

For practical use, `flow` runs preparation, per-gene clustering, counting and
classification in one command. Native Rust interval operations remove the
runtime `bedtools` dependency; per-gene parallelism, deterministic sampling and
hash-verified reuse support repeated analyses. BAM and GTF/GFF3 adapters connect
the workflow to standard alignment and annotation files.

TrackCluster-RS builds on the [original TrackCluster](https://github.com/Runsheng/trackcluster).
The current implementation and extensions are documented in the
[changelog](CHANGELOG.md) and [clustering behavior](docs/behavior/cluster.md).

## Workflow

[![TrackCluster-RS workflow showing junction correction, terminal-aware clustering, transcript classification, multi-sample quantification and optional RNA modification analysis](docs/figures/trackcluster_rs_fig1_preview.png)](docs/figures/trackcluster_rs_fig1.svg)

**a**, shared catalog and read assignments; **b**, junction correction and
terminal evidence; **c**, structural classification; **d**, sample-level counts
and usage; **e**, optional isoform-level modification analysis. Tracks and matrix
intensities are schematic.
[Vector SVG](docs/figures/trackcluster_rs_fig1.svg) ·
[600 dpi PNG](docs/figures/trackcluster_rs_fig1_600dpi.png) ·
[Full figure legend](docs/figures/trackcluster_rs_fig1_caption.md)

Start with **genome-aligned reads** and a **reference transcript annotation**.
Reads can be imported from BAM or supplied as BED12/bigGenePred-compatible
tracks; annotations can be converted from GTF/GFF3. Alignment and modification
calling are performed upstream. By default, discovery operates in loci with a
reference anchor. Add `flow --find-novel-genes` to discover unannotated loci
from unmatched reads; the minimum locus support is five distinct molecules.
The [alignment guide](docs/INTERCHANGE.md#align-reads-to-the-genome) covers
minimap2/Dorado commands, reference and strand requirements, and retaining
poly(A)/modification evidence through BAM import.

## Install

### Pre-built binaries

Download and unpack the archive for your platform from the
[latest release](https://github.com/lrslab/trackcluster-rs/releases/latest).

| Platform | Archive target |
| --- | --- |
| Linux x86_64 | `x86_64-unknown-linux-musl` (static) |
| Linux ARM64 | `aarch64-unknown-linux-gnu` (glibc 2.31+) |
| macOS Apple Silicon | `aarch64-apple-darwin` |

From the unpacked directory containing `trackcluster`, add the binaries to your
current shell and check the installation:

```bash
export PATH="$PWD:$PATH"
trackcluster --help
```

Release bundles include documentation and the tiny `examples/` inputs used
below. These examples are also available in a source checkout.

<details>
<summary>Linux x86_64: download and verify from the command line</summary>

```bash
REPO=lrslab/trackcluster-rs
TAG="$(curl -fsSL "https://api.github.com/repos/${REPO}/releases/latest" | sed -n 's/.*"tag_name": "\([^"]*\)".*/\1/p' | head -n1)"
ARCHIVE="trackcluster-${TAG}-x86_64-unknown-linux-musl"
curl -fLO "https://github.com/${REPO}/releases/download/${TAG}/${ARCHIVE}.tar.gz"
curl -fLO "https://github.com/${REPO}/releases/download/${TAG}/SHA256SUMS"
grep -F " ${ARCHIVE}.tar.gz" SHA256SUMS > "${ARCHIVE}.sha256"
test -s "${ARCHIVE}.sha256"
if command -v sha256sum >/dev/null 2>&1; then
  sha256sum -c "${ARCHIVE}.sha256"
else
  shasum -a 256 -c "${ARCHIVE}.sha256"
fi
if command -v gh >/dev/null 2>&1 && gh auth status >/dev/null 2>&1; then
  gh attestation verify "${ARCHIVE}.tar.gz" --repo "${REPO}"
fi
tar xzf "${ARCHIVE}.tar.gz"
# Accept both older flat archives and archives with a top-level directory.
if [ -d "${ARCHIVE}" ]; then cd "${ARCHIVE}"; fi
export PATH="$PWD:$PATH"
trackcluster --help
```

</details>

### From source

With Rust 1.90 or newer installed, run these commands from a source checkout:

```bash
cargo install --path . --locked --bins
trackcluster --help
```

This installs `trackcluster` and the manual `clusterj_batch` runner into
`~/.cargo/bin`. To build locally instead, use `cargo build --release --locked`
and run `./target/release/trackcluster`.

## Quickstart

Run the examples from the unpacked release directory or repository root, with
`trackcluster` on `PATH`. Use a dedicated output directory and keep all input
files outside it. The bundled examples are synthetic and demonstrate command
wiring rather than biological performance.

### One sample: discover, count and classify

```bash
trackcluster flow \
  --reads examples/reads.bed \
  --reference examples/ref.bed \
  --output-root out/single \
  --prefix sample
```

### Multiple samples: discover once, quantify separately

```bash
trackcluster flow \
  --manifest examples/samples.tsv \
  --reference examples/ref.bed \
  --output-root out/pooled \
  --prefix pooled
```

A manifest records sample identity, optional group and read-track path:

```tsv
sample	group	reads
S1	control	S1.reads.bed
S2	treated	S2.reads.bed
```

Relative read paths are resolved against the manifest directory. The run builds
one catalog and writes per-sample counts, within-gene isoform usage and group
summaries. Add `--emit-pooled-reads` to retain the pooled read tracks.

### Prioritize novel splice chains

After single-library direct RNA discovery, use [`rank-isoforms`](docs/RANKING.md)
to export every novel spliced chain in review order and optionally a BED
for a fixed review budget. Choose the incomplete-guide or comprehensive-guide
profile in advance. For 1,000 review slots, use `--review-bed first.bed --top-k 1000`.
Omit `--top-k` to get the broad tier. Use `--core-bed` for a nested shortlist.
Adding `--rescue-bed` nominates additional chains supported by repeated whole reads.

The priority-v4 order distinguishes assigned support from exact uncorrected
whole-chain observations. Rows marked `no_exact_chain` stay out of core.
A missed splice or a stronger competing path can lower priority even when
the assigned count is high. Clean novel chains observed with different end
pairs can gain priority. Neither ranking nor recovery changes discovery or
counts. See the [model card](docs/RANKING.md#model-card-for-priority-v4)
for evidence requirements, limitations and the meaning of each tier.

### Explore alternative counts

Use [single-library refinement](docs/REFINEMENT.md) in a separate directory
to examine dropped reads or revised assignments. Use `refine-guided` with BED
reads or `refine-isoforms` with BAM evidence. Keep the native catalog and
assignment evidence for ranking, modification and poly(A) analysis.

Two additional experiments require a source checkout. The optional
`tools/long-introns` companion runs minimap2 and samtools **before** discovery.
Its README covers installation and paired comparisons. The
[short-chain protection feature](docs/EXPERIMENTAL_SUBCHAINS.md) changes
the native merge policy and is disabled in the default build.

### Include novel genes

Novel-gene discovery is opt-in, as in the original TrackCluster:

```bash
trackcluster flow \
  --reads examples/novel.reads.bed --reference examples/ref.bed \
  --output-root out/novel --prefix sample --find-novel-genes
```

The same option works with `--manifest` and both clustering algorithms.
New genes join the final catalog, counts and optional assays. See the
[novel-gene workflow](docs/PIPELINE.md#novel-gene-discovery) for filtering,
audit outputs and recounting.

### One target gene: discover, count and analyze modifications

`flow-gene` takes a reference BED12/bigg containing one gene's transcripts and
selects its reads from complete inputs. Gene names are optional. The bundled
single-gene example includes synthetic modification observations:

```bash
trackcluster flow-gene \
  --reference examples/ref.bed \
  --manifest examples/single_gene.samples.tsv \
  --output-root out/gene --prefix gene \
  --max-reads-per-gene 0 \
  --mod-manifest examples/single_gene.mod_samples.tsv \
  --mod-analysis-threshold a1=0.5
```

The example's single truncated read fits both isoforms. Its expression count
is 1 for `ref_a`, and its modification is listed as shared. Neither model
has a resolved site fraction.

Use `--reads all_reads.bigg` for discovery/counting without a sample manifest.
Selected-read snapshots support repeated parameter comparisons; see the
[single-gene tutorial](docs/PIPELINE.md#single-gene-analysis-flow-gene).
Clustering uses one worker in this mode. Overlapping genes and fusion calls
require the context of a full-reference analysis.

### Given isoforms: count directly without discovery

Use a reference or external BED12/bigGenePred catalog as `--isoform`:

```bash
trackcluster count \
  --reads examples/reads.bed --isoform examples/ref.bed \
  --assign-against-catalog --out out/quant.csv

trackcluster count-multi \
  --manifest examples/samples.tsv --isoform examples/ref.bed \
  --assign-against-catalog --out out/quant_multi
```

Every input molecule with a same-chromosome, same-strand, exonic-overlap
candidate is assigned once, using splice-structure differences followed by
terminal distance; existing gene annotations constrain the candidates when
both sides have them. This mode uses the supplied catalog unchanged, retains
zero-count isoforms and needs no discovery mapping or separate `--reference`.
It writes the selected `*.read_to_isoform.tsv`, `*.unassigned_reads.tsv` with
reasons, and `*.assignment_stats.tsv` alongside counts. Multi-sample mode also
writes the count matrix and usage tables.

For these bundled inputs, the single-sample result is:

```csv
gene,isoform_id,count
GENEA,ref_a,1
GENEA,ref_b,0
```

The [direct-counting tutorial](docs/COUNTING.md) walks through the input records,
both commands, expected outputs, BAM/GTF conversion and assignment rules.
`count --out` is a CSV filename; `count-multi --out` is an output prefix.

### Your data: BAM and GTF/GFF3 to isoforms

If starting from FASTQ or unaligned Dorado BAM, first follow the
[alignment guide](docs/INTERCHANGE.md#align-reads-to-the-genome).
Replace the input filenames with your genome-aligned BAM and matching annotation:

```bash
trackcluster bam2bigg --bamfile alignments.bam --out reads.bed
trackcluster gff2bigg --gff annotation.gtf --out reference.bed
trackcluster flow \
  --reads reads.bed --reference reference.bed \
  --output-root out/study --prefix study --threads 8
```

`bam2bigg` defaults to MAPQ ≥ 30 and excludes secondary and supplementary
alignments. It emits score 0 because it does not import SL evidence; MAPQ is
an alignment filter. See [format adapters](docs/INTERCHANGE.md) for import rules.

### Main outputs

For the discovery examples above, start with these files:

| File | What it provides |
| --- | --- |
| `out/single/sample_isoform.bed` | Known and novel transcript structures |
| `out/single/sample_isoform_count.csv` | Counts with columns `gene,isoform_id,count` |
| `out/single/sample_read_to_isoform.unique.tsv` | Exact selected assignments used for unique-mode counts |
| `out/single/sample_unassigned_reads.tsv` | Clustered reads that fit no isoform, with a reason; they are not counted |
| `out/single/sample_shared_reads.tsv` | Counted reads that fit several isoforms equally well and were shared among them |
| `out/single/sample_assignment_evidence.tsv` | Chosen isoform, equally good alternatives, gene ties and aligned exons for each counted molecule |
| `out/single/sample_gene_id_ties.tsv` | Reads whose gene was decided by ID after all annotation evidence tied |
| `out/single/sample_class12.txt` | Legacy structural classification: 11 event labels plus `reference`, and `novel_gene` with `--find-novel-genes` |
| `out/single/sample_unused.bed` | Reads not retained in the catalog mapping |
| `out/pooled/pooled.isoform_counts.matrix.tsv` | Isoform-by-sample count matrix |
| `out/pooled/pooled.isoform_usage.long.tsv` | Per-sample within-gene isoform usage |
| `out/pooled/pooled.isoform_usage.group.tsv` | Usage summaries for supplied groups |

Raw clustering memberships remain in `*_read_to_isoform.tsv`; the `.unique.tsv`
file records the selected assignments actually used for counting. Novel isoforms
have deterministic structural IDs. Aggregate pooled counts are derived from the
same per-sample matrix. When all assigned reads carry `sample::read` IDs,
abundance fitting and whole-read allocation run independently in each sample.
See [file formats](docs/FORMATS.md) for provenance tables,
identity rules and exact schemas.

Export the resulting catalog for downstream tools:

```bash
trackcluster export \
  --input out/single/sample_isoform.bed \
  --gtf out/single/sample_isoform.gtf \
  --gff3 out/single/sample_isoform.gff3
```

## Isoform-level RNA modifications

One expression count per molecule does not establish which isoform produced it.
The optional modification workflow starts from those assignments and uses
**only reads with a resolved assignment** in each flow-derived site fraction,
Wilson interval and contrast. It excludes equally good isoform matches, gene
ID ties, unverified assignments and insufficient support for competing
intron-retention models. Expression counts still include shared molecules.

Normalize caller output with `mod-import-dorado` or `mod-import-m6anet`, then
create a modification manifest linking each sample to its observations, assay
metadata and coverage BAM. The [import commands](docs/CLI.md) and
[modification tutorial](docs/PIPELINE.md) describe the required provenance and
manifest fields. For a study with those inputs prepared:

```bash
trackcluster flow \
  --manifest samples.tsv \
  --reference reference.bed \
  --output-root out/mod-study --prefix study \
  --mod-manifest mod_samples.tsv \
  --mod-reference-fasta genome.fa \
  --mod-analysis-threshold dorado_rna004_m6a=0.5 \
  --mod-eligibility-profile strict
```

The assay ID and threshold above are examples; use the ID in your modification
manifest and a threshold appropriate to that assay. For a standalone
`mod-aggregate` run, keep the assignment evidence next to the unique mapping
or supply `--assignment-evidence`. Inspect `assignment_basis` for external and
legacy inputs. Without either evidence or BAM, exploratory mode trusts the input mapping.

Modified fractions use callable molecules as the denominator. Unknown calls,
missing observations and structural absence are tracked explicitly; callers,
models and chemistries remain in separate compatible assay strata. The default
eligibility profile is `exploratory`; `strict` adds exact BAM coverage, an indexed
reference FASTA, source-provenance checks and configurable coverage/callability
gates. Flow-managed results are current only when `*.mod.current.json` validates.

Check `*.mod_excluded_reads.tsv` for individual exclusions. Compare
`mod_fraction` with the descriptive `all_assigned_mod_fraction` in
`*.isoform_mod_sites.tsv`. A site covered only by excluded molecules has no
resolved estimate. For a sensitivity check, `sensitivity_low` and
`sensitivity_high` show how far a fraction could move under extreme
assignments of tied reads and missing calls. These limits require exact BAM
coverage and the identities of all tied models.
The retained subset can favor longer reads, and a single
best match in a catalog does not guarantee full-length transcript identity.
The default discovery cap can also affect which reads enter the analysis.
Use `--max-reads-per-gene 0` to assess that sensitivity.

Contrasts currently report **effect sizes only** (`p_value` and `q_value` are
`NA`). Technical partitions from `mod-subsample` are not biological replicates.
See [modification validation](docs/MODIFICATION_VALIDATION.md) for tested
boundaries, biological limitations and memory considerations.

## Practical controls

| Decision | Default and how to change it |
| --- | --- |
| Clustering mode | Junction mode (`clusterj`); use `--cluster-mode cluster` for two-pass exon/intron overlap clustering. |
| Junction correction | Weighted support ≥ 5 and a 10 bp window; configure `--junction-correction-min-support` and `--junction-correction-offset`, or use the `rna002`/`rna004` platform presets. A site below that support is corrected to the nearest supported intron start or intron end, whichever it is. An intron with that support is kept even a few bases from another; one with under 10% of a neighbour's support is corrected to it. |
| SL evidence | Off in `flow` (`--sw-score -1`); enable only when BED scores contain valid SL/SW evidence. |
| Very deep genes | Deterministic cap of 5,000 reads per gene; set `--max-reads-per-gene 0` to use all reads. Flow scales abundance outputs after sampling; independently sampled genes sharing molecules are rejected. |
| Read assignment | `unique`: one isoform per read. A read is matched by splice sites and 3' end; reads that fit several isoforms equally well are [shared in proportion to isoform abundance](docs/PIPELINE.md#how-a-reads-isoform-is-chosen). `--assignment-mode fractional` provides split-count compatibility. Modification aggregation requires unique assignments. |
| Malformed read tracks | Skipped and logged in `*_rejected_reads.tsv`; use `--invalid-read-policy fail` for strict parsing. |
| Gene-local failures | Logged while verified genes continue; use `--strict-gene-errors` to stop before downstream outputs when any gene fails. |

Review the rejected-read reports and batch summary after a run. Junction
correction and terminal-retention parameters control different decisions; wider
correction windows can merge nearby biological splice sites. Detailed defaults
and strand-aware rules are in [clustering behavior](docs/behavior/cluster.md).
Standalone `clusterj` uses a per-locus cap and does not scale later counts;
`flow` is the recommended entry point for abundance analyses.

Rerunning `flow` reuses gene results only when input, option, tool and output
hashes validate. To regenerate merged counts and descriptions from completed
gene outputs:

```bash
trackcluster flow --count-only \
  --reference examples/ref.bed --output-root out/single --prefix sample
```

For a pooled run, also supply the original `--manifest` to regenerate the
sample/group tables. The [pipeline tutorial](docs/PIPELINE.md) covers recounting,
manual batching, rejected reads and resuming completed work.

## Command guide

| Task | Commands |
| --- | --- |
| Complete workflow | `flow` |
| Complete workflow for one reference gene | `flow-gene` |
| Import, validate and export | `bam2bigg`, `gff2bigg`, `validate-bed`, `export` |
| Prepare and cluster | `preparedir`, `clusterj`, `cluster`, `clusterj_batch` (separate binary) |
| Quantify and interpret | `count`, `count-multi`, `desc`, `addgene` |
| Summarize Dorado/Nanopolish poly(A) tail lengths | `polya-aggregate`; `flow --polya-bam`, `--polya-nanopolish` or `--polya-manifest` |
| Import modification calls | `mod-import-dorado`, `mod-import-m6anet` |
| Summarize modifications and technical coverage | `mod-aggregate`, `mod-site-summary`, `mod-contrast`, `mod-subsample` |

Use `trackcluster <command> --help` or the [CLI reference](docs/CLI.md) for exact
options. `clusterj_batch --help` documents the separate manual junction-mode
runner; `flow` supports both clustering modes internally.

## Documentation and validation

| Need | Documentation |
| --- | --- |
| Run a complete analysis | [Pipeline tutorial](docs/PIPELINE.md) |
| Look up parameters | [CLI reference](docs/CLI.md) |
| Read outputs or audit assignments | [File formats](docs/FORMATS.md) |
| Import or export annotation files | [Interchange formats](docs/INTERCHANGE.md) |
| Understand clustering and event labels | [Clustering](docs/behavior/cluster.md), [classification](docs/behavior/desc.md) |
| Assess modification evidence | [Modification validation](docs/MODIFICATION_VALIDATION.md) |
| Score a change against known answers | [Simulated reads with known isoforms](tests/independent/simulated_reads_v1/README.md) |
| Use the Rust library | [Rust API policy](docs/RUST_API.md) |
| Check version changes | [Changelog](CHANGELOG.md) |

Validation includes frozen legacy/scientific-truth fixtures, simulated reads
with known isoforms, realistic multi-sample modification simulations and opt-in
public caller-data checks.
The [performance policy](https://github.com/lrslab/trackcluster-rs/blob/main/docs/PERFORMANCE.md)
describes the synthetic benchmark workloads and the limits of their
interpretation.

## Citation and lineage

TrackCluster was introduced in:

Li R, Ren X, Ding Q, Bi Y, Xie D, Zhao Z. **Direct full-length RNA sequencing
reveals unexpected transcriptome complexity during Caenorhabditis elegans
development.** *Genome Research* 30, 287-298 (2020).
[doi:10.1101/gr.251512.119](https://doi.org/10.1101/gr.251512.119)

For analyses with this implementation, cite the original method and record the
TrackCluster-RS version/commit and relevant parameters. The Rust CLI extends the
original workflow; legacy CLI parity remains in progress, and current output
contracts are documented in [file formats](docs/FORMATS.md).

## Development

Source checkouts pin Rust `1.90.0` through `rust-toolchain.toml`. Tests and
golden-fixture regeneration require a source checkout:

```bash
cargo test --locked --all --all-features
# Regenerate clustering/counting goldens only when intentionally updating them.
bash tests/generate_goldens.sh
```

Tests in `tests/cli/` and `tests/isoforms/` share one test binary per directory.
To run a single module, use its filename without `.rs` followed by `::`.

```bash
cargo test --locked --test cli integration_mod_import::
cargo test --locked --test isoforms integration_gene_choice::
```

`tests/genes/` holds real genes that are not in version control. When its
gene folders are present, the test suite also runs `flow` on them
([`tests/integration_real_genes.rs`](tests/integration_real_genes.rs)). It
checks that every read is assigned, set aside or listed, and that no read is
counted with an isoform whose splice sites differ from its own while another
isoform has them exactly. It runs every gene again as its mirror image on the
other strand and with another batch size, and neither may change the isoforms
or the reads clustered with each. It also compares one line of numbers per
gene with
[`tests/golden/real_genes/summary.tsv`](tests/golden/real_genes/summary.tsv).
After an intended change to clustering, counting or description, record the
new numbers and review what moved:

```bash
TRACKCLUSTER_UPDATE_REAL_GENES=1 cargo test --locked --test integration_real_genes
git diff tests/golden/real_genes/summary.tsv
```

Set `TRACKCLUSTER_REAL_GENES_ROOT` to run the same checks on a further
directory of `<gene>/<gene>_nano.bed` and `<gene>/<gene>_gff.bed` folders.
Their numbers are printed, not compared.

The Shoudong 488 check uses the Python 0.1.8 `tracktest/<gene>/` outputs
for `ATC24-1G10010` and `ATC24-1G10020` from sample `488_aba_1_s`.
With `sw_score=-1`, Python writes each score-zero read after junction
correction. The test uses those coordinates and the reference to derive the
expected no-SL catalog, fractional coverage and read-to-isoform pairs under
the [junction clustering rules](docs/behavior/cluster.md). It checks Rust
at both `--sw-score -1` and `11`, since every input read has score zero.

```bash
TRACKCLUSTER_SHOUDONG_488_ROOT=/path/to/dataset cargo test --locked --test integration_shoudong_488 -- --ignored
```

The checks above ask whether results are consistent. One more scores `flow`
against known answers
([`tests/integration_simulated_reads.rs`](tests/integration_simulated_reads.rs)).
It simulates reads from four made-up genes, so the isoform of every read is
known: read ends scatter as the ends of real reads do, most reads are truncated
at the 5' side, and a few splice boundaries are misplaced. Each gene runs with a
complete reference and with every third isoform left out. The scores say how
many reads are counted, how far the counts are from the true ones, how many
true isoforms are found and how many reported isoforms are none of the true
ones. They are compared with recorded scores, so a change to clustering or
counting shows as scores that got better or worse:

```bash
cargo test --locked --test integration_simulated_reads -- --nocapture
# After an intended change, record the new scores and review what moved.
TRACKCLUSTER_UPDATE_SIMULATED_READS=1 cargo test --locked --test integration_simulated_reads
git diff tests/independent/simulated_reads_v1
```

Where `tests/genes/` is present, reads are also simulated from six real
annotations. `TRACKCLUSTER_SIMULATED_READS_BIN` scores another build on the
same reads, for example the build of an earlier commit, and
`TRACKCLUSTER_SIMULATED_READS_KEEP` keeps the reads and outputs of every case.
The [corpus description](tests/independent/simulated_reads_v1/README.md)
explains the simulation, every score and what the check cannot show.

## License

Dual-licensed under [MIT](LICENSE-MIT) or [Apache-2.0](LICENSE-APACHE), at your option.

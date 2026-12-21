# Optional long-intron realignment

This standalone experimental tool ports Patch 10 and Patch 11. It runs
samtools and minimap2 on explicitly selected inputs. The root TrackCluster
CLI retains its pure Rust runtime and builds independently. This tool is
excluded from the root crate and must be built separately from a checkout.

## Build and test

Use Rust 1.90 and a POSIX system with samtools and minimap2 on PATH.
The optional Python scripts require Python 3.8 or later and the standard
library. Run the following from the repository root.

```bash
cargo build --release --locked --bin trackcluster
cargo build --release --locked --manifest-path tools/long-introns/Cargo.toml
cargo test --locked --manifest-path tools/long-introns/Cargo.toml
export PATH="$PWD/target/release:$PWD/tools/long-introns/target/release:$PATH"
cd tools/long-introns
python3 scripts/test_long_introns.py --tc trackcluster --rescuer trackcluster-long-introns --cohort
python3 scripts/test_clip_discovery.py --tc trackcluster --rescuer trackcluster-long-introns --cohort
```

## One library

Use transcript-oriented primary alignments, a matching genome and a visible
guide. The default route nominates reads near annotated long gaps. It uses
the interval (200,000, 1,000,000] bp by default. The upper and lower bounds
can be overridden. The annotated route expects the gene ID in guide column 18.

```bash
trackcluster-long-introns --sample S1 -b original.bam -g genome.fa \
  -r guide.bed --library-type drna -o mapped
trackcluster flow --reads mapped/reads.bed --reference guide.bed \
  --platform-preset rna004 --max-reads-per-gene 0 --strict-gene-errors \
  --output-root native --prefix S1
```

* With `--clip-mode only`, omit the guide at the realignment stage. This mode
  uses terminal CIGAR overhangs and the genome. With `--clip-mode augment`,
  keep the guide and try the clip route on the remaining candidates.
* Provide an indexed uncompressed FASTA for clip mode. If `-g` points to a
  minimap2 index, also set `--clip-fasta genome.fa`. The optional
  `--clip-seed` prescreen trades sensitivity for speed. `--clip-fastq`
  supplies original bases for hard clips. The tool checks identity and
  orientation before extension and protects records with modification tags.
* Use one new output directory per setting and keep the original BAM. The
  derived `merged.bam` contains the eligible primary records. Read
  `summary.json`, `invalid.tsv` and `run.json` before using it. Verify
  molecule counts and review changes in both directions on matched inputs.
* Supply the matching `mapped/merged.bam` to ranking and refinement. Rerun
  every alignment-dependent step, including modification imports, coverage
  and assignment evidence. Check that the assay supports the derived input.
  Combining corrected and original coordinates can invalidate the analysis.
* Keep hidden annotations and held-out libraries out of nomination, alignment
  and rescue. An accepted correction requires validation on independent data.

## Cohorts

Use the tab-separated [example](scripts/long_intron.example.tsv) as a template
and run from this directory. Use absolute file paths or paths relative to the
sample sheet. The input BAMs must have indices for the paired comparison.

```bash
python3 scripts/long_intron_cohort.py samples.tsv --out comparison \
  --tc trackcluster --rescuer trackcluster-long-introns --paired
```

The default workflow realigns, runs native per-library discovery by chromosome,
and runs `refine-isoforms` with the balanced preset, rescue, deletion rejection,
a 1% local minimum, terminal rescue, and reassignment within 5 nt. The paired
option applies the same downstream settings to the original input.
`--stage rescue` and `--stage cluster` can run separately. The second stage
checks hashes and prior settings. Supply the same sheet and rescue settings.

Cross-sample rescue is disabled by default. `--peer-recurrence` opts into a
separate experimental panel with one ID per independent biological sample.
Only use a panel with matched protocol and reference. Never use this option
for a single-library comparison. The script treats PacBio as full-length cDNA
for the derived fragment report. This is an approximation.

The archive contains compressed native counts, models, unique assignments,
assignment evidence, provenance, shared reads and gene ties alongside separate
derived tables. Shard exports support comparison and inspection. Rerun
whole-library native analysis to obtain complete provenance for downstream
assays. Output tables and logs can contain read names and local paths.

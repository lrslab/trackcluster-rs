# TrackCluster-RS Revision Plan and Validation Record

Date: 2026-10-31, Asia/Hong_Kong. Status: R1–R5 resolved; local CI verification passed on macOS and Linux.

The review found five confirmed defects: four affected input preservation or scientific-result consistency, and one failed a required CI check. All five repairs are now implemented. The original reproductions and acceptance criteria below describe the reviewed baseline; the implementation and validation records describe the repaired working tree.

The reviewed baseline is `main` at `6f8662ee2c0959e1ac36154dedcbcdcc68baa249` plus the current uncommitted single-gene, Dorado-provenance, and modification-scope changes. Reproducing this review requires that working tree, not just the commit. Checks used macOS ARM64, Rust/Cargo 1.90.0, and a case-insensitive filesystem. All five findings were reproduced before implementation. The older local `docs/CODE_REVIEW.md` describes a v0.2.0 review and remains a historical document.

## Implemented revisions

| ID | Repair | Regression evidence |
| --- | --- | --- |
| R1 | Reject ASCII-case-folded gene keys and reserved output names; check existing directory identity before preparation, publication, batch processing, and reuse. Bucketed preparation applies the same collision rule. | Portable key tests, in-memory and bucketed preservation tests, Unicode/long-key tests, and a macOS directory-alias test that preserves a previous complete flow. |
| R2 | Validate each assigned observation against its own primary BAM match blocks in the shared aggregation API. Regional QC no longer controls this validation. | Strict and exploratory CLI tests with 21 assigned reads and 20 calls, covering deletion, splice, off-alignment, chromosome, and strand mismatches; direct API regression and existing no-call denominator checks. |
| R3 | Invalidate modification pointers and remove all three poly(A) tables in the shared full-flow runner after preflight and before merged outputs change. Validate current catalog/mapping hashes when consuming managed modification tables. | CLI and public API recounts, unique-to-fractional and changed-tolerance unique recounts, late publication failure, preflight preservation, retained generation history, both downstream consumers, and reading relative outputs from a different working directory. |
| R4 | Share the complete external-input ownership preflight between `flow` and `flow-gene`, before managed-state creation or output changes. Remove the superseded poly(A)-only alias checks. | Future-catalog overwrite reproduction, nested observations/metadata/coverage, direct modification manifest/FASTA/contrasts, FASTA-index alias, relative paths, symlinked parents and hard links; prior complete outputs remain byte-identical. |
| R5 | Quote `PG:<id>` and `RG:<id>` as inline code in the rustdoc comment. | Strict documentation build with warnings denied. |

New integration coverage is in [integration_revision.rs](../../tests/integration_revision.rs) and [integration_flow_gene.rs](../../tests/integration_flow_gene.rs). Additional unit regressions are in [path_key.rs](../../src/flow/path_key.rs), [preparedir.rs](../../src/flow/preparedir.rs), and [aggregate.rs](../../src/modification/aggregate.rs). No clustering or sampling algorithm, dependency version, path-map schema, or warning policy was changed.

## Revision priorities

P1 means fix before the next release. These were independent defects; the previous passing test suite did not cover them.

| ID | Priority | Confirmed failure | Main implementation locations |
| --- | --- | --- | --- |
| R1 | P1 | Case-distinct gene IDs overwrite the same directory while the run reports success | [path_key.rs](../../src/flow/path_key.rs), [artifact_layout.rs](../../src/flow/artifact_layout.rs), preparation and reuse callers |
| R2 | P1 | Strict modification aggregation accepts an observation outside its own read's BAM match blocks | [mod_aggregate.rs](../../src/cli/mod_aggregate.rs), [aggregate.rs](../../src/modification/aggregate.rs), [scope.rs](../../src/modification/scope.rs) |
| R3 | P1 | Recounting leaves modification and poly(A) results from the previous assignments usable | [count.rs](../../src/cli/count.rs), [flow.rs](../../src/cli/flow.rs), [full.rs](../../src/flow/full.rs), [generation.rs](../../src/modification/generation.rs) |
| R4 | P1 | Ordinary `flow` overwrites a modification input before reporting an input-format error | Shared CLI input preflight in [flow.rs](../../src/cli/flow.rs), used by both flow entry points |
| R5 | P1 | New documentation comments fail the required strict rustdoc build | [types.rs](../../src/modification/types.rs), line 447 at review time |

## R1 Prevent gene directory collisions

### Baseline reproduction

Use two same-strand, nonoverlapping reference transcripts on `chr1`: `tx1` at `[100,200)` with gene `GeneA`, and `tx2` at `[300,400)` with gene `genea`. Supply one read inside each transcript and run `flow` with `--max-reads-per-gene 0`.

On the checked filesystem, `GeneA` and `genea` resolve to the same directory. The command exits with status 0 and reports two processed genes without errors, but the merged count file contains only:

```csv
gene,isoform_id,count
genea,tx2,1
```

The first gene's prepared read and reference files have been replaced by the second gene's files. This is loss of one input molecule and one gene, not a fractional-counting effect.

### Original cause and repair requirements

`GenePathKey::from_gene_id` preserves ordinary ASCII spelling. Before the repair, `validate_unique_path_keys` compared keys using a case-sensitive `HashMap`, and `validate_pipeline_gene_namespace` used the same kind of comparison against reserved filenames. Those checks did not model a case-insensitive destination.

For the immediate repair, retain existing path-key encoding and reject ASCII-case-folded collisions before publishing prepared files. Apply the same collision rule to gene keys and reserved top-level artifacts. A portable validation rule is preferable to accepting a run on Linux that silently loses data when its output is later created on macOS. Preserve the original biological ID in diagnostics and reports.

Also inspect an existing `.trackcluster_gene_id` marker before replacing it: a directory belonging to a different biological gene must fail validation. This covers successive runs that each contain only one of the colliding names. Audit marker checks in preparation, batch execution, and reuse. Do not change or renumber existing path-map formats as part of this minimal repair; supporting both colliding names would require a separately versioned encoding change.

### Required regression coverage

- A pure path-validation test rejects `GeneA`/`genea` on every platform, without depending on filesystem behavior.
- A filesystem integration test detects whether the temporary volume ignores case and exercises the actual collision when it does. The failure must precede input publication and preserve a previous valid run.
- A gene such as `GENE_ISOFORM.BED` cannot collide with the reserved output `gene_isoform.bed` for prefix `gene`.
- Reusing a directory whose identity marker names another gene fails before overwriting it.
- Existing Unicode and hashed gene-key round trips remain valid. Case-distinct sample IDs remain supported by the ordinal-prefixed single-gene snapshot paths.

Use [integration_output_root_ownership.rs](../../tests/integration_output_root_ownership.rs), [integration_preparedir.rs](../../tests/integration_preparedir.rs), and the path-key unit tests for these checks.

## R2 Validate every assigned observation against its own coverage

### Baseline reproduction

The minimal strict-mode reproduction has one isoform, `chr1:[100,200)` on `+`, and 21 uniquely assigned reads, `S1::r0` through `S1::r20`. All BAM records start at SAM position 101. Read `r0` has CIGAR `25M5D55M`; the other reads have `80M`.

The observation file contains calls at genomic `pos0=125` for `r0` through `r19`: probability 0.9 for `r0`, and 0.1 for the other 19 reads. Read `r20` has no observation. The reference base is A; metadata declares a complete synthetic assay, and the analysis threshold is 0.5. The BAM is structurally valid, but `r0` does not cover position 125 because it lies in its deletion.

Independent `mod-aggregate --eligibility-profile strict` exits successfully and emits:

| Field | Actual value |
| --- | --- |
| `n_assigned` | 21 |
| `n_covering` | 20 |
| `n_candidate` | 20 |
| `n_callable` | 20 |
| `n_modified` | 1 |
| `mod_fraction` | 0.05 |
| `eligibility` | `eligible` |
| `eligibility_reason` | `ok` |

Coverage from `r20` masks the invalid observation from `r0` in the aggregate totals. The expected behavior is an explicit read/site mismatch error.

### Original cause and repair requirements

On the reviewed baseline, in `run_with_output_paths`, the assigned-read lookup was populated only when `scope.is_some()`. The call to `validate_observation_coverage` was also inside the optional scope-statistics branch. Consequently, the per-read check applied to `flow-gene`, while ordinary `flow` and standalone `mod-aggregate` could reach aggregation without it.

Place the invariant in the shared aggregation/coverage layer so CLI and Rust API callers enforce it whenever coverage is supplied. For every observation belonging to a final assigned read, require a matching coverage record with the same chromosome and strand, and require the site to fall in that read's `M`, `=`, or `X` blocks. A deletion, skipped region, or another read's coverage cannot satisfy this requirement. Build the needed assigned-read lookup independently of regional QC reporting.

Keep unassigned observations in their existing QC scope, and retain assigned reads without calls in the coverage denominator. Reject inconsistent evidence before publishing output; silently dropping the offending observation would change the assay denominator and hide the input problem.

### Required regression coverage

- Reuse the scenario in `coverage_mismatches_cannot_be_hidden_by_other_covering_reads` from [integration_flow_gene.rs](../../tests/integration_flow_gene.rs), extending it to ordinary `flow`, standalone `mod-aggregate`, and the aggregation API.
- Cover positions in `D` and `N` operations, outside the alignment, and chromosome/strand mismatches. Include a different covering read so aggregate counts alone cannot catch the error.
- The 21-read reproduction fails in both exploratory and strict profiles when coverage is supplied.
- Missing assigned reads and duplicate primary records still fail; assigned reads without calls still contribute coverage.
- Valid inputs retain their current counts, site states, join statistics, and eligibility. No-coverage exploratory mode keeps its existing behavior.

## R3 Invalidate dependent results when recounting

### Baseline reproduction

Run these commands from the repository root. They use a fresh temporary output tree:

```bash
revision_root="$(mktemp -d)"
tc="$PWD/target/debug/trackcluster"

"$tc" flow-gene \
  --reference examples/ref.bed \
  --manifest examples/single_gene.samples.tsv \
  --output-root "$revision_root/gene" --prefix gene \
  --max-reads-per-gene 0 --heartbeat-seconds 0 \
  --mod-manifest examples/single_gene.mod_samples.tsv \
  --mod-analysis-threshold a1=0.5

"$tc" count \
  --output-root "$revision_root/gene" --prefix gene \
  --reference examples/ref.bed --assignment-mode fractional

"$tc" mod-site-summary \
  --sites "$revision_root/gene/gene.isoform_mod_sites.tsv" \
  --out "$revision_root/summary"
```

Before the repair, all three commands succeeded. Recounting changes the two isoform counts from `1,0` to `0.5,0.5` and removes `gene_read_to_isoform.unique.tsv`. However, `gene.mod.current.json` remains valid and `mod-site-summary` accepts the old modification table. A separate run with the bundled Nanopolish example confirmed that the old poly(A) table also remains byte-for-byte unchanged after the same recount.

### Original cause and repair requirements

On the reviewed baseline, `run_output_root_count` called `run_full_flow` directly. The invalidation of the modification pointer and removal of poly(A) tables lived in the separate flow CLI wrapper, so this recount entry point bypassed them. `validate_current_flat` verified modification output hashes and, for single-gene results, selection inputs; it did not verify the current merged catalog and final assignment against the generation's recorded inputs.

Establish a shared lifecycle for operations that replace core flow results:

1. Validate options, external inputs, output ownership, and reusable discovery artifacts.
2. Before the first replacement of the catalog, mappings, or counts, invalidate the modification current pointer and remove the three flat poly(A) outputs.
3. Publish replacement core outputs. Publish a new modification pointer only after the requested modification stage completes successfully.

Use this lifecycle for ordinary flow, single-gene flow, both count-only forms, and the shared full-flow API. Preserve historical modification generation directories. Flat modification files may remain for diagnosis only if every managed-result consumer rejects them without a valid current pointer.

As an additional consistency check, managed-result readers should compare the recorded `isoform_bed` and `read_to_isoform` hashes against the current core artifacts. Resolve these managed paths against the output prefix/root, rather than the reader's working directory: existing `InputArtifact.path` values can be relative. Keep historical generation inspection separate from validation of current flat outputs.

### Required regression coverage

- The reproduction above either removes stale compatibility outputs or makes `mod-site-summary` reject them after recounting; a valid current pointer must not survive.
- `mod-contrast` also rejects stale managed design tables.
- A unique-to-unique recount with parameters that change assignments invalidates the previous optional results too.
- Recounting a run with poly(A) output removes all three old poly(A) files.
- Input/preflight failures preserve the prior valid generation. Failures after core replacement begins leave no valid pointer to the old generation.
- An unchanged, valid generation remains readable from a different working directory.

Extend [integration_count.rs](../../tests/integration_count.rs), [integration_polya.rs](../../tests/integration_polya.rs), and modification-generation tests. Preserve ordinary `flow --count-only` regeneration and the single-gene restoration of discovery settings.

## R4 Protect all external inputs before any flow mutation

### Baseline reproduction

An ordinary flow's modification manifest points its `observations` column at `<output-root>/gene_isoform.bed`. That file initially contains a valid normalized observation TSV; the filename extension is immaterial to the observation reader. The reads manifest, reference, and assay metadata are outside the output root.

Running `flow --prefix gene` with the modification manifest replaces the observation file with the merged isoform BED. The modification stage then fails with an observations-header mismatch. The command exits with status 1, but the original input has already been lost, without requiring `--force`.

### Original cause and repair requirements

On the reviewed baseline, ordinary flow's core input checks covered reads, reference, and the reads manifest. `polya_aggregate::prepare_flow` gathered modification inputs but compared them only against the three poly(A) output paths. `flow-gene` had a more complete external-input ownership check, but ordinary flow did not call it.

Extract that collection and validation into a shared CLI preflight. Resolve direct inputs and nested manifest paths once, then apply the existing whole-output-tree ownership and alias checks to:

- Reads, reference, reads manifest, and every sample read file.
- Modification manifest, every observation file, assay metadata, and coverage BAM.
- Modification reference FASTA and its `.fai`, plus contrast specifications.
- Poly(A) manifests and their BAM/TSV sources.
- Selection provenance when single-gene snapshot reuse is requested.

Run this preflight before `ensure_managed`, pointer invalidation, stale-output deletion, preparation, or core publication. Use it for both flow entry points. Retain the core library's existing reads/reference checks; internally prepared files should continue to be passed as managed artifacts, not mislabeled as external inputs.

### Required regression coverage

- The overwrite reproduction fails during preflight and preserves the observation file's exact bytes.
- Cover each nested input role and direct modification option, including the FASTA index and contrasts.
- Exercise relative manifest paths, source aliases, and an existing valid output tree; existing symlink/hardlink protections remain effective.
- Verify an invalid request leaves the previous current pointer, poly(A) tables, counts, and catalog unchanged.
- Ordinary `flow` and `flow-gene` enforce the same external-input policy; valid snapshot reuse into a separate output tree still works.

Extend [integration_output_root_ownership.rs](../../tests/integration_output_root_ownership.rs) and the existing `nested_modification_inputs_are_protected_before_output_invalidation` test in [integration_flow_gene.rs](../../tests/integration_flow_gene.rs).

## R5 Restore the required documentation build

### Reproduced behavior and repair

The baseline comment on `DoradoProvenanceEvidence.model_sources` contained literal `PG:<id>` and `RG:<id>` without Markdown code quoting. This command failed with two `unclosed HTML tag id` errors at line 447:

```bash
RUSTDOCFLAGS="-D warnings" cargo doc --locked --no-deps --all-features
```

The command is required by [ci.yml](../../.github/workflows/ci.yml), and the release workflow depends on CI verification. Quote both examples as inline code in the comment:

```rust
/// Exact model evidence locations, formatted as `PG:<id>` or `RG:<id>`.
```

Acceptance is a successful strict rustdoc build with the existing warning policy. This comment correction needs no additional unit test and must not disable `rustdoc::invalid_html_tags`.

## Implementation sequence and compatibility

R5 restored the CI documentation step. R4 moved input validation ahead of shared invalidation for R3. R1 and R2 added the path-identity and per-read coverage invariants, with focused regressions. All four behavioral repairs now have regression coverage for the originally reproduced failures.

Preserve the existing gene-local assignment rules and cross-gene fractional conservation. The documented rejection of globally ambiguous mappings by modification aggregation is a separate behavior from R1 and R2. Also preserve single-gene scope filtering, zero-assignment sample reporting, coverage from reads without calls, snapshot provenance, and the current clustering and sampling algorithms.

Coordinate shared-flow edits with the separate [locus parallelism plan](standalone_locus_parallelism_plan.md). These repairs concern validation and result lifecycle; a scheduling change must retain the repaired preflight, invalidation, and failure boundaries.

## Baseline validation record

| Check | Result | Date |
| --- | --- | --- |
| Four runtime reproductions, including an additional poly(A) recount case | All reproduced on the reviewed baseline | 2026-10-31 |
| `cargo test --locked --all --all-features` | Passed: 547 tests, zero failures, two ignored | 2026-10-31 |
| Strict rustdoc build | Failed with exit 101: two unclosed HTML tags at `types.rs:447` | 2026-10-31 |
| Formatting and Clippy with warnings denied | Passed in the preceding review | 2026-10-30 |
| Release build and benchmark compilation | Passed in the preceding review | 2026-10-30 |
| Source packaging and bundled workflows using debug, release, and packaged binaries | Passed in the preceding review | 2026-10-30 |

In the baseline suite, the ignored checks require the external Shoudong 488 dataset and run a 120,000-read performance probe, respectively. They are not evidence of real-data or large-run performance validation. Linux execution was not exercised locally. File hashes of `src/**/*.rs`, `Cargo.toml`, `Cargo.lock`, and `build.rs` were unchanged throughout this recheck; the initial review and documentation-only recheck made no implementation changes. The subsequent repairs are recorded above.

For repeat verification, run the focused regressions above and the normal repository checks:

```bash
cargo fmt --all -- --check
cargo clippy --locked --all-targets --all-features -- -D warnings
cargo test --locked --all --all-features
cargo bench --locked --all-features --no-run
RUSTDOCFLAGS="-D warnings" cargo doc --locked --no-deps --all-features
cargo build --locked --release
cargo package --locked

revision_smoke_root="$(mktemp -d)"
bash scripts/smoke_release.sh \
  "$PWD/target/release" "$PWD" 0.3.2 "$revision_smoke_root"
```

`cargo package --locked` expects a clean release tree; use `--allow-dirty` only for a local pre-commit verification, as in the preceding review. Match the smoke-script version argument to `Cargo.toml` if the package version changes.

R1–R5 meet the regression and local cross-platform CI acceptance criteria below. The case-insensitive filesystem integration check remains alongside platform-independent collision tests so a Linux-only run cannot conceal R1.

## Post-revision validation

All checks below passed on 2026-10-31 using Rust/Cargo 1.90.0 on native macOS ARM64 and an isolated Linux ARM64 (Debian Bookworm) container. Linux tested an identical copy of the repaired source and tests. These are local equivalents of the checks in [ci.yml](../../.github/workflows/ci.yml); the hosted GitHub Actions matrix was not invoked, and Linux x86_64 was not exercised.

| Check | macOS ARM64 | Linux ARM64 |
| --- | --- | --- |
| `cargo fmt --all -- --check` | Passed | Passed |
| `cargo clippy --locked --all-targets --all-features -- -D warnings` | Passed | Passed |
| CI guard against external process execution in runtime Rust | Passed | Passed |
| `cargo test --locked --all --all-features` | **560 passed, 0 failed, 2 ignored** | **560 passed, 0 failed, 2 ignored** |
| `cargo bench --locked --all-features --no-run` | Passed | Passed on retry |
| `RUSTDOCFLAGS="-D warnings" cargo doc --locked --no-deps --all-features` | Passed | Passed |
| `cargo build --locked --release` | Passed | Passed |
| `cargo package --locked --allow-dirty`, including package compilation | Passed; 201 files | Passed; 201 files |
| Install packaged binaries and run shipped examples | Passed | Passed |
| Packaged modification generation and source-fingerprint tamper probe from CI | Passed | Passed |
| `cargo audit` 0.22.1 | Passed | Passed |

The repaired suite adds **13 regression tests** to the reviewed baseline. Both dependency audits scanned 135 dependencies against 1,395 advisories without reporting a vulnerability. The two ignored tests are unchanged: the Shoudong 488 comparison requires an external dataset that is not configured here, and the 120,000-read overlap probe is an opt-in performance test. They were not run; benchmark compilation does not establish large-dataset performance.

Packaging used `--allow-dirty` to preserve the user's existing uncommitted changes. No dependency versions, warning policies, or CI/test exclusions were changed. Raw logs and the verification summary are saved locally under `target/revision-validation-20261031/` as ignored build artifacts.

One initial macOS build failed while writing incremental dependency graphs in the synced workspace, before tests ran. The complete verification then passed with incremental compilation disabled and a fresh build directory outside Dropbox. The first Linux benchmark build was killed by the container's memory limit while another compiler job was running (`oom_kill=1`). Benchmark compilation and the remaining build/package checks passed when rerun sequentially with `CARGO_BUILD_JOBS=1`. These resource workarounds did not change the source, optimization level, warning policy, or test selection.

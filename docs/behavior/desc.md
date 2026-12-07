# `desc` and Figure 2 classification contract

This document defines the Rust implementation of the TrackCluster paper's
Figure 2 classification. The output labels remain compatible with the legacy
Python implementation in `trackcluster/post.py` and `trackcluster/flow.py`.

## Inputs

- Isoform-like BED, usually produced by `clusterj`, `cluster`, or `addgene`.
- Reference BED containing `isoform_anno` records with gene names.

Each input transcript needs a populated gene-name field for reference
comparison. The Rust implementation reads and writes this value through the
TrackCluster bigGenePred extra-field convention.

Which isoforms get rows:

- An isoform is compared with the references of its gene, and has a
  `_desc.txt` and a `_class4.txt` row for each gene it is listed under.
- An isoform whose gene has no reference record at all has nothing to be
  compared with. It gets a [`novel_gene`](#isoforms-of-a-gene-without-a-reference)
  row in every file. `flow` produces such isoforms only with
  `--find-novel-genes`.
- An isoform without a gene name has no rows, and neither has one whose gene
  has references only on another chromosome or strand.
- `_class12.txt` further leaves out an isoform that is no Figure 2 event; see
  [isoforms without a `class12` row](#isoforms-without-a-class12-row).

### Exons written as several blocks

A BED record can give one exon as blocks that abut: a block starts where the
block before it ends. Nothing is spliced out there. `desc` joins such blocks
into one exon, in isoforms and in references, before it compares them, as
[junction-mode clustering](cluster.md#junction-mode-exons-written-as-several-blocks)
does:

- The point where two such blocks meet is not a splice boundary. It is neither
  missed nor extra, it is no new junction, and an exon across it retains no
  intron.
- `_desc.txt` numbers exons and introns, not blocks.

Every output file is therefore the one written for the same records with one
block for each exon. An annotated isoform with an exon written as two blocks
matches itself (`all_matched>=_<ref>` in `_class4.txt`), and an isoform that
differs from it by one splice site is `new_junction` in `_class12.txt`, not
`intron_retention`.

## Outputs

The Rust `desc` command writes four `trackcluster-description-v2` files. The
prefix is controlled by `-o/--out`.

- `<prefix>_desc.txt`: `isoform_id`, `reference_id`, `gene_id`,
  `missing_features`, `extra_features`
- `<prefix>_class4.txt`: `isoform_id`, `class`
- `<prefix>_fusion.txt`: `isoform_id`, `gene_ids` (only multi-gene entries)
- `<prefix>_class12.txt`: `isoform_id`, `class`

## Reference selection

An isoform is compared only with references on the same chromosome and a
compatible strand. Its nearest reference minimizes these values in order:

1. number of extra boundary groups;
2. number of extra boundaries;
3. number of missed boundary groups;
4. number of missed boundaries;
5. total transcript-end displacement;
6. reference ID, for a deterministic final tie-break.

Boundary vectors are placed in transcript order. Consequently, 5′ and 3′
always mean biological transcript direction: their genomic sides are reversed
on the minus strand.

## Figure 2 `class12`

`class12` consists of the 11 novel-event labels in Figure 2 G–M, the
compatibility bucket `reference`, and `novel_gene` for an isoform of a gene
that has no reference. These are the only valid values. `novel_gene` is not a
Figure 2 category: Figure 2 compares an isoform with the annotation of its
gene, and such an isoform has none.

| Figure panel | Figure meaning | Stable `class12` value |
| --- | --- | --- |
| G | 3′ terminal exon addition | `3'extra` |
| G | 3′ terminal exon loss | `3'missing` |
| H | 5′ terminal exon addition | `5'extra` |
| H | 5′ terminal exon loss | `5'missing` |
| I | Extra UTR with a matched splice chain | `full_matched>=` |
| I | Missing UTR with a matched splice chain | `full_matched<` |
| J | Internal exon inclusion | `inner_extra_exon` |
| J | Internal exon skipping | `inner_miss_exon` |
| K | Intron retention | `intron_retention` |
| L | Alternative splice site/new junction | `new_junction` |
| M | Fusion of two or more genes | `fusion_gene` |
| — | Input record is annotated (`isoform_anno`) | `reference` |
| — | The isoform's gene has no reference record | `novel_gene` |

The legacy strings are intentionally retained for downstream compatibility.
For example, `full_matched>=` means Figure 2 “Extra UTR”; it does not mean that
an exactly equal, non-reference transcript automatically qualifies as novel.

Complete terminal-exon addition/loss is distinct from moving the outer
boundary of the same terminal exon. A one-for-one replacement of splice-site
boundaries is Figure 2L `new_junction`, not exon inclusion/skipping or intron
retention. Intron retention is detected geometrically when one query exon spans
a reference intron, including the first or last intron.

### Figure 2I UTR threshold

Extra/Missing UTR requires all of the following:

- the internal splice-boundary chain matches the selected reference within
  `--offset-bp`;
- the difference is confined to transcript ends;
- the absolute difference in summed exon length is at least 5% of the selected
  reference's summed exon length.

The threshold is evaluated without floating-point rounding:

```text
abs(query_summed_exon_length - reference_summed_exon_length) * 100
    >= reference_summed_exon_length * 5
```

Exactly 5% qualifies. A longer query is `full_matched>=`; a shorter query is
`full_matched<`. An exactly equal query or a difference below 5% is not a novel
UTR event, and has no `class12` row unless another Figure 2 rule applies. An
annotated input record still becomes `reference`.

Such isoforms do occur in `flow` catalogs. Junction clustering merges a track
with the reference's splice chain into the reference, unless enough reads end
together with it (or, with SL evidence, start together with it) and most of
them end more than `--same-junction-3prime-offset` from the reference's end.
That isoform is kept whatever the size of the difference, so a transcript
ending 60 bases early in a long gene is in the catalog and is below 5%. It has
`_desc.txt` and `_class4.txt` rows (`all_matched_<_<ref>`), and no `class12`
row.

Figure 2 does not separately specify a case in which one end extends while the
other truncates. The implementation uses the net difference in summed exon
length; if that net difference is below 5%, it does not emit a UTR bucket.

### Overlap resolution: later rules overwrite earlier rules

Evidence can match more than one description. `class12` evaluates the following
list from low to high priority:

```text
novel_gene
< new_junction
< 5'missing
< 3'missing
< 5'extra
< 3'extra
< intron_retention
< inner_miss_exon
< inner_extra_exon
< fusion_gene
< full_matched<
< full_matched>=
< reference
```

The evaluator deliberately continues after a match. Every later match
overwrites the previous value, and the last matching label is written. For
example, an isoform missing complete exons at both transcript ends matches both
terminal-missing rules and is written as `3'missing`; `reference` always has
the highest priority. Figure-specific evidence is made disjoint where needed:
an alternative splice-site replacement is removed from whole-exon/retention
evidence, and a fusion is not also treated as a UTR event.

`novel_gene` comes first because an isoform of a gene without a reference has
no other evidence. The one exception is a fusion: fusion detection ignores the
gene field, so such an isoform can still be found to span two annotated genes,
and is then `fusion_gene`.

### Isoforms without a `class12` row

An isoform that matches no Figure 2 evidence set is omitted from
`<prefix>_class12.txt` rather than receiving an invented fallback category.
`_class12.txt` therefore does not have one row per catalog isoform. `flow`
says so in its log when it happens, with the number of isoforms, the reads
they hold and the reason:

```text
flow: 2 of 146 isoform(s), holding 150 read(s), have no class12 row: matched_splice_chain_within_5_percent=2 (150 reads)
```

| Reason | Meaning |
| --- | --- |
| `matched_splice_chain_within_5_percent` | The splice chain matches a reference and the summed exon length differs by under 5% ([UTR threshold](#figure-2i-utr-threshold)). The isoform has `_desc.txt` and `_class4.txt` rows |
| `no_reference_at_locus` | The isoform has no gene name, or its gene has references only on another chromosome or strand. It has no row in any file |
| `no_figure2_event` | The isoform was compared with a reference and no Figure 2 rule applies |

The read counts are the final counts, after any per-gene downsampling scale.
Nothing is logged when every isoform has a row.

### Isoforms of a gene without a reference

An isoform that is not annotated itself, and whose gene has no reference
record, is written as:

- `_desc.txt`: `reference_id` `none`, its own gene in `gene_id`, and
  `No reference.` in both feature columns;
- `_class4.txt`: `no_reference`;
- `_class12.txt`: `novel_gene`.

In `flow` these are the isoforms of the genes found by `--find-novel-genes`;
without that option no such isoform is in the catalog and the values are never
written. Standalone `desc` writes them for an isoform whose gene is missing
from the reference BED. An isoform listed under several genes is compared with
the ones that have references, and is `novel_gene` only when none has.

## Preliminary `class4` and detailed descriptions

`class4` is a diagnostic intermediate with these values:

- `new_junction`: at least one query junction does not match any same-locus
  reference junction within the offset;
- `all_matched>=_<ref>`: a splice chain matches and query genomic span is at
  least the reference span;
- `all_matched_<_<ref>`: a splice chain matches and query genomic span is
  shorter than the reference span;
  of several references with the splice chain, both `all_matched` values name
  the one with the nearest transcript ends, then the smaller ID, as in
  [reference selection](#reference-selection), whatever the order of the
  reference rows;
- `new_combination`: no new junction exists, but no complete reference splice
  chain matches;
- `no_reference`: the isoform's gene has no reference record
  ([above](#isoforms-of-a-gene-without-a-reference)).

`class12` does not blindly copy the `all_matched` direction. It applies the
Figure 2I summed-exon 5% rule against the same selected reference.

The `_desc.txt` miss/extra fields retain detailed compatibility descriptions,
including 5′/3′ terminal missing/extra, intron retention, and internal exon
missing/extra.

## Settled junctions in junction-mode `flow`

Junction clustering settles the catalog's splice sites before anything is
described: a stray site is corrected to a supported one, and a site with
enough reads is kept apart
[even a few bases from an annotated one](cluster.md#introns-a-few-bases-apart).
The fuzzy comparison within `--offset-bp` was written for uncorrected tracks,
where a difference of a few bases is alignment noise. On its own it would
describe an isoform kept for such a site as spliced like the reference: no
missing or extra feature, `all_matched`, and no `class12` row.

`flow` and `flow-gene` in junction mode (`--cluster-mode clusterj`, the
default) therefore add two rules:

- **A nearby site is an alternative splice site.** An isoform whose splice
  chain equals its reference's within the offset, but not exactly, is Figure
  2L: `new_junction` in `_class4.txt` and `_class12.txt`. Its `_desc.txt` row
  lists the replaced boundaries, in the same wording as for a site farther
  away (`Exon miss: exon 2 to 2` and `Exon extra: exon 2 to 2` for a moved
  acceptor of exon 2). It is not a UTR event.
- **An exact reference comes first.** When a reference has exactly the
  isoform's splice chain, the isoform is compared with that one, not with
  another reference that is only within the offset of it. Two annotated
  transcripts that differ by a few bases at one site are thereby each
  described as themselves.

Nothing else changes. An isoform that differs from its reference in other
ways too, such as a truncated one with a nearby site, is still compared within
the offset, and the nearby site is not reported for it.

Overlap mode (`--cluster-mode cluster`) and standalone `desc` do not apply
these rules: their input junctions are not corrected.

## Optional end-shift diagnostics

`--end-shift-bp <N>` adds strand-aware diagnostic text for splice-equal records
to `_desc.txt`; `0` disables it and is the default.

- `5 end extension: <bp>` / `5 end truncation: <bp>`
- `3 end extension: <bp>` / `3 end truncation: <bp>`

This option never changes `class12`. Its base-pair cutoff controls only whether
the detailed text is printed and is independent of the mandatory Figure 2I 5%
classification threshold. The former Rust-only values
`5'end_extension`, `3'end_extension`, `5'end_truncation`, and
`3'end_truncation` are not Figure 2 categories and are no longer emitted.

## Important parameters

- `--offset-bp` defaults to `10` bp and controls fuzzy junction matching.
- `--fusion-fraction-read` defaults to `0.1`.
- `--fusion-fraction-ref` defaults to `0.1`.
- Fusion detection ignores the input gene field, reassigns genes by overlap,
  and requires two or more distinct genes after applying both fractions.

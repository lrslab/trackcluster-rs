#!/usr/bin/env bash
# Exercise the shipped examples with already-built binaries; no Cargo required.
set -euo pipefail

if [[ $# -ne 4 ]]; then
  echo "usage: $0 <bin-dir> <asset-root> <version> <work-dir>" >&2
  exit 2
fi

bin_dir="$(cd "$1" && pwd)"
asset_root="$(cd "$2" && pwd)"
version="$3"
mkdir -p "$4"
work_dir="$(cd "$4" && pwd)"
trackcluster="$bin_dir/trackcluster"

test "$("$trackcluster" --version)" = "trackcluster $version"
test "$("$bin_dir/clusterj_batch" --version)" = "clusterj-batch $version"
"$trackcluster" --help > "$work_dir/trackcluster-help.txt"
"$bin_dir/clusterj_batch" --help > "$work_dir/clusterj-batch-help.txt"
grep -F 'polya-aggregate' "$work_dir/trackcluster-help.txt"

"$trackcluster" validate-bed --input "$asset_root/examples/minimal.bed"
"$trackcluster" gff2bigg \
  --gff "$asset_root/examples/annotation.gff3" --out "$work_dir/reference.bed"
"$trackcluster" validate-bed --input "$work_dir/reference.bed"

"$trackcluster" flow \
  --reads "$asset_root/examples/reads.bed" --reference "$asset_root/examples/ref.bed" \
  --output-root "$work_dir/single" --prefix sample --threads 1 --heartbeat-seconds 0
"$trackcluster" flow \
  --manifest "$asset_root/examples/samples.tsv" --reference "$asset_root/examples/ref.bed" \
  --output-root "$work_dir/pooled" --prefix pooled --threads 1 --heartbeat-seconds 0
"$trackcluster" export --input "$work_dir/single/sample_isoform.bed" \
  --gtf "$work_dir/single/sample_isoform.gtf" --gff3 "$work_dir/single/sample_isoform.gff3"
"$trackcluster" flow --count-only \
  --reference "$asset_root/examples/ref.bed" --output-root "$work_dir/single" \
  --prefix sample --threads 1 --heartbeat-seconds 0

"$trackcluster" flow \
  --reads "$asset_root/examples/novel.reads.bed" --reference "$asset_root/examples/ref.bed" \
  --output-root "$work_dir/novel" --prefix sample --find-novel-genes --heartbeat-seconds 0
"$trackcluster" flow --count-only \
  --reference "$asset_root/examples/ref.bed" --output-root "$work_dir/novel" \
  --prefix sample --heartbeat-seconds 0

"$trackcluster" count \
  --reads "$asset_root/examples/reads.bed" --isoform "$asset_root/examples/ref.bed" \
  --assign-against-catalog --out "$work_dir/quant.csv"
"$trackcluster" count-multi \
  --manifest "$asset_root/examples/samples.tsv" --isoform "$asset_root/examples/ref.bed" \
  --assign-against-catalog --out "$work_dir/quant_multi"
"$trackcluster" polya-aggregate \
  --nanopolish "$asset_root/examples/polya.nanopolish.tsv" --sample S1 \
  --isoforms "$asset_root/examples/ref.bed" \
  --read-to-isoform "$work_dir/quant.read_to_isoform.tsv" --out "$work_dir/quant"
"$trackcluster" flow \
  --reads "$asset_root/examples/reads.bed" --reference "$asset_root/examples/ref.bed" \
  --output-root "$work_dir/polya" --prefix sample --threads 1 --heartbeat-seconds 0 \
  --polya-nanopolish "$asset_root/examples/polya.nanopolish.tsv" --polya-sample S1

"$trackcluster" flow-gene \
  --reference "$asset_root/examples/ref.bed" \
  --manifest "$asset_root/examples/single_gene.samples.tsv" \
  --output-root "$work_dir/gene" --prefix gene --max-reads-per-gene 0 \
  --mod-manifest "$asset_root/examples/single_gene.mod_samples.tsv" \
  --mod-analysis-threshold a1=0.5
"$trackcluster" flow-gene \
  --reference "$asset_root/examples/ref.bed" \
  --manifest "$work_dir/gene/gene_selected_samples.tsv" \
  --selection-provenance "$work_dir/gene/gene_selection.json" \
  --output-root "$work_dir/gene_rna004" --prefix gene \
  --max-reads-per-gene 0 --platform-preset rna004

python3 - "$work_dir" <<'PY'
import csv
import json
import sys
from pathlib import Path

root = Path(sys.argv[1])


def rows(name, delimiter="\t"):
    with (root / name).open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream, delimiter=delimiter))


novel_counts = rows("novel/sample_isoform_count.csv", ",")
assert sum(float(row["count"]) for row in novel_counts) == 6
novel = [row for row in novel_counts if row["gene"] == "NOVEL_chr1_1000_1100_f"]
assert len(novel) == 1 and float(novel[0]["count"]) == 5
assert novel[0]["isoform_id"].startswith("tc_novel_v1:")
assert len((root / "novel/sample_isoform_novel.bed").read_text().splitlines()) == 1
assert rows("novel/sample_novel_loci.tsv")[0]["status"] == "retained"

assert rows("quant.csv", ",") == [
    {"gene": "GENEA", "isoform_id": "ref_a", "count": "1"},
    {"gene": "GENEA", "isoform_id": "ref_b", "count": "0"},
]
assert rows("quant_multi.isoform_counts.matrix.tsv") == [
    {"gene": "GENEA", "isoform_id": "ref_a", "S1": "1", "S2": "1"},
    {"gene": "GENEA", "isoform_id": "ref_b", "S1": "0", "S2": "0"},
]
assert (root / "quant.read_to_isoform.tsv").read_text() == "read_trunc\tref_a\n"
assert (root / "quant_multi.read_to_isoform.tsv").read_text() == (
    "S1::read_s1\tref_a\nS2::read_s2\tref_a\n"
)
summary = {row["isoform_id"]: row for row in rows("quant.isoform_polya.tsv")}
assert summary["ref_a"]["caller"] == "nanopolish"
assert summary["ref_a"]["polya_reads"] == "1"
assert summary["ref_a"]["polya_median_nt"] == "80.250000"
assert summary["ref_b"]["assigned_reads"] == "0"
assert summary["ref_b"]["polya_median_nt"] == "NA"
calls = rows("polya/sample.read_polya.tsv")
assert len(calls) == 1
assert calls[0]["read_id"] == "read_trunc"
assert calls[0]["polya_length_nt"] == "80.25"
assert calls[0]["status"] == "estimated"
mapping = (root / "polya/sample_read_to_isoform.unique.tsv").read_text()
assert mapping == f"read_trunc\t{calls[0]['isoform_id']}\n"
assert rows("polya/sample.polya_qc.tsv")[0]["read_join_rate"] == "1.000000"
gene_counts = rows("gene/gene_isoform_count.csv", ",")
assert gene_counts == [
    {"gene": "GENEA", "isoform_id": "ref_a", "count": "1"},
    {"gene": "GENEA", "isoform_id": "ref_b", "count": "0"},
]
assert rows("gene_rna004/gene_isoform_count.csv", ",") == gene_counts
gene_sites = {row["isoform_id"]: row for row in rows("gene/gene.isoform_mod_sites.tsv")}
assert set(gene_sites) == {"ref_a", "ref_b"}
assert gene_sites["ref_a"]["pos0"] == "125"
assert gene_sites["ref_a"]["n_callable"] == "1"
assert gene_sites["ref_a"]["n_modified"] == "1"
assert gene_sites["ref_a"]["mod_fraction"] == "1"
assert gene_sites["ref_b"]["n_assigned"] == "0"
assert gene_sites["ref_b"]["mod_fraction"] == "NA"
gene_filter = rows("gene/gene.mod_region_filter.tsv")[0]
assert gene_filter["source_rows"] == "2"
assert gene_filter["in_scope_rows"] == "1"
assert gene_filter["out_of_scope_rows"] == "1"
assert json.loads((root / "gene/gene.mod.current.json").read_text())["complete"]
assert json.loads((root / "gene/gene_selection.json").read_text())["status"] == "complete"
for name in [
    "single/sample_isoform.gtf",
    "single/sample_isoform.gff3",
    "single/sample_isoform_count.csv",
    "pooled/pooled.isoform_counts.matrix.tsv",
]:
    assert (root / name).stat().st_size > 0, name
print("Release examples passed: flow, export, recount, fixed catalog, Nanopolish poly(A), single-gene modifications and snapshot reuse.")
PY

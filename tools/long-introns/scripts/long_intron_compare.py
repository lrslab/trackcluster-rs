#!/usr/bin/env python3
"""Compare paired long-intron runs by supported intron chain, independent of model ID."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
from pathlib import Path
from long_intron_cohort import bed_key, load, require, write_tsv


def tab(path):
    with (gzip.open(path, "rt") if path.suffix == ".gz" else path.open()) as f:
        yield from csv.DictReader(f, delimiter="\t")


def keys(path):
    with gzip.open(path, "rt") as f:
        for line in f:
            x = line.rstrip("\n").split("\t")
            yield x[17], x[3], bed_key(x)


def observed(d, raw=False):
    counts, exact = Counter(), Counter()
    if not (d / "counts.csv.gz").exists():
        require(not (d / "audit.json").exists(), "missing count table " + str(d))
        return counts, exact, 0, 0
    with gzip.open(d / "counts.csv.gz", "rt") as f:
        by_id = {(r["gene"], r["isoform_id"]): int(r["count"]) for r in csv.DictReader(f)}
    audit = load(d / "audit.json")
    require(sum(by_id.values()) == audit["retained"], "count sum mismatch: " + str(d))
    singles = 0
    for g, i, k in keys(d / "models.bed.gz"):
        n = by_id.pop((g, i), 0)
        if not n:
            continue
        if ":single:" in k:
            singles += n
        else:
            counts[g, k] += n
    require(singles + sum(counts.values()) == audit["retained"], "unrecognized model: " + str(d))
    if raw:
        for x in tab(d / "raw.tsv.gz"):
            exact[x["chain"]] = int(x["exact_raw"])
    return counts, exact, audit["retained"], singles


def compare(out, archive=None):
    entries = list(tab(out / "parts.tsv"))
    panel_order = list(dict.fromkeys(r["panel"] for r in entries))
    result = []
    union = []
    flags = []
    fields = "panel sample gene chain type change before after raw_after".split()
    with gzip.open(out / "changes.tsv.gz", "wt", compresslevel=2) as f, \
         gzip.open(out / "shared_support.tsv.gz", "wt", compresslevel=2) as support:
        print(*fields, sep="\t", file=f)
        print("panel", "gene", "chain", "type", "before", "after", "before_samples", "after_samples",
              "exact_after", "exact_after_samples", sep="\t", file=support)
        for panel in panel_order:
            rows = [x for x in entries if x["panel"] == panel and x["arm"] == "after"]
            samples = list(dict.fromkeys(x["sample"] for x in rows))
            parts = dict((x["part"], x["chroms"]) for x in rows)
            group = out / "clustered" / panel
            all_counts = {n: Counter() for n in samples}
            totals = Counter()
            for part, chroms in parts.items():
                a = group / "after" / part
                known = {k for _, _, k in keys(a / "reference.bed.gz")}
                old_sum, new_sum, old_n, new_n, raw_sum, raw_n = (Counter() for _ in range(6))
                for n in samples:
                    if archive is None:
                        before = group / "before" / part / n
                    else:
                        require("," not in chroms, "archived baseline must use equivalent chromosome shards")
                        before = archive / (n + "." + chroms) / "local"
                    require(before.is_dir() and (a / n).is_dir(), "missing comparison " + str(before))
                    old, _, assigned_before, singles_before = observed(before)
                    new, raw, assigned_after, singles_after = observed(a / n, True)
                    old_sum.update(old)
                    new_sum.update(new)
                    old_n.update(old.keys())
                    new_n.update(new.keys())
                    raw_sum.update(raw)
                    raw_n.update(raw.keys())
                    c = all_counts[n]
                    c.update(dict(assigned_before=assigned_before, assigned_after=assigned_after,
                                  single_reads_before=singles_before, single_reads_after=singles_after))
                    for g, k in sorted(old.keys() | new.keys()):
                        x, y = old[g, k], new[g, k]
                        kind = "known" if k in known else "novel"
                        c[kind + "_before"] += (x > 0)
                        c[kind + "_after"] += (y > 0)
                        if x == y:
                            continue
                        label = "gained" if not x else "lost" if not y else "count_only"
                        c[kind + "_" + label] += 1
                        print(panel, n, g, k, kind, label, x, y, raw[k], sep="\t", file=f)
                for g, k in sorted(old_sum.keys() | new_sum.keys()):
                    x, y = old_sum[g, k], new_sum[g, k]
                    i, j = old_n[g, k], new_n[g, k]
                    kind = "known" if k in known else "novel"
                    totals[kind + "_before"] += int(x > 0)
                    totals[kind + "_after"] += int(y > 0)
                    totals[kind + "_gained"] += int(not x)
                    totals[kind + "_lost"] += int(not y)
                    totals[kind + "_shared"] += int(bool(x and y))
                    totals[kind + "_replicated_before"] += int(i >= 2)
                    totals[kind + "_replicated_after"] += int(j >= 2)
                    print(panel, g, k, kind, x, y, i, j, raw_sum[k], raw_n[k], sep="\t", file=support)
                    if x and not y and raw_sum[k] >= 5 and raw_n[k] >= min(2, len(samples)):
                        flags.append([panel, g, k, kind, x, i, raw_sum[k], raw_n[k]])
            names = ["assigned_before", "assigned_after", "single_reads_before", "single_reads_after"]
            names += [t + "_" + e for t in ("known", "novel") for e in ("before", "after", "lost", "gained", "count_only")]
            for n, c in all_counts.items():
                result.append(dict(panel=panel, sample=n, **{k: c[k] for k in names}))
            names = [t + "_" + e for t in ("known", "novel") for e in
                     ("before", "after", "lost", "gained", "shared", "replicated_before", "replicated_after")]
            union.append(dict(panel=panel, samples=len(samples), **{k: totals[k] for k in names}))
    write_tsv(out / "chain_comparison.tsv", result)
    write_tsv(out / "chain_union.tsv", union)
    with (out / "review.tsv").open("w") as f:
        print("panel", "gene", "chain", "type", "assigned_before", "samples_before", "exact_remaining",
              "samples_remaining", sep="\t", file=f)
        for z in sorted(flags, key=lambda it: -it[6]):
            print(*z, sep="\t", file=f)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--archive", type=Path, help="matched archived TC-08 output per sample.chrom/local")
    args = p.parse_args()
    compare(args.out, args.archive)

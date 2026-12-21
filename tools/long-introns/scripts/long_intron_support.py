#!/usr/bin/env python3
"""Read-only assignment evidence for genes whose per-sample chain counts change."""
import argparse
import gzip
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

from long_intron_cohort import bed_key, read_sheet, require, sha, load
from long_intron_compare import keys, tab


def parse_chain(key):
    prefix, seq = key.rsplit(":", 1)
    if prefix.endswith(":single"):
        return prefix[:-7], ()
    return prefix, tuple(tuple(map(int, j.split("-"))) for j in seq.split(","))


def fits(query, model, nt=0):
    """Query junctions in order with no internal skips. Transcript ends are unconstrained."""
    if not query or len(query) > len(model):
        return False
    x, y = query[0]
    for i in range(len(model) - len(query) + 1):
        a, b = model[i]
        if abs(x - a) <= nt and abs(y - b) <= nt and all(
                abs(l - c) <= nt and abs(r - d) <= nt
                for (l, r), (c, d) in zip(query, model[i:])):
            return True
    return False


class Catalog:
    """Keep both arms and the visible reference fixed when testing distinguishability."""
    def __init__(self, paths):
        self.paths = defaultdict(dict)
        for gene, k in paths:
            strand, chain = parse_chain(k)
            if chain:
                self.paths[gene, strand][k] = chain

    @lru_cache(maxsize=65536)
    def classify(self, gene, raw):
        strand, chain = parse_chain(raw)
        exact, near = set(), set()
        if chain:
            for k, target in self.paths[gene, strand].items():
                if fits(chain, target):
                    exact.add(k)
                    near.add(k)
                elif fits(chain, target, 5):
                    near.add(k)
        return chain, exact, near


FIELDS = ("assigned", "realigned", "unchanged_alignment", "unchanged_assignment",
          "edited_turnover", "unedited_turnover", "unedited_same_gene_switch",
          "unedited_fits_both", "unedited_fits_both_5", "full_chain", "first_gap",
          "unique", "shared", "off_chain", "no_junction", "unique_5", "shared_5",
          "off_chain_5", "all_long_gaps")


def collect_part(out, panel, arm, part, sample, genes):
    """Collect assignments only at affected genes. Identifiers stay in memory."""
    folder = out / "clustered" / panel / arm / part["part"] / sample
    if not (folder / "audit.json").exists():
        require(not int(part["eligible"]) and folder.is_dir(), folder)
        return {}
    models = {}
    for g, m, k in keys(folder / "models.bed.gz"):
        if g in genes and ":single:" not in k:
            require(models.setdefault(m.encode(), (g, k)) == (g, k), "duplicate model ID")
    selected = {}
    if models:
        with gzip.open(folder / "read_to_isoform.tsv.gz", "rb") as f:
            for line in f:
                name, model = line.rstrip(b"\r\n").split(b"\t", 2)[:2]
                if model in models:
                    require(name not in selected, "duplicate assignment in part")
                    selected[name] = models[model]
    return selected


def audit_sample(out, row, parts, genes, catalog, collector, observer):
    panel, sample = row["panel"], row["sample"]
    chosen = {}
    for arm in ("before", "after"):
        lookup = {}
        for part in parts[panel, sample, arm]:
            z = collector(out, panel, arm, part, sample, genes)
            require(not (lookup.keys() & z.keys()), "duplicate sample assignment")
            lookup.update(z)
        chosen[arm] = lookup
    before, after = chosen["before"], chosen["after"]
    folder = out / "rescued" / sample
    manifest = load(folder / "run.json")
    q = manifest["request"]
    low, high = q["old_max_intron"], q["max_intron"]
    edits = {}
    for x in tab(folder / "decisions.tsv.gz"):
        if x["verdict"] != "replace":
            continue
        prefix = x["chrom"] + ":" + x["strand"] + ":"
        old = x["original"]
        old = prefix + (old if old != "." else "single:" + x["old_start"] + "-" + x["old_end"])
        edits[x["read"].encode()] = (old, prefix + x["new_chain"])
    totals = defaultdict(Counter)
    info = {}
    for (gene, strand), paths in catalog.paths.items():
        for k, j in paths.items():
            info[gene, k] = (j[0 if strand.endswith(":+") else -1], {v for v in j if low < v[1]-v[0] <= high})
    with (folder / "reads.bed").open("rb") as f:
        for line in f:
            rid = line.split(b"\t", 4)[3]
            if rid not in before and rid not in after:
                continue
            old, new = before.pop(rid, None), after.pop(rid, None)
            raw = bed_key(line.decode().split("\t", 12))
            realigned = rid in edits
            prev, now = edits.get(rid, (raw, raw))
            require(now == raw, "decision and BED disagree")
            for arm, dest, other, seq in (("before", old, new, prev), ("after", new, old, now)):
                if dest is None:
                    continue
                g, k = dest
                chain, strict, close = catalog.classify(g, seq)
                first, span = info[g, k]
                c = totals[arm, g, k]
                c["assigned"] += 1
                c["realigned" if realigned else "unchanged_alignment"] += 1
                if dest == other:
                    c["unchanged_assignment"] += 1
                elif realigned:
                    c["edited_turnover"] += 1
                else:
                    c["unedited_turnover"] += 1
                    if other and other[0] == g:
                        c["unedited_same_gene_switch"] += 1
                        if k in strict and other[1] in strict:
                            c["unedited_fits_both"] += 1
                        if k in close and other[1] in close:
                            c["unedited_fits_both_5"] += 1
                c["full_chain"] += int(k == seq)
                same = k.rsplit(":", 1)[0] == parse_prefix(seq)
                c["first_gap"] += int(same and first in chain)
                c["all_long_gaps"] += int(same and bool(span) and span.issubset(chain))
                label = "no_junction"
                if not chain:
                    c[label] += 1
                else:
                    for suffix, possible in (("_5", close), ("", strict)):
                        label = "off_chain" if k not in possible else ("unique" if len(possible) == 1 else "shared")
                        c[label + suffix] += 1
                if observer:
                    observer(sample, rid, arm, g, k, realigned, label, dest != other, k == seq)
    require(not before and not after, "missing assigned read in BED " + sample)
    return totals


def parse_prefix(key):
    return key.rsplit(":", 2)[0] if ":single:" in key else key.rsplit(":", 1)[0]


def review_assignments(out, sheet, dest=None, collector=collect_part, observer=None):
    dest = dest or out / "assignment_review.tsv"
    by_panel, parts, changes = defaultdict(set), defaultdict(list), {}
    for x in tab(out / "changes.tsv.gz"):
        by_panel[x["panel"]].add(x["gene"])
        key = x["panel"], x["sample"], x["gene"], x["chain"]
        changes[key] = int(x["before"]), int(x["after"])
    for r in tab(out / "parts.tsv"):
        parts[r["panel"], r["sample"], r["arm"]].append(r)
    expected, positive = {}, defaultdict(set)
    for x in tab(out / "shared_support.tsv.gz"):
        p, g, k = x["panel"], x["gene"], x["chain"]
        if g in by_panel[p]:
            positive[p].add((g, k))
            for arm in ("before", "after"):
                expected[p, g, k, arm] = int(x[arm])
    tmp = dest.with_name("." + dest.name + ".tmp")
    with tmp.open("w") as f:
        print("panel", "sample", "gene", "chain", "arm", *FIELDS, sep="\t", file=f)
        for p, genes in by_panel.items():
            rows = [r for r in sheet if r["panel"] == p]
            reference = rows[0]["reference"]
            digest = sha(reference)
            paths = positive[p].copy()
            with reference.open() as handle:
                for line in handle:
                    if not line.strip() or line.startswith("#"):
                        continue
                    x = line.rstrip("\n").split("\t")
                    if x[17] in genes and int(x[9]) > 1:
                        paths.add((x[17], bed_key(x)))
            catalog = Catalog(paths)
            for row in rows:
                n = row["sample"]
                r = load(out / "rescued" / n / "run.json")
                require(r["request"]["reference"] == digest, "changed annotation")
                counts = audit_sample(out, row, parts, genes, catalog, collector, observer)
                per_sample = defaultdict(Counter)
                for (arm, g, k), c in sorted(counts.items()):
                    size = c["assigned"]
                    require(size == c["realigned"] + c["unchanged_alignment"], n)
                    require(size == c["edited_turnover"] + c["unedited_turnover"] + c["unchanged_assignment"], n)
                    for suffix in ("", "_5"):
                        require(size == c["no_junction"] + sum(c[v + suffix] for v in ("unique", "shared", "off_chain")), n)
                    expected[p, g, k, arm] -= size
                    per_sample[g, k][arm] += size
                    print(p, n, g, k, arm, *(c[v] for v in FIELDS), sep="\t", file=f)
                for (g, k), c in per_sample.items():
                    if c["before"] != c["after"]:
                        require(changes.pop((p, n, g, k), None) == (c["before"], c["after"]), n)
                print("Reviewed assignments", p, n, len(counts), flush=True)
            catalog.classify.cache_clear()
    require(not changes and not any(expected.values()), "assignment support totals disagree")
    tmp.replace(dest)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--sheet", required=True, type=Path)
    args = parser.parse_args()
    review_assignments(args.out, read_sheet(args.sheet))

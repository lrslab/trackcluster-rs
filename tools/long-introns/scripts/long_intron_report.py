#!/usr/bin/env python3
"""Make per-gene review lists and an offline summary from an audited cohort."""
import argparse
import re
import subprocess as sp
import tempfile
from collections import Counter, defaultdict
from pathlib import Path
from long_intron_cohort import load, require, read_sheet, sha
from long_intron_compare import tab


def alternatives(reference, targets):
    """Report visible alternatives only. Never change rescue, assignment or filtering."""
    lookup = defaultdict(set)
    for chrom, strand, gene, left, right in targets:
        lookup[chrom, strand, gene].add((left, right))
    seen = set()
    single, split = defaultdict(set), defaultdict(set)
    if not targets:
        return single, split
    with reference.open() as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            r = line.rstrip("\n").split("\t")
            if len(r) < 18 or int(r[9]) < 2:
                continue
            base = r[0], r[5], r[17]
            if base not in lookup:
                continue
            starts = [int(r[1]) + int(o) for o in r[11].rstrip(",").split(",")]
            sizes = [int(v) for v in r[10].rstrip(",").split(",")]
            require(len(starts) == len(sizes) == int(r[9]), "invalid block count " + r[3])
            gaps = [(a + w, b) for a, b, w in zip(starts, starts[1:], sizes)]
            for a, b in lookup[base]:
                key = base + (a, b)
                if (a, b) in gaps:
                    seen.add(key)
                for left, right in gaps:
                    if (left, right) != (a, b) and max(abs(left - a), abs(right - b)) <= 30:
                        single[key].add(f"{left}-{right}")
                for (left, x), (y, right) in zip(gaps, gaps[1:]):
                    if max(abs(left - a), abs(right - b)) <= 30 and 0 < y - x <= 30:
                        split[key].add(f"{left}-{x},{y}-{right}")
    require(seen == set(targets), "added junction missing from visible annotation")
    return single, split


def edge_review(out, sheet):
    """Summarize one row per panel, gene and added long junction, including negatives."""
    by_panel = defaultdict(list)
    for row in sheet:
        by_panel[row["panel"]].append(row)
    dest = out / "edge_review.tsv"
    tmp = out / ".edge_review.tsv.tmp"
    with tmp.open("w") as w:
        print("panel", "gene", "chrom", "strand", "gap", "reads", "samples", "min_anchor_12",
              "other_nearby", "alternative_short_exon", "review", sep="\t", file=w)
        for panel, rows in by_panel.items():
            reference = rows[0]["reference"]
            ref_hash = None
            counts, boundary = Counter(), Counter()
            support = defaultdict(set)
            for row in rows:
                n = row["sample"]
                d = out / "rescued" / n
                manifest = load(d / "run.json")
                decisions = d / "decisions.tsv.gz"
                req = manifest["request"]
                blind = req.get("clip", {}).get("mode") == "only"
                if not blind and ref_hash is None:
                    ref_hash = sha(reference)
                require(row["reference"] == reference and req["reference"] == (None if blind else ref_hash),
                        "reference changed " + n)
                require(sha(decisions) == manifest["files"][decisions.name], "decisions changed " + n)
                for rec in tab(decisions):
                    if rec["verdict"] != "replace":
                        continue
                    for gap in rec["added"].split(","):
                        left, right = map(int, gap.split("-"))
                        key = rec["chrom"], rec["strand"], rec["gene"], left, right
                        counts[key] += 1
                        boundary[key] += int(rec["anchor"] == "12")
                        support[key].add(n)
            # Clip-only edits have no gene label. Do not assume a match to a reference
            # gene and do not run reference-path review for them.
            near, short = alternatives(reference, {k for k in counts if k[2] != "."})
            order = sorted(counts, key=lambda k: (-bool(short[k]), -bool(near[k]), -counts[k], k))
            for k in order:
                chrom, strand, gene, a, b = k
                print(panel, gene, chrom, strand, f"{a}-{b}", counts[k], len(support[k]), boundary[k],
                      ",".join(sorted(near[k])) or ".", "|".join(sorted(short[k])) or ".",
                      int(bool(near[k] or short[k])), sep="\t", file=w)
    tmp.replace(dest)


def local_paths(genome, chrom, gap, alt):
    """Compare the spliced sequences over their common outer genomic window."""
    a, b = map(int, gap.split("-"))
    sites = [tuple(map(int, v.split("-"))) for v in alt.split(",")]
    x, y = sites[0][0], sites[-1][1]
    f, e = min(a, x), max(b, y)

    def bases(l, r):
        require(0 <= l <= r, "invalid interval")
        if l == r:
            return ""
        lines = sp.check_output(["samtools", "faidx", str(genome),
                                 f"{chrom}:{l+1}-{r}"], text=True).splitlines()
        seq = "".join(lines[1:]).upper()
        require(len(seq) == r - l, "cannot read local FASTA interval " + chrom)
        return seq

    direct = bases(f, a) + bases(b, e)
    other = bases(f, x)
    if len(sites) == 2:
        other += bases(sites[0][1], sites[1][0])
    other += bases(y, e)
    return a, b, a - f, e - b, direct, other


def junction_window(fields, sig):
    """SEQ and QUAL in a SAM record already follow increasing genomic position."""
    a, b, left, right, _, _ = sig
    ops = [(int(n), op) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", fields[5])]
    q, g = 0, int(fields[3]) - 1
    for idx, (size, op) in enumerate(ops):
        if op == "N" and g == a and g + size == b:
            def flank(step):
                total, j = 0, idx + step
                while 0 <= j < len(ops) and ops[j][1] in "M=X":
                    total += ops[j][0]
                    j += step
                return total
            if (fields[9] == "*" or flank(-1) < max(1, left) or
                    flank(1) < max(1, right)):
                return "", ""
            qual = fields[10][q-left:q+right] if fields[10] != "*" else ""
            return fields[9][q-left:q+right].upper(), qual
        if op in "MIS=X":
            q += size
        if op in "MDN=X":
            g += size
    raise ValueError("new junction absent from corrected alignment")


def path_vote(sig, window):
    """Descriptive local support only. Never use votes to alter any assignment."""
    ref, alt = sig[-2:]
    seq, qual = window
    if set(ref + alt) - set("ACGT"):
        return "unclear_reference", False
    if ref == alt:
        return "identical", False
    if len(ref) != len(alt):
        return "different_length", False
    diff = [i for i, nt in enumerate(ref) if nt != alt[i]]
    if len(seq) != len(ref) or any(seq[i] not in "ACGT" for i in diff):
        return "not_callable", False
    high = len(qual) == len(seq) and all(ord(qual[i]) >= 53 for i in diff)
    if all(seq[i] == ref[i] for i in diff):
        return "direct", high
    if all(seq[i] == alt[i] for i in diff):
        return "alternative", high
    return "neither", False


def path_review(out, sheet, observer=None):
    """Read only small indexed slices. Count each read once per competing path."""
    cols = ("direct", "alternative", "neither", "not_callable", "identical",
            "different_length", "unclear_reference")
    by_panel, signatures, expected = defaultdict(lambda: defaultdict(list)), {}, {}
    genome = {r["panel"]: r["genome"] for r in sheet}
    for x in tab(out / "edge_review.tsv"):
        if x["review"] != "1":
            continue
        panel, chrom = x["panel"], x["chrom"]
        base = chrom, x["strand"], x["gene"], x["gap"]
        for kind, sep in (("alternative_short_exon", "|"), ("other_nearby", ",")):
            if x[kind] == ".":
                continue
            for alt in x[kind].split(sep):
                k = (panel,) + base + (kind, alt)
                by_panel[panel][base].append(k)
                expected[k] = int(x["reads"])
                signatures[k] = local_paths(genome[panel], chrom, x["gap"], alt)
    counts, samples = defaultdict(Counter), defaultdict(set)
    for row in sheet:
        panel, sample = row["panel"], row["sample"]
        if not by_panel[panel]:
            continue
        src = out / "rescued" / sample
        wanted = defaultdict(list)
        for rec in tab(src / "decisions.tsv.gz"):
            if rec["verdict"] != "replace":
                continue
            for gap in rec["added"].split(","):
                base = rec["chrom"], rec["strand"], rec["gene"], gap
                if base in by_panel[panel]:
                    wanted[rec["read"]].extend(by_panel[panel][base])
        if not wanted:
            continue
        regions = {(k[1], signatures[k][0]) for kk in wanted.values() for k in kk}
        with tempfile.TemporaryDirectory(dir=out, prefix=".path_") as tmp:
            names, bed, selected = [Path(tmp) / n for n in ("ids", "sites.bed", "selected.sam")]
            names.write_text("".join(n + "\n" for n in wanted))
            bed.write_text("".join(f"{c}\t{a-1}\t{a}\n" for c, a in sorted(regions)))
            with selected.open("w") as f:
                sp.run(["samtools", "view", "-M", "-L", bed, "-N", names, src / "merged.bam"],
                       stdout=f, check=True)
            with selected.open() as f:
                for line in f:
                    v = line.rstrip("\n").split("\t", 11)
                    rid = v[0]
                    require(rid in wanted, "unexpected or duplicate record in path review")
                    for k in wanted.pop(rid):
                        require(v[2] == k[1] and ("-" if int(v[1]) & 16 else "+") == k[2],
                                "chromosome or strand changed in path review")
                        sig = signatures[k]
                        vote, high = path_vote(sig, junction_window(v, sig))
                        counts[k][vote] += 1
                        if high:
                            counts[k][vote + "_q20"] += 1
                        samples[k].add(sample)
                        if observer:
                            observer(sample, rid, k, vote, high)
            require(not wanted, "missing repaired read in path review " + sample)
    tmp = out / ".path_review.tsv.tmp"
    with tmp.open("w") as w:
        print("panel", "chrom", "strand", "gene", "gap", "kind", "competitor",
              "direct_nt", "alternative_nt", "differences", "reads", "samples",
              *cols, "direct_q20", "alternative_q20", sep="\t", file=w)
        for k in sorted(expected):
            x, y = signatures[k][-2:]
            diff = sum(a != b for a, b in zip(x, y)) if len(x) == len(y) and not (
                set(x + y) - set("ACGT")) else "."
            c = counts[k]
            require(sum(c[n] for n in cols) == expected[k], "support count mismatch")
            print(*k, len(x), len(y), diff, expected[k], len(samples[k]),
                  *(c[n] for n in cols), c["direct_q20"], c["alternative_q20"],
                  sep="\t", file=w)
    tmp.replace(out / "path_review.tsv")



def long_key(k, low, high):
    """Only positive multi-exon chains are passed to this function."""
    return any(low < b - a <= high for a, b in
               (map(int, j.split("-")) for j in k.rsplit(":", 1)[1].split(",")))


def nested_calls(called, visible, annotated, low, high):
    """For each novel long-intron chain find a strictly longer expressed
    reference chain containing every junction in the same order without gaps.
    No abundance thresholds or target labels are used. The parent gene ID
    must be confirmed by the visible reference, not only by coordinates.
    """
    parents = defaultdict(list)
    novel = []
    for (gene, k), count in called.items():
        if not count or not long_key(k, low, high):
            continue
        cs, body = k.rsplit(":", 1)
        js = body.split(",")
        if k not in visible:
            novel.append((gene, k, cs, js, count))
        elif (gene, k) in annotated:
            parents[gene, cs].append((k, js, count))
    for gene, k, cs, js, count in sorted(novel):
        hits = []
        for parent, big, n in parents[gene, cs]:
            if len(big) <= len(js) or js[0] not in big:
                continue
            i = big.index(js[0])
            if big[i:i + len(js)] != js:
                continue
            left, right = i, len(big) - len(js) - i
            five, three = (left, right) if cs.endswith(":+") else (right, left)
            hits.append((-n, len(big), parent, five, three))
        if hits:
            neg_count, _, parent, five, three = min(hits)
            yield gene, k, count, len(hits), parent, -neg_count, five, three


def subchain_review(out, paired, runs):
    """Flag shorter models without discarding evidence or reassigning reads."""
    from long_intron_compare import keys, observed
    root = out / "clustered"
    groups = defaultdict(list)
    for row in runs:
        groups[row["panel"]].append(row["sample"])
    arms = ["before", "after"] if paired else ["after"]
    by_panel = defaultdict(Counter)
    parts = defaultdict(set)
    for part in tab(out / "parts.tsv"):
        if part["arm"] == "after":
            parts[part["panel"]].add(part["part"])
    if paired:
        for item in tab(out / "shared_support.tsv.gz"):
            for arm in arms:
                if int(item[arm]):
                    by_panel[item["panel"], arm][item["gene"], item["chain"]] += int(item[arm])
    matched = 0
    with (out / "subchain_review.tsv").open("w") as f, (out / "subchain_counts.tsv").open("w") as stats:
        print("panel", "arm", "gene", "chain", "assigned", "parent_count", "example_parent",
              "parent_assigned", "additional_5p_junctions", "additional_3p_junctions", sep="\t", file=f)
        print("panel", "arm", "positive_long", "novel_long", "flagged", "novel_long_unflagged",
              "flagged_assignments", sep="\t", file=stats)
        for panel, samples in groups.items():
            bounds = set()
            for n in samples:
                v = load(out / "rescued" / n / "run.json")["request"]
                bounds.add((v["old_max_intron"], v["max_intron"]))
            require(len(bounds) == 1 and parts[panel], "missing parts or inconsistent intron bounds")
            low, high = bounds.pop()
            annotated, visible = set(), set()
            for tag in sorted(parts[panel]):
                d = root / panel / "after" / tag
                for gene, _, k in keys(d / "reference.bed.gz"):
                    if ":single:" not in k and long_key(k, low, high):
                        annotated.add((gene, k))
                        visible.add(k)
                if not paired:
                    for n in samples:
                        calls, _, _, _ = observed(d / n)
                        by_panel[panel, "after"].update(calls)
            for arm in arms:
                calls = by_panel[panel, arm]
                active = {a: count for a, count in calls.items() if long_key(a[1], low, high)}
                n_novel = sum(k not in visible for _, k in active)
                flags = list(nested_calls(active, visible, annotated, low, high))
                for row in flags:
                    print(panel, arm, *row, sep="\t", file=f)
                if arm == "after":
                    matched += len(flags)
                print(panel, arm, len(active), n_novel, len(flags), n_novel - len(flags),
                      sum(row[2] for row in flags), sep="\t", file=stats)
    return matched



def reference_scope(gene, chain, index):
    """Separate a new gene-to-chain pairing from a new genomic splice structure."""
    names = index.get(chain, set())
    if gene in names:
        return "same_gene"
    return "other_gene_only" if names else "absent"


def annotation_scope(out):
    """Compare two definitions on the same positive gene-chain pairs."""
    from long_intron_compare import keys
    from long_intron_cohort import write_tsv
    groups = {r["panel"]: r for r in tab(out / "chain_union.tsv")}
    parts = defaultdict(set)
    for row in tab(out / "parts.tsv"):
        if row["arm"] == "after":
            parts[row["panel"]].add(row["part"])
    require(set(parts) == set(groups), "panel mismatch in annotation scope")
    output = []
    fields = ("before", "after", "shared", "gained", "lost", "replicated_before", "replicated_after")
    with (out / "other_gene_matches.tsv").open("w") as f:
        print("panel", "gene", "annotated_genes", "chain", "before", "after",
              "before_samples", "after_samples", sep="\t", file=f)
        for panel, stats in groups.items():
            index = defaultdict(set)
            for part in sorted(parts[panel]):
                ref = out / "clustered" / panel / "after" / part / "reference.bed.gz"
                for gene, _, k in keys(ref):
                    if ":single:" not in k:
                        index[k].add(gene)
            hist = defaultdict(Counter)
            for x in tab(out / "shared_support.tsv.gz"):
                if x["panel"] != panel:
                    continue
                g, k = x["gene"], x["chain"]
                mode = reference_scope(g, k, index)
                require((x["type"] == "novel") == (mode == "absent"), "inconsistent annotation lookup")
                a, b, na, nb = [int(x[t]) for t in ("before", "after", "before_samples", "after_samples")]
                require((a or b) and bool(a) == bool(na) and bool(b) == bool(nb), "invalid chain support")
                if mode == "other_gene_only":
                    print(panel, g, ",".join(sorted(index[k])), k, a, b, na, nb, sep="\t", file=f)
                for scope, known in (("coordinate", mode != "absent"), ("same_gene", mode == "same_gene")):
                    h = hist[scope, "known" if known else "novel"]
                    h["before"] += int(a > 0)
                    h["after"] += int(b > 0)
                    h["shared"] += int(a > 0 and b > 0)
                    h["gained"] += int(not a)
                    h["lost"] += int(not b)
                    h["replicated_before"] += int(na >= 2)
                    h["replicated_after"] += int(nb >= 2)
            for scope in ("coordinate", "same_gene"):
                for kind in ("known", "novel"):
                    values = {key: hist[scope, kind][key] for key in fields}
                    if scope == "coordinate":
                        require(all(v == int(stats[kind + "_" + key]) for key, v in values.items()),
                                "chain summary does not match visible annotation")
                    output.append(dict(panel=panel, scope=scope, type=kind, **values))
    write_tsv(out / "annotation_scope.tsv", output)
    return output



def report(out, paired=False, clustered=None):
    runs = list(tab(out / "rescue.tsv"))
    panels = list(dict.fromkeys(r["panel"] for r in runs))
    rows = defaultdict(Counter)
    samples = defaultdict(set)
    if paired:
        structure = {r["panel"]: r for r in tab(out / "chain_union.tsv")}
        assigned = list(tab(out / "chain_comparison.tsv"))
    for run in runs:
        panel, n = run["panel"], run["sample"]
        d = out / "rescued" / n
        s = load(d / "summary.json")
        found = 0
        for rec in tab(d / "decisions.tsv.gz"):
            if rec["verdict"] != "replace":
                continue
            found += 1
            if rec["gene"] == ".":
                continue
            k = panel, rec["gene"]
            c = rows[k]
            c["edited_reads"] += 1
            samples[k].add(n)
            c["added_long_junctions"] += len(rec["added"].split(","))
            c["replaced_preexisting_gaps"] += int(rec["removed"] not in ("", ".", "-"))
            for reason in rec["edge"].split(","):
                c[reason] += 1
        require(found == int(run["replaced"]) == s["replaced"], "edit count " + n)
    if paired:
        for rec in tab(out / "shared_support.tsv.gz"):
            k = rec["panel"], rec["gene"]
            a, b = int(rec["before"]), int(rec["after"])
            if a == b:
                continue
            c = rows[k]
            c["delta_assigned_spliced"] += b - a
            suffix = "gain" if not a else "loss" if not b else "count_only"
            c[rec["type"] + "_" + suffix] += 1
        for rec in tab(out / "review.tsv"):
            rows[rec["panel"], rec["gene"]]["review_chains"] += 1
    cols = ["edited_reads", "added_long_junctions", "five", "three", "internal", "replaced_preexisting_gaps"]
    if paired:
        cols += [k + "_" + z for k in ("known", "novel") for z in ("gain", "loss", "count_only")]
        cols += ["delta_assigned_spliced", "review_chains"]
    with (out / "genes.tsv").open("w") as f:
        print("panel", "gene", "edited_samples", *cols, sep="\t", file=f)
        for k, r in sorted(rows.items(), key=lambda z: (z[0][0], -z[1]["review_chains"],
                                                         -z[1]["edited_reads"], z[0][1])):
            print(*k, len(samples[k]), *(r[col] for col in cols), sep="\t", file=f)
    lines = ["# TC-RS 长内含子复核", "",
             "每个样本只计通过输入质量条件、可转换为外显子结构的主比对。候选经重新比对和结构检查后才会替换。原 BAM 保持不变。",
             "", "| 样本 | 有效 reads | 候选 | 替换 | 替换占比 | 核对的 MM 记录 | 格式异常 |",
             "|---|---:|---:|---:|---:|---:|---:|"]
    for x in runs:
        n, k = int(x["eligible"]), int(x["replaced"])
        lines.append("| {} | {:,} | {:,} | {:,} | {:.4%} | {:,} | {:,} |".format(
            x["sample"], n, int(x["candidates"]), k, k / n, int(x["mod_records_verified"]), int(x["invalid_cigar"])))
    clips = [run for run in runs if (out / "rescued" / run["sample"] / "clip_summary.json").is_file()]
    if clips:
        lines += ["", "## 无注释提示的剪切复查", "",
                  "候选按 read ID 去重。剪切复查可包含注释路径未通过的 reads。未指定基因的接头单列在 edge_review.tsv，"
                  "gene 记为 .，不纳入按基因汇总和注释路径比较。它们尚不能证明新异构体。",
                  "", "| 样本 | 重比对 | 通过单条检查 | 通过重复支持 | 发现 H | 利用 H 修正 |",
                  "|---|---:|---:|---:|---:|---:|"]
        for x in clips:
            n = x["sample"]
            q = load(out / "rescued" / n / "clip_summary.json")
            lines.append("| {} | {:,} | {:,} | {:,} | {:,} | {:,} |".format(
                n, q["remapped"], q["proposed"], q["accepted"], q["hard_seen"], q["hard_edited"]))
    if paired:
        lines += ["", "## 最终有 reads 分配的多外显子剪接链", "",
                  "每组按基因、染色体、方向和有序内含子坐标去重。同一条链仅起止位置变化不另计。单外显子模型的分配量见 chain_comparison.tsv。",
                  "", "| 同组样本 | 类别 | 修正前 | 修正后 | 共有 | 新增 | 消失 |",
                  "|---|---|---:|---:|---:|---:|---:|"]
        for p in panels:
            for kind, label in (("known", "已有注释"), ("novel", "注释外")):
                s = structure[p]
                a, b, both, plus, minus = [int(s[kind + "_" + key]) for key in
                                           ("before", "after", "shared", "gained", "lost")]
                require(a == both + minus and b == both + plus, "chain balance")
                lines.append(f"| {p} | {label} | {a:,} | {b:,} | {both:,} | {plus:,} | {minus:,} |")
        scope_rows = annotation_scope(out)
        lines += ["", "上表按参考中的染色体、方向和整条剪接链判定注释状态。若同一坐标只在另一个基因有注释，上表仍计作已有注释。"
                  "下表进一步要求参考基因相同。两种口径共用相同的分配结果。",
                  "", "| 同组样本 | 同基因注释外 · 修正前 | 修正后 | 共有 | 新增 | 消失 |",
                  "|---|---:|---:|---:|---:|---:|"]
        for item in scope_rows:
            if item["scope"] == "same_gene" and item["type"] == "novel":
                lines.append("| {panel} | {before:,} | {after:,} | {shared:,} | {gained:,} | {lost:,} |".format(**item))
        lines += ["", "[两种统计口径](annotation_scope.tsv) · [仅在其他基因匹配的链](other_gene_matches.tsv)"]
        nflags = sum(1 for _ in tab(out / "review.tsv"))
        n0, n1 = [sum(int(v["assigned_" + arm]) for v in assigned) for arm in ("before", "after")]
        lines += ["", f"计入单外显子模型后，最终分配 reads 从 {n0:,} 变为 {n1:,}，净变化 {n1-n0:+,}。",
                  "", f"有 {nflags:,} 条消失的链在修正后仍有至少 5 条精确整链 reads 支持，见 [review.tsv](review.tsv)。"
                  "多样本组还要求至少两份样本有支持。该清单仅用于复核，不恢复或删除模型。",
                  "", "真实样本的新增和消失数不能单独解释为准确率。"]
    if clustered is None:
        clustered = (out / "parts.tsv").is_file()
    if clustered:
        nested = subchain_review(out, paired, runs)
        lines += ["", f"[长内含子短链复核](subchain_review.tsv) 中有 {nested:,} 条修正后的注释外链，"
                  "其全部接头连续包含在同基因、同组有分配的更长注释链中。"
                  "这些链可能来自读段截断，也可能来自真实的短转录本。保留原模型和所有分配，只做标记。"
                  "[按组统计](subchain_counts.tsv)"]
    if paired and (out / "assignment_review.tsv").is_file():
        totals = Counter()
        for x in tab(out / "assignment_review.tsv"):
            if x["arm"] == "after":
                for label in ("assigned", "no_junction", "unedited_same_gene_switch", "shared", "unique"):
                    totals[label] += int(x[label])
        lines += ["", "[逐样本归属证据](assignment_review.tsv) 仅覆盖至少一个样本的剪接链计数发生变化的基因。"
                  f"修正后在这些基因的多外显子模型上分配了 {totals['assigned']:,} 条 reads，"
                  f"其中 {totals['no_junction']:,} 条没有跨过任何剪接接头，"
                  f"{totals['shared']:,} 条的剪接模式可同时匹配多条链，"
                  f"{totals['unique']:,} 条的剪接模式只匹配所分配的这一条链。"
                  "其他读段的接头与所分配的链未能逐个精确吻合。"
                  f"另按新旧归属比较，{totals['unedited_same_gene_switch']:,} 条比对未变的 reads 在同一基因内换了剪接链。"
                  "此数与前面的分类重叠。"]
    if (out / "edge_review.tsv").is_file():
        flagged = sum(int(x["review"]) for x in tab(out / "edge_review.tsv"))
        lines += ["", f"[长接头复核表](edge_review.tsv) 中有 {flagged:,} 个分组内接头存在相近的注释路径。"
                  "同一基因可能使用邻近剪接位点，或在中间保留一个短外显子。标记仅用于复核，所有计数保持不变。"]
    if (out / "path_review.tsv").is_file():
        paths = list(tab(out / "path_review.tsv"))
        identical = sum(int(x["identical"]) > 0 for x in paths)
        lines += ["", f"[局部序列复核表](path_review.tsv) 比较了 {len(paths):,} 对候选路径，"
                  f"其中 {identical:,} 对局部剪接序列完全相同。每对路径独立统计。"
                  "等长路径只在有区别的碱基上计票，序列相同、长度不同或覆盖不足时不作取舍。"
                  "票数只描述局部序列，不改变比对或模型。"]
    lines += ["", "[基因明细](genes.tsv) · [每库汇总](rescue.tsv)", "",
              "每条 read 在替换数中只计一次。一个分子可以同时补回多个接头。发生在 5′、3′ 或内部的标记可能重叠。"
              "未检测到修饰标签时，核对的 MM 记录为 0。对带标签样本所做的检查仅保证记录保留。"]
    (out / "REPORT.zh.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--paired", action="store_true")
    p.add_argument("--sheet", type=Path, help="also regenerate edge and path reviews using the original sheet")
    args = p.parse_args()
    if args.sheet:
        rows = read_sheet(args.sheet, reference_optional=True)
        edge_review(args.out, rows)
        path_review(args.out, rows)
    report(args.out, args.paired)

#!/usr/bin/env python3
"""End-to-end clip-only and mixed-mode fixtures. Uses real minimap2 and samtools."""
import argparse
import csv
import gzip
import json
import os
from pathlib import Path
import random
import shutil
import subprocess as sp
import sys
import tempfile


def rows(path):
    with (gzip.open(path, "rt") if path.suffix == ".gz" else path.open()) as rd:
        return list(csv.DictReader(rd, delimiter="\t"))


def inverse(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tc", required=True)
    ap.add_argument("--rescuer", default="trackcluster-long-introns")
    ap.add_argument("--cohort", action="store_true")
    cfg = ap.parse_args()
    rescuer = Path(shutil.which(cfg.rescuer) or cfg.rescuer).resolve(strict=True)
    tc = Path(shutil.which(cfg.tc) or cfg.tc).resolve(strict=True)
    os.umask(0o077)
    rng = random.Random(529173)
    scripts = Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory(prefix="tc_clip_") as tmp:
        p = Path(tmp)

        def run(*args, ok=True):
            proc = sp.run([str(a) for a in args], cwd=p, capture_output=True, text=True)
            if (proc.returncode == 0) != ok:
                raise RuntimeError(str(args) + "\n" + proc.stdout[-1200:] + "\n" + proc.stderr[-1800:])
            return proc.stdout

        size = 4360000
        genome = bytearray(rng.choices(b"ACGT", k=size))
        records, source, expect, full, bad, known = {}, [], {}, {}, {}, set()
        bed = []
        # Each locus has a 250 kb gap next to a 175 bp gap. The last one spans
        # the genome prescreen's 4 Mb tile boundary.
        for j, (left_soft, neg, kind, n) in enumerate([
            (True, False, "guided", 5), (False, True, "hidden", 4),
            (True, True, "hidden", 4), (False, False, "hidden", 4),
            (True, False, "singleton", 1), (True, False, "identical", 5),
            (False, True, "noncanonical", 5), (True, True, "hard", 5),
            (False, False, "hard", 5), (True, False, "poly", 4),
            (True, False, "short", 4), (False, True, "hard_decoy", 2),
            (True, False, "tile", 4)]):
            left = 4000060 if kind == "tile" else 10050 + j * 320000
            right = left + 250000
            a, b = (b"CT", b"AC") if neg else (b"GT", b"AG")
            if kind == "noncanonical":
                genome[left-5:left+12] = b"A" * 17
                genome[right-12:right+6] = b"A" * 18
            else:
                genome[left:left+2], genome[right-2:right] = a, b
            mid = right + 220 if left_soft else left - 425
            genome[mid:mid+2], genome[mid+173:mid+175] = a, b
            # Make the retained exon ends unambiguous. A 4-bp repeat here
            # can induce an alternative, equally scoring old junction.
            genome[mid-1], genome[mid+175] = (71, 65) if neg else (67, 65)
            if kind == "guided":
                bed.append("\t".join(map(str, ["X", left-250, right+605, "tx1", 100, "+", 0, 0, 0,
                    3, "250,220,210,", "0,250250,250645,", "none", "none", "none", "-1,-1,-1,",
                    "isoform_anno", "Gene1", "none", "none"])))
            hard = kind.startswith("hard")
            cases = ["ok"] * n
            if kind == "hard" and neg:
                cases += ["missing", "duplicate", "sequence_mismatch", "quality_mismatch",
                          "length_or_sequence", "protected_tags", "unknown_tag"]
            for i, condition in enumerate(cases):
                name = f"{kind}_{j}_{i}"
                clip = 64 if kind == "short" else 250 - (0 if kind == "identical" else i)
                if left_soft:
                    core = genome[right:right+220] + genome[right+395:right+605]
                    tip = genome[left-clip:left]
                    pos, block = right, "220M175N210M"
                    newpos, new = left-clip, f"{clip}M250000N220M175N210M"
                else:
                    core = genome[left-645:left-425] + genome[left-250:left]
                    tip = genome[right:right+clip]
                    pos, block = left-645, "220M175N250M"
                    newpos, new = pos, f"220M175N250M250000N{clip}M"
                if kind in ("poly", "hard_decoy"):
                    tip = b"A" * clip
                true = (tip + core if left_soft else core + tip).decode()
                quality = "".join(chr(43 + (u % 25)) for u in range(len(true)))
                hard_n = clip - 40 if hard and i % 2 else clip if hard else 0
                soft_n = clip - hard_n
                h = str(hard_n) + "H" if hard_n else ""
                z = str(soft_n) + "S" if soft_n else ""
                cigar = h + z + block if left_soft else block + z + h
                sl = slice(hard_n, None) if left_soft else slice(0, len(true) - hard_n)
                seq, qual = true[sl], quality[sl]
                tags = ["NM:i:0", "AS:i:4", "SA:Z:X,40000,+,10M,60,0;"]
                if not hard or condition == "protected_tags":
                    tags += ["MM:Z:A+a,0;", "ML:B:C,137", f"MN:i:{len(seq)}"]
                if condition == "unknown_tag":
                    tags.append("ZZ:Z:opaque")
                rec = [name, 16 if neg else 0, "X", pos+1, 60, cigar, "*", 0, 0, seq, qual] + tags
                records[name] = list(map(str, rec))
                if hard:
                    qs, qq = (inverse(true), quality[::-1]) if neg else (true, quality)
                    if condition == "sequence_mismatch":
                        qs = ("T" if qs[0] != "T" else "A") + qs[1:]
                    elif condition == "quality_mismatch":
                        qq = "!" + qq[1:]
                    elif condition == "length_or_sequence":
                        qs, qq = qs[1:], qq[1:]
                    if condition != "missing":
                        source += [f"@{name} instrument\n{qs}\n+\n{qq}\n"] * (2 if condition == "duplicate" else 1)
                    if condition != "ok":
                        bad[name] = {"missing": "fastq_missing", "duplicate": "fastq_duplicate",
                                     "unknown_tag": "protected_tags"}.get(condition, condition)
                if condition == "ok" and kind in ("guided", "hidden", "hard", "tile"):
                    full[name] = (str(newpos+1), new, true, quality)
                    if not hard:
                        expect[name] = full[name]
                    if kind == "guided":
                        known.add(name)
        (p/"reads.sam").write_text(f"@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:X\tLN:{size}\n@SQ\tSN:Unused\tLN:2000\n" +
                                   "".join("\t".join(r) + "\n" for r in records.values()))
        (p/"ref.bed").write_text("\n".join(bed) + "\n")
        (p/"gen.fa").write_bytes(b">X\n" + b"\n".join(genome[i:i+79] for i in range(0, size, 79)) + b"\n")
        (p/"full.fastq").write_text("".join(source))
        (p/"full.fastq.gz").write_bytes(gzip.compress("".join(source).encode()))
        run("samtools", "faidx", "gen.fa")
        run("samtools", "sort", "-o", "orig.bam", "reads.sam")
        run("samtools", "index", "orig.bam")
        run("minimap2", "-k14", "-x", "splice", "-d", "ref.mmi", "gen.fa")
        base = [rescuer, "-b", "orig.bam", "--sample", "S", "-t", 2]
        mixed = ["--clip-mode", "augment", "-r", "ref.bed"]
        blind = ["--clip-mode", "only"]
        from_idx = ["-g", "ref.mmi", "--clip-fasta", "gen.fa"]
        from_fa = ["-g", "gen.fa"]

        def check(label, targets, args):
            folder = p/label
            run(*base, "-o", label, *args)
            stats = json.loads((folder/"summary.json").read_text())
            assert stats["eligible"] == len(records) == stats["read_ids_checked"]
            assert stats["original_mm"] == stats["mod_records_verified"] > 0
            report = rows(folder/"decisions.tsv.gz")
            hits = {r["read"] for r in report if r["verdict"] == "replace"}
            assert hits == set(targets), (label, sorted(hits ^ set(targets)),
                {r["read"]:(r["verdict"],r["original"],r["new_chain"]) for r in report if r["read"] in hits ^ set(targets)})
            assert len(report) == len({x["read"] for x in report}) == stats["candidates"]
            assert stats["replaced"] == len(targets)
            for x in report:
                if x["read"] in targets:
                    assert x["removed"] == "." and x["original"] in x["new_chain"]
                if x["read"].startswith(("identical_", "singleton_")):
                    assert x["verdict"] == "clip_low_consensus"
            for line in run("samtools", "view", folder/"merged.bam").splitlines():
                a = line.split("\t")
                name = a[0]
                if name not in targets:
                    assert a == records[name], (name, a[:6])
                    continue
                assert (a[3], a[5], a[9], a[10]) == full[name], (name, a[:6])
                assert a[1] == records[name][1] and "AS:i:4" not in a
                assert all(not t.startswith("SA:") for t in a[11:])
                assert all(t in a for t in records[name] if t.startswith(("MM:", "ML:", "MN:")))
            if "--clip-mode" in args:
                summary = json.loads((folder/"clip_summary.json").read_text())
                assert "--junc-bed" not in (folder/"clip_minimap2.log").read_text()
                if "only" in args:
                    assert stats["annotated_long_sites"] == 0
                    assert (folder/"minimap2.log").stat().st_size == 0
                if "augment" in args:
                    assert summary["accepted"] + len(known) == len(targets)
                state = {r["read"]:r["status"] for r in rows(folder/"hard_clips.tsv.gz")}
                assert len(state) == summary["hard_seen"] == 19
                if "--clip-fastq" in args:
                    assert summary["hard_edited"] == 10
                    assert all(state[n] == why for n, why in bad.items()), state
                else:
                    assert set(state.values()) == {"needs_full_sequence"}
        check("legacy", known, ["-r", "ref.bed"] + from_fa)
        check("soft", expect, blind + from_fa)
        # Header-only extras are allowed, but using one must abort the run.
        missing = (p/"reads.sam").read_text() + "missing_contig\t0\tUnused\t2\t60\t4M\t*\t0\t0\tTGCA\tIIII\n"
        (p/"missing.sam").write_text(missing)
        run("samtools", "view", "-bo", "missing.bam", "missing.sam")
        run(rescuer, "-b", "missing.bam", "--sample", "S",
            "-o", "bad_contig", *blind, *from_fa, ok=False)
        assert not (p/"bad_contig").exists()
        check("seed", expect, blind + from_idx + ["--clip-seed"])
        check("hard", full, blind + from_fa + ["--clip-fastq", "full.fastq"])
        check("mixed", full, mixed + from_idx + ["--clip-seed", "--clip-fastq", "full.fastq.gz"])
        run(*base, "-o", "reject", *from_fa, *blind, "-r", "ref.bed", ok=False)
        run(*base, "-o", "reject", *from_fa, *blind, "--clip-support", 1, ok=False)
        run(*base, "-o", "reject", *from_idx, "-r", "ref.bed", ok=False)
        run(*base, "-o", "seed", *from_idx, *blind, "--clip-seed", "--clip-min", 130, ok=False)
        run(*base, "-o", "seed", *from_idx, *blind, "--clip-seed")
        (p/"seed/clip_reads.tsv.gz").write_text("tampered")
        run(*base, "-o", "seed", *from_idx, *blind, "--clip-seed", ok=False)
        if cfg.cohort:
            header = "sample\tpanel\tlibrary_type\tbam\tgenome\tindex\tpreset\tclip_fastq"
            sample = "S\tP\tdrna\torig.bam\tgen.fa\tref.mmi\trna004\tfull.fastq.gz"
            (p/"no_ref.tsv").write_text(header + "\n" + sample + "\n")
            (p/"with_ref.tsv").write_text(header + "\treference\n" + sample + "\tref.bed\n")
            call = [sys.executable, scripts/"long_intron_cohort.py", "--tc", tc, "--rescuer", rescuer, "--clip-seed"]
            run(*call, "no_ref.tsv", "--out", "c1", *blind, "--stage", "rescue")
            run(sys.executable, scripts/"long_intron_report.py", "c1", "--sheet", "no_ref.tsv")
            assert len(rows(p/"c1/edge_review.tsv")) == 7 and not rows(p/"c1/genes.tsv")
            run(*call, "no_ref.tsv", "--out", "c1", *blind, "--stage", "cluster", ok=False)
            run(*call, "with_ref.tsv", "--out", "c2", "--clip-mode", "augment", "--stage", "rescue")
            assert len(rows(p/"c2/edge_review.tsv")) == 7 and len(rows(p/"c2/genes.tsv")) == 1
            run(*call, "with_ref.tsv", "--out", "c2", "--clip-mode", "augment", "--stage", "cluster",
                "--paired")
            assert (p/"c2/changes.tsv.gz").is_file()
            run(*call, "with_ref.tsv", "--out", "c2", "--clip-mode", "augment", "--stage", "cluster",
                "--clip-min", "101", ok=False)
        print(f"PASS {len(records)} eligible, {len(known)} visible, {len(expect)} soft and "
              f"{len(full)-len(expect)} hard repairs. Includes minus strand, 5/3 ends, controls, MM/ML and cache.")


if __name__ == "__main__":
    main()

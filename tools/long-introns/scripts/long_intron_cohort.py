#!/usr/bin/env python3
"""One-command TC-RS long-intron rescue, native clustering and 08 local filtering.
Python 3.8+, POSIX, samtools and minimap2 on PATH. The only optional covariate
used for filtering is panel membership. See the companion README.md.
"""
import argparse
import collections
import csv
import fcntl
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess as sp
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor


def require(condition, message):
    if not condition:
        raise ValueError(str(message))


def load(path):
    return json.loads(path.read_text())


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for x in iter(lambda: f.read(2 ** 20), b""):
            h.update(x)
    return "sha256:" + h.hexdigest()


def manifest_hash(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True).encode()).hexdigest()


def write_tsv(path, rows):
    rows = list(rows)
    require(rows, "no records for " + str(path))
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def command(log, *args, stdout=None):
    line = list(map(str, args))
    print(time.strftime("%FT%T"), shlex.join(line), file=log, flush=True)
    try:
        sp.run(line, stdout=log if stdout is None else stdout, stderr=log, check=True)
    except sp.CalledProcessError as exc:
        raise RuntimeError("see " + str(log.name)) from exc


def read_sheet(sheet, reference_optional=False):
    with sheet.open(encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    require(rows, "empty input sheet")
    panels, names, bams = {}, set(), set()
    for r in rows:
        n = r["sample"]
        for k in ("sample", "panel"):
            require(re.fullmatch(r"[a-zA-Z0-9_.-]{1,150}", r[k]) and r[k] not in (".", ".."), k)
        require(n not in ("reference.bed.gz", "complete.json"), "reserved sample name " + n)
        require(n not in names, "duplicate sample " + n)
        names.add(n)
        require(r["library_type"] in ("drna", "pacbio", "pcr-cdna"), n)
        require(r["preset"] in ("generic", "rna004", "rna002"), n)
        r["index"] = r.get("index") or r["genome"]
        if not r.get("reference"):
            require(reference_optional, "reference needed for annotated rescue or clustering: " + n)
            r["reference"] = None
        if r.get("clip_fastq"):
            r["clip_fastq"] = (sheet.resolve().parent / r["clip_fastq"]).absolute()
            require(r["clip_fastq"].is_file(), "missing clip_fastq for " + n)
        for k in ("bam", "reference", "genome", "index"):
            if k == "reference" and r[k] is None:
                continue
            # Retain symbolic FASTA paths to support an adjacent index.
            path = (sheet.resolve().parent / r[k]).absolute()
            require(path.is_file(), path)
            r[k] = path
        require(Path(str(r["genome"]) + ".fai").is_file(), "missing .fai for " + n)
        sig = tuple(r[k] for k in ("reference", "genome", "index", "library_type", "preset"))
        require(panels.setdefault(r["panel"], sig) == sig, "mixed reference/protocol in " + r["panel"])
        key = r["bam"].stat()
        key = (key.st_dev, key.st_ino)
        require(key not in bams, "same BAM counted twice")
        bams.add(key)
    return rows


def verified(path, request):
    p = load(path / "complete.json")
    require(p["input"] == request, "parameters or inputs changed, use a fresh output: " + str(path))
    for k, h in p["files"].items():
        require(sha(path / k) == h, "checksum mismatch: " + str(path / k))
    return p["summary"]


def compress(src, dest):
    with src.open("rb") as f, gzip.GzipFile(str(dest), "wb", compresslevel=2, mtime=0) as g:
        shutil.copyfileobj(f, g, 1024 * 1024)


def has_bam_index(bam):
    return any(p.is_file() for p in (bam.with_suffix(".bai"), Path(str(bam) + ".bai"),
                                      bam.with_suffix(".csi"), Path(str(bam) + ".csi")))


def mapping(a, r, logdir):
    n = r["sample"]
    path = a.out / "rescued" / n
    path.parent.mkdir(exist_ok=True)
    if a.stage != "cluster":
        with (logdir / (n + ".rescue.log")).open("a") as log:
            extra = (["--no-guide"] if a.no_guide else []) + (["--fail-on-invalid"] if a.fail_on_invalid else [])
            if a.clip_mode != "only":
                extra += ["-r", r["reference"]]
            if a.clip_mode != "off":
                extra += ["--clip-mode", a.clip_mode, "--clip-min", a.clip_min,
                          "--clip-support", a.clip_support, "--clip-fasta", r["genome"]]
                if a.clip_mode == "augment":
                    extra += ["--clip-near", a.clip_near]
                if a.clip_seed:
                    extra.append("--clip-seed")
                if r.get("clip_fastq"):
                    extra += ["--clip-fastq", r["clip_fastq"]]
            command(log, a.rescuer, "--sample", n, "-b", r["bam"], "-g", r["index"],
                    "--library-type", r["library_type"], "--threads", a.map_threads,
                    "--min-mapq", a.min_mapq, "--old-max-intron", a.old_max_intron, "--max-intron", a.max_intron,
                    "--out-dir", path, *extra)
    s = load(path / "summary.json")
    m = load(path / "run.json")
    q = m["request"]
    require(q["schema"] == "tc_long_intron_v1" and q["tool"]["name"] == "trackcluster-long-introns"
            and re.fullmatch("sha256:[a-f0-9]{64}", q["binary"]), "unexpected rescue tool: " + n)
    if a.stage != "cluster":
        require(q["binary"] == sha(a.rescuer), "rescue executable changed: " + n)
    require(s["sample"] == n == q["sample"] and s["eligible"] == s["read_ids_checked"] and
            s["original_mm"] == s["mod_records_verified"], "read audit failed: " + n)
    require(q["min_mapq"] == a.min_mapq and q["max_intron"] == a.max_intron and
            q["old_max_intron"] == a.old_max_intron and q["guide"] != a.no_guide and
            q.get("fail_on_invalid", False) == a.fail_on_invalid and
            q["library"].lower() == r["library_type"].replace("-", ""), "rescue settings differ: " + n)
    expected = None
    if a.clip_mode != "off":
        expected = dict(mode=a.clip_mode, min=a.clip_min, support=a.clip_support,
                        near=a.clip_near if a.clip_mode == "augment" else 0, seed=a.clip_seed,
                        fasta=a.hashes[r["genome"]], fai=a.hashes[Path(str(r["genome"]) + ".fai")],
                        fastq=a.hashes[r["clip_fastq"]] if r.get("clip_fastq") else None)
        require(all(k in m["files"] for k in ("clip_summary.json", "hard_clips.tsv.gz",
                "clip_minimap2.log", "clip_junctions.tsv", "clip_reads.tsv.gz")), "incomplete clip audit")
    require(q.get("clip") == expected, "clip settings or inputs changed: " + n)
    if a.stage == "cluster":
        # Reusing a separately published run requires all file hashes to match.
        require(q["reference"] == (None if a.clip_mode == "only" else a.hashes[r["reference"]]) and q["genome"] == a.hashes[r["index"]], n)
        require(q["bam"] == sha(r["bam"]), "changed input BAM " + n)
        for k, v in m["files"].items():
            require(sha(path / k) == v, "changed rescue output " + str(path / k))
    if a.paired and a.stage != "rescue":
        require(has_bam_index(r["bam"]), "index original BAM for --paired: " + str(r["bam"]))
    r["dir"] = path
    r["stamp"] = sha(path / "run.json")
    r["audit"] = s
    print(n, "eligible", s["eligible"], "candidates", s["candidates"], "replaced", s["replaced"], flush=True)
    return dict(sample=n, panel=r["panel"], library_type=r["library_type"], condition=r.get("condition", ""),
                **{k: s.get(k, 0) for k in ("eligible", "candidates", "replaced", "replaced_mm", "original_mm",
                                             "mod_records_verified", "read_ids_checked", "invalid_cigar",
                                             "skipped_mapq255", "annotated_long_sites", "edited_junctions")})


def shards(r):
    # Whole chromosomes preserve overlapping-gene competition and gene context.
    ref = collections.defaultdict(list)
    with r["reference"].open("rb") as f:
        for line in f:
            if line.strip() and not line.startswith(b"#"):
                ref[line.split(b"\t", 1)[0].decode()].append(line)
    sizes = {}
    with open(str(r["genome"]) + ".fai") as f:
        for line in f:
            c, size = line.split("\t", 2)[:2]
            sizes[c] = int(size)
    require(set(ref) <= sizes.keys(), "reference contains unknown FASTA contigs")
    grouped, small = [], []
    for c in sizes:
        require(not c.startswith("-"), "unsupported contig " + c)
        if c not in ref:
            continue
        if sizes[c] >= 5000000:
            grouped.append([c])
        else:
            small.append(c)
    if small:
        grouped.append(small)
    require(grouped, "no eligible annotated contigs")
    for i, names in enumerate(grouped, 1):
        tag = "part%03d" % i
        yield tag, names, b"".join(x for c in names for x in ref[c])


def aligned_contigs(bam):
    output = sp.check_output(["samtools", "idxstats", str(bam)], text=True)
    return {x[0]: int(x[2]) for x in (s.split("\t") for s in output.splitlines()) if x[0] != "*"}


def bed_key(fields):
    """Exact ordered reference gaps in BED coordinates. Single-exon identity includes both ends."""
    start = int(fields[1])
    prefix = fields[0] + ":" + fields[5] + ":"
    if fields[9] == "1":
        return prefix + "single:" + fields[1] + "-" + fields[2]
    offsets = [start + int(z) for z in fields[11].rstrip(",").split(",")]
    sizes = list(map(int, fields[10].rstrip(",").split(",")))
    require(len(offsets) == len(sizes) == int(fields[9]), "invalid BED blocks")
    return prefix + ",".join("%d-%d" % (p + w, q) for p, w, q in zip(offsets, sizes, offsets[1:]))


def supports(bed, path):
    # Single-exon endpoints are not diagnostic junctions.
    counts = collections.Counter()
    total = 0
    with bed.open() as f:
        for row in f:
            fields = row.split("\t", 12)
            total += 1
            if fields[9] != "1":
                counts[bed_key(fields)] += 1
    with path.open("w") as f:
        print("chain\texact_raw", file=f)
        for k, v in sorted(counts.items()):
            print(k, v, sep="\t", file=f)
    return total


def prepare_sample(a, row, folder, arm, chroms, ref, log):
    n = row["sample"]
    source = row["dir"] / "merged.bam" if arm == "after" else row["bam"]
    available = [c for c in chroms if row["idx"].get(c)]
    if not available:
        return 0
    bam, bed = folder / "reads.bam", folder / "reads.bed"
    args = ["samtools", "view", "--no-PG", "-O", "bam,level=1", "-F", 2308, "-q", a.min_mapq]
    if a.min_mapq:
        args += ["-e", "mapq < 255"]
    command(log, *args, "-o", bam, source, *available)
    command(log, "samtools", "quickcheck", bam)
    command(log, a.tc, "bam2bigg", "-b", bam, "--min-mapq", a.min_mapq, "--group", n, "-o", bed,
            "--invalid-record-policy", "fail" if arm == "after" else "skip")
    total = supports(bed, folder / "raw.tsv")
    expected = sum(row["idx"].get(k, 0) for k in chroms)
    require(total == expected, "%s %s count mismatch, observed %d expected %d" % (arm, n, total, expected))
    if not total:
        return 0
    command(log, a.tc, "flow", "--reads", bed, "--reference", ref, "--output-root", folder / "native",
            "--prefix", "model", "--threads", a.threads, "--platform-preset", row["preset"],
            "--assignment-mode", "unique", "--max-reads-per-gene", 0, "--strict-gene-errors",
            "--invalid-read-policy", "fail")
    bed.unlink()
    # This sample folder is private temporary scratch. The full pairwise
    # assignment matrix can be tens of GB per sample on deep libraries.
    # Keep native counts and assignment provenance alongside derived outputs.
    native = folder / "native"
    require(native.is_dir() and not native.is_symlink(), "invalid native output")
    with tempfile.TemporaryDirectory(dir=folder, prefix="flow_") as scratch:
        transient = Path(scratch) / "native"
        native.rename(transient)
        native.mkdir()
        for name in ("model_isoform.bed", "model_read_to_isoform.unique.tsv", "model_isoform_count.csv",
                     "model_assignment_evidence.tsv", "model_unique_assignment.provenance.tsv",
                     "model_shared_reads.tsv", "model_gene_id_ties.tsv"):
            result = transient / name
            require(result.is_file() and not result.is_symlink(), "missing TC result " + name)
            result.rename(native / name)
    return total


def filter_one(a, row, folder, arm, ref, genome, log, phase, peers, skip_invalid):
    n = row["sample"]
    # In 08, library-type governs only the discovery/fragment report. Use the
    # full-length cDNA report for PacBio and count all retained models separately.
    library = "pcr-cdna" if row["library_type"] == "pacbio" else row["library_type"]
    cmd = [a.tc, "refine-isoforms", "--bam", folder / "reads.bam", "--genome", genome, "--reference", ref,
           "--models", folder / "native/model_isoform.bed", "--assignments",
           folder / "native/model_read_to_isoform.unique.tsv", "--out-dir", folder / phase,
           "--preset", "balanced", "--rescue", "--reject-deletion", "--min-local-percent", "1", "--terminal",
           "--reassign-dropped", "5", "--library-type", library, "--review-min-reads", "10",
           "--review-min-new-junctions", "3"]
    if skip_invalid:
        cmd += ["--skip-invalid"]
    if phase == "first":
        cmd += ["--recurrence-id", n, "--write-recurrence"]
    elif peers:
        cmd += ["--recurrence-id", n]
        for other in peers:
            cmd += ["--recurrence-peer", folder.parent / other / "first"]
    command(log, *cmd)
    audit = load(folder / phase / "audit.json")
    require(audit["skipped_invalid"] == 0 or arm == "before", n + " unexpected skipped records")
    require(audit["input"] == audit["retained"] + audit["unassigned"], n + " invalid filter totals")
    require(audit["retained"] <= audit["primary"], n + " assignment count too high")
    return audit


def archive_sample(row, w, target, count, d):
    target.mkdir()
    if not count:
        return dict(sample=row["sample"], eligible=0, native=0, assigned=0, skipped_invalid=0)
    audit = load(d / "audit.json")
    with (d / "counts.csv").open() as f:
        require(sum(int(x["count"]) for x in csv.DictReader(f)) == audit["retained"], "count sum")
    shutil.copyfile(d / "run.json", target / "run.json")
    shutil.copyfile(d / "audit.json", target / "audit.json")
    for k in ("counts.csv", "library_chains.tsv", "decisions.tsv", "models.bed", "read_to_isoform.tsv",
              "recurrence.tsv", "recurrence_reads.tsv", "chain_review.tsv", "changes.tsv", "reassignment.tsv"):
        if (d / k).exists():
            compress(d / k, target / (k + ".gz"))
    compress(w / "native/model_isoform.bed", target / "native_models.bed.gz")
    compress(w / "native/model_read_to_isoform.unique.tsv", target / "native_assignments.tsv.gz")
    for file in ("isoform_count.csv", "assignment_evidence.tsv", "unique_assignment.provenance.tsv",
                 "shared_reads.tsv", "gene_id_ties.tsv"):
        compress(w / ("native/model_" + file), target / ("native_" + file + ".gz"))
    compress(w / "raw.tsv", target / "raw.tsv.gz")
    return dict(sample=row["sample"], eligible=count, native=audit["input"], assigned=audit["retained"],
                skipped_invalid=audit["skipped_invalid"])


def shard_run(a, group, arm, job, request):
    tag, chroms, payload = job
    panel = group[0]["panel"]
    dest = a.out / "clustered" / panel / arm / tag
    dest.parent.mkdir(exist_ok=True, parents=True)
    token = manifest_hash([request, arm, chroms])
    if dest.exists():
        return verified(dest, token)
    logpath = a.out / "logs" / (".".join((panel, arm, tag)) + ".log")
    print(time.strftime("%FT%T"), panel, arm, tag, ",".join(chroms[:2]), flush=True)
    with tempfile.TemporaryDirectory(prefix="tc_li_", dir=a.scratch) as temp, \
         tempfile.TemporaryDirectory(prefix=".tc_stage_", dir=dest.parent) as stage, logpath.open("a") as log:
        root, export = Path(temp), Path(stage) / "result"
        export.mkdir()
        ref, genome = root / "ref.bed", root / "ref.fa"
        ref.write_bytes(payload)
        with genome.open("wb") as f:
            command(log, "samtools", "faidx", group[0]["genome"], *chroms, stdout=f)
        command(log, "samtools", "faidx", genome)
        require([ln.split("\t")[0] for ln in Path(str(genome) + ".fai").read_text().splitlines()] == chroms,
                "wrong FASTA shard")
        compress(ref, export / "reference.bed.gz")
        # Recurrence evidence must use identical invalid-record settings for
        # every peer in both passes. The corrected BAM has no invalid blocks.
        skip_invalid = arm == "before" and any(r["audit"].get("invalid_cigar", 0) for r in group)
        counts = {}
        for r in group:
            n = r["sample"]
            w = root / "samples" / n
            w.mkdir(parents=True)
            counts[n] = prepare_sample(a, r, w, arm, chroms, ref, log)
            if counts[n] and a.peer_recurrence and len(group) > 1:
                filter_one(a, r, w, arm, ref, genome, log, "first", [], skip_invalid)
        summary = []
        for r in group:
            n = r["sample"]
            w = root / "samples" / n
            peers = [s for s in counts if s != n and counts[s]] if a.peer_recurrence else []
            phase = "first" if a.peer_recurrence and len(group) > 1 and not peers else "result"
            if counts[n] and phase == "result":
                filter_one(a, r, w, arm, ref, genome, log, phase, peers, skip_invalid)
            item = archive_sample(r, w, export / n, counts[n], w / phase)
            summary.append(dict(panel=panel, arm=arm, part=tag, chroms=",".join(chroms), **item))
        hashes = {str(x.relative_to(export)): sha(x) for x in export.rglob("*") if x.is_file()}
        (export / "complete.json").write_text(json.dumps(dict(input=token, files=hashes, summary=summary),
                                                          indent=2) + "\n")
        export.rename(dest)
        print(time.strftime("%FT%T"), "published", panel, arm, tag, sum(counts.values()), flush=True)
        return summary


def cluster(a, rows):
    by_panel = collections.defaultdict(list)
    for r in rows:
        by_panel[r["panel"]].append(r)
        r["idx"] = aligned_contigs(r["dir"] / "merged.bam")
        require(sum(r["idx"].values()) == r["audit"]["eligible"], "index count " + r["sample"])
    result, totals = [], []
    for panel, group in by_panel.items():
        tasks = list(shards(group[0]))
        spec = dict(workflow=2, tc=sha(a.tc), peer_recurrence=a.peer_recurrence,
                    driver=sha(Path(__file__)), genome=a.hashes[group[0]["genome"]],
                    samtools=sha(Path(shutil.which("samtools"))), reference=a.hashes[group[0]["reference"]],
                    members=[(r["sample"], r["stamp"], r["preset"], r["library_type"]) for r in group],
                    min_mapq=a.min_mapq, threads=a.threads)
        request = manifest_hash(spec)
        folder = a.out / "clustered" / panel
        folder.mkdir(parents=True, exist_ok=True)
        plan = folder / "request.json"
        if plan.exists():
            require(manifest_hash(load(plan)) == request, "changed panel, use new output")
        else:
            plan.write_text(json.dumps(spec, indent=2) + "\n")
        for arm in (("after", "before") if a.paired else ("after",)):
            summary = []
            with ThreadPoolExecutor(max_workers=a.jobs) as pool:
                for lines in pool.map(lambda task: shard_run(a, group, arm, task, request), tasks):
                    summary.extend(lines)
                    write_tsv(folder / (arm + ".tsv"), summary)
            result += summary
            contigs = {c for _, names, _ in tasks for c in names}
            for r in group:
                v = [z for z in summary if z["sample"] == r["sample"]]
                x = {k: sum(z[k] for z in v) for k in ("eligible", "native", "assigned", "skipped_invalid")}
                out = sum(q for c, q in r["idx"].items() if c not in contigs)
                require(x["eligible"] + out == r["audit"]["eligible"], "chromosome balance")
                totals.append(dict(panel=panel, arm=arm, sample=r["sample"], non_catalog_contigs=out, **x))
        write_tsv(a.out / "parts.tsv", result)
        write_tsv(a.out / "assignments.tsv", totals)


def parse():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("sheet", type=Path, help="TSV with sample, panel, library_type, bam, genome, reference, index, preset")
    p.add_argument("--tc", default="trackcluster")
    p.add_argument("--rescuer", default="trackcluster-long-introns")
    p.add_argument("--peer-recurrence", action="store_true",
                   help="Use first-pass evidence from independent biological samples in the same panel. Each sample ID must denote one biological sample.")
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--stage", choices=["rescue", "cluster", "all"], default="all")
    p.add_argument("--paired", action="store_true", help="Also cluster the original indexed BAM with identical settings")
    p.add_argument("--scratch", type=Path, help="temporary work space for one full chromosome per job")
    p.add_argument("--jobs", default=1, type=int, help="parallel chromosome jobs")
    p.add_argument("--threads", default=2, type=int, help="TC threads per job")
    p.add_argument("--map-threads", default=4, type=int)
    p.add_argument("--min-mapq", type=int, default=30)
    p.add_argument("--old-max-intron", type=int, default=200000)
    p.add_argument("--max-intron", type=int, default=1000000)
    p.add_argument("--no-guide", action="store_true")
    p.add_argument("--fail-on-invalid", action="store_true")
    p.add_argument("--clip-mode", choices=["off", "only", "augment"], default="off",
                   help="For hard clips supply an optional clip_fastq column per sample.")
    p.add_argument("--clip-min", type=int, default=100)
    p.add_argument("--clip-support", type=int, default=3)
    p.add_argument("--clip-near", type=int, default=2)
    p.add_argument("--clip-seed", action="store_true")
    a = p.parse_args()
    require(a.clip_min >= 40 and a.clip_support >= 2 and 0 <= a.clip_near <= 30, "invalid clip thresholds")
    require(a.clip_mode == "augment" or a.clip_near == 2, "--clip-near requires augment")
    if a.clip_mode == "only":
        a.no_guide = True
    if a.clip_mode == "off":
        require(not a.clip_seed and a.clip_min == 100 and a.clip_support == 3, "enable clip mode")
    require(min(a.jobs, a.threads, a.map_threads) > 0, "positive jobs and threads required")
    def resolve(cmd):
        found = shutil.which(cmd)
        require(found, "missing " + cmd)
        return Path(found).resolve(strict=True)
    resolve("samtools")
    if a.stage != "cluster":
        resolve("minimap2")
        a.rescuer = resolve(a.rescuer)
    if a.stage != "rescue":
        a.tc = resolve(a.tc)
    a.out = a.out.resolve()
    return a


def main():
    os.umask(0o077)
    os.environ.update(LC_ALL="C", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    a = parse()
    rows = read_sheet(a.sheet, a.stage == "rescue" and a.clip_mode == "only")
    require(a.clip_mode != "off" or not any(r.get("clip_fastq") for r in rows), "clip_fastq needs clip mode")
    a.out.mkdir(parents=True, exist_ok=True)
    logdir = a.out / "logs"
    logdir.mkdir(exist_ok=True)
    if a.scratch:
        a.scratch.mkdir(parents=True, exist_ok=True)
    with (a.out / ".cohort.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        record = a.out / ".cohort.json"
        sheet_key = dict(schema=2, sheet_sha256=sha(a.sheet), min_mapq=a.min_mapq,
                         guide=not a.no_guide, fail_on_invalid=a.fail_on_invalid,
                         old_max=a.old_max_intron, new_max=a.max_intron)
        if a.clip_mode != "off":
            sheet_key["clip"] = dict(mode=a.clip_mode, min=a.clip_min, support=a.clip_support,
                                     seed=a.clip_seed, near=a.clip_near if a.clip_mode == "augment" else 0)
        if record.exists():
            require(load(record) == sheet_key, "sample sheet or settings changed, use a fresh output")
        else:
            record.write_text(json.dumps(sheet_key, indent=2) + "\n")
        a.hashes = {}
        for r in rows:
            paths = [r["genome"], r["index"]]
            if a.stage != "rescue" or a.clip_mode != "only":
                paths.append(r["reference"])
            if a.clip_mode != "off":
                paths.append(Path(str(r["genome"]) + ".fai"))
                if r.get("clip_fastq"):
                    paths.append(r["clip_fastq"])
            for path in paths:
                if path not in a.hashes:
                    a.hashes[path] = sha(path)
        results = [mapping(a, r, logdir) for r in rows]
        fingerprints = set()
        for r in rows:
            source = load(r["dir"] / "run.json")["request"]["bam"]
            require(source not in fingerprints, "identical BAM content supplied twice")
            fingerprints.add(source)
        write_tsv(a.out / "rescue.tsv", results)
        if a.stage != "rescue":
            cluster(a, rows)
            if a.paired:
                from long_intron_compare import compare
                from long_intron_support import review_assignments
                compare(a.out)
                review_assignments(a.out, rows)
        from long_intron_report import edge_review, path_review, report
        edge_review(a.out, rows)
        path_review(a.out, rows)
        report(a.out, a.paired and a.stage != "rescue", a.stage != "rescue")
    print("Verified", a.out, flush=True)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Measure on real reads how reads are cut short at the 5' side.

usage: measure_truncation.py [--stretch BASES] GENE=REFERENCE_BED=READS_BED[,READS_BED...][=UP_TO] ...

No test runs this script. It is the measurement behind the choice between the two
truncation models of this corpus (see README.md), and it measures the same on other
reads. REFERENCE_BED is the annotation of one gene and every READS_BED the reads of one
library, in the BED format `flow` reads. Reads of other genes in a file are ignored, so
the same files can be given for several genes. Use reads that were not selected by an
earlier run: a read set without its short reads says nothing here.

For every gene the script reports:

- the 3' end site: where most reads end. Reads that end from 60 bases before it to 20
  bases past it are kept, and a read's length is the number of exonic bases it covers:
  how far it was read from the 3' end before it stopped;
- the break rate: of the reads that reached a stretch of the transcript, the share that
  stopped in it, per 1,000 bases, by library and for all libraries together;
- the share of reads read to the start, and what a constant break rate predicts for it;
- how well two models describe where reads stop: a constant break rate, and a fixed share
  of complete reads with the others stopping anywhere along the transcript with equal
  chance. Each has one fitted number;
- where the reads that reach the start begin, measured from the annotated 5' end, and how
  much likelier a read that begins there is a complete copy than a broken one;
- in how many stretches as wide as that start more than 1 read in 30, in 50, in 100
  and in 300 of the reads that reach the stretch stop in it. Unique counting weighs a
  read that begins at the 5' end of an isoform `COMPLETE_READ_WEIGHT` times as much
  for that isoform as for a longer one, so an isoform that starts later keeps the
  reads that begin at its start when they are more than 1 in that weight of the reads
  that reach it. Where reads stop that often for another reason, an isoform that
  starts there and is not expressed is given reads.

With several genes it also fits one break rate to all of them and predicts the share of
reads read to the start of each gene from its length alone.

Reads shorter than 200 bases are left out, because aligners lose many of them. A read
that comes within 100 bases of the length of the shortest annotated transcript counts as
read to the start, and stretches beyond that length are not measured: reads that stop
there may be complete copies of that transcript. Only transcripts that end at the end site
count: the site lies in their last exon or within 500 bases past it.

UP_TO measures up to that many bases instead, for a gene whose short annotated transcripts
are themselves in doubt. --stretch sets the width of a stretch of the break-rate table
(400 bases); use a wider one for a few hundred reads.
"""
import collections
import math
import os
import sys

SHORTEST = 200  # reads shorter than this are left out
EDGE = 100  # a read this close to the transcript length is read to the start
STRETCH = 400  # bases per stretch of the break-rate table
BEFORE, PAST = 60, 20  # how far from the end site a read may end
START_WINDOW = 15  # a read "starts at" an annotated 5' end within this many bases
WEIGHTS = (30, 50, 100, 300)  # values of COMPLETE_READ_WEIGHT to judge


def records(path):
    out = []
    with open(path) as lines:
        for line in lines:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 12:
                continue
            start = int(fields[1])
            sizes = [int(value) for value in fields[10].strip(",").split(",")]
            offsets = [int(value) for value in fields[11].strip(",").split(",")]
            exons = sorted((start + offset, start + offset + size) for offset, size in zip(offsets, sizes))
            out.append((fields[0], fields[5], exons, fields[3]))
    return out


def three_prime(strand, exons):
    return exons[-1][1] if strand == "+" else exons[0][0]


def five_prime(strand, exons):
    return exons[0][0] if strand == "+" else exons[-1][1]


def covered(exons):
    return sum(end - start for start, end in exons)


def reads_of_gene(reference, strand, path):
    """The reads of one file on the strand of the gene that overlap it, once per read name."""
    chrom = reference[0][0]
    low = min(exons[0][0] for _, _, exons, _ in reference)
    high = max(exons[-1][1] for _, _, exons, _ in reference)
    seen, out = set(), []
    for read_chrom, read_strand, exons, name in records(path):
        if read_chrom != chrom or read_strand != strand or name in seen:
            continue
        if exons[-1][1] <= low or exons[0][0] >= high:
            continue
        seen.add(name)
        out.append(exons)
    return out


def end_site(strand, reads):
    """The coordinate with the most read 3' ends within 10 bases."""
    ends = collections.Counter(three_prime(strand, exons) for exons in reads)
    coordinates = sorted(ends)
    return max(coordinates, key=lambda c: sum(ends[x] for x in coordinates if abs(x - c) <= 10))


def lengths_to_site(reference, strand, site):
    """Exonic bases from the 5' end to the end site, for the transcripts that end there."""
    out = []
    for _, _, exons, _ in reference:
        if strand == "+":
            last_start, last_end = exons[-1]
            if not last_start < site <= last_end + 500:
                continue
            total = sum(min(end, site) - start for start, end in exons if start < site)
            total += max(0, site - last_end)
        else:
            last_start, last_end = exons[0]
            if not last_start - 500 <= site < last_end:
                continue
            total = sum(end - max(start, site) for start, end in exons if end > site)
            total += max(0, last_start - site)
        out.append(total)
    return sorted(out)


def break_rate(lengths, low, high):
    """Breaks per 1,000 bases between low and high among the reads that reached low."""
    reached = [length for length in lengths if length >= low]
    breaks = sum(1 for length in reached if length < high)
    bases = sum(min(length, high) - low for length in reached)
    if not bases:
        return float("nan"), float("nan")
    return 1000 * breaks / bases, 1000 * math.sqrt(breaks) / bases


def measure(gene, reference_path, read_paths, up_to=None, stretch=STRETCH):
    reference = records(reference_path)
    strand = reference[0][1]
    sign = 1 if strand == "+" else -1
    by_library = {
        os.path.splitext(os.path.basename(path))[0]: reads_of_gene(reference, strand, path) for path in read_paths
    }
    all_reads = [exons for reads in by_library.values() for exons in reads]
    site = end_site(strand, all_reads)

    def at_site(reads):
        return [exons for exons in reads if -BEFORE <= sign * (three_prime(strand, exons) - site) <= PAST]

    def lengths(reads):
        return [covered(exons) for exons in at_site(reads) if covered(exons) >= SHORTEST]

    pooled = lengths(all_reads)
    transcripts = lengths_to_site(reference, strand, site)
    length = up_to + EDGE if up_to else transcripts[0]
    nearest = min(abs(three_prime(strand, exons) - site) for _, _, exons, _ in reference)
    print(f"== {gene}: {len(reference)} annotated transcript(s), {len(all_reads):,} reads on its strand")
    print(
        f"   3' end site {site}: {len(at_site(all_reads)):,} reads end there"
        f" ({100 * len(at_site(all_reads)) / len(all_reads):.0f}%); the nearest annotated 3' end is {nearest} bases away"
    )
    print(f"   annotated transcripts reach the site after {transcripts} bases; {len(pooled):,} reads of at least {SHORTEST} bases")
    if up_to:
        print(f"   measured up to {up_to:,} bases, as asked: \"read to the start\" below means read at least that far")
    if len(pooled) < 100:
        print("   too few reads to measure")
        return None

    edges = list(range(SHORTEST, length - EDGE, stretch))
    if length - EDGE - edges[-1] < stretch // 2 and len(edges) > 1:
        edges[-1] = length - EDGE
    else:
        edges.append(length - EDGE)
    libraries = {name: lengths(reads) for name, reads in by_library.items()}
    print("   break rate per 1,000 bases, among the reads that reached the stretch:")
    print("     %-12s" % "bases" + "".join("%-11s" % name[:10] for name in libraries) + "all libraries")
    for low, high in list(zip(edges, edges[1:])) + [(SHORTEST, length - EDGE)]:
        label = "all" if (low, high) == (SHORTEST, length - EDGE) and len(edges) > 2 else f"{low}-{high}"
        cells = "".join("%-11s" % f"{break_rate(values, low, high)[0]:.2f}" for values in libraries.values())
        rate, error = break_rate(pooled, low, high)
        print("     %-12s" % label + cells + f"{rate:.2f} +- {error:.2f}")
        if len(edges) == 2:
            break

    complete = sum(1 for value in pooled if value >= length - EDGE)
    breaks = len(pooled) - complete
    bases = sum(min(value, length - EDGE) - SHORTEST for value in pooled)
    rate = breaks / bases
    span = length - EDGE - SHORTEST
    share = complete / len(pooled)
    per_library = [
        sum(1 for value in values if value >= length - EDGE) / len(values) for values in libraries.values() if values
    ]
    print(
        f"   read to the start: {100 * share:.1f}% of the reads"
        f" (libraries {100 * min(per_library):.0f}% to {100 * max(per_library):.0f}%);"
        f" a constant rate of {1000 * rate:.2f} per 1,000 bases gives {100 * math.exp(-rate * span):.1f}%"
    )
    constant = breaks * math.log(rate) - rate * bases
    anywhere = breaks * math.log((1 - share) / span) + complete * math.log(share)
    print(
        f"   where reads stop, log-likelihood per read: constant rate {constant / len(pooled):.4f},"
        f" anywhere {anywhere / len(pooled):.4f} (constant rate {constant - anywhere:+.0f} in all)"
    )

    if up_to:
        return {"gene": gene, "length": length, "values": pooled, "share": share}
    starts = sorted({five_prime(strand, exons) for _, _, exons, _ in reference})
    inside = collections.Counter()
    for exons in at_site(all_reads):
        if covered(exons) >= length - EDGE:
            inside[min((sign * (five_prime(strand, exons) - start) for start in starts), key=abs)] += 1
    reached = sum(inside.values())
    ranked = sorted(inside.elements())
    near = sum(count for offset, count in inside.items() if abs(offset) <= START_WINDOW)
    width = 2 * START_WINDOW + 1
    windows = []
    for low in range(SHORTEST + 100, length - EDGE - 300, width):
        still = sum(1 for value in pooled if value >= low)
        windows.append(sum(1 for value in pooled if low <= value < low + width) / still)
    elsewhere = sum(windows) / len(windows)
    print(
        f"   the {reached:,} reads read to the start begin {ranked[reached // 20]}, {ranked[reached // 2]} and"
        f" {ranked[19 * reached // 20]} bases inside the annotated 5' end (5%, median, 95%);"
        f" {100 * near / reached:.0f}% begin within {START_WINDOW} bases of it"
    )
    print(
        f"   a stretch as wide elsewhere stops {100 * elsewhere:.2f}% of the reads that reach it:"
        f" a read that begins at the annotated 5' end is {near / reached / elsewhere:.0f} times as likely"
        " a complete copy as a broken one"
    )
    most = max(range(len(windows)), key=windows.__getitem__)
    print(
        f"   of the {len(windows)} stretches of {width} bases, half stop under"
        f" {100 * sorted(windows)[len(windows) // 2]:.2f}% and the one {SHORTEST + 100 + most * width} bases"
        f" from the 3' end stops {100 * windows[most]:.2f}%; stretches that stop more than 1 read in "
        + ", ".join(f"{weight}: {sum(1 for value in windows if value * weight > 1)}" for weight in WEIGHTS)
    )
    return {"gene": gene, "length": length, "values": pooled, "share": share}


def main():
    arguments = sys.argv[1:]
    stretch = STRETCH
    if arguments[:1] == ["--stretch"]:
        stretch = int(arguments[1])
        arguments = arguments[2:]
    if not arguments:
        sys.exit(__doc__)
    measured = []
    for argument in arguments:
        gene, reference_path, read_paths, *up_to = argument.split("=")
        result = measure(gene, reference_path, read_paths.split(","), int(up_to[0]) if up_to else None, stretch)
        if result:
            measured.append(result)
    if len(measured) < 2:
        return
    breaks = sum(sum(1 for value in m["values"] if value < m["length"] - EDGE) for m in measured)
    bases = sum(sum(min(value, m["length"] - EDGE) - SHORTEST for value in m["values"]) for m in measured)
    rate = breaks / bases
    complete = sum(sum(1 for value in m["values"] if value >= m["length"] - EDGE) for m in measured)
    one_share = complete / sum(len(m["values"]) for m in measured)
    print()
    print(f"== one break rate for all genes: {1000 * rate:.3f} per 1,000 bases, so a read lasts {1 / rate:,.0f} bases on average")
    print("   %-10s %-12s %-22s %-26s %s" % ("gene", "transcript", "read to the start", "a constant rate predicts", "a fixed share predicts"))
    for m in measured:
        predicted = math.exp(-rate * (m["length"] - EDGE - SHORTEST))
        print(
            "   %-10s %-12s %-22s %-26s %s"
            % (m["gene"], f"{m['length']:,} bases", f"{100 * m['share']:.1f}%", f"{100 * predicted:.1f}%", f"{100 * one_share:.1f}%")
        )


if __name__ == "__main__":
    main()

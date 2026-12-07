#!/usr/bin/env python3
"""Measure where real reads end around an annotated transcript, and write `end_noise.tsv`.

usage: make_end_noise.py READS_BED REFERENCE_BED GENE > end_noise.tsv

No test runs this script. It records how `end_noise.tsv` was measured, and measures the
same table from other reads. READS_BED holds the reads of one gene and REFERENCE_BED its
annotation, both in the BED format `flow` reads. The transcript with the most exons is
taken as the transcript the reads are copies of, so use a gene with one main isoform.
GENE is only named in the header.

Two tables are written:

- three_prime: bases from the annotated 3' end to the read's 3' end, in the direction of
  transcription, for reads within -60..20. Positive: the read runs past the annotated end.
- five_prime: bases from the annotated 5' end to the read's 5' end, for reads that have
  every exon and lie within -30..80. Positive: the read starts inside the transcript.

The share of reads that have every exon is printed in the header. The simulator's
`FULL_LENGTH_PERCENT` and its mean bases before a break were set from it. A table from
other reads gives other simulated reads: record the scores again (see README.md).
"""
import collections
import math
import sys

THREE_PRIME_RANGE = (-60, 20)
FIVE_PRIME_RANGE = (-30, 80)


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
            out.append({"strand": fields[5], "exons": exons})
    return out


def five_prime(record):
    return record["exons"][0][0] if record["strand"] == "+" else record["exons"][-1][1]


def three_prime(record):
    return record["exons"][-1][1] if record["strand"] == "+" else record["exons"][0][0]


if len(sys.argv) != 4:
    sys.exit(__doc__)
reads_path, reference_path, gene = sys.argv[1:4]
transcript = max(records(reference_path), key=lambda record: len(record["exons"]))
sign = 1 if transcript["strand"] == "+" else -1
reads = [read for read in records(reads_path) if read["strand"] == transcript["strand"]]
complete = [read for read in reads if len(read["exons"]) == len(transcript["exons"])]


def table(values, low, high):
    return collections.Counter(value for value in values if low <= value <= high)


past_the_end = table((sign * (three_prime(read) - three_prime(transcript)) for read in reads), *THREE_PRIME_RANGE)
inside_the_start = table((sign * (five_prime(read) - five_prime(transcript)) for read in complete), *FIVE_PRIME_RANGE)
length = sum(end - start for start, end in transcript["exons"])
share = len(complete) / len(reads)

print(f"# Where real reads end around an annotated transcript: the end scatter given to simulated reads.")
print(f"# Measured on {len(reads):,} long reads of {gene} (one annotated transcript, {len(transcript['exons'])} exons, {length:,} bases).")
print("# three_prime: bases from the annotated 3' end to the read's 3' end, in the direction of")
print(f"#   transcription. Positive: the read runs past the annotated end. Reads within {THREE_PRIME_RANGE[0]}..{THREE_PRIME_RANGE[1]}: {sum(past_the_end.values()):,}.")
print(f"# five_prime: bases from the annotated 5' end to the read's 5' end, for the {len(complete):,} reads that")
print(f"#   have every exon. Positive: the read starts inside the transcript. Reads within {FIVE_PRIME_RANGE[0]}..{FIVE_PRIME_RANGE[1]}: {sum(inside_the_start.values()):,}.")
print(f"# Reads with every exon: {100 * share:.1f}%. A read that lasts {-length / math.log(share):,.0f} bases on average before it")
print(f"#   breaks is read to the start of this transcript as often.")
print("# The simulator draws one row of each kind per read, with the chance of a row in proportion to `reads`.")
print("end\toffset\treads")
for offset in sorted(past_the_end):
    print(f"three_prime\t{offset}\t{past_the_end[offset]}")
for offset in sorted(inside_the_start):
    print(f"five_prime\t{offset}\t{inside_the_start[offset]}")

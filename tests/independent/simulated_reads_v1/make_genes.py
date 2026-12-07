#!/usr/bin/env python3
"""Write the made-up genes of this corpus.

usage: make_genes.py OUT_DIR        (OUT_DIR is the `genes` folder next to this file)

No test runs this script. It is kept because the gene structures are defined here: exon
and intron lengths, and every isoform as a change to the full structure. To change a
gene, change it here, write the files again, and record the scores again
(see README.md). The scores recorded from the old genes are then not comparable.

Exons are laid out in the direction of transcription, from the 5' end of the gene.
A gene on the minus strand is flipped when its records are written.
"""
import os
import sys


def layout(exons, introns):
    """Exon intervals in the direction of transcription, starting at 0."""
    assert len(introns) == len(exons) - 1
    out, position = [], 0
    for index, length in enumerate(exons):
        out.append([position, position + length])
        position += length
        if index < len(introns):
            position += introns[index]
    return out


def copy(exons):
    return [list(exon) for exon in exons]


def without(exons, *skipped):
    """The exons without the ones numbered in `skipped`, counting from 1."""
    return [list(exon) for number, exon in enumerate(exons, 1) if number not in skipped]


def record(chrom, origin, span, strand, name, gene, exons):
    """One isoform as a line of the format `flow --reference` reads."""
    exons = sorted((start, end) for start, end in exons)
    for (_, end), (start, _) in zip(exons, exons[1:]):
        assert end < start, (name, exons)
    if strand == "+":
        genomic = [(origin + start, origin + end) for start, end in exons]
    else:
        genomic = sorted((origin + span - end, origin + span - start) for start, end in exons)
    start, end = genomic[0][0], genomic[-1][1]
    sizes = "".join(f"{e - s}," for s, e in genomic)
    starts = "".join(f"{s - start}," for s, _ in genomic)
    frames = "-1," * len(genomic)
    return (
        f"{chrom}\t{start}\t{end}\t{name}\t100\t{strand}\t0\t0\t0\t{len(genomic)}\t{sizes}\t{starts}"
        f"\tnone\tnone\tnone\t{frames}\tisoform_anno\t{gene}\tsynthetic\tnone\n"
    )


genes = {}

# plain: one transcript with a long last exon.
exons = layout(
    [70, 170, 105, 140, 125, 130, 155, 85, 120, 1640],
    [1400, 210, 330, 420, 690, 300, 510, 95, 1900],
)
genes["plain"] = ("+", 20000, [("plain.1", exons)])

# few: five isoforms of one gene.
exons = layout(
    [210, 96, 143, 120, 88, 162, 135, 110, 900],
    [820, 350, 1100, 240, 460, 90, 700, 1500],
)
site6 = copy(exons)
site6[5][0] += 9  # exon 6 begins 9 bases later
end7 = copy(exons[:7])
end7[6][1] += 420  # ends 420 bases into intron 7
tail = copy(exons)
tail[8][1] -= 300  # the same splice sites, a 3' end 300 bases earlier
genes["few"] = (
    "-",
    100000,
    [
        ("few.1", copy(exons)),
        ("few.skip4", without(exons, 4)),
        ("few.site6", site6),
        ("few.end7", end7),
        ("few.tail", tail),
    ],
)

# many: ten isoforms that share most splice sites.
exons = layout(
    [180, 110, 95, 130, 150, 75, 120, 140, 160, 100, 135, 700],
    [900, 400, 650, 300, 1200, 250, 500, 350, 800, 450, 600],
)
first_b = [exons[0][1] + 300, exons[0][1] + 450]  # a second first exon, in intron 1
last_b = [exons[10][1] + 200, exons[10][1] + 600]  # a second last exon, in intron 11
site9 = copy(exons)
site9[8][1] += 24  # exon 9 ends 24 bases later
genes["many"] = (
    "+",
    200000,
    [
        ("many.1", copy(exons)),
        ("many.skip3", without(exons, 3)),
        ("many.skip3_4", without(exons, 3, 4)),
        ("many.skip7", without(exons, 7)),
        ("many.skip3_7", without(exons, 3, 7)),
        ("many.first_b", [first_b] + without(exons, 1)),
        ("many.first_b_skip7", [first_b] + without(exons, 1, 7)),
        ("many.site9", site9),
        ("many.last_b", without(exons, 12) + [last_b]),
        ("many.skip10", without(exons, 10)),
    ],
)

# nested: a long gene whose short isoforms are parts of longer ones.
exons = layout(
    [185, 310, 275, 330, 345, 280, 300, 560, 280, 295, 190, 90, 610, 275, 660,
     870, 285, 280, 770, 210, 240, 305, 215, 220, 170, 150, 115, 550, 275, 530],
    [65, 80, 55, 670, 75, 50, 430, 240, 60, 2100, 610, 50, 100, 45, 50,
     140, 50, 60, 120, 1310, 400, 850, 1470, 110, 55, 45, 60, 410, 60],
)
early_end = copy(exons[:20])
early_end[19][1] += 620  # the first 20 exons, ending 620 bases into intron 20
site15 = copy(early_end)
site15[14][0] += 8  # exon 15 begins 8 bases later
late_start = copy(exons[20:])
late_start[0][0] = late_start[0][1] - 34  # the last 10 exons, starting inside exon 21
late_start_early_end = copy(early_end[17:])
late_start_early_end[0][0] += 31  # the last 3 exons of early_end, starting inside exon 18
no_introns = [[early_end[19][0] + 1, early_end[19][1] - 54]]  # inside the last exon of early_end
short_end = copy(exons[:10])
short_end[9][1] += 470  # the first 10 exons, ending 470 bases into intron 10
genes["nested"] = (
    "-",
    300000,
    [
        ("nested.long", copy(exons)),
        ("nested.early_end", early_end),
        ("nested.early_end_skip9", without(early_end, 9)),
        ("nested.early_end_skip12_13", without(early_end, 12, 13)),
        ("nested.early_end_site15", site15),
        ("nested.late_start", late_start),
        ("nested.late_start_early_end", late_start_early_end),
        ("nested.no_introns", no_introns),
        ("nested.short_end", short_end),
    ],
)

if len(sys.argv) != 2:
    sys.exit(__doc__)
for gene, (strand, origin, isoforms) in genes.items():
    span = max(end for _, isoform in isoforms for _, end in isoform)
    lines = [record("chrSim", origin, span, strand, name, gene.upper(), isoform) for name, isoform in isoforms]
    with open(os.path.join(sys.argv[1], gene + ".bed"), "w") as out:
        out.write("".join(lines))
    for name, isoform in isoforms:
        length = sum(end - start for start, end in isoform)
        print(f"{gene}\t{strand}\t{name}\t{len(isoform)} exons\t{length} bases")

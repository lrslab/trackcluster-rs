//! Shared unit-test fixtures. Keep parser and malformed-input tests independent
//! of the transcript builder.
mod dir;
pub(crate) use dir::TestDir;

use crate::model::{Bed12Attrs, Coord, Interval, Strand, Transcript};

pub(crate) fn transcript(
    chrom: &str,
    strand: Strand,
    name: &str,
    exons: &[(u32, u32)],
    fields: &[&str],
) -> Transcript {
    scored_transcript(chrom, strand, name, exons, 0, None, fields)
}

/// Use the entire span as the thick region unless the fixture specifies one.
pub(crate) fn scored_transcript(
    chrom: &str,
    strand: Strand,
    name: &str,
    exons: &[(u32, u32)],
    score: u32,
    thick: Option<(u32, u32)>,
    fields: &[&str],
) -> Transcript {
    let start = exons.iter().map(|e| e.0).min().expect("at least one exon");
    let end = exons.iter().map(|e| e.1).max().unwrap();
    let (thick_start, thick_end) = thick.unwrap_or((start, end));
    let blocks = exons
        .iter()
        .map(|&(s, e)| Interval::new(Coord::new(s), Coord::new(e)).unwrap())
        .collect();
    Transcript::new(
        chrom.to_owned(),
        strand,
        Coord::new(start),
        Coord::new(end),
        name.to_owned(),
        blocks,
        Bed12Attrs {
            score,
            thick_start: Coord::new(thick_start),
            thick_end: Coord::new(thick_end),
            item_rgb: "0".to_owned(),
            extra_fields: fields.iter().map(|s| (*s).to_owned()).collect(),
        },
    )
    .unwrap()
}

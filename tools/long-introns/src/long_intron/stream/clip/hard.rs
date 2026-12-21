//! A hard clip is evidence of missing sequence, not sequence. Only use a
//! unique, verified, original FASTQ record, and never extend base-linked tags.
use super::*;
use flate2::read::MultiGzDecoder;
use std::collections::HashMap;
use std::io::{Read, Seek, SeekFrom};

#[derive(Default)]
pub(super) enum Match {
    #[default]
    Missing,
    Found(String, String),
    Duplicate,
}
pub(super) type Wanted = HashMap<String, Match>;

pub(super) fn ends(p: &PathInfo) -> [u32; 2] {
    let n = |op: Option<&(u32, u8)>| match op {
        Some(&(n, b'H')) => n,
        _ => 0,
    };
    [n(p.ops.first()), n(p.ops.last())]
}
pub(super) fn unsafe_tags(f: &[&str]) -> bool {
    // Non-alignment tags may encode per-base coordinates. Only RG and
    // barcode/UMI tags whose interpretation cannot change are carried over.
    f[11..].iter().any(|v| {
        v.starts_with("ts:i:")
            || !matches!(
                v.get(..2),
                Some(
                    "RG" | "BC"
                        | "QT"
                        | "RX"
                        | "QX"
                        | "CB"
                        | "CR"
                        | "CY"
                        | "UB"
                        | "UR"
                        | "UY"
                        | "MI"
                        | "NM"
                        | "MD"
                        | "AS"
                        | "SA"
                        | "MC"
                        | "MQ"
                        | "CG"
                        | "cs"
                        | "cg"
                        | "tp"
                        | "cm"
                        | "s1"
                        | "s2"
                        | "de"
                        | "dv"
                        | "ms"
                        | "nn"
                        | "rl"
                        | "XS"
                        | "XA"
                        | "X0"
                        | "X1"
                        | "NH"
                        | "HI"
                        | "IH"
                        | "XG"
                        | "XO"
                        | "XM"
                        | "UQ"
                        | "BQ"
                        | "UP"
                        | "CC"
                        | "CP"
                        | "jM"
                        | "jI"
                        | "ts"
                        | "zd"
                )
            )
    })
}
pub(super) fn lookup(path: &Path, ids: &mut Wanted) -> Result<()> {
    if ids.is_empty() {
        return Ok(());
    }
    let mut file = File::open(path)?;
    let mut magic = [0; 2];
    file.read_exact(&mut magic)?;
    file.seek(SeekFrom::Start(0))?;
    let reader: Box<dyn Read> = if magic == [31, 139] {
        Box::new(MultiGzDecoder::new(file))
    } else {
        Box::new(file)
    };
    let mut f = BufReader::new(reader).lines();
    while let Some(head) = f.next() {
        let head = head?;
        let name = head
            .strip_prefix('@')
            .and_then(|s| s.split_whitespace().next())
            .context("expected a four-line FASTQ header")?;
        let s = f.next().context("missing FASTQ sequence")??;
        let sep = f.next().context("missing FASTQ separator")??;
        let q = f.next().context("missing FASTQ qualities")??;
        ensure!(
            sep.starts_with('+')
                && !s.is_empty()
                && s.len() == q.len()
                && q.bytes().all(|b| (33..=126).contains(&b)),
            "invalid FASTQ record"
        );
        if let Some(v) = ids.get_mut(name) {
            *v = if matches!(v, Match::Missing) {
                Match::Found(s.to_ascii_uppercase(), q)
            } else {
                Match::Duplicate
            };
        }
    }
    Ok(())
}
pub(super) fn recover(
    fields: &[&str],
    p: &PathInfo,
    entry: Match,
) -> Result<std::result::Result<String, &'static str>> {
    let (mut s, mut q) = match entry {
        Match::Missing => return Ok(Err("fastq_missing")),
        Match::Duplicate => return Ok(Err("fastq_duplicate")),
        Match::Found(s, q) => (s, q),
    };
    let [l, r] = ends(p);
    if fields[9] == "*"
        || fields[9].len() != p.query as usize
        || s.len() != l as usize + r as usize + p.query as usize
        || q.len() != s.len()
    {
        return Ok(Err("length_or_sequence"));
    }
    if !s.bytes().all(|b| b"ACMGRSVTWYHKDBN".contains(&b)) {
        return Ok(Err("ambiguous_fastq"));
    }
    if fields[1].parse::<u16>()? & 16 != 0 {
        s = reverse(&s)?;
        q = q.chars().rev().collect();
    }
    let keep = l as usize..s.len() - r as usize;
    if &s[keep.clone()] != fields[9] {
        return Ok(Err("sequence_mismatch"));
    }
    if fields[10] != "*" && &q[keep] != fields[10] {
        return Ok(Err("quality_mismatch"));
    }
    let mut ops: Vec<(u32, u8)> = Vec::new();
    for (i, &(n, b)) in p.ops.iter().enumerate() {
        if b == b'H' && i > 0 && i + 1 < p.ops.len() {
            return Ok(Err("internal_hard"));
        }
        let b = if b == b'H' { b'S' } else { b };
        if b == b'S' {
            if let Some((m, b'S')) = ops.last_mut() {
                *m = m.checked_add(n).context("clip overflow")?;
                continue;
            }
        }
        ops.push((n, b));
    }
    let cigar = ops
        .iter()
        .map(|(n, b)| format!("{}{}", n, *b as char))
        .collect::<String>();
    let mut v = fields.to_vec();
    v[9] = &s;
    v[10] = &q;
    v[5] = &cigar;
    Ok(Ok(v.join("\t")))
}

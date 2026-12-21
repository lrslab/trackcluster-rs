//! Indexed FASTA access for genomic reference-base validation.

use std::collections::BTreeMap;
use std::ffi::OsString;
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

use anyhow::Context;

use crate::model::Strand;

#[derive(Clone, Debug)]
struct FaiRecord {
    length: u64,
    offset: u64,
    line_bases: u64,
    line_width: u64,
}

/// Random-access reader backed by a samtools-compatible `.fai` index.
#[derive(Debug)]
pub struct IndexedFasta {
    reader: BufReader<File>,
    // The buffer is kept unconsumed while sampling nearby splice and end bases.
    window_start: u64,
    records: BTreeMap<String, FaiRecord>,
}

pub(crate) fn fai_path(path: &Path) -> PathBuf {
    let mut value: OsString = path.as_os_str().to_os_string();
    value.push(".fai");
    PathBuf::from(value)
}

fn parse_u64(field: &str, value: &str, line_number: usize) -> anyhow::Result<u64> {
    value
        .parse::<u64>()
        .with_context(|| format!("parse FASTA index {field} {value:?} at line {line_number}"))
}

impl IndexedFasta {
    /// Open an uncompressed FASTA and its adjacent `<fasta>.fai` index.
    pub fn open(path: &Path) -> anyhow::Result<Self> {
        let index_path = fai_path(path);
        let index =
            File::open(&index_path).with_context(|| format!("open FASTA index {index_path:?}"))?;
        let mut records = BTreeMap::new();
        for (line_index, line) in BufReader::new(index).lines().enumerate() {
            let line_number = line_index + 1;
            let line = line
                .with_context(|| format!("read FASTA index {index_path:?} line {line_number}"))?;
            let fields = line.split('\t').collect::<Vec<_>>();
            if fields.len() < 5 {
                anyhow::bail!(
                    "FASTA index {index_path:?} line {line_number} has {} fields; expected at least 5",
                    fields.len()
                );
            }
            let name = fields[0];
            if name.is_empty() || name.chars().any(char::is_control) {
                anyhow::bail!(
                    "FASTA index {index_path:?} line {line_number} has invalid sequence name {name:?}"
                );
            }
            let record = FaiRecord {
                length: parse_u64("length", fields[1], line_number)?,
                offset: parse_u64("offset", fields[2], line_number)?,
                line_bases: parse_u64("line_bases", fields[3], line_number)?,
                line_width: parse_u64("line_width", fields[4], line_number)?,
            };
            if record.line_bases == 0 || record.line_width < record.line_bases {
                anyhow::bail!(
                    "FASTA index {index_path:?} line {line_number} has invalid line geometry {} bases in {} bytes",
                    record.line_bases,
                    record.line_width
                );
            }
            if records.insert(name.to_owned(), record).is_some() {
                anyhow::bail!("FASTA index {index_path:?} contains duplicate sequence {name:?}");
            }
        }
        if records.is_empty() {
            anyhow::bail!("FASTA index {index_path:?} contains no sequences");
        }

        let fasta = File::open(path).with_context(|| format!("open FASTA {path:?}"))?;
        Ok(Self {
            reader: BufReader::new(fasta),
            window_start: 0,
            records,
        })
    }

    /// Return the length of a named reference contig in bases.
    pub fn length(&self, chrom: &str) -> anyhow::Result<u64> {
        self.records
            .get(chrom)
            .map(|record| record.length)
            .with_context(|| format!("reference FASTA has no sequence {chrom:?}"))
    }

    /// Read a nonempty, zero-based, half-open interval of at most 20 Mb.
    /// Returns uppercase bases without FASTA line breaks. Supports LF and CRLF.
    pub fn read_interval(&mut self, chrom: &str, low: u32, high: u32) -> anyhow::Result<Vec<u8>> {
        let rec = self
            .records
            .get(chrom)
            .with_context(|| format!("unknown contig {chrom}"))?;
        anyhow::ensure!(
            low < high && u64::from(high) <= rec.length,
            "interval outside {chrom}"
        );
        anyhow::ensure!(
            high - low <= 20_000_000 && rec.line_width - rec.line_bases <= 2,
            "unsupported FASTA line widths or interval"
        );
        let offset = |p: u32| -> anyhow::Result<u64> {
            let i = u64::from(p);
            (i / rec.line_bases)
                .checked_mul(rec.line_width)
                .and_then(|v| v.checked_add(i % rec.line_bases))
                .and_then(|v| v.checked_add(rec.offset))
                .context("FASTA offset overflow")
        };
        let start = offset(low)?;
        let mut v = vec![0u8; (offset(high - 1)? - start + 1) as usize];
        self.reader.seek(SeekFrom::Start(start))?;
        // Seeking empties the cached base window. Read directly from the file so
        // no residual read-ahead bytes can be mistaken for that previous window.
        self.reader.get_mut().read_exact(&mut v)?;
        v.retain(|x| !matches!(x, b'\n' | b'\r'));
        anyhow::ensure!(
            v.len() == (high - low) as usize && v.iter().all(u8::is_ascii_alphabetic),
            "FASTA and index disagree at {chrom}:{low}-{high}"
        );
        v.make_ascii_uppercase();
        Ok(v)
    }

    /// Read one uppercase genomic reference base at a zero-based coordinate.
    pub fn base(&mut self, chrom: &str, pos0: u32) -> anyhow::Result<u8> {
        let record = self
            .records
            .get(chrom)
            .with_context(|| format!("reference FASTA has no sequence {chrom:?}"))?;
        let pos0 = u64::from(pos0);
        if pos0 >= record.length {
            anyhow::bail!(
                "reference coordinate {chrom}:{pos0} is outside sequence length {}",
                record.length
            );
        }
        let byte_offset = record.offset
            + (pos0 / record.line_bases) * record.line_width
            + pos0 % record.line_bases;
        // Seek once per window, including a little space for reverse-strand
        // scans. A fresh seek for every base would discard the read-ahead
        // buffer for each of the 60 bases around every candidate end.
        let cached = byte_offset
            .checked_sub(self.window_start)
            .and_then(|delta| usize::try_from(delta).ok())
            .and_then(|i| self.reader.buffer().get(i).copied());
        let base = match cached {
            Some(b) => b,
            None => {
                let start = byte_offset.saturating_sub(64);
                self.reader
                    .seek(SeekFrom::Start(start))
                    .with_context(|| format!("seek FASTA to {chrom}:{pos0}"))?;
                self.window_start = start;
                let index = (byte_offset - start) as usize;
                if let Some(&b) = self.reader.fill_buf()?.get(index) {
                    b
                } else {
                    // A short read need not mean EOF. Fall back to the
                    // single-byte operation and preserve its error context.
                    self.reader.seek(SeekFrom::Start(byte_offset))?;
                    self.window_start = byte_offset.saturating_add(1);
                    let mut b = [0u8; 1];
                    self.reader
                        .read_exact(&mut b)
                        .with_context(|| format!("read FASTA base at {chrom}:{pos0}"))?;
                    b[0]
                }
            }
        }
        .to_ascii_uppercase();
        if !base.is_ascii_alphabetic() {
            anyhow::bail!(
                "reference FASTA base at {chrom}:{pos0} is not alphabetic: byte {}",
                base
            );
        }
        Ok(base)
    }

    /// Read one base in the orientation of the genomic strand.
    pub fn oriented_base(&mut self, chrom: &str, pos0: u32, strand: Strand) -> anyhow::Result<u8> {
        let base = self.base(chrom, pos0)?;
        match strand {
            Strand::Plus => Ok(base),
            Strand::Minus => complement(base)
                .with_context(|| format!("complement reference base at {chrom}:{pos0}")),
            Strand::Unknown => {
                anyhow::bail!("cannot orient reference base at {chrom}:{pos0} on unknown strand")
            }
        }
    }
}

fn complement(base: u8) -> anyhow::Result<u8> {
    match base {
        b'A' => Ok(b'T'),
        b'C' => Ok(b'G'),
        b'G' => Ok(b'C'),
        b'T' | b'U' => Ok(b'A'),
        b'R' => Ok(b'Y'),
        b'Y' => Ok(b'R'),
        b'M' => Ok(b'K'),
        b'K' => Ok(b'M'),
        b'S' => Ok(b'S'),
        b'W' => Ok(b'W'),
        b'B' => Ok(b'V'),
        b'V' => Ok(b'B'),
        b'D' => Ok(b'H'),
        b'H' => Ok(b'D'),
        b'N' => Ok(b'N'),
        _ => anyhow::bail!("unsupported reference base byte {base}"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;
    use std::time::{SystemTime, UNIX_EPOCH};

    #[test]
    fn sample_forward_and_reverse_across_windows_lines_and_contigs() {
        let root = std::env::temp_dir().join(format!(
            "tc-reference-{}-{}",
            std::process::id(),
            SystemTime::now()
                .duration_since(UNIX_EPOCH)
                .unwrap()
                .as_nanos(),
        ));
        fs::create_dir_all(&root).unwrap();
        let path = root.join("two.fa");
        let mut fasta = b">a\r\n".to_vec();
        let mut bases = Vec::new();
        for i in 0..380 {
            for j in 0..71 {
                let base = b"aCutGN"[(i * 5 + j) % 6];
                bases.push(base.to_ascii_uppercase());
                fasta.push(base);
            }
            fasta.extend_from_slice(b"\r\n");
        }
        fasta.extend_from_slice(b">b\n");
        let offset = fasta.len();
        fasta.extend_from_slice(b"tG!C\n");
        fs::write(&path, fasta).unwrap();
        fs::write(
            fai_path(&path),
            format!("a\t{}\t4\t71\t73\nb\t4\t{offset}\t4\t5\n", bases.len()),
        )
        .unwrap();
        let mut fa = IndexedFasta::open(&path).unwrap();
        for i in (0..bases.len()).chain((0..bases.len()).rev()) {
            assert_eq!(fa.base("a", i as u32).unwrap(), bases[i]);
            if i % 7003 == 0 {
                assert_eq!(fa.base("b", 0).unwrap(), b'T');
                assert!(fa.base("b", 2).is_err());
                assert_eq!(fa.oriented_base("b", 3, Strand::Minus).unwrap(), b'G');
            }
        }
        fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn reads_wrapped_fasta_bases_in_both_orientations() {
        let nonce = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let root =
            std::env::temp_dir().join(format!("trackcluster-fasta-{}-{nonce}", std::process::id()));
        fs::create_dir_all(&root).unwrap();
        let fasta = root.join("reference.fa");
        fs::write(&fasta, b">chr1\nACGT\nNATC\n").unwrap();
        fs::write(fai_path(&fasta), b"chr1\t8\t6\t4\t5\n").unwrap();

        let mut reader = IndexedFasta::open(&fasta).unwrap();
        assert_eq!(reader.base("chr1", 0).unwrap(), b'A');
        assert_eq!(reader.base("chr1", 4).unwrap(), b'N');
        assert_eq!(reader.oriented_base("chr1", 6, Strand::Plus).unwrap(), b'T');
        assert_eq!(
            reader.oriented_base("chr1", 6, Strand::Minus).unwrap(),
            b'A'
        );
        assert!(reader.base("chr1", 8).is_err());
        assert!(reader.base("missing", 0).is_err());
        assert_eq!(reader.read_interval("chr1", 2, 6).unwrap(), b"GTNA");
        assert_eq!(reader.base("chr1", 0).unwrap(), b'A');
        assert_eq!(reader.read_interval("chr1", 7, 8).unwrap(), b"C");
        assert_eq!(reader.base("chr1", 6).unwrap(), b'T');
        assert!(reader.read_interval("chr1", 2, 2).is_err());
        assert!(reader.read_interval("chr1", 2, 9).is_err());
        assert!(reader.read_interval("missing", 0, 1).is_err());
        let crlf = root.join("crlf.fa");
        fs::write(&crlf, b">x\r\nacgt\r\ngcta\r\n").unwrap();
        fs::write(fai_path(&crlf), b"x\t8\t4\t4\t6\n").unwrap();
        let mut crlf = IndexedFasta::open(&crlf).unwrap();
        assert_eq!(crlf.base("x", 2).unwrap(), b'G');
        assert_eq!(crlf.read_interval("x", 1, 7).unwrap(), b"CGTGCT");
        assert_eq!(crlf.base("x", 0).unwrap(), b'A');

        fs::remove_dir_all(root).unwrap();
    }
}

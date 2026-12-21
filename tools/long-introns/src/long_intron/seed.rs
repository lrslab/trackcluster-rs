//! Optional low-cost prescreen. CIGAR clips are already in genomic orientation.
//! A seed is never enough to approve a splice. No transcript catalog is used.
use anyhow::{ensure, Result};
use std::collections::VecDeque;
use trackcluster_rs::io::fasta::IndexedFasta;
const TILE: u32 = 4_000_000;
const K: usize = 16;
const STEP: usize = 4;
const HEADS: usize = 1 << 21;
const END: u32 = u32::MAX;
#[derive(Default)]
pub(super) struct Screen {
    tiles: VecDeque<Tile>,
}
struct Tile {
    chrom: String,
    number: u32,
    seq: Vec<u8>,
    buckets: Vec<u32>,
    links: Vec<u32>,
}
#[inline]
fn base(v: u8) -> Option<u32> {
    match v {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}
#[inline]
fn hash(word: u32) -> usize {
    (word.wrapping_mul(0x9e3779b1) >> 11) as usize
}
impl Tile {
    fn build(fa: &mut IndexedFasta, c: &str, n: u32, length: u32) -> Result<Self> {
        let start = n * TILE;
        let seq = fa.read_interval(
            c,
            start,
            length.min(start.saturating_add(TILE + K as u32 - 1)),
        )?;
        let mut buckets = vec![END; HEADS];
        let mut links = Vec::with_capacity(1 + seq.len() / STEP);
        let (mut code, mut valid) = (0u32, 0usize);
        for (i, &ch) in seq.iter().enumerate() {
            if let Some(b) = base(ch) {
                code = (code << 2) | b;
                valid += 1;
            } else {
                valid = 0;
                code = 0;
            }
            if i + 1 >= K && (i + 1 - K).is_multiple_of(STEP) {
                let at = hash(code);
                links.push(if valid >= K {
                    let old = buckets[at];
                    buckets[at] = ((i + 1 - K) / STEP) as u32;
                    old
                } else {
                    END
                });
            }
        }
        Ok(Self {
            chrom: c.into(),
            number: n,
            seq,
            buckets,
            links,
        })
    }
    fn contains(&self, q: &[u8], lo: u32, hi: u32) -> bool {
        let mut code = 0u32;
        let mut valid = 0usize;
        // Skip low-information seeds. Verify the actual sequence after hashing.
        for (i, &ch) in q.iter().enumerate() {
            if let Some(b) = base(ch) {
                code = (code << 2) | b;
                valid += 1;
            } else {
                valid = 0;
                code = 0;
            }
            if valid < K {
                continue;
            }
            let mut link = self.buckets[hash(code)];
            if link == END {
                continue;
            }
            let word = &q[i + 1 - K..=i];
            let mut count = [0u8; 4];
            for &b in word {
                count[base(b).unwrap() as usize] += 1;
            }
            if count.iter().filter(|&&v| v != 0).count() < 3 || *count.iter().max().unwrap() > 12 {
                continue;
            }
            let mut found = false;
            // A large bucket is repetitive. Reject it rather than favour one end.
            for _ in 0..64 {
                if link == END {
                    break;
                }
                let pos = link as usize * STEP;
                let g = self.number * TILE + pos as u32;
                if g >= lo && g <= hi && &self.seq[pos..pos + K] == word {
                    found = true;
                }
                link = self.links[link as usize];
            }
            if found && link == END {
                return true;
            }
        }
        false
    }
}
impl Screen {
    fn scan(
        &mut self,
        fa: &mut IndexedFasta,
        c: &str,
        len: u32,
        low: u32,
        high: u32,
        q: &[u8],
    ) -> Result<bool> {
        if len < K as u32 {
            return Ok(false);
        }
        let high = high.min(len - K as u32);
        if low > high {
            return Ok(false);
        }
        for n in (low / TILE)..=(high / TILE) {
            let i = match self
                .tiles
                .iter()
                .position(|v| v.chrom == c && v.number == n)
            {
                Some(i) => i,
                None => {
                    if self.tiles.len() >= 4 {
                        self.tiles.pop_back();
                    }
                    self.tiles.push_front(Tile::build(fa, c, n, len)?);
                    0
                }
            };
            self.tiles.swap(i, 0);
            if self.tiles[0].contains(q, low, high) {
                return Ok(true);
            }
        }
        Ok(false)
    }
    /// Search only on the side of the long overhang. Include a 30 bp
    /// alignment margin and enough room for the recovered exonic sequence.
    pub(super) fn passes(
        &mut self,
        fa: &mut IndexedFasta,
        c: &str,
        extent: [u32; 2],
        clips: [u32; 2],
        seq: &[u8],
        limits: [u32; 3],
    ) -> Result<bool> {
        let length = u32::try_from(fa.length(c)?)?;
        let [lo, hi] = extent;
        let [min, max, cut] = limits;
        ensure!(
            hi <= length && lo < hi && clips[0] as usize + clips[1] as usize <= seq.len(),
            "invalid clip coordinates at {c}"
        );
        if clips[0] >= cut && lo.saturating_add(30) > min {
            let start = lo
                .saturating_sub(max)
                .saturating_sub(clips[0])
                .saturating_sub(30);
            let end = lo.saturating_add(30).saturating_sub(min);
            if self.scan(fa, c, length, start, end, &seq[..clips[0] as usize])? {
                return Ok(true);
            }
        }
        if clips[1] >= cut {
            let start = hi.saturating_add(min).saturating_sub(30);
            let end = hi
                .saturating_add(max)
                .saturating_add(clips[1])
                .saturating_add(30);
            if self.scan(
                fa,
                c,
                length,
                start,
                end,
                &seq[seq.len() - clips[1] as usize..],
            )? {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

//! Deterministic, unbiased sampling helpers shared by flow and clusterj.

/// A seeded generator of 64-bit numbers: SplitMix64 (Steele, Lea and Flood 2014).
///
/// The state steps by a fixed odd constant and every number returned is a mix of the
/// whole state, so each of its bits is as good as any other. [`Self::gen_below`] needs
/// that: it takes a remainder, which for an even bound keeps the low bits of the number.
///
/// The state of a multiply-and-add generator must not be returned as it is. Its lowest
/// bit alternates and bit `k` repeats every `2^(k+1)` steps, so a reservoir sample
/// replaced the same few slots again and again and the positions that fill the
/// reservoir first stayed in it too often: of 25,000 positions sampled down to 5,000,
/// the first 5,000 were kept 1.6 times as often as the rest, and of 100,000 positions
/// 2.7 times as often.
#[derive(Clone, Copy, Debug)]
pub(crate) struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub(crate) fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub(crate) fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut mixed = self.state;
        mixed = (mixed ^ (mixed >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        mixed = (mixed ^ (mixed >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        mixed ^ (mixed >> 31)
    }

    pub(crate) fn gen_below(&mut self, upper: usize) -> usize {
        debug_assert!(upper > 0);
        let upper = upper as u64;
        // Reject the short leading interval before taking the remainder. This
        // removes modulo bias while preserving the sampler's deterministic
        // seed and bounded-memory behavior.
        let threshold = upper.wrapping_neg() % upper;
        loop {
            let value = self.next_u64();
            if value >= threshold {
                return (value % upper) as usize;
            }
        }
    }
}

pub(crate) fn fnv1a64(bytes: &[u8]) -> u64 {
    let mut hash = 14695981039346656037;
    update_fnv1a64(&mut hash, bytes);
    hash
}

pub(crate) fn update_fnv1a64(hash: &mut u64, bytes: &[u8]) {
    for &b in bytes {
        *hash ^= b as u64;
        *hash = hash.wrapping_mul(1099511628211);
    }
}

/// Reservoir-sample `target` indices from `0..len` in encounter order.
pub(crate) fn reservoir_sample_indices(len: usize, target: usize, seed: u64) -> Vec<usize> {
    if target == 0 || len == 0 {
        return Vec::new();
    }
    if len <= target {
        return (0..len).collect();
    }

    let mut rng = SplitMix64::new(seed);
    let mut sampled: Vec<usize> = (0..target).collect();
    for next in target..len {
        let idx = rng.gen_below(next + 1);
        if idx < target {
            sampled[idx] = next;
        }
    }
    sampled.sort_unstable();
    sampled
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reservoir_keeps_everything_when_under_the_cap() {
        assert_eq!(reservoir_sample_indices(3, 10, 1), vec![0, 1, 2]);
    }

    #[test]
    fn reservoir_is_deterministic_and_sized_to_the_cap() {
        let first = reservoir_sample_indices(20, 5, 7);
        let second = reservoir_sample_indices(20, 5, 7);
        assert_eq!(first, second);
        assert_eq!(first.len(), 5);
        assert!(first.windows(2).all(|pair| pair[0] < pair[1]));
        assert!(first.iter().all(|&idx| idx < 20));
    }

    #[test]
    fn the_generator_gives_the_published_splitmix64_numbers() {
        // The first numbers for seed 0 from the reference implementation. A sample is
        // repeatable only while these stay as they are.
        let mut rng = SplitMix64::new(0);
        assert_eq!(rng.next_u64(), 0xe220_a839_7b1d_cdaf);
        assert_eq!(rng.next_u64(), 0x6e78_9e6a_a1b9_65f4);
        assert_eq!(rng.next_u64(), 0x06c4_5d18_8009_454f);
    }

    #[test]
    fn draws_below_an_even_bound_do_not_alternate() {
        // The lowest bit of a multiply-and-add generator's state alternates, so its
        // draws below 2 went 1, 0, 1, 0 and none repeated the one before. About half
        // of 999 should.
        let mut rng = SplitMix64::new(1);
        let draws: Vec<usize> = (0..1_000).map(|_| rng.gen_below(2)).collect();
        assert!(draws.iter().all(|&draw| draw < 2));
        let repeats = draws.windows(2).filter(|pair| pair[0] == pair[1]).count();
        assert!(
            (400..=600).contains(&repeats),
            "{repeats} of 999 draws repeat the one before"
        );
    }

    #[test]
    fn a_sample_keeps_every_part_of_the_list_equally_often() {
        // Twenty samples of 5,000 should keep 10,000 positions in each tenth of the
        // list, give or take a few per cent. The start of the list is the test: its
        // positions fill the reservoir before any is replaced. With the generator this
        // one replaced, the first tenth of 25,000 positions kept 14,410 and the first
        // tenth of 100,000 kept 18,537.
        for len in [25_000, 100_000] {
            let mut kept = [0usize; 10];
            for seed in 0..20 {
                for index in reservoir_sample_indices(len, 5_000, seed) {
                    kept[index * 10 / len] += 1;
                }
            }
            for (tenth, &count) in kept.iter().enumerate() {
                assert!(
                    (9_500..=10_500).contains(&count),
                    "tenth {tenth} of {len} positions kept {count}, not about 10,000: {kept:?}"
                );
            }
        }
    }
}

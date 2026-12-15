//! The random source that RDKit uses for the extra bits of a feature.
//!
//! RDKit (`FingerprintGenerator.cpp`, `getFingerprintHelper`) uses a
//! Mersenne twister of Boost with a state of 4 words, not of 624, so that it
//! is fast to seed. It seeds the twister with the code of each feature and
//! draws each extra bit through `boost::uniform_int<>(0, INT_MAX)`.

/// The number of words of the state.
const N: usize = 4;
/// The offset of the word that each step of the twist combines.
const M: usize = 2;
/// The number of bits of the lower part of a word in the twist.
const R: u32 = 31;
/// The twist matrix.
const A: u32 = 0x9908_b0df;
/// The multiplier of the seed sequence.
const F: u32 = 1_812_433_253;

/// A Mersenne twister with the parameters
/// `mersenne_twister<uint32_t, 32, 4, 2, 31, 0x9908b0df, 11, 7, 0x9d2c5680,
/// 15, 0xefc60000, 18>` of Boost.
#[derive(Debug, Clone)]
pub(crate) struct Twister {
    state: [u32; N],
    index: usize,
}

impl Twister {
    /// Returns a twister seeded with `seed`, as `seed(value)` of Boost.
    pub(crate) fn new(seed: u32) -> Twister {
        let mut state = [0; N];
        state[0] = seed;
        (1..N).for_each(|i| {
            let previous = state[i - 1];
            state[i] = F
                .wrapping_mul(previous ^ (previous >> 30))
                .wrapping_add(i as u32);
        });
        let mut twister = Twister { state, index: N };
        twister.normalise();
        twister
    }

    /// Changes the first word so that the state is the state after a
    /// twist, as `normalize_state` of Boost. Boost does this after it
    /// seeds the twister.
    fn normalise(&mut self) {
        let upper = u32::MAX << R;
        let lower = !upper;
        let y = self.state[M - 1] ^ self.state[N - 1];
        let y = if y & (1 << 31) != 0 {
            ((y ^ A) << 1) | 1
        } else {
            y << 1
        };
        self.state[0] = (self.state[0] & upper) | (y & lower);
        if self.state.iter().all(|&word| word == 0) {
            self.state[0] = 1 << 31;
        }
    }

    /// Makes the next state from the current state.
    fn twist(&mut self) {
        let upper = u32::MAX << R;
        let lower = !upper;
        (0..N).for_each(|j| {
            let next = self.state[(j + 1) % N];
            let y = (self.state[j] & upper) | (next & lower);
            let mag = if next & 1 != 0 { A } else { 0 };
            self.state[j] = self.state[(j + M) % N] ^ (y >> 1) ^ mag;
        });
        self.index = 0;
    }

    /// Returns the next 32-bit output.
    pub(crate) fn next_u32(&mut self) -> u32 {
        if self.index == N {
            self.twist();
        }
        let mut z = self.state[self.index];
        self.index += 1;
        z ^= z >> 11;
        z ^= (z << 7) & 0x9d2c_5680;
        z ^= (z << 15) & 0xefc6_0000;
        z ^ (z >> 18)
    }

    /// Returns the next value of `boost::uniform_int<>(0, INT_MAX)` that
    /// uses this twister.
    ///
    /// The range of the twister has 2³² values and the range of the result
    /// has 2³¹. Boost divides the output of the twister by the size of a
    /// bucket, which is 2, and no output is rejected.
    pub(crate) fn next_uniform(&mut self) -> u32 {
        self.next_u32() >> 1
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The seeds and first values of RDKit's random source, from
    /// `tests/data/twister_rdkit.py`.
    const TABLE: &str = include_str!("../tests/data/twister_rdkit.tsv");

    #[test]
    fn the_first_value_agrees_with_rdkit_for_1000_seeds() {
        let pairs: Vec<(u64, u32)> = TABLE
            .lines()
            .filter(|line| !line.starts_with('#'))
            .map(|line| {
                let (code, value) = line.split_once('\t').unwrap();
                (code.parse().unwrap(), value.parse().unwrap())
            })
            .collect();
        assert_eq!(pairs.len(), 1000);
        // RDKit seeds the twister with the code converted to 32 bits.
        let wrong: Vec<_> = pairs
            .iter()
            .filter(|&&(code, value)| Twister::new(code as u32).next_uniform() != value)
            .collect();
        assert!(wrong.is_empty(), "{} seeds differ: {wrong:?}", wrong.len());
    }
}

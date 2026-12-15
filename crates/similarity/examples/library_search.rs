//! Measures the time of one query against 1 million fingerprints of 2048
//! bits. Run it in a release build:
//!
//! ```text
//! cargo run --release -p mm-similarity --example library_search
//! ```
//!
//! Each fingerprint has 50 bits from a fixed pseudo-random sequence, which
//! is near the bit count of ECFP4 for a drug-like molecule.

use std::time::Instant;

use mm_similarity::{BitFingerprint, Library, Measure};

const SIZE: u32 = 2048;
const COUNT: usize = 1_000_000;
const BITS: usize = 50;

/// Returns the next value of a xorshift sequence.
fn next(state: &mut u64) -> u64 {
    *state ^= *state << 13;
    *state ^= *state >> 7;
    *state ^= *state << 17;
    *state
}

fn fingerprint(state: &mut u64) -> BitFingerprint {
    let bits: Vec<u32> = (0..BITS)
        .map(|_| (next(state) % u64::from(SIZE)) as u32)
        .collect();
    BitFingerprint::from_bits(SIZE, bits).expect("each bit is less than the size")
}

fn main() {
    let mut state = 0x2545_f491_4f6c_dd1d;
    let start = Instant::now();
    let mut library = Library::new(SIZE).expect("the size is not 0");
    (0..COUNT).for_each(|_| {
        library
            .push(&fingerprint(&mut state))
            .expect("the sizes are equal");
    });
    println!("build: {:?} for {COUNT} fingerprints", start.elapsed());
    let query = fingerprint(&mut state);
    let runs = 10;
    let start = Instant::now();
    (0..runs).for_each(|_| {
        let similarities = library
            .similarities(&query, Measure::Tanimoto)
            .expect("the sizes are equal");
        assert_eq!(similarities.len(), COUNT);
    });
    println!("similarities: {:?} for each query", start.elapsed() / runs);
    let start = Instant::now();
    (0..runs).for_each(|_| {
        let best = library
            .best(&query, 10, Measure::Tanimoto)
            .expect("the sizes are equal");
        assert_eq!(best.len(), 10);
    });
    println!("best 10: {:?} for each query", start.elapsed() / runs);
}

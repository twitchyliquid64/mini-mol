//! The hash function of RDKit (`Code/RDGeneral/hash/hash.hpp`), which is a
//! copy of the hash of Boost with a 32-bit result.
//!
//! The hash of a 32-bit integer is the integer. The hash of a sequence
//! starts from 0 and combines each element with [`combine`].

/// Combines `value` into `seed`, as `hash_combine` of RDKit:
/// `seed ^= value + 0x9e3779b9 + (seed << 6) + (seed >> 2)`, with wrapping
/// arithmetic on 32 bits.
pub(crate) fn combine(seed: &mut u32, value: u32) {
    *seed ^= value
        .wrapping_add(0x9e37_79b9)
        .wrapping_add(*seed << 6)
        .wrapping_add(*seed >> 2);
}

/// Returns the hash of a sequence of 32-bit integers, as the hash of a
/// `std::vector<std::uint32_t>` in RDKit.
pub(crate) fn sequence(values: impl IntoIterator<Item = u32>) -> u32 {
    values.into_iter().fold(0, |mut seed, value| {
        combine(&mut seed, value);
        seed
    })
}

/// Returns the hash of a pair of 32-bit integers, as the hash of a
/// `std::pair` in RDKit.
pub(crate) fn pair(first: u32, second: u32) -> u32 {
    sequence([first, second])
}

#[cfg(test)]
mod tests {
    use super::*;

    // RDKit gives the code 2246733040 to methane in a Morgan fingerprint
    // of radius 0.

    #[test]
    fn combine_into_zero() {
        let mut seed = 0;
        combine(&mut seed, 6);
        assert_eq!(seed, 0x9e37_79bf);
    }

    #[test]
    fn the_hash_of_a_sequence_combines_from_zero() {
        assert_eq!(sequence([]), 0);
        assert_eq!(sequence([6]), 0x9e37_79bf);
        // The connectivity invariant of the carbon of methane: atomic
        // number 6, total degree 4, 4 hydrogens, charge 0, mass difference
        // 0.
        assert_eq!(sequence([6, 4, 4, 0, 0]), 2_246_733_040);
        assert_eq!(pair(1, 2), sequence([1, 2]));
    }
}

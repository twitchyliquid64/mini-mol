//! A bit vector with a fixed size, and its text forms.

use std::fmt::Write as _;

use crate::SimilarityError;

/// The number of bits in one word of a [`BitFingerprint`].
const WORD: u32 = u64::BITS;

/// A bit vector with a fixed size, as RDKit's `ExplicitBitVect`.
///
/// The bits are numbered from 0 to `size - 1`. Bit `i` is bit `i % 64` of
/// word `i / 64`. The bits of the last word that are not part of the
/// vector are always 0.
///
/// ```
/// use mm_similarity::BitFingerprint;
///
/// let fp = BitFingerprint::from_bits(16, [1, 3, 8])?;
/// assert_eq!(fp.count(), 3);
/// assert_eq!(fp.to_fps_hex(), "0a01");
/// assert_eq!(fp.ones().collect::<Vec<_>>(), [1, 3, 8]);
/// # Ok::<(), mm_similarity::SimilarityError>(())
/// ```
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct BitFingerprint {
    words: Box<[u64]>,
    size: u32,
}

impl BitFingerprint {
    /// Returns a fingerprint of `size` bits with no bit set.
    ///
    /// # Errors
    ///
    /// Returns [`SimilarityError::ZeroSize`] if `size` is 0.
    pub fn new(size: u32) -> Result<BitFingerprint, SimilarityError> {
        if size == 0 {
            return Err(SimilarityError::ZeroSize);
        }
        Ok(BitFingerprint {
            words: vec![0; size.div_ceil(WORD) as usize].into_boxed_slice(),
            size,
        })
    }

    /// Returns a fingerprint of `size` bits with each bit of `bits` set.
    ///
    /// # Errors
    ///
    /// Returns [`SimilarityError::ZeroSize`] if `size` is 0, and
    /// [`SimilarityError::BitOutOfRange`] if a bit is not less than `size`.
    pub fn from_bits(
        size: u32,
        bits: impl IntoIterator<Item = u32>,
    ) -> Result<BitFingerprint, SimilarityError> {
        bits.into_iter()
            .try_fold(BitFingerprint::new(size)?, |mut fp, bit| {
                fp.set(bit)?;
                Ok(fp)
            })
    }

    /// Returns the number of bits of the fingerprint, set or not.
    pub fn size(&self) -> u32 {
        self.size
    }

    /// Returns the words of the fingerprint. Bit `i` is bit `i % 64` of
    /// word `i / 64`.
    pub fn words(&self) -> &[u64] {
        &self.words
    }

    /// Sets bit `bit`.
    ///
    /// # Errors
    ///
    /// Returns [`SimilarityError::BitOutOfRange`] if `bit` is not less than
    /// the size.
    pub fn set(&mut self, bit: u32) -> Result<(), SimilarityError> {
        if bit >= self.size {
            return Err(SimilarityError::BitOutOfRange {
                bit,
                size: self.size,
            });
        }
        self.words[(bit / WORD) as usize] |= 1 << (bit % WORD);
        Ok(())
    }

    /// Returns whether bit `bit` is set. A bit that is not less than the
    /// size is not set.
    pub fn contains(&self, bit: u32) -> bool {
        bit < self.size && self.words[(bit / WORD) as usize] & (1 << (bit % WORD)) != 0
    }

    /// Returns the number of bits that are set.
    pub fn count(&self) -> u32 {
        self.words.iter().map(|word| word.count_ones()).sum()
    }

    /// Returns the number of bits that are set in both fingerprints.
    ///
    /// # Errors
    ///
    /// Returns [`SimilarityError::SizeMismatch`] if the sizes differ.
    pub fn count_common(&self, other: &BitFingerprint) -> Result<u32, SimilarityError> {
        if self.size != other.size {
            return Err(SimilarityError::SizeMismatch {
                left: self.size,
                right: other.size,
            });
        }
        Ok(common(&self.words, &other.words))
    }

    /// Returns the bits that are set, in increasing order.
    pub fn ones(&self) -> impl Iterator<Item = u32> + '_ {
        self.words.iter().zip(0..).flat_map(|(&word, index)| {
            std::iter::successors((word != 0).then_some(word), |rest| {
                let next = rest & (rest - 1);
                (next != 0).then_some(next)
            })
            .map(move |rest| index * WORD + rest.trailing_zeros())
        })
    }

    /// Returns the fingerprint folded by `factor`, as RDKit's
    /// `FoldFingerprint`. The result has `size / factor` bits. Bit `i` of
    /// the result is set if a bit `j` with `j % (size / factor) == i` is set.
    ///
    /// A fingerprint of size 2048 folded by 2 has the bits of the same
    /// fingerprint made with size 1024.
    ///
    /// # Errors
    ///
    /// Returns [`SimilarityError::FoldFactor`] if `factor` is 0 or does not
    /// divide the size.
    pub fn fold(&self, factor: u32) -> Result<BitFingerprint, SimilarityError> {
        if factor == 0 || !self.size.is_multiple_of(factor) {
            return Err(SimilarityError::FoldFactor {
                factor,
                size: self.size,
            });
        }
        let size = self.size / factor;
        BitFingerprint::from_bits(size, self.ones().map(|bit| bit % size))
    }

    /// Returns the bits that are set as decimal numbers separated by
    /// commas: `"1,3,8"`. An empty fingerprint gives an empty string.
    pub fn to_bit_list(&self) -> String {
        self.ones().fold(String::new(), |mut text, bit| {
            if !text.is_empty() {
                text.push(',');
            }
            write!(text, "{bit}").expect("writing to a String does not fail");
            text
        })
    }

    /// Reads a fingerprint of `size` bits from the bits that are set, as
    /// decimal numbers separated by commas or white space.
    ///
    /// # Errors
    ///
    /// Returns [`SimilarityError::ZeroSize`] if `size` is 0,
    /// [`SimilarityError::BadNumber`] if an item is not a number, and
    /// [`SimilarityError::BitOutOfRange`] if a bit is not less than `size`.
    pub fn from_bit_list(text: &str, size: u32) -> Result<BitFingerprint, SimilarityError> {
        let bits = text
            .split(|c: char| c == ',' || c.is_whitespace())
            .filter(|item| !item.is_empty())
            .map(|item| {
                item.parse::<u32>()
                    .map_err(|_| SimilarityError::BadNumber(item.to_owned()))
            })
            .collect::<Result<Vec<_>, _>>()?;
        BitFingerprint::from_bits(size, bits)
    }

    /// Returns the fingerprint as a string of `0` and `1`, one character
    /// for each bit, bit 0 first, as RDKit's `ToBitString`.
    pub fn to_bit_string(&self) -> String {
        (0..self.size)
            .map(|bit| if self.contains(bit) { '1' } else { '0' })
            .collect()
    }

    /// Reads a fingerprint from a string of `0` and `1`, bit 0 first. The
    /// size is the length of the string.
    ///
    /// # Errors
    ///
    /// Returns [`SimilarityError::ZeroSize`] if the string is empty, and
    /// [`SimilarityError::BadCharacter`] if a character is not `0` or `1`.
    pub fn from_bit_string(text: &str) -> Result<BitFingerprint, SimilarityError> {
        let size = u32::try_from(text.chars().count()).map_err(|_| SimilarityError::TooLong)?;
        text.chars()
            .zip(0..)
            .try_fold(BitFingerprint::new(size)?, |mut fp, (c, bit)| {
                match c {
                    '0' => {}
                    '1' => fp.set(bit)?,
                    _ => {
                        return Err(SimilarityError::BadCharacter {
                            character: c,
                            position: bit,
                        });
                    }
                }
                Ok(fp)
            })
    }

    /// Returns the fingerprint as the hex text of an FPS file, as RDKit's
    /// `BitVectToFPSText`.
    ///
    /// Each byte is two lowercase hex digits. Byte `k` holds bits `8k` to
    /// `8k + 7`, with bit `8k` as its least significant bit. The text has
    /// `2 * ceil(size / 8)` digits.
    pub fn to_fps_hex(&self) -> String {
        self.bytes().fold(String::new(), |mut text, byte| {
            write!(text, "{byte:02x}").expect("writing to a String does not fail");
            text
        })
    }

    /// Reads a fingerprint of `size` bits from the hex text of an FPS file.
    /// Upper case and lower case digits are both accepted.
    ///
    /// # Errors
    ///
    /// Returns [`SimilarityError::ZeroSize`] if `size` is 0,
    /// [`SimilarityError::BadLength`] if the text does not have
    /// `2 * ceil(size / 8)` digits, [`SimilarityError::BadCharacter`] if a
    /// character is not a hex digit, and [`SimilarityError::BitOutOfRange`]
    /// if the text sets a bit that is not less than `size`.
    pub fn from_fps_hex(text: &str, size: u32) -> Result<BitFingerprint, SimilarityError> {
        let fp = BitFingerprint::new(size)?;
        let expected = 2 * size.div_ceil(8) as usize;
        let found = text.chars().count();
        if found != expected {
            return Err(SimilarityError::BadLength { expected, found });
        }
        let digits = text
            .chars()
            .zip(0..)
            .map(|(c, position)| {
                c.to_digit(16).ok_or(SimilarityError::BadCharacter {
                    character: c,
                    position,
                })
            })
            .collect::<Result<Vec<_>, _>>()?;
        digits
            .as_chunks::<2>()
            .0
            .iter()
            .zip(0u32..)
            .try_fold(fp, |fp, (&[high, low], byte)| {
                let value = high << 4 | low;
                (0..8)
                    .filter(|bit| value & (1 << bit) != 0)
                    .try_fold(fp, |mut fp, bit| {
                        fp.set(byte * 8 + bit)?;
                        Ok(fp)
                    })
            })
    }

    /// Returns the bytes of the fingerprint. Byte `k` holds bits `8k` to
    /// `8k + 7`, with bit `8k` as its least significant bit.
    fn bytes(&self) -> impl Iterator<Item = u8> + '_ {
        self.words
            .iter()
            .flat_map(|word| word.to_le_bytes())
            .take(self.size.div_ceil(8) as usize)
    }
}

/// Returns the number of bits that are set in both word slices.
pub(crate) fn common(a: &[u64], b: &[u64]) -> u32 {
    a.iter().zip(b).map(|(x, y)| (x & y).count_ones()).sum()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_zero_size_is_an_error() {
        assert_eq!(BitFingerprint::new(0), Err(SimilarityError::ZeroSize));
    }

    #[test]
    fn a_bit_beyond_the_size_is_an_error() {
        assert_eq!(
            BitFingerprint::from_bits(10, [10]),
            Err(SimilarityError::BitOutOfRange { bit: 10, size: 10 })
        );
    }

    #[test]
    fn ones_gives_the_bits_in_order_across_words() {
        let fp = BitFingerprint::from_bits(200, [199, 0, 64, 63, 130]).unwrap();
        assert_eq!(fp.ones().collect::<Vec<_>>(), [0, 63, 64, 130, 199]);
        assert_eq!(fp.count(), 5);
        assert!(fp.contains(130));
        assert!(!fp.contains(131));
        assert!(!fp.contains(500));
    }

    #[test]
    fn fold_by_two_maps_each_bit_to_its_remainder() {
        let fp = BitFingerprint::from_bits(8, [1, 6, 7]).unwrap();
        let folded = fp.fold(2).unwrap();
        assert_eq!(folded.size(), 4);
        assert_eq!(folded.ones().collect::<Vec<_>>(), [1, 2, 3]);
        assert!(fp.fold(3).is_err());
        assert!(fp.fold(0).is_err());
    }

    #[test]
    fn the_text_forms_read_what_they_write() {
        let fp = BitFingerprint::from_bits(13, [0, 4, 9, 12]).unwrap();
        assert_eq!(fp.to_bit_string(), "1000100001001");
        assert_eq!(fp.to_fps_hex(), "1112");
        assert_eq!(fp.to_bit_list(), "0,4,9,12");
        assert_eq!(
            BitFingerprint::from_bit_string(&fp.to_bit_string()),
            Ok(fp.clone())
        );
        assert_eq!(
            BitFingerprint::from_fps_hex(&fp.to_fps_hex(), 13),
            Ok(fp.clone())
        );
        assert_eq!(BitFingerprint::from_fps_hex("1112", 13), Ok(fp.clone()));
        assert_eq!(BitFingerprint::from_bit_list("0, 4 9,12", 13), Ok(fp));
    }

    #[test]
    fn fps_hex_rejects_a_bit_beyond_the_size() {
        assert_eq!(
            BitFingerprint::from_fps_hex("0020", 13),
            Err(SimilarityError::BitOutOfRange { bit: 13, size: 13 })
        );
        assert!(matches!(
            BitFingerprint::from_fps_hex("00", 13),
            Err(SimilarityError::BadLength {
                expected: 4,
                found: 2
            })
        ));
        assert!(matches!(
            BitFingerprint::from_fps_hex("0g00", 13),
            Err(SimilarityError::BadCharacter {
                character: 'g',
                position: 1
            })
        ));
    }
}

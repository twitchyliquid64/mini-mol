//! The error type of the crate.

use thiserror::Error;

/// An error of a fingerprint operation.
#[derive(Debug, Clone, PartialEq, Error)]
pub enum SimilarityError {
    /// A fingerprint must have at least one bit.
    #[error("a fingerprint must have at least one bit")]
    ZeroSize,
    /// A bit or a code is not less than the size of the fingerprint.
    #[error("bit {bit} is not less than the size {size}")]
    BitOutOfRange {
        /// The bit or the code.
        bit: u32,
        /// The size of the fingerprint.
        size: u32,
    },
    /// Two bit fingerprints have different sizes.
    #[error("the fingerprints have different sizes: {left} and {right}")]
    SizeMismatch {
        /// The size of the first fingerprint.
        left: u32,
        /// The size of the second fingerprint.
        right: u32,
    },
    /// Two count fingerprints have different sizes, or one is folded and
    /// the other is not. `None` is a sparse fingerprint.
    #[error("the count fingerprints have different sizes: {left:?} and {right:?}")]
    CountSizeMismatch {
        /// The size of the first fingerprint.
        left: Option<u32>,
        /// The size of the second fingerprint.
        right: Option<u32>,
    },
    /// A sparse count fingerprint has no size, so it has no bit form.
    #[error("a sparse count fingerprint has no bit form: fold it first")]
    NotFolded,
    /// A fold factor must be at least 1 and divide the size.
    #[error("the fold factor {factor} does not divide the size {size}")]
    FoldFactor {
        /// The fold factor.
        factor: u32,
        /// The size of the fingerprint.
        size: u32,
    },
    /// A weight of a Tversky similarity is not in the range 0 to 1.
    #[error("a Tversky weight must be in the range 0 to 1, not {0}")]
    TverskyWeight(f64),
    /// An item of a bit list is not a decimal number.
    #[error("{0:?} is not a bit number")]
    BadNumber(String),
    /// A character of a text form is not a digit of that form.
    #[error("character {character:?} at position {position} is not a valid digit")]
    BadCharacter {
        /// The character.
        character: char,
        /// The position of the character, counted from 0.
        position: u32,
    },
    /// A text form does not have the length that the size requires.
    #[error("the text has {found} digits, but the size requires {expected}")]
    BadLength {
        /// The number of digits that the size requires.
        expected: usize,
        /// The number of digits of the text.
        found: usize,
    },
    /// A text form is longer than the largest size.
    #[error("the text is longer than the largest fingerprint size")]
    TooLong,
    /// A condensed matrix does not have one value for each pair of items.
    #[error("a condensed matrix of {items} items has {expected} values, not {found}")]
    MatrixLength {
        /// The number of items.
        items: usize,
        /// The number of values that the items require.
        expected: usize,
        /// The number of values.
        found: usize,
    },
    /// An item index is not less than the number of items.
    #[error("item {index} is not less than the number of items {len}")]
    ItemOutOfRange {
        /// The index.
        index: usize,
        /// The number of items.
        len: usize,
    },
    /// A selection asks for more items than there are.
    #[error("cannot pick {pick} items from {len}")]
    TooManyPicks {
        /// The number of items to pick.
        pick: usize,
        /// The number of items.
        len: usize,
    },
    /// A list of first picks has an item twice.
    #[error("item {0} is twice in the first picks")]
    DuplicatePick(usize),
}

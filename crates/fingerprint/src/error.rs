//! The error type of the crate.

use mm_similarity::SimilarityError;
use thiserror::Error;

/// An error of the options of a fingerprint generator.
///
/// A generator checks its options when it is made. After that, it does not
/// fail.
#[derive(Debug, Clone, PartialEq, Error)]
pub enum FingerprintError {
    /// A fingerprint must have at least one bit.
    #[error("a fingerprint must have at least one bit")]
    ZeroSize,
    /// Each feature must set at least one bit.
    #[error("each feature must set at least one bit")]
    ZeroBitsPerFeature,
    /// The count simulation needs at least one bound.
    #[error("the count simulation needs at least one bound")]
    NoCountBounds,
    /// The count simulation has at least as many bounds as the size.
    #[error("the count simulation has {bounds} bounds, which is not less than the size {size}")]
    CountBoundsSize {
        /// The number of bounds.
        bounds: usize,
        /// The size of the fingerprint.
        size: u32,
    },
    /// The feature invariants have more patterns than an invariant has
    /// bits.
    #[error("{0} feature patterns: an invariant has bits for 32 only")]
    TooManyFeatures(usize),
    /// A feature pattern is not valid SMARTS.
    #[error("the feature pattern {smarts:?} is not valid SMARTS")]
    Pattern {
        /// The pattern.
        smarts: String,
        /// The error of the SMARTS parser.
        source: mm_parse::smarts::Error,
    },
    /// The distances of an atom pair fingerprint are not valid: the
    /// smallest is larger than the largest, or the largest is more than 30.
    #[error("the distances {min} to {max} are not valid: the largest distance is 30")]
    Distances {
        /// The smallest distance.
        min: u32,
        /// The largest distance.
        max: u32,
    },
    /// A topological torsion has fewer than 2 atoms, or too many atoms for
    /// its code to fit in 64 bits.
    #[error("a torsion of {0} atoms is not valid: the range is 2 to 7")]
    TorsionAtoms(u32),
    /// The path lengths of a path fingerprint are not valid: the smallest
    /// is 0, or larger than the largest.
    #[error("the path lengths {min} to {max} are not valid: the smallest length is 1")]
    PathLengths {
        /// The smallest number of bonds.
        min: u32,
        /// The largest number of bonds.
        max: u32,
    },
    /// An error of the fingerprint types.
    #[error(transparent)]
    Similarity(#[from] SimilarityError),
}

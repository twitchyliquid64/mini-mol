//! The error type of the crate.

use thiserror::Error;

/// An error of a fingerprint operation.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum SimilarityError {
    /// A fingerprint must have at least one bit.
    #[error("a fingerprint must have at least one bit")]
    ZeroSize,
}

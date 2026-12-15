//! The error type of the crate.

use mm_similarity::SimilarityError;
use thiserror::Error;

/// An error of a fingerprint calculation.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum FingerprintError {
    /// An error of the fingerprint types.
    #[error(transparent)]
    Similarity(#[from] SimilarityError),
}

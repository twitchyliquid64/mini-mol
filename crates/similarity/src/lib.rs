//! Fingerprint types, the similarity between two fingerprints, and the bulk
//! operations on many fingerprints.
//!
//! This crate uses no chemistry. `mm-fingerprint` calculates the
//! fingerprints of a molecule and exports the types of this crate again.

mod error;

pub use error::SimilarityError;

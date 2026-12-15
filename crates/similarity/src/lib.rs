//! Fingerprint types, the similarity between two fingerprints, and the bulk
//! operations on many fingerprints.
//!
//! This crate uses no chemistry. `mm-fingerprint` calculates the
//! fingerprints of a molecule and exports the types of this crate again.
//!
//! - [`BitFingerprint`] is a bit vector with a fixed size, as RDKit's
//!   `ExplicitBitVect`. It reads and writes the list of the bits that are
//!   set, the string of `0` and `1`, and the hex text of FPS files.
//! - [`CountFingerprint`] is a count for each code, as RDKit's
//!   `SparseIntVect`, folded to a size or not.
//! - [`Measure`] is Tanimoto, Dice or Tversky. The results agree with
//!   RDKit's `DataStructs` functions, also for empty fingerprints.
//!
//! ```
//! use mm_similarity::{BitFingerprint, Measure, tanimoto};
//!
//! let a = BitFingerprint::from_fps_hex("0f00", 16)?;
//! let b = BitFingerprint::from_bits(16, [2, 3, 4])?;
//! assert_eq!(tanimoto(&a, &b)?, 2.0 / 5.0);
//! assert_eq!(Measure::Dice.bits(&a, &b)?, 4.0 / 7.0);
//! # Ok::<(), mm_similarity::SimilarityError>(())
//! ```

mod bits;
mod cluster;
mod counts;
mod error;
mod library;
mod measure;

pub use bits::BitFingerprint;
pub use cluster::{Cluster, CondensedMatrix, Reordering, butina, max_min};
pub use counts::CountFingerprint;
pub use error::SimilarityError;
pub use library::{Hit, Library};
pub use measure::{
    Measure, Tversky, count_dice, count_tanimoto, count_tversky, dice, tanimoto, tversky,
};

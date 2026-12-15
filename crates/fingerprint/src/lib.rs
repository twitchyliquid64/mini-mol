//! The fingerprints of RDKit: Morgan (ECFP and FCFP), atom pairs,
//! topological torsions, MACCS keys and the RDKit path fingerprint.
//!
//! A bit that this crate sets is the bit that RDKit 2026.09.3 sets for the
//! same molecule, where the aromaticity models of the two programs agree.
//! The fingerprint types and the similarity functions are those of
//! `mm-similarity`, which this crate exports again.

mod error;

pub use error::FingerprintError;
pub use mm_similarity::*;

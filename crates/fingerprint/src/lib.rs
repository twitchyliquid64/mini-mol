//! The fingerprints of RDKit: Morgan (ECFP and FCFP), atom pairs,
//! topological torsions, MACCS keys and the RDKit path fingerprint.
//!
//! A bit that this crate sets is the bit that RDKit 2026.09.3 sets for the
//! same molecule, where the aromaticity models of the two programs agree.
//! The fingerprint types and the similarity functions are those of
//! `mm-similarity`, which this crate exports again.
//!
//! The generators follow RDKit's `rdFingerprintGenerator`. Each kind of
//! fingerprint makes a list of environments, each with a code. One shared
//! function makes the result from the codes: it takes each code modulo the
//! size, adds the extra bits of each feature, and applies the count
//! simulation.
//!
//! - [`Prepared`] is a molecule that is ready for every generator.
//! - Each generator ([`Morgan`]) is made from its options and checks them.
//!   It then does not fail. It has `bits`, `counts` (folded),
//!   `sparse_counts` (not folded) and `explain` (the bits with the
//!   environments that set each bit, as [`BitInfo`]).
//!
//! ```
//! use mm_fingerprint::{Morgan, MorganOptions, Prepared, tanimoto};
//!
//! let morgan = Morgan::new(MorganOptions::ecfp4())?;
//! let fingerprint = |smiles: &str| -> Result<_, Box<dyn std::error::Error>> {
//!     let molecule = mm_parse::smiles::parse(smiles)?.into_molecule();
//!     Ok(morgan.bits(&Prepared::new(&molecule)?))
//! };
//! let similarity = tanimoto(&fingerprint("CCO")?, &fingerprint("CCN")?)?;
//! assert!((similarity - 1.0 / 3.0).abs() < 1e-12);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

mod data;
mod error;
mod features;
mod generator;
mod hash;
mod kind;
mod maccs;
mod morgan;
mod pairs;
mod paths;
mod prepared;
mod random;
mod result;
mod subgraphs;

pub use error::FingerprintError;
pub use features::FeatureDefinitions;
pub use kind::{Generator, Kind};
pub use maccs::{MACCS_SIZE, maccs};
pub use mm_similarity::*;
pub use morgan::{Invariants, Morgan, MorganOptions};
pub use pairs::{AtomPairOptions, AtomPairs, TorsionOptions, Torsions, atom_codes};
pub use paths::{PathOptions, Paths};
pub use prepared::Prepared;
pub use result::{BitInfo, CountBounds, Environment};

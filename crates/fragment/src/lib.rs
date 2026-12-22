//! Parts of a molecule: its scaffold and its framework.
//!
//! - [`murcko_scaffold`] returns the Murcko scaffold of a molecule: its
//!   rings and the chains that join them, without the side chains.
//! - [`generic_framework`] returns a molecule with each atom changed to
//!   carbon and each bond changed to a single bond.
//!
//! The results agree with RDKit's `MurckoScaffold.GetScaffoldForMol` and
//! `MurckoScaffold.MakeScaffoldGeneric`.
//!
//! ```
//! use mm_fragment::{generic_framework, murcko_scaffold};
//! use mm_parse::smiles;
//!
//! // Paracetamol has one ring and two side chains.
//! let paracetamol = smiles::molecule("CC(=O)Nc1ccc(O)cc1")?;
//! let scaffold = murcko_scaffold(&paracetamol);
//! assert_eq!(smiles::write_canonical(scaffold.molecule()), "c1ccccc1");
//!
//! let framework = generic_framework(scaffold.molecule())?;
//! assert_eq!(smiles::write_canonical(&framework), "C1CCCCC1");
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

mod scaffold;

pub use scaffold::{FrameworkError, Scaffold, generic_framework, murcko_scaffold};

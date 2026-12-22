//! Parts of a molecule: its scaffold and its framework.
//!
//! - [`murcko_scaffold`] returns the Murcko scaffold of a molecule: its
//!   rings and the chains that join them, without the side chains.
//! - [`generic_framework`] returns a molecule with each atom changed to
//!   carbon and each bond changed to a single bond.
//!
//! - [`replace_core`] removes a core from a molecule and returns the side
//!   chains. [`replace_side_chains`] removes the side chains and returns
//!   the core. Each puts a wildcard atom with a label, such as `[1*]`, at
//!   each attachment point.
//!
//! - [`recap`] cuts a molecule into its RECAP fragments: it cuts the bonds
//!   that common reactions make, such as the bond of an amide.
//!
//! - [`brics`] cuts a molecule into its BRICS fragments. The label of
//!   each wildcard atom gives the kind of atom that was at the cut, so the
//!   fragments can be joined again.
//!
//! - [`decompose_r_groups`] finds one core in each molecule of a series
//!   and returns a table of the substituents: the R groups.
//!
//! The results agree with RDKit's `MurckoScaffold.GetScaffoldForMol`,
//! `MurckoScaffold.MakeScaffoldGeneric`, `ReplaceCore`,
//! `ReplaceSidechains`, `Recap.RecapDecompose` and
//! `BRICS.BRICSDecompose`. The documentation of each function lists the
//! differences.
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

mod brics;
mod build;
mod data;
mod recap;
mod replace;
mod rgroup;
mod scaffold;

pub use brics::{BricsOptions, brics};
pub use recap::{Recap, RecapOptions, recap};
pub use replace::{replace_core, replace_side_chains};
pub use rgroup::{RGroupError, RGroupOptions, RGroupRow, RGroups, decompose_r_groups};
pub use scaffold::{FrameworkError, Scaffold, generic_framework, murcko_scaffold};

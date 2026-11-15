//! Readers for the file formats molecules are written in.
//!
//! - [`cif`]: the CIF format, as tables of values, with no chemistry in it.
//! - [`ccd`]: the PDB's Chemical Component Dictionary, read from CIF into
//!   [`mm_core::Molecule`]s.
//! - [`smiles`]: SMILES strings, such as `CCO` and `c1ccccc1`, read and
//!   written.

pub mod ccd;
pub mod cif;
pub mod smiles;

/// Runs the README's examples as tests.
#[cfg(doctest)]
#[doc = include_str!("../../../README.md")]
struct Readme;

//! Readers for the file formats molecules are written in.
//!
//! - [`cif`]: the CIF format, as tables of values, with no chemistry in it.
//! - [`ccd`]: the PDB's Chemical Component Dictionary, read from CIF into
//!   [`mm_core::Molecule`]s.

pub mod ccd;
pub mod cif;

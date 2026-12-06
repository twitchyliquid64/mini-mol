//! Parsers for molecular file formats, and a SMILES writer.
//!
//! - [`cif`]: the CIF format, parsed into tables of values with no
//!   chemical interpretation.
//! - [`ccd`]: the PDB Chemical Component Dictionary, parsed from CIF into
//!   [`mm_core::Molecule`]s.
//! - [`mmcif`]: mmCIF structure files, parsed into atom rows and the
//!   connections that the file records. The `mm-structure` crate builds
//!   molecules from them.
//! - [`smiles`]: SMILES strings, such as `CCO` and `c1ccccc1`, parsed and
//!   written.

pub mod ccd;
pub mod cif;
pub mod mmcif;
pub mod smiles;

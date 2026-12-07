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
//! - [`smarts`]: SMARTS patterns, such as `[OX2H][CX4]`, parsed into
//!   [`mm_query::Query`]s for substructure search.

pub mod ccd;
pub mod cif;
pub mod mmcif;
pub mod smarts;
pub mod smiles;

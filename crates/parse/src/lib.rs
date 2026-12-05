//! Readers for the file formats molecules are written in.
//!
//! - [`cif`]: the CIF format, as tables of values, with no chemistry in it.
//! - [`ccd`]: the PDB's Chemical Component Dictionary, read from CIF into
//!   [`mm_core::Molecule`]s.
//! - [`mmcif`]: mmCIF files of structures, as rows of atoms and the joins
//!   the file states. The `mm-structure` crate makes molecules of them.
//! - [`smiles`]: SMILES strings, such as `CCO` and `c1ccccc1`, read and
//!   written.

pub mod ccd;
pub mod cif;
pub mod mmcif;
pub mod smiles;

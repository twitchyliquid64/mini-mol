//! Parsers for molecular file formats, and a SMILES writer.
//!
//! - [`cif`]: the CIF format, parsed into tables of values with no
//!   chemical interpretation.
//! - [`ccd`]: the PDB Chemical Component Dictionary, parsed from CIF into
//!   [`mm_core::Molecule`]s.
//! - [`mmcif`]: mmCIF structure files, parsed into atom rows and the
//!   connections that the file records. The `mm_bio::structure` module
//!   builds molecules from them.
//! - [`molfile`]: MDL Molfiles (V2000), read and written, with 2D or
//!   3D coordinates.
//! - [`sdf`]: SDF files, a sequence of Molfiles with data fields, read
//!   and written.
//! - [`smiles`]: SMILES strings, such as `CCO` and `c1ccccc1`, parsed and
//!   written, and reaction SMILES, such as `CO.Br>>CBr.O`, parsed into a
//!   SMILES for each part.
//! - [`smarts`]: SMARTS patterns, such as `[OX2H][CX4]`, parsed into
//!   [`mm_query::Query`]s for substructure search, and reaction SMARTS,
//!   such as `[C:1]Cl>>[C:1]Br`, parsed into a query for each template.
//! - [`xyz`]: XYZ files, elements and 3D positions with no bonds, read
//!   and written.

pub mod ccd;
pub mod cif;
pub mod mmcif;
pub mod molfile;
pub mod sdf;
pub mod smarts;
pub mod smiles;
pub mod xyz;

/// Formats a parse error for display: the message, the input on the next
/// line, and a caret under the character at byte `offset`.
///
/// The caret is positioned by characters and not by bytes, so it is also
/// correct after non-ASCII text. An offset past the end, or inside a
/// character, points to the end.
fn pointed(message: &impl std::fmt::Display, offset: usize, input: &str) -> String {
    let before = input.get(..offset).unwrap_or(input);
    let column = before.chars().count();
    format!("{message}\n  {input}\n  {}^", " ".repeat(column))
}

#[cfg(test)]
mod tests {
    use super::pointed;

    #[test]
    fn the_caret_counts_characters_and_not_bytes() {
        // `é` has two bytes, so byte 3 is the start of the second `C`.
        assert_eq!(pointed(&"error", 3, "éCC"), "error\n  éCC\n    ^");
    }

    #[test]
    fn an_offset_inside_a_character_points_to_the_end() {
        assert_eq!(pointed(&"error", 1, "éC"), "error\n  éC\n    ^");
    }
}

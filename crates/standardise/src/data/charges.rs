//! The patterns and tables of [`uncharge`](crate::uncharge) and of the
//! charge corrections of [`reionise`](crate::reionise).
//!
//! Copied from RDKit 2026.09.3 (tag `Release_2026_09_3`,
//! <https://github.com/rdkit/rdkit>):
//!
//! - `Code/GraphMol/MolStandardize/Charge.cpp`: the charge corrections and
//!   the patterns of the `Uncharger`. Copyright (C) 2018-2021 Susan H.
//!   Leung and other RDKit contributors.
//! - `Code/GraphMol/Atom.cpp`: the table of `isEarlyAtom`. Copyright (C)
//!   2001-2024 Greg Landrum and other RDKit contributors.
//!
//! These files are part of the RDKit. BSD 3-Clause licence.

/// The charge corrections: the SMARTS pattern of an atom that is written
/// with no charge, and the charge that it gets.
pub(crate) const CHARGE_CORRECTIONS: &[(&str, i8)] = &[
    ("[Li,Na,K;X0+0]", 1),
    ("[Mg,Ca;X0+0]", 2),
    ("[Cl;X0+0]", -1),
];

/// A positive atom with a hydrogen. It has no negative neighbour, or it
/// has two or more negative neighbours.
pub(crate) const POSITIVE_WITH_HYDROGEN: &str = "[+,+2,+3,+4;!h0;!$(*~[-]),$(*(~[-])~[-])]";

/// A positive atom with no hydrogen and no negative neighbour.
pub(crate) const POSITIVE_WITHOUT_HYDROGEN: &str = "[+,+2,+3,+4;h0;!$(*~[-])]";

/// A negative atom with no positive neighbour.
pub(crate) const NEGATIVE: &str = "[-!$(*~[+,+2,+3,+4])]";

/// The negative atom of the anion of an acid.
pub(crate) const NEGATIVE_ACID: &str = concat!(
    // Carboxylate, carbonate, sulfite and sulfate, and their thio
    // analogues. The pattern also matches some less common structures.
    "[$([O,S;-][C,S;+0]=[O,S]),",
    // Phosphite, phosphate and nitrate, and their thio analogues.
    "$([O,S;-][N,P;+](=[O,S])[O,S;-]),",
    // Halite, halate and perhalate.
    "$([O-][Cl,Br,I;+,+2,+3][O-]),",
    // The tetrazole anion.
    "$([n-]1nnnc1),$([n-]1ncnn1)]",
);

/// The atomic numbers of the elements that RDKit calls early: the
/// elements to the left of carbon in the periodic table, and some heavier
/// elements that RDKit treats in the same way.
///
/// An early atom has fewer valence electrons than bonding orbitals. A
/// negative charge therefore increases the number of bonds that it forms,
/// and a positive charge decreases it. For the other elements the effect
/// of a charge is the opposite.
pub(crate) const EARLY_ATOMS: &[u8] = &[
    3, 4, 5, 11, 12, 13, 19, 20, 21, 22, 30, 31, 32, 37, 38, 39, 40, 41, 48, 49, 50, 51, 55, 56,
    57, 58, 59, 60, 61, 72, 73, 80, 81, 82, 83, 87, 88, 89, 90, 91, 92, 93, 104, 105, 106, 107,
    108, 109, 110, 111, 112, 113, 114, 115, 116, 117, 118,
];

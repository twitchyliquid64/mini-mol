//! The names of the atoms of a residue or a nucleotide, in the PDB
//! convention: `CA`, `OG`, `C5'`, `N9`.
//!
//! A name is a value of [`AminoAtom`] or [`NucleotideAtom`].
//! [`Residue::atom`](crate::Residue::atom) and
//! [`Nucleotide::atom`](crate::Nucleotide::atom) return the atom that has
//! a given name. To parse a name from text, use `from_name`. Both types
//! can be the label of a [`Locants`](mm_core::Locants), which is how a
//! residue or nucleotide stores its atom names.

use std::fmt;

macro_rules! atom_names {
    ($(#[$meta:meta])* $name:ident { $($variant:ident = $text:literal,)* }) => {
        $(#[$meta])*
        #[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
        pub enum $name {
            $($variant,)*
        }

        impl $name {
            /// Every name, in declaration order.
            pub const ALL: &[$name] = &[$($name::$variant,)*];

            /// Returns the name in the PDB convention.
            pub const fn name(self) -> &'static str {
                match self {
                    $($name::$variant => $text,)*
                }
            }

            /// Parses a name from text. The comparison ignores ASCII case.
            /// If no name matches, returns `None`.
            pub fn from_name(name: &str) -> Option<$name> {
                Self::ALL
                    .iter()
                    .copied()
                    .find(|atom| atom.name().eq_ignore_ascii_case(name))
            }
        }

        impl mm_core::Label for $name {
            type View<'a> = $name;

            fn view(&self) -> $name {
                *self
            }
        }

        impl fmt::Display for $name {
            fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                f.pad(self.name())
            }
        }
    };
}

atom_names! {
    /// The name of a non-hydrogen atom of an amino acid residue.
    ///
    /// The backbone atoms are `N`, `CA`, `C` and `O`. `OXT` is the
    /// hydroxyl oxygen of a free acid. The name of a side chain atom is
    /// its element symbol, then a letter for its distance from the α
    /// carbon (B, G, D, E, Z, H for β to η). A number follows if two atoms
    /// are at the same distance.
    AminoAtom {
        N = "N",
        CA = "CA",
        C = "C",
        O = "O",
        OXT = "OXT",
        CB = "CB",
        CG = "CG",
        CG1 = "CG1",
        CG2 = "CG2",
        CD = "CD",
        CD1 = "CD1",
        CD2 = "CD2",
        CE = "CE",
        CE1 = "CE1",
        CE2 = "CE2",
        CE3 = "CE3",
        CZ = "CZ",
        CZ2 = "CZ2",
        CZ3 = "CZ3",
        CH2 = "CH2",
        ND1 = "ND1",
        ND2 = "ND2",
        NE = "NE",
        NE1 = "NE1",
        NE2 = "NE2",
        NH1 = "NH1",
        NH2 = "NH2",
        NZ = "NZ",
        OD1 = "OD1",
        OD2 = "OD2",
        OE1 = "OE1",
        OE2 = "OE2",
        OG = "OG",
        OG1 = "OG1",
        OH = "OH",
        SD = "SD",
        SG = "SG",
    }
}

atom_names! {
    /// The name of a non-hydrogen atom of a nucleotide.
    ///
    /// The names of the sugar atoms have a prime: `C1'` to `C5'`, and the
    /// oxygens on them. The phosphorus on the 5′ oxygen is `P`. The
    /// phosphate oxygens that are bonded to no other atom are `OP1` to
    /// `OP3`. The base atoms are numbered round the rings. A substituent
    /// atom on a ring has the number of the ring atom that it is bonded
    /// to, except the methyl carbon of thymine, which is `C7`.
    NucleotideAtom {
        P = "P",
        OP1 = "OP1",
        OP2 = "OP2",
        OP3 = "OP3",
        O5Prime = "O5'",
        C5Prime = "C5'",
        C4Prime = "C4'",
        O4Prime = "O4'",
        C3Prime = "C3'",
        O3Prime = "O3'",
        C2Prime = "C2'",
        O2Prime = "O2'",
        C1Prime = "C1'",
        N1 = "N1",
        C2 = "C2",
        N3 = "N3",
        C4 = "C4",
        C5 = "C5",
        C6 = "C6",
        N7 = "N7",
        C8 = "C8",
        N9 = "N9",
        N2 = "N2",
        N4 = "N4",
        N6 = "N6",
        O2 = "O2",
        O4 = "O4",
        O6 = "O6",
        C7 = "C7",
    }
}

//! The terms of [`tautomer_score`](crate::tautomer_score).
//!
//! Copied from `Code/GraphMol/MolStandardize/Tautomer.cpp` of RDKit
//! 2026.09.3 (tag `Release_2026_09_3`, <https://github.com/rdkit/rdkit>):
//! the list in `getDefaultTautomerScoreSubstructs`, and the numbers of
//! `scoreRings` and `scoreHeteroHs`. The order, the names and the patterns
//! are those of RDKit.
//!
//! Copyright (C) 2018-2021 Susan H. Leung and other RDKit contributors.
//! This file is part of the RDKit. BSD 3-Clause licence.

/// One term of the score: each match of the pattern adds `score`.
#[derive(Debug)]
pub(crate) struct Term {
    pub(crate) name: &'static str,
    /// The pattern, as SMARTS.
    pub(crate) pattern: &'static str,
    pub(crate) score: i32,
}

/// The terms for substructures, in the order of RDKit.
#[rustfmt::skip]
pub(crate) const TERMS: &[Term] = &[
    Term { name: "benzoquinone", pattern: "[#6]1([#6]=[#6][#6]([#6]=[#6]1)=,:[N,S,O])=,:[N,S,O]", score: 25 },
    Term { name: "oxim", pattern: "[#6]=[N][OH]", score: 4 },
    Term { name: "C=O", pattern: "[#6]=,:[#8]", score: 2 },
    Term { name: "N=O", pattern: "[#7]=,:[#8]", score: 2 },
    Term { name: "P=O", pattern: "[#15]=,:[#8]", score: 2 },
    Term { name: "C=hetero", pattern: "[C]=[!#1;!#6]", score: 1 },
    Term { name: "C(=hetero)-hetero", pattern: "[C](=[!#1;!#6])[!#1;!#6]", score: 2 },
    Term { name: "aromatic C = exocyclic N", pattern: "[c]=!@[N]", score: -1 },
    Term { name: "methyl", pattern: "[CX4H3]", score: 1 },
    Term { name: "guanidine terminal=N", pattern: "[#7]C(=[NR0])[#7H0]", score: 1 },
    Term { name: "guanidine endocyclic=N", pattern: "[#7;R][#6;R]([N])=[#7;R]", score: 2 },
    Term { name: "aci-nitro", pattern: "[#6]=[N+]([O-])[OH]", score: -4 },
];

/// The score of a ring in which every bond is aromatic.
pub(crate) const AROMATIC_RING: i32 = 100;

/// The additional score of such a ring if every atom is carbon.
pub(crate) const CARBON_RING: i32 = 150;

/// The score of each hydrogen on phosphorus, sulfur, selenium or
/// tellurium.
pub(crate) const HETERO_HYDROGEN: i32 = -1;

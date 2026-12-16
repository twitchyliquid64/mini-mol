//! Hydrogen bond donors and acceptors, and rotatable bonds.

use std::sync::LazyLock;

use mm_core::Element;
use mm_query::{MatchOptions, Query};

use crate::Descriptors;
use crate::data::lipinski;

/// Parses a SMARTS pattern of a table that RDKit defines.
pub(crate) fn pattern(smarts: &str) -> Query {
    mm_parse::smarts::parse(smarts)
        .unwrap_or_else(|e| panic!("a SMARTS pattern of RDKit: {}", e.pointed(smarts)))
}

static DONOR: LazyLock<Query> = LazyLock::new(|| pattern(lipinski::DONOR));
static ACCEPTOR: LazyLock<Query> = LazyLock::new(|| pattern(lipinski::ACCEPTOR));
static ROTATABLE: LazyLock<Query> = LazyLock::new(|| pattern(lipinski::ROTATABLE_STRICT));

impl Descriptors {
    /// Returns the number of hydrogen bond donors, as RDKit's
    /// `CalcNumHBD`: the atoms that match RDKit's donor pattern. These are
    /// an N–H, an O–H, an S–H and an aromatic N–H, each neutral, and an
    /// N⁺–H with four bonds.
    pub fn hbond_donors(&self) -> usize {
        self.count_matches(&DONOR)
    }

    /// Returns the number of hydrogen bond acceptors, as RDKit's
    /// `CalcNumHBA`: the atoms that match RDKit's acceptor pattern. These
    /// include an ether or carbonyl oxygen, a hydroxyl oxygen that is not
    /// part of an acid, an anionic oxygen or sulfur, an amine nitrogen
    /// that is not an amide nitrogen, and an aromatic nitrogen with no
    /// hydrogen.
    pub fn hbond_acceptors(&self) -> usize {
        self.count_matches(&ACCEPTOR)
    }

    /// Returns the number of hydrogens on nitrogen and oxygen atoms, as
    /// RDKit's `NHOHCount` (`CalcNumLipinskiHBD`). This is the donor count
    /// of Lipinski's rule of five.
    pub fn lipinski_donors(&self) -> usize {
        self.molecule
            .atoms()
            .filter(|atom| matches!(atom.element(), Some(Element::Nitrogen | Element::Oxygen)))
            .map(|atom| atom.hydrogen_count())
            .sum()
    }

    /// Returns the number of nitrogen and oxygen atoms, as RDKit's
    /// `NOCount` (`CalcNumLipinskiHBA`). This is the acceptor count of
    /// Lipinski's rule of five.
    pub fn lipinski_acceptors(&self) -> usize {
        self.molecule
            .atoms()
            .filter(|atom| matches!(atom.element(), Some(Element::Nitrogen | Element::Oxygen)))
            .count()
    }

    /// Returns the number of limits of Lipinski's rule of five that the
    /// molecule exceeds, from 0 to 4. RDKit has no such function. The
    /// limits are:
    ///
    /// - a molecular weight above 500 ([`molecular_weight`](Self::molecular_weight));
    /// - a log P above 5 ([`crippen_log_p`](Self::crippen_log_p));
    /// - more than 5 donors ([`lipinski_donors`](Self::lipinski_donors));
    /// - more than 10 acceptors ([`lipinski_acceptors`](Self::lipinski_acceptors)).
    ///
    /// An unknown molecular weight does not count as a violation.
    pub fn lipinski_violations(&self) -> usize {
        [
            self.molecular_weight().is_some_and(|weight| weight > 500.0),
            self.crippen_log_p() > 5.0,
            self.lipinski_donors() > 5,
            self.lipinski_acceptors() > 10,
        ]
        .into_iter()
        .filter(|&broken| broken)
        .count()
    }

    /// Returns the number of rotatable bonds, as RDKit's
    /// `CalcNumRotatableBonds` with the strict definition.
    ///
    /// A rotatable bond is a single bond that is not in a ring, between two
    /// atoms that each have another neighbour that is not hydrogen. The
    /// strict definition also excludes a bond to an atom with a triple
    /// bond, to a CF₃, CCl₃, CBr₃, tert-butyl or methyl group, and the C–N
    /// bond of an amide, a thioamide and an amidine.
    pub fn rotatable_bonds(&self) -> usize {
        self.count_matches(&ROTATABLE)
    }

    /// Returns the number of matches of `query`, with one match for each
    /// set of atoms, as RDKit counts them.
    pub(crate) fn count_matches(&self, query: &Query) -> usize {
        query
            .matches(&self.target(), MatchOptions::default())
            .count()
    }
}

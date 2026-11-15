//! Bonds: the edges between atoms in a molecule.

use crate::molecule::AtomId;

/// How many electron pairs a bond shares.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum BondOrder {
    Single,
    Double,
    Triple,
}

impl BondOrder {
    /// What the bond adds to each of its atoms' bond sum, the total compared
    /// against [`Element::normal_valences`](crate::Element::normal_valences).
    pub const fn valence(self) -> u8 {
        match self {
            BondOrder::Single => 1,
            BondOrder::Double => 2,
            BondOrder::Triple => 3,
        }
    }
}

/// A bond between two atoms of one molecule.
///
/// The atoms are kept in the order the bond was added, not sorted: stereo
/// notation such as SMILES's `/` and `\` depends on which end a bond was written
/// from. Two bonds joining the same pair of atoms are the same bond whichever
/// way round they were written, and a molecule holds at most one.
///
/// Built only by [`MoleculeBuilder::add_bond`](crate::MoleculeBuilder::add_bond),
/// which checks both atoms belong to the molecule.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Bond {
    pub(crate) a: AtomId,
    pub(crate) b: AtomId,
    pub(crate) order: BondOrder,
}

impl Bond {
    /// The two atoms, in the order the bond was added.
    pub const fn atoms(&self) -> (AtomId, AtomId) {
        (self.a, self.b)
    }

    pub const fn order(&self) -> BondOrder {
        self.order
    }

    /// The atom at the other end from `atom`, or `None` if `atom` is not on
    /// this bond.
    pub fn other(&self, atom: AtomId) -> Option<AtomId> {
        if atom == self.a {
            Some(self.b)
        } else if atom == self.b {
            Some(self.a)
        } else {
            None
        }
    }

    /// Whether this bond joins `x` and `y`, either way round.
    pub fn joins(&self, x: AtomId, y: AtomId) -> bool {
        (self.a, self.b) == (x, y) || (self.a, self.b) == (y, x)
    }
}

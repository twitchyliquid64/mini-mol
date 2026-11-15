//! Bonds: the edges between atoms in a molecule.

use crate::molecule::AtomId;
use crate::stereo::BondStereo;

/// Names one bond of a [`Molecule`](crate::Molecule), the way [`AtomId`]
/// names an atom: only the molecule hands them out, and one is meaningful
/// only for the molecule it came from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct BondId(pub(crate) u32);

impl BondId {
    /// The bond's position in [`Molecule::bonds`](crate::Molecule::bonds),
    /// counting from 0 in the order the bonds were added.
    pub const fn index(self) -> usize {
        self.0 as usize
    }
}

/// How many electron pairs a bond shares.
///
/// There is no aromatic order. An aromatic ring is held in a Kekulé form,
/// alternating single and double bonds, so every bond sum is a whole number;
/// that a bond is aromatic is recorded separately, by [`Bond::is_aromatic`].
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
/// Built only by [`MoleculeBuilder`](crate::MoleculeBuilder), which checks
/// both atoms belong to the molecule.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Bond {
    pub(crate) a: AtomId,
    pub(crate) b: AtomId,
    pub(crate) order: BondOrder,
    pub(crate) aromatic: bool,
    pub(crate) stereo: Option<BondStereo>,
}

impl Bond {
    /// The two atoms, in the order the bond was added.
    pub const fn atoms(&self) -> (AtomId, AtomId) {
        (self.a, self.b)
    }

    /// The bond's order. For an aromatic bond this is its order in the
    /// molecule's Kekulé form.
    pub const fn order(&self) -> BondOrder {
        self.order
    }

    /// Whether the source said this bond is aromatic: a lowercase SMILES
    /// ring, or the CCD's aromatic flag. This is what the input stated, not
    /// something checked here; [`Ring::huckel`](crate::Ring::huckel) is the
    /// check.
    pub const fn is_aromatic(&self) -> bool {
        self.aromatic
    }

    /// For a double bond, whether its neighbours are cis or trans across it,
    /// where the source said. `None` is not stated, which is also what a
    /// bond with nothing to tell apart has.
    pub const fn stereo(&self) -> Option<BondStereo> {
        self.stereo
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

//! Bonds: the edges between atoms in a molecule.

use thiserror::Error;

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

/// The order an aromatic bond is added with
/// ([`MoleculeBuilder::add_aromatic_bond`](crate::MoleculeBuilder::add_aromatic_bond)):
/// its order in a Kekulé form, which is single or double, never triple, or
/// left open for the builder to choose.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum AromaticOrder {
    Single,
    Double,
    /// Left for [`build`](crate::MoleculeBuilder::build) to make single or
    /// double, as SMILES's `c1ccccc1` leaves it.
    Open,
}

/// A triple bond was given as an aromatic bond's order, which in a Kekulé
/// form is single or double.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
#[error("an aromatic bond is single or double in a Kekulé form, not triple")]
pub struct TripleAromaticBond;

/// An aromatic bond's order in a Kekulé form, as [`Bond::order`] gives it
/// for a bond already in a molecule.
impl TryFrom<BondOrder> for AromaticOrder {
    type Error = TripleAromaticBond;

    fn try_from(order: BondOrder) -> Result<AromaticOrder, TripleAromaticBond> {
        match order {
            BondOrder::Single => Ok(AromaticOrder::Single),
            BondOrder::Double => Ok(AromaticOrder::Double),
            BondOrder::Triple => Err(TripleAromaticBond),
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Element, Hydrogens, MoleculeBuilder};

    #[test]
    fn an_aromatic_bond_is_single_or_double_never_triple() {
        assert_eq!(
            AromaticOrder::try_from(BondOrder::Single),
            Ok(AromaticOrder::Single)
        );
        assert_eq!(
            AromaticOrder::try_from(BondOrder::Double),
            Ok(AromaticOrder::Double)
        );
        assert_eq!(
            AromaticOrder::try_from(BondOrder::Triple),
            Err(TripleAromaticBond)
        );
    }

    #[test]
    fn an_aromatic_bond_keeps_the_order_it_is_given() {
        let mut b = MoleculeBuilder::new();
        let [x, y] = [Element::Carbon; 2].map(|e| b.add_atom(e));
        b.add_aromatic_bond(x, y, AromaticOrder::Double).unwrap();
        let mol = b.build(Hydrogens::Infer).unwrap();
        let bond = mol.bond_between(x, y).unwrap();
        assert_eq!(
            (bond.order(), bond.is_aromatic()),
            (BondOrder::Double, true)
        );
    }
}

//! Bonds: the edges between atoms in a molecule.

use thiserror::Error;

use crate::molecule::AtomId;
use crate::stereo::BondStereo;

/// The identifier of one bond of a [`Molecule`](crate::Molecule).
///
/// Like an [`AtomId`], a `BondId` is created only by the molecule and is
/// valid only for the molecule that created it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct BondId(pub(crate) u32);

impl BondId {
    /// Returns the index of the bond in
    /// [`Molecule::bonds`](crate::Molecule::bonds). Indices start at 0 and
    /// follow the order in which the bonds were added.
    pub const fn index(self) -> usize {
        self.0 as usize
    }
}

/// The order of a bond: the number of electron pairs that it shares.
///
/// There is no aromatic order. An aromatic ring is stored in a Kekulé form,
/// with alternating single and double bonds, so every bond order sum is an
/// integer. [`Bond::is_stated_aromatic`] records separately that a bond is aromatic.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum BondOrder {
    Single,
    Double,
    Triple,
}

impl BondOrder {
    /// Returns the contribution of the bond to the bond order sum of each of
    /// its atoms. That sum is compared with
    /// [`Element::normal_valences`](crate::Element::normal_valences).
    pub const fn valence(self) -> u8 {
        match self {
            BondOrder::Single => 1,
            BondOrder::Double => 2,
            BondOrder::Triple => 3,
        }
    }
}

/// The order given to
/// [`MoleculeBuilder::add_aromatic_bond`](crate::MoleculeBuilder::add_aromatic_bond)
/// for an aromatic bond.
///
/// It is the order of the bond in a Kekulé form, which is single or double
/// and cannot be triple, or [`Open`](Self::Open) to let the builder assign
/// the order.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum AromaticOrder {
    Single,
    Double,
    /// [`build`](crate::MoleculeBuilder::build) assigns single or double.
    /// The SMILES `c1ccccc1` gives its bonds this order.
    Open,
}

/// The error for a triple bond order given to an aromatic bond. An aromatic
/// bond is single or double in a Kekulé form.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
#[error("an aromatic bond is single or double in a Kekulé form, not triple")]
pub struct TripleAromaticBond;

/// Converts the Kekulé-form order of an aromatic bond, as returned by
/// [`Bond::order`] for a bond of a molecule. Returns [`TripleAromaticBond`]
/// for [`BondOrder::Triple`].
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

/// The change that
/// [`MoleculeBuilder::append_with`](crate::MoleculeBuilder::append_with)
/// makes to a bond when it copies a molecule.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum BondEdit {
    /// Copies the bond with its order and its aromatic flag.
    Keep,
    /// Does not copy the bond. The two atoms are not bonded in the copy.
    Remove,
    /// Copies the bond with this order. The copy is not marked as aromatic.
    Order(BondOrder),
    /// Copies the bond as a bond that is marked as aromatic
    /// ([`Bond::is_stated_aromatic`]), with this order. For
    /// [`AromaticOrder::Open`],
    /// [`build`](crate::MoleculeBuilder::build) assigns single or double.
    Aromatic(AromaticOrder),
}

/// A bond between two atoms of one molecule.
///
/// The two atoms keep the order in which the bond was added and are not
/// sorted. Stereo notation such as the SMILES `/` and `\` depends on the end
/// from which a bond was written. A bond between a pair of atoms is the same
/// bond in either direction, and a molecule has at most one bond for each
/// pair.
///
/// Only [`MoleculeBuilder`](crate::MoleculeBuilder) creates bonds. It checks
/// that both atoms belong to the molecule.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Bond {
    pub(crate) a: AtomId,
    pub(crate) b: AtomId,
    pub(crate) order: BondOrder,
    pub(crate) aromatic: bool,
    pub(crate) stereo: Option<BondStereo>,
}

impl Bond {
    /// Returns the two atoms, in the order in which the bond was added.
    pub const fn atoms(&self) -> (AtomId, AtomId) {
        (self.a, self.b)
    }

    /// Returns the order of the bond. For an aromatic bond, this is its
    /// order in the Kekulé form of the molecule.
    pub const fn order(&self) -> BondOrder {
        self.order
    }

    /// Returns whether the source marked this bond as aromatic, for example
    /// with a lowercase SMILES ring or the aromatic flag of the CCD.
    ///
    /// The value is copied from the input and is not checked, so it depends
    /// on how the source wrote the molecule. To test the bond with a rule
    /// of aromaticity, use
    /// [`BondRef::in_aromatic_ring`](crate::BondRef::in_aromatic_ring).
    pub const fn is_stated_aromatic(&self) -> bool {
        self.aromatic
    }

    /// Returns the cis/trans configuration of a double bond, if the source
    /// specified it.
    ///
    /// Returns `None` if the configuration is not specified. This includes
    /// a bond that has no cis and trans forms to distinguish.
    pub const fn stereo(&self) -> Option<BondStereo> {
        self.stereo
    }

    /// Returns the atom at the opposite end of the bond from `atom`, or
    /// `None` if `atom` is not an atom of this bond.
    pub fn other(&self, atom: AtomId) -> Option<AtomId> {
        if atom == self.a {
            Some(self.b)
        } else if atom == self.b {
            Some(self.a)
        } else {
            None
        }
    }

    /// Returns whether this bond joins `x` and `y`, in either order.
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
            (bond.order(), bond.is_stated_aromatic()),
            (BondOrder::Double, true)
        );
    }
}

//! Tables that hold one value for each atom of a molecule, or each bond,
//! ring or ring system.
//!
//! An algorithm over a molecule keeps things by atom: whether it has been
//! visited, where it is drawn, which group it is in. An [`AtomMap`] is the
//! table for that, looked up by [`AtomId`] as a molecule is. A [`BondMap`]
//! is the same by [`BondId`], and a [`RingMap`] and [`RingSystemMap`] by
//! [`RingId`] and [`RingSystemId`]:
//!
//! ```
//! use mm_core::{AtomMap, BondOrder, Element, Hydrogens, MoleculeBuilder};
//!
//! let mut b = MoleculeBuilder::new();
//! let carbon = b.add_atom(Element::Carbon);
//! let oxygen = b.add_atom(Element::Oxygen);
//! b.add_bond(carbon, oxygen, BondOrder::Single).unwrap();
//! let methanol = b.build(Hydrogens::AsStated).unwrap();
//!
//! let mut seen = AtomMap::new(&methanol, false);
//! seen[oxygen] = true;
//! assert_eq!((seen[carbon], seen[oxygen]), (false, true));
//!
//! let degree = AtomMap::from_fn(&methanol, |id| methanol.atom(id).degree());
//! assert_eq!(degree[carbon], 1);
//! ```
//!
//! Like the ids it is looked up by, a map is meaningful only for the
//! molecule it was made for.

use std::marker::PhantomData;
use std::ops::{Index, IndexMut};

use crate::{AtomId, BondId, Molecule, RingId, RingSystemId};

/// One value for each atom of a molecule, looked up by [`AtomId`].
pub type AtomMap<T> = IdMap<AtomId, T>;

/// One value for each bond of a molecule, looked up by [`BondId`].
pub type BondMap<T> = IdMap<BondId, T>;

/// One value for each ring of a molecule, looked up by [`RingId`].
pub type RingMap<T> = IdMap<RingId, T>;

/// One value for each ring system of a molecule, looked up by
/// [`RingSystemId`].
pub type RingSystemMap<T> = IdMap<RingSystemId, T>;

/// What an [`IdMap`] is looked up by: [`AtomId`], [`BondId`], [`RingId`]
/// or [`RingSystemId`].
pub trait Id: Copy + sealed::Sealed {
    #[doc(hidden)]
    fn count(molecule: &Molecule) -> usize;
    #[doc(hidden)]
    fn at(index: usize) -> Self;
    #[doc(hidden)]
    fn position(self) -> usize;
}

mod sealed {
    pub trait Sealed {}
    impl Sealed for crate::AtomId {}
    impl Sealed for crate::BondId {}
    impl Sealed for crate::RingId {}
    impl Sealed for crate::RingSystemId {}
}

impl Id for AtomId {
    fn count(molecule: &Molecule) -> usize {
        molecule.len()
    }

    fn at(index: usize) -> AtomId {
        AtomId(index as u32)
    }

    fn position(self) -> usize {
        self.index()
    }
}

impl Id for BondId {
    fn count(molecule: &Molecule) -> usize {
        molecule.bonds.len()
    }

    fn at(index: usize) -> BondId {
        BondId(index as u32)
    }

    fn position(self) -> usize {
        self.index()
    }
}

impl Id for RingId {
    fn count(molecule: &Molecule) -> usize {
        molecule.rings().len()
    }

    fn at(index: usize) -> RingId {
        RingId(index as u32)
    }

    fn position(self) -> usize {
        self.index()
    }
}

impl Id for RingSystemId {
    fn count(molecule: &Molecule) -> usize {
        molecule.ring_systems().len()
    }

    fn at(index: usize) -> RingSystemId {
        RingSystemId(index as u32)
    }

    fn position(self) -> usize {
        self.index()
    }
}

/// One value for each atom, bond, ring or ring system of a molecule: an
/// [`AtomMap`], a [`BondMap`], a [`RingMap`] or a [`RingSystemMap`]. See
/// the [module docs](self).
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct IdMap<I, T> {
    values: Vec<T>,
    id: PhantomData<fn(I)>,
}

impl<I: Id, T> IdMap<I, T> {
    /// A map with `value` for every atom, or bond, of `molecule`.
    pub fn new(molecule: &Molecule, value: T) -> IdMap<I, T>
    where
        T: Clone,
    {
        vec![value; I::count(molecule)].into()
    }

    /// A map with what `value` gives for each atom, or bond, of `molecule`,
    /// asked in order.
    pub fn from_fn(molecule: &Molecule, value: impl FnMut(I) -> T) -> IdMap<I, T> {
        (0..I::count(molecule)).map(I::at).map(value).collect()
    }

    /// The value for `id`, or `None` if it is out of range, which means it
    /// came from a different molecule. Indexing, `map[id]`, panics there.
    pub fn get(&self, id: I) -> Option<&T> {
        self.values.get(id.position())
    }

    pub fn get_mut(&mut self, id: I) -> Option<&mut T> {
        self.values.get_mut(id.position())
    }

    /// How many atoms, or bonds, there are values for.
    pub fn len(&self) -> usize {
        self.values.len()
    }

    pub fn is_empty(&self) -> bool {
        self.values.is_empty()
    }

    /// Every id, in order.
    pub fn ids(&self) -> impl ExactSizeIterator<Item = I> + use<I, T> {
        (0..self.values.len()).map(I::at)
    }

    /// Every id with its value, in order.
    pub fn iter(&self) -> impl ExactSizeIterator<Item = (I, &T)> {
        self.values.iter().enumerate().map(|(i, v)| (I::at(i), v))
    }

    /// Every id with its value, to change, in order.
    pub fn iter_mut(&mut self) -> impl ExactSizeIterator<Item = (I, &mut T)> {
        let values = self.values.iter_mut().enumerate();
        values.map(|(i, v)| (I::at(i), v))
    }

    /// The values alone, in order of id: the value for the atom or bond
    /// whose `index()` is `i` is at `i`.
    pub fn values(&self) -> &[T] {
        &self.values
    }

    /// The values alone, to change.
    pub fn values_mut(&mut self) -> &mut [T] {
        &mut self.values
    }

    /// The values alone, in order of id.
    pub fn into_values(self) -> Vec<T> {
        self.values
    }
}

/// The values in order of id: the first is the first atom's, or bond's.
impl<I, T> From<Vec<T>> for IdMap<I, T> {
    fn from(values: Vec<T>) -> IdMap<I, T> {
        IdMap {
            values,
            id: PhantomData,
        }
    }
}

/// From the values in order of id: the first is the first atom's, or
/// bond's.
impl<I, T> FromIterator<T> for IdMap<I, T> {
    fn from_iter<V: IntoIterator<Item = T>>(values: V) -> IdMap<I, T> {
        Vec::from_iter(values).into()
    }
}

impl<I, T> Default for IdMap<I, T> {
    fn default() -> IdMap<I, T> {
        Vec::new().into()
    }
}

impl<I: Id, T> Index<I> for IdMap<I, T> {
    type Output = T;

    fn index(&self, id: I) -> &T {
        &self.values[id.position()]
    }
}

impl<I: Id, T> IndexMut<I> for IdMap<I, T> {
    fn index_mut(&mut self, id: I) -> &mut T {
        &mut self.values[id.position()]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Hydrogens;
    use crate::{BondOrder, Element, MoleculeBuilder};

    #[test]
    fn a_map_holds_a_value_for_each_atom_and_bond() {
        let mut b = MoleculeBuilder::new();
        let [c, n, o] =
            [Element::Carbon, Element::Nitrogen, Element::Oxygen].map(|e| b.add_atom(e));
        b.add_bond(c, n, BondOrder::Single).unwrap();
        b.add_bond(c, o, BondOrder::Double).unwrap();
        let mol = b.build(Hydrogens::AsStated).unwrap();

        let mut atoms = AtomMap::new(&mol, 0);
        atoms[o] += 2;
        assert_eq!(atoms.values(), [0, 0, 2]);
        assert_eq!(atoms.iter().map(|(id, &v)| (id, v)).last(), Some((o, 2)));
        assert_eq!(atoms.ids().collect::<Vec<_>>(), [c, n, o]);

        let orders = BondMap::from_fn(&mol, |id| mol.bond(id).order());
        let double = mol.bond_between(c, o).unwrap().id();
        assert_eq!(orders.len(), 2);
        assert_eq!(orders[double], BondOrder::Double);

        let symbols: AtomMap<&str> = mol.atoms().map(|a| a.element.symbol()).collect();
        assert_eq!(symbols[n], "N");
        assert_eq!(symbols.get(n), Some(&"N"));
    }
}

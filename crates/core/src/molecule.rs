//! A molecule as a graph: atoms joined by bonds.
//!
//! A molecule is assembled with a [`MoleculeBuilder`] and then frozen into a
//! [`Molecule`], which never changes. So an [`AtomId`] a molecule handed out
//! stays valid for that molecule's whole life, with nothing that could delete
//! the atom out from under it. Changing a molecule means building a new one.
//!
//! Walking a molecule is done through [`AtomRef`] handles, which borrow the
//! molecule they came from and so cannot be pointed at a different one. A bare
//! [`AtomId`] is only for *storing* a reference to an atom.
//!
//! An [`AtomId`] does not record which molecule it came from, so one used on
//! the wrong molecule is caught only if it is out of range there. If borrowing
//! handles get cumbersome — atoms held across an API boundary, say, or kept
//! alongside an owned molecule — the fallback is an owned id carrying a
//! process-unique molecule id, taken from a global counter when the molecule
//! is built and checked on every lookup. Nothing needs it yet.
//!
//! Building a molecule also finds its rings ([`Molecule::rings`]), and gives
//! any aromatic bonds whose order was left open single or double orders.

use std::ops::Deref;

use thiserror::Error;

use crate::kekule::{self, KekuleError};
use crate::rings::{Ring, RingSystem, Rings};
use crate::{Atom, Bond, BondId, BondOrder, Formula};

/// Names one atom of a [`Molecule`].
///
/// It can only be had from the builder or molecule that holds the atom: there
/// is no way to make one from an integer. An id is meaningful only for the
/// molecule it came from; see the [module docs](self).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct AtomId(pub(crate) u32);

impl AtomId {
    /// The atom's position in the molecule, counting from 0 in the order the
    /// atoms were added.
    pub const fn index(self) -> usize {
        self.0 as usize
    }
}

/// Written as its [`index`](AtomId::index): `3`.
impl std::fmt::Display for AtomId {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        self.index().fmt(f)
    }
}

/// Why a bond could not be added.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
pub enum BondError {
    #[error("atom {0} is not in this molecule")]
    UnknownAtom(AtomId),
    #[error("atom {0} cannot be bonded to itself")]
    SelfBond(AtomId),
    #[error("atoms {0} and {1} are already bonded")]
    AlreadyBonded(AtomId, AtomId),
}

/// Assembles a [`Molecule`] an atom and a bond at a time.
#[derive(Debug, Clone, Default)]
pub struct MoleculeBuilder {
    atoms: Vec<Atom>,
    bonds: Vec<Bond>,
    /// For each atom, the indices into `bonds` of the bonds it is on.
    adjacency: Vec<Vec<usize>>,
    /// The aromatic bonds whose order [`MoleculeBuilder::build`] chooses.
    open: Vec<usize>,
}

impl MoleculeBuilder {
    pub fn new() -> MoleculeBuilder {
        MoleculeBuilder::default()
    }

    /// Adds an atom, returning the id that names it.
    pub fn add_atom(&mut self, atom: impl Into<Atom>) -> AtomId {
        let id = AtomId(u32::try_from(self.atoms.len()).expect("more than u32::MAX atoms"));
        self.atoms.push(atom.into());
        self.adjacency.push(Vec::new());
        id
    }

    /// Bonds two atoms already added. There is at most one bond between any
    /// pair of atoms; to make it double, add it as [`BondOrder::Double`].
    pub fn add_bond(&mut self, a: AtomId, b: AtomId, order: BondOrder) -> Result<(), BondError> {
        self.push_bond(a, b, order, false).map(drop)
    }

    /// Bonds two atoms with a bond the source calls aromatic
    /// ([`Bond::is_aromatic`]).
    ///
    /// `order` is the bond's order in a Kekulé form, where the source gives
    /// one, as the CCD does. `None` leaves it to [`build`](Self::build) to
    /// choose single or double, as SMILES's `c1ccccc1` does.
    pub fn add_aromatic_bond(
        &mut self,
        a: AtomId,
        b: AtomId,
        order: Option<BondOrder>,
    ) -> Result<(), BondError> {
        let bond = self.push_bond(a, b, order.unwrap_or(BondOrder::Single), true)?;
        if order.is_none() {
            self.open.push(bond);
        }
        Ok(())
    }

    fn push_bond(
        &mut self,
        a: AtomId,
        b: AtomId,
        order: BondOrder,
        aromatic: bool,
    ) -> Result<usize, BondError> {
        for id in [a, b] {
            if id.index() >= self.atoms.len() {
                return Err(BondError::UnknownAtom(id));
            }
        }
        if a == b {
            return Err(BondError::SelfBond(a));
        }
        if self.adjacency[a.index()]
            .iter()
            .any(|&bond| self.bonds[bond].joins(a, b))
        {
            return Err(BondError::AlreadyBonded(a, b));
        }

        let bond = self.bonds.len();
        self.bonds.push(Bond {
            a,
            b,
            order,
            aromatic,
        });
        self.adjacency[a.index()].push(bond);
        self.adjacency[b.index()].push(bond);
        Ok(bond)
    }

    /// Freezes the molecule. Every id this builder handed out names the same
    /// atom in the molecule.
    ///
    /// Aromatic bonds added with no order are made single or double first,
    /// as the [`crate::kekule`] module describes, which fails if no
    /// arrangement fits. Then the molecule's rings are found.
    pub fn build(self) -> Result<Molecule, KekuleError> {
        let mut bonds = self.bonds;
        kekule::assign(&self.atoms, &mut bonds, &self.adjacency, &self.open)?;
        let mut molecule = Molecule {
            atoms: self.atoms,
            bonds,
            adjacency: self.adjacency,
            rings: Rings::default(),
        };
        molecule.rings = Rings::find(&molecule);
        Ok(molecule)
    }
}

/// A molecule: atoms joined by bonds. Built with a [`MoleculeBuilder`], and
/// unchangeable once built.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Molecule {
    pub(crate) atoms: Vec<Atom>,
    pub(crate) bonds: Vec<Bond>,
    pub(crate) adjacency: Vec<Vec<usize>>,
    /// Found from the bonds when the molecule is built.
    rings: Rings,
}

impl Molecule {
    /// Fills in every atom's [`Atom::hydrogens`] still `None`, from its bonds
    /// and [`Element::implicit_hydrogens`](crate::Element::implicit_hydrogens).
    ///
    /// An atom whose count is already known, zero included, is left alone. So
    /// is one that cannot be inferred, which stays `None`:
    ///
    /// - an element with no normal valences: the transition metals of
    ///   groups 3 through 11;
    /// - a charged atom. Charge changes the valence (N⁺ takes four bonds, O⁻
    ///   one) and the valence table describes neutral atoms only. SMILES
    ///   never leaves a charged atom's hydrogens to be inferred, so nothing
    ///   reads one this way yet.
    ///
    /// Only hydrogen counts change, never atoms or bonds, so every [`AtomId`]
    /// still names the same atom and the rings are the same rings. Their
    /// [`Ring::huckel`] is checked again, since it can turn on hydrogens.
    pub fn infer_hydrogens(mut self) -> Molecule {
        for i in 0..self.atoms.len() {
            let atom = self.atoms[i];
            if atom.hydrogens.is_some() || atom.charge != 0 {
                continue;
            }
            let bond_sum = self.atom(AtomId(i as u32)).bond_sum();
            self.atoms[i].hydrogens = atom.element.implicit_hydrogens(bond_sum);
        }
        let mut rings = std::mem::take(&mut self.rings);
        rings.assess(&self);
        self.rings = rings;
        self
    }

    /// The number of atoms, not counting hydrogens held as a count on their
    /// heavy atom ([`Atom::hydrogens`]).
    pub fn len(&self) -> usize {
        self.atoms.len()
    }

    pub fn is_empty(&self) -> bool {
        self.atoms.is_empty()
    }

    /// The atom `id` names.
    ///
    /// # Panics
    ///
    /// If `id` is out of range, which means it came from a different molecule.
    pub fn atom(&self, id: AtomId) -> AtomRef<'_> {
        assert!(
            id.index() < self.atoms.len(),
            "{id:?} is not in this molecule"
        );
        AtomRef { molecule: self, id }
    }

    /// Every atom, in the order they were added.
    pub fn atoms(&self) -> impl ExactSizeIterator<Item = AtomRef<'_>> {
        (0..self.atoms.len()).map(|i| AtomRef {
            molecule: self,
            id: AtomId(i as u32),
        })
    }

    /// Every bond, in the order they were added: [`BondId::index`] is the
    /// position here.
    pub fn bonds(&self) -> &[Bond] {
        &self.bonds
    }

    /// The bond `id` names.
    ///
    /// # Panics
    ///
    /// If `id` is out of range, which means it came from a different molecule.
    pub fn bond(&self, id: BondId) -> &Bond {
        self.bonds
            .get(id.index())
            .unwrap_or_else(|| panic!("{id:?} is not in this molecule"))
    }

    /// The bond joining `a` and `b`, if they are bonded.
    pub fn bond_between(&self, a: AtomId, b: AtomId) -> Option<BondId> {
        self.adjacency
            .get(a.index())?
            .iter()
            .find(|&&bond| self.bonds[bond].joins(a, b))
            .map(|&bond| BondId(bond as u32))
    }

    /// The molecular formula, hydrogens included.
    pub fn formula(&self) -> Formula {
        Formula::of(self)
    }

    /// Every ring: the relevant cycles, smallest first. See the
    /// [`rings`](crate::rings) module for which rings these are.
    pub fn rings(&self) -> &[Ring] {
        &self.rings.rings
    }

    /// Every ring system, in order of their lowest atom id.
    pub fn ring_systems(&self) -> &[RingSystem] {
        &self.rings.systems
    }

    /// The ring system bond `id` is on, or `None` if it is on no ring.
    ///
    /// # Panics
    ///
    /// If `id` is out of range, which means it came from a different molecule.
    pub fn ring_system_of(&self, id: BondId) -> Option<&RingSystem> {
        self.rings.by_bond[id.index()].map(|i| &self.rings.systems[i])
    }
}

/// One atom of a [`Molecule`], with the molecule it belongs to.
///
/// Dereferences to the [`Atom`] itself, so `atom.element` and `atom.charge`
/// read straight through.
#[derive(Debug, Clone, Copy)]
pub struct AtomRef<'m> {
    molecule: &'m Molecule,
    id: AtomId,
}

impl<'m> AtomRef<'m> {
    pub fn id(self) -> AtomId {
        self.id
    }

    pub fn molecule(self) -> &'m Molecule {
        self.molecule
    }

    /// The bonds this atom is on, each with the atom at its other end.
    pub fn neighbours(self) -> impl Iterator<Item = (AtomRef<'m>, &'m Bond)> {
        let molecule = self.molecule;
        molecule.adjacency[self.id.index()].iter().map(move |&i| {
            let bond = &molecule.bonds[i];
            let other = bond
                .other(self.id)
                .expect("adjacency lists only the atom's own bonds");
            (
                AtomRef {
                    molecule,
                    id: other,
                },
                bond,
            )
        })
    }

    /// The number of atoms bonded to this one, not counting hydrogens held
    /// as a count.
    pub fn degree(self) -> usize {
        self.molecule.adjacency[self.id.index()].len()
    }

    /// The rings this atom is on, smallest first.
    pub fn rings(self) -> impl Iterator<Item = &'m Ring> {
        let rings = &self.molecule.rings;
        rings.by_atom[self.id.index()]
            .iter()
            .map(|&i| &rings.rings[i])
    }

    pub fn is_in_ring(self) -> bool {
        !self.molecule.rings.by_atom[self.id.index()].is_empty()
    }

    /// Whether the source called any of this atom's bonds aromatic, which is
    /// what a lowercase SMILES atom means.
    pub fn is_aromatic(self) -> bool {
        self.neighbours().any(|(_, bond)| bond.is_aromatic())
    }

    /// The total order of this atom's bonds: what is compared against
    /// [`Element::normal_valences`](crate::Element::normal_valences) to infer
    /// its hydrogens.
    pub fn bond_sum(self) -> u8 {
        self.neighbours()
            .map(|(_, bond)| bond.order().valence())
            .fold(0, u8::saturating_add)
    }
}

impl Deref for AtomRef<'_> {
    type Target = Atom;

    fn deref(&self) -> &Atom {
        &self.molecule.atoms[self.id.index()]
    }
}

/// Two handles are equal when they name the same atom of the same molecule
/// (the same molecule in memory, not merely an equal one).
impl PartialEq for AtomRef<'_> {
    fn eq(&self, other: &Self) -> bool {
        std::ptr::eq(self.molecule, other.molecule) && self.id == other.id
    }
}

impl Eq for AtomRef<'_> {}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Element;

    /// Acetic acid, CH3-C(=O)-OH, as the heavy-atom skeleton.
    fn acetic_acid() -> (Molecule, [AtomId; 4]) {
        let mut b = MoleculeBuilder::new();
        let methyl = b.add_atom(Element::Carbon);
        let carboxyl = b.add_atom(Element::Carbon);
        let carbonyl_o = b.add_atom(Element::Oxygen);
        let hydroxyl_o = b.add_atom(Element::Oxygen);
        b.add_bond(methyl, carboxyl, BondOrder::Single).unwrap();
        b.add_bond(carboxyl, carbonyl_o, BondOrder::Double).unwrap();
        b.add_bond(carboxyl, hydroxyl_o, BondOrder::Single).unwrap();
        (
            b.build().unwrap(),
            [methyl, carboxyl, carbonyl_o, hydroxyl_o],
        )
    }

    #[test]
    fn bond_sums_and_degrees() {
        let (mol, [methyl, carboxyl, carbonyl_o, hydroxyl_o]) = acetic_acid();
        let sums: Vec<_> = [methyl, carboxyl, carbonyl_o, hydroxyl_o]
            .map(|id| (mol.atom(id).degree(), mol.atom(id).bond_sum()))
            .into();
        assert_eq!(sums, [(1, 1), (3, 4), (1, 2), (1, 1)]);
    }

    #[test]
    fn neighbours_see_the_other_end() {
        let (mol, [methyl, carboxyl, carbonyl_o, _]) = acetic_acid();
        let mut seen: Vec<_> = mol
            .atom(carboxyl)
            .neighbours()
            .map(|(atom, bond)| (atom.element, bond.order()))
            .collect();
        seen.sort();
        assert_eq!(
            seen,
            [
                (Element::Carbon, BondOrder::Single),
                (Element::Oxygen, BondOrder::Single),
                (Element::Oxygen, BondOrder::Double),
            ]
        );
        let (oxygen, _) = mol.atom(carbonyl_o).neighbours().next().unwrap();
        assert_eq!(oxygen, mol.atom(carboxyl));
        assert_ne!(oxygen, mol.atom(methyl));
    }

    #[test]
    fn atom_refs_deref_to_the_atom() {
        let (mol, [_, _, carbonyl_o, _]) = acetic_acid();
        let o = mol.atom(carbonyl_o);
        assert_eq!(o.element, Element::Oxygen);
        assert_eq!(o.hydrogens, None);
    }

    #[test]
    fn bad_bonds_are_refused() {
        let mut b = MoleculeBuilder::new();
        let c = b.add_atom(Element::Carbon);
        let o = b.add_atom(Element::Oxygen);
        b.add_bond(c, o, BondOrder::Single).unwrap();

        assert_eq!(
            b.add_bond(o, c, BondOrder::Double),
            Err(BondError::AlreadyBonded(o, c))
        );
        assert_eq!(
            b.add_bond(c, c, BondOrder::Single),
            Err(BondError::SelfBond(c))
        );

        let mut other = MoleculeBuilder::new();
        other.add_atom(Element::Carbon);
        other.add_atom(Element::Carbon);
        let stray = other.add_atom(Element::Carbon);
        assert_eq!(
            b.add_bond(c, stray, BondOrder::Single),
            Err(BondError::UnknownAtom(stray))
        );
    }

    #[test]
    fn infer_hydrogens_fills_acetic_acid() {
        let (mol, ids) = acetic_acid();
        let mol = mol.infer_hydrogens();
        let hydrogens = ids.map(|id| mol.atom(id).hydrogens);
        // CH3-C(=O)-OH
        assert_eq!(hydrogens, [Some(3), Some(0), Some(0), Some(1)]);
    }

    #[test]
    fn infer_hydrogens_picks_sulfur_valence_from_its_bonds() {
        // Methanethiol CS, DMSO CS(=O)C and dimethyl sulfone CS(=O)(=O)C.
        let sulfur_h = |oxygens: &[BondOrder]| {
            let mut b = MoleculeBuilder::new();
            let s = b.add_atom(Element::Sulfur);
            let c = b.add_atom(Element::Carbon);
            b.add_bond(s, c, BondOrder::Single).unwrap();
            if !oxygens.is_empty() {
                let c2 = b.add_atom(Element::Carbon);
                b.add_bond(s, c2, BondOrder::Single).unwrap();
            }
            for &order in oxygens {
                let o = b.add_atom(Element::Oxygen);
                b.add_bond(s, o, order).unwrap();
            }
            b.build().unwrap().infer_hydrogens().atom(s).hydrogens
        };
        assert_eq!(sulfur_h(&[]), Some(1));
        assert_eq!(sulfur_h(&[BondOrder::Double]), Some(0));
        assert_eq!(sulfur_h(&[BondOrder::Double, BondOrder::Double]), Some(0));
    }

    #[test]
    fn infer_hydrogens_leaves_known_counts_alone() {
        // `[C]` in SMILES: a carbon known to carry no hydrogens.
        let mut b = MoleculeBuilder::new();
        let bare = b.add_atom(Atom {
            hydrogens: Some(0),
            ..Atom::new(Element::Carbon)
        });
        let mol = b.build().unwrap().infer_hydrogens();
        assert_eq!(mol.atom(bare).hydrogens, Some(0));
    }

    #[test]
    fn infer_hydrogens_leaves_what_it_cannot_infer_unknown() {
        let mut b = MoleculeBuilder::new();
        let iron = b.add_atom(Element::Iron);
        let ammonium = b.add_atom(Atom {
            charge: 1,
            ..Atom::new(Element::Nitrogen)
        });
        let mol = b.build().unwrap().infer_hydrogens();
        assert_eq!(mol.atom(iron).hydrogens, None);
        assert_eq!(mol.atom(ammonium).hydrogens, None);
    }

    #[test]
    #[should_panic(expected = "is not in this molecule")]
    fn out_of_range_ids_panic() {
        let (mol, _) = acetic_acid();
        let mut other = MoleculeBuilder::new();
        for _ in 0..5 {
            other.add_atom(Element::Carbon);
        }
        let stray = other.add_atom(Element::Carbon);
        mol.atom(stray);
    }
}

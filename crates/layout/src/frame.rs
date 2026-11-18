//! A ring system taken on its own, with its atoms numbered from 0.

use mm_core::{AtomId, Molecule, RingSystem};

/// One ring system of a molecule, as a graph of its own: its atoms are
/// numbered from 0 in the order of [`RingSystem::atoms`], and its bonds and
/// rings are given by those numbers.
///
/// A drawing of the system is then a point for each atom, by number.
pub(crate) struct Frame<'m> {
    pub mol: &'m Molecule,
    pub system: &'m RingSystem,
    /// Each bond's two atoms, in the order of [`RingSystem::bonds`].
    pub bonds: Vec<(usize, usize)>,
    /// Each ring's atoms, in order round the ring, in the order of
    /// [`RingSystem::rings`].
    pub rings: Vec<Vec<usize>>,
}

impl<'m> Frame<'m> {
    pub fn new(mol: &'m Molecule, system: &'m RingSystem) -> Frame<'m> {
        let mut frame = Frame {
            mol,
            system,
            bonds: Vec::new(),
            rings: Vec::new(),
        };
        let number = |atom: AtomId| frame.number(atom).expect("an atom of the system");
        let bonds = system
            .bonds()
            .iter()
            .map(|&id| {
                let (a, b) = mol.bond(id).atoms();
                (number(a), number(b))
            })
            .collect();
        let rings = system
            .rings()
            .iter()
            .map(|&i| mol.rings()[i].atoms().iter().map(|&a| number(a)).collect())
            .collect();
        frame.bonds = bonds;
        frame.rings = rings;
        frame
    }

    /// The system's atoms: atom number `i` is `atoms()[i]`.
    pub fn atoms(&self) -> &'m [AtomId] {
        self.system.atoms()
    }

    /// How many atoms the system has.
    pub fn len(&self) -> usize {
        self.atoms().len()
    }

    /// The number of `atom`, or `None` if it is not of this system.
    pub fn number(&self, atom: AtomId) -> Option<usize> {
        // A ring system's atoms are in order of id.
        self.atoms().binary_search(&atom).ok()
    }

    /// The system's atoms bonded to `atom`, which is any atom of the
    /// molecule, by number.
    pub fn beside(&self, atom: AtomId) -> impl Iterator<Item = usize> + '_ {
        self.mol
            .atom(atom)
            .neighbours()
            .filter_map(|(n, _)| self.number(n.id()))
    }
}

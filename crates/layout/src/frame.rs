//! A ring system as a separate graph, with its atoms numbered from 0.

use mm_core::{AtomId, Molecule, RingSystem};

/// One ring system of a molecule, as a separate graph.
///
/// The atoms of the system are numbered from 0 in the order of
/// [`RingSystem::atoms`]. Its bonds and rings refer to atoms by those
/// numbers. A drawing of the system is a slice of points, indexed by atom
/// number.
pub(crate) struct Frame<'m> {
    pub mol: &'m Molecule,
    pub system: &'m RingSystem,
    /// The two atoms of each bond, in the order of [`RingSystem::bonds`].
    pub bonds: Vec<(usize, usize)>,
    /// The atoms of each ring, in order around the ring. The rings are in
    /// the order of [`RingSystem::rings`].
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
            .map(|&ring| mol.ring(ring).atoms().iter().map(|&a| number(a)).collect())
            .collect();
        frame.bonds = bonds;
        frame.rings = rings;
        frame
    }

    /// Returns the atoms of the system. Atom number `i` is `atoms()[i]`.
    pub fn atoms(&self) -> &'m [AtomId] {
        self.system.atoms()
    }

    /// Returns the number of atoms in the system.
    pub fn len(&self) -> usize {
        self.atoms().len()
    }

    /// Returns the number of `atom`, or `None` if `atom` is not in this
    /// system.
    pub fn number(&self, atom: AtomId) -> Option<usize> {
        // The atoms of a ring system are sorted by id.
        self.atoms().binary_search(&atom).ok()
    }

    /// Returns the numbers of the atoms of the system that are bonded to
    /// `atom`. `atom` can be any atom of the molecule.
    pub fn beside(&self, atom: AtomId) -> impl Iterator<Item = usize> + '_ {
        self.mol
            .atom(atom)
            .neighbours()
            .filter_map(|n| self.number(n.id()))
    }
}

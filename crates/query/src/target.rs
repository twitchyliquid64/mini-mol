//! [`Target`]: a molecule prepared for matching.

use mm_core::{
    Aromaticity, AtomId, AtomMap, BondMap, BondOrder, Element, Hybridisation, Molecule,
    UnknownHydrogens,
};

use crate::{AtomPrimitive, BondPrimitive};

/// A molecule and the properties of its atoms and bonds that queries test,
/// calculated once.
///
/// Make one target and use it for many queries.
///
/// # Aromaticity
///
/// An atom or bond is aromatic if it is in a ring that is aromatic by
/// the rule of the target ([`Ring::is_aromatic`](mm_core::Ring::is_aromatic)).
/// [`Target::new`] uses [`Aromaticity::default`], which is Hückel's rule
/// only, and which the functional groups also use. The aromatic flag of
/// the source ([`Bond::is_stated_aromatic`](mm_core::Bond::is_stated_aromatic)) is then
/// not used. A molecule in a Kekulé form therefore matches an aromatic
/// query, and the result does not depend on how the molecule was written.
/// [`Target::with_aromaticity`] sets a different rule. RDKit also
/// calculates aromaticity, but with a different model. The two models give
/// different results for some rings, for example the rings of azulene.
#[derive(Debug, Clone)]
pub struct Target<'m> {
    molecule: &'m Molecule,
    atoms: AtomMap<AtomFacts>,
    aromatic_bonds: BondMap<bool>,
}

#[derive(Debug, Clone, Copy)]
struct AtomFacts {
    aromatic: bool,
    implicit_hydrogens: u8,
    total_hydrogens: u8,
    degree: u8,
    valence: u8,
    ring_count: u8,
    smallest_ring: Option<u32>,
    ring_bonds: u8,
    hetero_neighbours: u8,
    hybridisation: Option<Hybridisation>,
}

impl<'m> Target<'m> {
    /// Prepares `molecule` for matching.
    ///
    /// # Errors
    ///
    /// Returns [`UnknownHydrogens`] if an atom has an unknown implicit
    /// hydrogen count. The hydrogen counts and Hückel's rule need the
    /// counts. [`Molecule::infer_hydrogens`] makes them known.
    pub fn new(molecule: &'m Molecule) -> Result<Target<'m>, UnknownHydrogens> {
        Target::with_aromaticity(molecule, Aromaticity::default())
    }

    /// Prepares `molecule` for matching, with `rule` to decide which rings
    /// are aromatic.
    ///
    /// [`Query::from_molecule`](crate::Query::from_molecule) always uses
    /// [`Aromaticity::default`]. If `rule` makes a ring of the target
    /// aromatic that the default rule does not, a query made from the same
    /// molecule does not match that ring.
    ///
    /// # Errors
    ///
    /// Returns [`UnknownHydrogens`] in the same cases as [`Target::new`].
    pub fn with_aromaticity(
        molecule: &'m Molecule,
        rule: Aromaticity,
    ) -> Result<Target<'m>, UnknownHydrogens> {
        molecule.check_hydrogens()?;
        let aromatic_bonds = aromatic_bonds(molecule, rule);
        let saturate = |n: usize| u8::try_from(n).unwrap_or(u8::MAX);
        let atoms = molecule
            .atoms()
            .map(|atom| {
                let implicit = atom.hydrogens.expect("checked above");
                let hydrogen_atoms = atom
                    .neighbours()
                    .filter(|n| n.element == Element::Hydrogen)
                    .count();
                AtomFacts {
                    aromatic: atom.bonds().any(|(bond, _)| aromatic_bonds[bond.id()]),
                    implicit_hydrogens: implicit,
                    total_hydrogens: implicit.saturating_add(saturate(hydrogen_atoms)),
                    degree: saturate(atom.degree()),
                    valence: atom.bond_sum().saturating_add(implicit),
                    ring_count: saturate(atom.rings().len()),
                    smallest_ring: atom.rings().map(|ring| ring.len() as u32).min(),
                    ring_bonds: saturate(atom.bonds().filter(|(b, _)| b.is_in_ring()).count()),
                    hetero_neighbours: saturate(
                        atom.neighbours()
                            .filter(|n| !matches!(n.element, Element::Carbon | Element::Hydrogen))
                            .count(),
                    ),
                    hybridisation: atom.hybridisation(),
                }
            })
            .collect();
        Ok(Target {
            molecule,
            atoms,
            aromatic_bonds,
        })
    }

    pub fn molecule(&self) -> &'m Molecule {
        self.molecule
    }

    /// Returns whether atom `id` is in a ring that is aromatic by the rule
    /// of the target.
    ///
    /// # Panics
    ///
    /// Panics if `id` is not an atom of the molecule.
    pub fn is_aromatic_atom(&self, id: AtomId) -> bool {
        self.atoms[id].aromatic
    }

    /// Returns whether the bond between `a` and `b` is in a ring that is
    /// aromatic by the rule of the target. Returns `false` if there is no
    /// such bond.
    pub fn is_aromatic_bond(&self, a: AtomId, b: AtomId) -> bool {
        self.molecule
            .bond_between(a, b)
            .is_some_and(|bond| self.aromatic_bonds[bond.id()])
    }

    /// Returns the value of `primitive` for atom `id`. Returns `None` for
    /// [`AtomPrimitive::Recursive`], which needs a search.
    pub(crate) fn atom_test(&self, primitive: &AtomPrimitive, id: AtomId) -> Option<bool> {
        let atom = self.molecule.atom(id);
        let facts = &self.atoms[id];
        Some(match primitive {
            AtomPrimitive::Any => true,
            AtomPrimitive::Element(element) => atom.element == *element,
            AtomPrimitive::Aromatic => facts.aromatic,
            AtomPrimitive::Aliphatic => !facts.aromatic,
            AtomPrimitive::TotalHydrogens(n) => facts.total_hydrogens == *n,
            AtomPrimitive::ImplicitHydrogens(n) => facts.implicit_hydrogens == *n,
            AtomPrimitive::Degree(n) => facts.degree == *n,
            AtomPrimitive::Connectivity(n) => {
                u16::from(facts.degree) + u16::from(facts.implicit_hydrogens) == u16::from(*n)
            }
            AtomPrimitive::Valence(n) => facts.valence == *n,
            AtomPrimitive::Charge(charge) => atom.charge == *charge,
            AtomPrimitive::Isotope(isotope) => atom.isotope == Some(*isotope),
            AtomPrimitive::InRing => facts.ring_count > 0,
            AtomPrimitive::RingCount(n) => facts.ring_count == *n,
            AtomPrimitive::SmallestRing(size) => facts.smallest_ring == Some(*size),
            AtomPrimitive::RingBonds(n) => facts.ring_bonds == *n,
            AtomPrimitive::HeteroNeighbours(n) => facts.hetero_neighbours == *n,
            AtomPrimitive::Hybridisation(h) => facts.hybridisation == Some(*h),
            AtomPrimitive::Recursive(_) => return None,
        })
    }

    /// Returns whether the bond between `a` and `b` satisfies `primitive`.
    /// The bond must exist.
    pub(crate) fn bond_test(&self, primitive: BondPrimitive, a: AtomId, b: AtomId) -> bool {
        let bond = self
            .molecule
            .bond_between(a, b)
            .expect("the caller checks that the bond exists");
        let aromatic = self.aromatic_bonds[bond.id()];
        match primitive {
            BondPrimitive::Single => bond.order() == BondOrder::Single && !aromatic,
            BondPrimitive::Double => bond.order() == BondOrder::Double && !aromatic,
            BondPrimitive::Triple => bond.order() == BondOrder::Triple,
            BondPrimitive::Aromatic => aromatic,
            BondPrimitive::Ring => bond.is_in_ring(),
            BondPrimitive::Any => true,
        }
    }
}

/// Returns, for each bond, whether it is in a ring that is aromatic by
/// `rule`.
pub(crate) fn aromatic_bonds(molecule: &Molecule, rule: Aromaticity) -> BondMap<bool> {
    let mut aromatic = BondMap::new(molecule, false);
    molecule
        .rings()
        .iter()
        .filter(|ring| ring.is_aromatic(rule))
        .flat_map(|ring| ring.bonds())
        .for_each(|&bond| aromatic[bond] = true);
    aromatic
}

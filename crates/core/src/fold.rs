//! Converts explicit hydrogen atoms to hydrogen counts:
//! [`Molecule::fold_hydrogens`].

use crate::{Atom, AtomId, AtomMap, CheckedMolecule, Molecule, UnknownHydrogens};

impl Molecule {
    /// Returns a copy of the molecule in which each plain hydrogen atom
    /// ([`AtomRef::is_plain_hydrogen`](crate::AtomRef::is_plain_hydrogen))
    /// is an implicit hydrogen of its neighbour.
    ///
    /// The other atoms stay in the same order. Stereo is kept as
    /// [`with_atoms`](Self::with_atoms) keeps it. A hydrogen atom that is
    /// not plain, such as deuterium or H⁺, stays an atom.
    ///
    /// A molecule with hydrogen atoms and the same molecule with hydrogen
    /// counts give the same result. Use this method before a calculation
    /// that must not depend on how the source wrote the hydrogens. RDKit
    /// removes the same hydrogen atoms when it reads a molecule.
    ///
    /// ```
    /// use mm_core::{BondOrder, Element, Hydrogens, MoleculeBuilder};
    ///
    /// let mut b = MoleculeBuilder::new();
    /// let hydrogen = b.add_atom(Element::Hydrogen);
    /// let oxygen = b.add_atom(Element::Oxygen);
    /// b.add_bond(hydrogen, oxygen, BondOrder::Single).unwrap();
    /// let water = b.build(Hydrogens::Infer).unwrap();
    ///
    /// let folded = water.fold_hydrogens().unwrap();
    /// assert_eq!(folded.molecule().len(), 1);
    /// assert_eq!(folded.map()[hydrogen], None);
    /// let copy = folded.map()[oxygen].unwrap();
    /// assert_eq!(folded.molecule().atom(copy).hydrogens, Some(2));
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`UnknownHydrogens`] if the implicit hydrogen count of an
    /// atom is not known.
    pub fn fold_hydrogens(&self) -> Result<Folded, UnknownHydrogens> {
        Ok(self.as_checked()?.fold_hydrogens())
    }
}

impl CheckedMolecule {
    /// Converts the plain hydrogen atoms to hydrogen counts. See
    /// [`Molecule::fold_hydrogens`].
    pub fn fold_hydrogens(&self) -> Folded {
        let (molecule, map) = self.copy_atoms(|atom| {
            let plain = atom
                .neighbours()
                .filter(|neighbour| neighbour.is_plain_hydrogen())
                .count();
            let hydrogens = u8::try_from(plain)
                .ok()
                .and_then(|plain| atom.hydrogens?.checked_add(plain))
                .expect("the counts are known, and an atom has fewer than 256 hydrogens");
            (!atom.is_plain_hydrogen()).then_some(Atom {
                hydrogens: Some(hydrogens),
                ..*atom
            })
        });
        let molecule = molecule
            .checked()
            .expect("each count is the sum of a known count and the hydrogen atoms");
        Folded { molecule, map }
    }
}

/// A molecule with its plain hydrogen atoms converted to hydrogen counts,
/// from [`Molecule::fold_hydrogens`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Folded {
    molecule: CheckedMolecule,
    map: AtomMap<Option<AtomId>>,
}

impl Folded {
    /// Returns the molecule without plain hydrogen atoms. Every atom has
    /// a known hydrogen count.
    pub fn molecule(&self) -> &CheckedMolecule {
        &self.molecule
    }

    /// Returns the molecule without plain hydrogen atoms, and discards the
    /// map.
    pub fn into_molecule(self) -> Molecule {
        self.molecule.into_molecule()
    }

    /// Returns the molecule without plain hydrogen atoms, with its check of
    /// the hydrogen counts, and discards the map.
    pub fn into_checked(self) -> CheckedMolecule {
        self.molecule
    }

    /// Returns a map from each atom of the source molecule to its atom in
    /// the folded molecule. A plain hydrogen atom of the source maps to
    /// `None`.
    pub fn map(&self) -> &AtomMap<Option<AtomId>> {
        &self.map
    }

    /// Returns the molecule without plain hydrogen atoms, and the
    /// [`map`](Self::map).
    pub fn into_parts(self) -> (CheckedMolecule, AtomMap<Option<AtomId>>) {
        (self.molecule, self.map)
    }
}

#[cfg(test)]
mod tests {
    use crate::{Atom, BondOrder, Element, Hydrogens, MoleculeBuilder};

    #[test]
    fn a_molecule_without_hydrogen_atoms_does_not_change() {
        let mut b = MoleculeBuilder::new();
        let carbon = b.add_atom(Element::Carbon);
        let oxygen = b.add_atom(Element::Oxygen);
        b.add_bond(carbon, oxygen, BondOrder::Single).unwrap();
        let methanol = b.build(Hydrogens::Infer).unwrap();

        let folded = methanol.fold_hydrogens().unwrap();
        assert_eq!(folded.molecule().as_molecule(), &methanol);
        assert_eq!(folded.map()[oxygen], Some(oxygen));
    }

    #[test]
    fn deuterium_stays_an_atom() {
        let mut b = MoleculeBuilder::new();
        let deuterium = b.add_atom(Atom {
            isotope: Some(2),
            ..Atom::new(Element::Hydrogen)
        });
        let oxygen = b.add_atom(Element::Oxygen);
        b.add_bond(deuterium, oxygen, BondOrder::Single).unwrap();
        let heavy_water = b.build(Hydrogens::Infer).unwrap();

        let folded = heavy_water.fold_hydrogens().unwrap().into_molecule();
        assert_eq!(folded.len(), 2);
    }

    #[test]
    fn an_unknown_hydrogen_count_is_an_error() {
        let mut b = MoleculeBuilder::new();
        let carbon = b.add_atom(Element::Carbon);
        let skeleton = b.build(Hydrogens::AsStated).unwrap();

        let unknown = skeleton.fold_hydrogens().unwrap_err();
        assert_eq!(unknown.atoms(), [carbon]);
    }
}

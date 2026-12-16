//! [`CheckedMolecule`]: a molecule in which the implicit hydrogen count of
//! each atom is known.

use std::borrow::Borrow;
use std::ops::Deref;

use crate::molecule::UnknownHydrogens;
use crate::{AtomId, BondId, Molecule};

/// A molecule in which the implicit hydrogen count ([`Atom::hydrogens`])
/// of each atom is known.
///
/// Many functions need the counts: canonical ranking, the possible stereo,
/// substructure search, and the classification of atoms. A function that
/// takes a `CheckedMolecule` needs no check and returns no
/// [`UnknownHydrogens`] error.
///
/// [`Molecule::checked`] makes a `CheckedMolecule` from an owned molecule.
/// [`Molecule::as_checked`] makes a `&CheckedMolecule` from a reference
/// and does not copy the molecule. A molecule read from SMILES always has
/// known counts, and `mm_parse::smiles::molecule` returns this type.
///
/// The type dereferences to [`Molecule`], so every method of `Molecule` is
/// also available.
///
/// ```
/// use mm_core::{BondOrder, Element, Hydrogens, MoleculeBuilder};
///
/// let mut b = MoleculeBuilder::new();
/// let carbon = b.add_atom(Element::Carbon);
/// let oxygen = b.add_atom(Element::Oxygen);
/// b.add_bond(carbon, oxygen, BondOrder::Single).unwrap();
///
/// let skeleton = b.clone().build(Hydrogens::AsStated).unwrap();
/// assert!(skeleton.checked().is_err());
///
/// let methanol = b.build(Hydrogens::Infer).unwrap().checked().unwrap();
/// let ranking = methanol.canonical_ranking();
/// assert_ne!(ranking.rank(carbon), ranking.rank(oxygen));
/// ```
///
/// [`Atom::hydrogens`]: crate::Atom::hydrogens
// The `repr(transparent)` lets `Molecule::as_checked` convert a reference.
#[derive(Debug, Clone, PartialEq, Eq)]
#[repr(transparent)]
pub struct CheckedMolecule(Molecule);

impl Molecule {
    /// Converts this molecule to a [`CheckedMolecule`].
    ///
    /// # Errors
    ///
    /// Returns [`UnknownHydrogens`] if the implicit hydrogen count of an
    /// atom is not known.
    pub fn checked(self) -> Result<CheckedMolecule, UnknownHydrogens> {
        self.check_hydrogens()?;
        Ok(CheckedMolecule(self))
    }

    /// Returns this molecule as a [`CheckedMolecule`]. The molecule is not
    /// copied.
    ///
    /// # Errors
    ///
    /// Returns [`UnknownHydrogens`] if the implicit hydrogen count of an
    /// atom is not known.
    pub fn as_checked(&self) -> Result<&CheckedMolecule, UnknownHydrogens> {
        self.check_hydrogens()?;
        let pointer = std::ptr::from_ref(self).cast::<CheckedMolecule>();
        // SAFETY: `CheckedMolecule` is `repr(transparent)` over `Molecule`,
        // so the two types have the same layout and the cast pointer is
        // valid and aligned. The reference has the lifetime of `self`, and
        // `CheckedMolecule` gives no mutable access, so the shared borrow
        // rules hold. The check above gives the invariant of the type.
        Ok(unsafe { &*pointer })
    }
}

impl CheckedMolecule {
    /// Returns the molecule.
    pub fn as_molecule(&self) -> &Molecule {
        &self.0
    }

    /// Returns the molecule and discards the check.
    pub fn into_molecule(self) -> Molecule {
        self.0
    }

    /// Returns the implicit hydrogen count of `atom`.
    ///
    /// # Panics
    ///
    /// Panics if `atom` is out of range. This occurs when the id comes from
    /// a different molecule.
    pub fn hydrogens(&self, atom: AtomId) -> u8 {
        self.0
            .atom(atom)
            .hydrogens
            .expect("a checked molecule has a known hydrogen count for each atom")
    }

    /// Returns the molecule made of `atoms` and the bonds between them. See
    /// [`Molecule::fragment`]. Each atom keeps its hydrogen count, so the
    /// fragment is also checked.
    ///
    /// # Panics
    ///
    /// Panics if an id is out of range. This occurs when the id comes from
    /// a different molecule.
    pub fn fragment(&self, atoms: &[AtomId]) -> CheckedMolecule {
        CheckedMolecule(self.0.fragment(atoms))
    }

    /// Returns a copy of the molecule without some of its stereo
    /// configurations. See [`Molecule::without_stereo`]. The hydrogen
    /// counts do not change, so the copy is also checked.
    pub fn without_stereo(
        &self,
        centre: impl Fn(AtomId) -> bool,
        bond: impl Fn(BondId) -> bool,
    ) -> CheckedMolecule {
        CheckedMolecule(self.0.without_stereo(centre, bond))
    }
}

impl Deref for CheckedMolecule {
    type Target = Molecule;

    fn deref(&self) -> &Molecule {
        &self.0
    }
}

impl AsRef<Molecule> for CheckedMolecule {
    fn as_ref(&self) -> &Molecule {
        &self.0
    }
}

impl Borrow<Molecule> for CheckedMolecule {
    fn borrow(&self) -> &Molecule {
        &self.0
    }
}

impl From<CheckedMolecule> for Molecule {
    fn from(checked: CheckedMolecule) -> Molecule {
        checked.0
    }
}

impl TryFrom<Molecule> for CheckedMolecule {
    type Error = UnknownHydrogens;

    fn try_from(molecule: Molecule) -> Result<CheckedMolecule, UnknownHydrogens> {
        molecule.checked()
    }
}

#[cfg(test)]
mod tests {
    use crate::{BondOrder, CheckedMolecule, Element, Hydrogens, Molecule, MoleculeBuilder};

    #[test]
    fn a_reference_is_checked_without_a_copy() {
        let mut b = MoleculeBuilder::new();
        let carbon = b.add_atom(Element::Carbon);
        let oxygen = b.add_atom(Element::Oxygen);
        b.add_bond(carbon, oxygen, BondOrder::Single).unwrap();
        let methanol = b.build(Hydrogens::Infer).unwrap();

        let checked = methanol.as_checked().unwrap();
        assert!(std::ptr::eq(checked.as_molecule(), &methanol));
        assert_eq!(checked.len(), 2);
    }

    #[test]
    fn an_unknown_count_is_refused() {
        let mut b = MoleculeBuilder::new();
        let carbon = b.add_atom(Element::Carbon);
        let skeleton = b.build(Hydrogens::AsStated).unwrap();

        assert_eq!(skeleton.as_checked().unwrap_err().atoms(), [carbon]);
        assert_eq!(skeleton.clone().checked().unwrap_err().atoms(), [carbon]);
        assert_eq!(
            CheckedMolecule::try_from(skeleton).unwrap_err().atoms(),
            [carbon]
        );
    }

    #[test]
    fn a_checked_molecule_without_stereo_is_the_molecule_without_stereo() {
        let mut b = MoleculeBuilder::new();
        let carbon = b.add_atom(Element::Carbon);
        let oxygen = b.add_atom(Element::Oxygen);
        b.add_bond(carbon, oxygen, BondOrder::Single).unwrap();
        let methanol = b.build(Hydrogens::Infer).unwrap();

        let checked = methanol.as_checked().unwrap();
        assert_eq!(
            checked.without_stereo(|_| true, |_| true).as_molecule(),
            &methanol.without_stereo(|_| true, |_| true)
        );
    }

    #[test]
    fn a_conversion_and_its_reverse_give_the_same_molecule() {
        let mut b = MoleculeBuilder::new();
        let carbon = b.add_atom(Element::Carbon);
        let oxygen = b.add_atom(Element::Oxygen);
        b.add_bond(carbon, oxygen, BondOrder::Single).unwrap();
        let methanol = b.build(Hydrogens::Infer).unwrap();

        let checked = CheckedMolecule::try_from(methanol.clone()).unwrap();
        assert_eq!(Molecule::from(checked.clone()), methanol);
        assert_eq!(checked.into_molecule(), methanol);
    }

    #[test]
    fn a_checked_molecule_gives_the_results_of_the_molecule() {
        let mut b = MoleculeBuilder::new();
        let carbon = b.add_atom(Element::Carbon);
        let oxygen = b.add_atom(Element::Oxygen);
        b.add_bond(carbon, oxygen, BondOrder::Single).unwrap();
        let methanol = b.build(Hydrogens::Infer).unwrap();

        let checked = methanol.as_checked().unwrap();
        assert_eq!(
            checked.canonical_ranking(),
            methanol.canonical_ranking().unwrap()
        );
        assert_eq!(
            checked.possible_stereo(),
            methanol.possible_stereo().unwrap()
        );
    }
}

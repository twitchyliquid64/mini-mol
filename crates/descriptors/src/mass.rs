//! The average and the exact mass of a molecule.

use mm_core::{AtomRef, Element};

use crate::Descriptors;

/// The mass of an electron, in daltons (CODATA 2018). RDKit subtracts it
/// once for each unit of positive charge and adds it once for each unit of
/// negative charge.
const ELECTRON_MASS: f64 = 5.485_799_090_65e-4;

impl Descriptors {
    /// Returns the average molecular weight, in daltons, as RDKit's
    /// `Descriptors.MolWt`.
    ///
    /// An atom with no isotope counts its average atomic weight. An atom
    /// with an isotope ([`Atom::isotope`](mm_core::Atom::isotope)) counts
    /// the mass of that isotope. Each implicit hydrogen counts the average
    /// weight of hydrogen.
    /// A wildcard atom counts 0, also with an isotope. The isotope of a
    /// wildcard is a label, not a mass.
    ///
    /// The atomic weights are those of RDKit, which are older IUPAC values
    /// ([`Element::standard_weight`]).
    /// [`Formula::weight`](mm_core::Formula::weight) uses
    /// [`Element::atomic_weight`] instead and ignores isotopes, so the two
    /// results can differ, for example by 0.007 for each sulfur atom.
    ///
    /// Returns `None` if an atom has an isotope with no known mass
    /// ([`Element::isotope_mass`]).
    pub fn molecular_weight(&self) -> Option<f64> {
        self.molecule.atoms().try_fold(0.0, |sum, atom| {
            let mass = match (atom.element(), atom.isotope) {
                (None, _) => 0.0,
                (Some(element), Some(number)) => element.isotope_mass(number)?,
                (Some(element), None) => element.standard_weight(),
            };
            Some(sum + mass + implicit(atom) * Element::Hydrogen.standard_weight())
        })
    }

    /// Returns the exact (monoisotopic) mass, in daltons, as RDKit's
    /// `Descriptors.ExactMolWt`.
    ///
    /// An atom with no isotope counts the mass of the most abundant isotope
    /// of its element ([`Element::monoisotopic_mass`]). An atom with an
    /// isotope counts the mass of that isotope. Each implicit hydrogen
    /// counts the mass of ¹H. The mass of one electron is subtracted for
    /// each unit of positive formal charge, and added for each unit of
    /// negative charge.
    /// A wildcard atom counts 0, also with an isotope.
    ///
    /// Returns `None` if an atom has an isotope with no known mass.
    pub fn exact_mass(&self) -> Option<f64> {
        self.molecule.atoms().try_fold(0.0, |sum, atom| {
            let mass = match (atom.element(), atom.isotope) {
                (None, _) => 0.0,
                (Some(element), Some(number)) => element.isotope_mass(number)?,
                (Some(element), None) => element.monoisotopic_mass(),
            };
            let electrons = f64::from(atom.charge) * ELECTRON_MASS;
            let hydrogens = implicit(atom) * Element::Hydrogen.monoisotopic_mass();
            Some(sum + mass - electrons + hydrogens)
        })
    }
}

/// Returns the number of implicit hydrogens of `atom`.
fn implicit(atom: AtomRef<'_>) -> f64 {
    f64::from(atom.hydrogens.expect("Descriptors::new checks the counts"))
}

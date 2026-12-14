//! A molecule prepared for perception: [`Reactant`].

use std::sync::OnceLock;

use mm_algo::{FunctionalGroup, PiSystems, functional_groups, pi_systems};
use mm_core::{CanonicalRanking, Molecule, UnknownHydrogens};
use mm_query::Target;

/// A molecule with known hydrogen counts, prepared for perception.
///
/// Every perception function of this crate takes a `&Reactant`. The
/// reactant calculates the results that several functions share at their
/// first use and keeps them: the π systems, the functional groups, the
/// symmetry classes and the target for substructure search. A function that
/// does not use a result does not calculate it.
///
/// The molecule is used as written. An amine is a base and an ammonium ion
/// is an acid. To apply the conditions of a reaction, change the molecule
/// first (for example with `mm_standardise::protonate`) and make a new
/// reactant.
#[derive(Debug)]
pub struct Reactant<'m> {
    molecule: &'m Molecule,
    pi_systems: OnceLock<PiSystems>,
    groups: OnceLock<Vec<FunctionalGroup>>,
    symmetry: OnceLock<CanonicalRanking>,
    target: OnceLock<Target<'m>>,
}

impl<'m> Reactant<'m> {
    /// Prepares `molecule` for perception.
    ///
    /// # Errors
    ///
    /// Returns [`UnknownHydrogens`] if the hydrogen count of an atom is
    /// unknown ([`Molecule::check_hydrogens`]). The hydrogen count
    /// distinguishes the oxygen of an alcohol from the oxygen of an
    /// alkoxide.
    pub fn new(molecule: &'m Molecule) -> Result<Self, UnknownHydrogens> {
        molecule.check_hydrogens()?;
        Ok(Reactant {
            molecule,
            pi_systems: OnceLock::new(),
            groups: OnceLock::new(),
            symmetry: OnceLock::new(),
            target: OnceLock::new(),
        })
    }

    /// Returns the molecule.
    pub fn molecule(&self) -> &'m Molecule {
        self.molecule
    }

    /// Returns the π systems of the molecule, by Hückel's method
    /// ([`mm_algo::pi_systems`]).
    pub fn pi_systems(&self) -> &PiSystems {
        self.pi_systems.get_or_init(|| {
            pi_systems(self.molecule).expect("Reactant::new checks the hydrogen counts")
        })
    }

    /// Returns the functional groups of the molecule
    /// ([`mm_algo::functional_groups`]).
    pub fn groups(&self) -> &[FunctionalGroup] {
        self.groups.get_or_init(|| {
            functional_groups(self.molecule).expect("Reactant::new checks the hydrogen counts")
        })
    }

    /// Returns the canonical ranking of the molecule without its stereo
    /// configurations. Its [`class`](CanonicalRanking::class) is the
    /// symmetry class of each atom.
    ///
    /// The ranking does not use the stereo, so that enantiotopic atoms are
    /// in one class. The two methyl groups of meso-2,3-butanediol are
    /// enantiotopic. No automorphism that keeps the stated configurations
    /// maps one to the other, because the mirror plane exchanges the R and
    /// the S centre. A configuration on an atom that is not a stereocentre,
    /// as in `C[C@H](C)O`, also does not divide a class.
    pub fn symmetry(&self) -> &CanonicalRanking {
        self.symmetry.get_or_init(|| {
            self.molecule
                .without_stereo(|_| true, |_| true)
                .canonical_ranking()
                .expect("Reactant::new checks the hydrogen counts")
        })
    }

    /// Returns the target for substructure search with the SMARTS tables of
    /// this crate.
    #[allow(dead_code)] // The SMARTS tables of the later modules use it.
    pub(crate) fn target(&self) -> &Target<'m> {
        self.target.get_or_init(|| {
            Target::new(self.molecule).expect("Reactant::new checks the hydrogen counts")
        })
    }
}

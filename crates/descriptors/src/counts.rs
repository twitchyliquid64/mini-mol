//! Counts of atoms and rings.

use mm_core::{AtomId, BondOrder, Element, Ring};

use crate::Descriptors;

/// The kind of ring, by its atoms, that a ring count includes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Atoms {
    /// Every ring.
    Any,
    /// A ring with at least one atom that is not carbon.
    Hetero,
    /// A ring of carbon atoms only.
    Carbon,
}

/// The kind of ring, by its bonds, that a ring count includes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Bonds {
    /// Every bond is aromatic.
    Aromatic,
    /// At least one bond is not aromatic.
    Aliphatic,
    /// Every bond is a single bond that is not aromatic.
    Saturated,
    /// Any bonds.
    Any,
}

impl Descriptors {
    /// Returns the number of atoms that are not carbon or hydrogen, as
    /// RDKit's `CalcNumHeteroatoms`. A wildcard is not a heteroatom.
    pub fn heteroatoms(&self) -> usize {
        self.molecule
            .atoms()
            .filter(|atom| {
                atom.element()
                    .is_some_and(|element| !matches!(element, Element::Carbon | Element::Hydrogen))
            })
            .count()
    }

    /// Returns the fraction of the carbon atoms that are sp³: the carbon
    /// atoms with four neighbours, hydrogens included, divided by all
    /// carbon atoms. This is RDKit's `CalcFractionCSP3`. A molecule with no
    /// carbon gives 0.
    pub fn fraction_sp3(&self) -> f64 {
        let (sp3, carbons) = self
            .molecule
            .atoms()
            .filter(|atom| atom.is(Element::Carbon))
            .fold((0_u32, 0_u32), |(sp3, carbons), atom| {
                let four = atom.degree() + usize::from(atom.hydrogens.unwrap_or(0)) == 4;
                (sp3 + u32::from(four), carbons + 1)
            });
        if carbons == 0 {
            0.0
        } else {
            f64::from(sp3) / f64::from(carbons)
        }
    }

    /// Returns the number of rings, as RDKit's `CalcNumRings`: the number
    /// of relevant cycles ([`Molecule::rings`]).
    ///
    /// For most molecules this is the size of a smallest set of smallest
    /// rings (SSSR): the number of bonds, minus the number of atoms, plus
    /// the number of connected components. A cage has more relevant cycles
    /// than that: cubane has 6, one for each face, and an SSSR has 5. RDKit
    /// counts a symmetrised SSSR, which also has 6.
    ///
    /// [`Molecule::rings`]: mm_core::Molecule::rings
    pub fn rings(&self) -> usize {
        self.molecule.rings().len()
    }

    /// Returns the number of aromatic rings, as RDKit's
    /// `CalcNumAromaticRings`. A ring is aromatic if each of its bonds is
    /// in a ring that is aromatic by Hückel's rule.
    ///
    /// The ring counts use the relevant cycles, as [`rings`](Self::rings)
    /// does.
    pub fn aromatic_rings(&self) -> usize {
        self.count_rings(Bonds::Aromatic, Atoms::Any)
    }

    /// Returns the number of aromatic rings with at least one atom that is
    /// not carbon, as RDKit's `CalcNumAromaticHeterocycles`.
    pub fn aromatic_heterocycles(&self) -> usize {
        self.count_rings(Bonds::Aromatic, Atoms::Hetero)
    }

    /// Returns the number of aromatic rings of carbon atoms only, as
    /// RDKit's `CalcNumAromaticCarbocycles`.
    pub fn aromatic_carbocycles(&self) -> usize {
        self.count_rings(Bonds::Aromatic, Atoms::Carbon)
    }

    /// Returns the number of rings with at least one bond that is not
    /// aromatic, as RDKit's `CalcNumAliphaticRings`.
    pub fn aliphatic_rings(&self) -> usize {
        self.count_rings(Bonds::Aliphatic, Atoms::Any)
    }

    /// Returns the number of aliphatic rings with at least one atom that is
    /// not carbon, as RDKit's `CalcNumAliphaticHeterocycles`.
    pub fn aliphatic_heterocycles(&self) -> usize {
        self.count_rings(Bonds::Aliphatic, Atoms::Hetero)
    }

    /// Returns the number of aliphatic rings of carbon atoms only, as
    /// RDKit's `CalcNumAliphaticCarbocycles`.
    pub fn aliphatic_carbocycles(&self) -> usize {
        self.count_rings(Bonds::Aliphatic, Atoms::Carbon)
    }

    /// Returns the number of rings with only single bonds that are not
    /// aromatic, as RDKit's `CalcNumSaturatedRings`.
    pub fn saturated_rings(&self) -> usize {
        self.count_rings(Bonds::Saturated, Atoms::Any)
    }

    /// Returns the number of saturated rings with at least one atom that is
    /// not carbon, as RDKit's `CalcNumSaturatedHeterocycles`.
    pub fn saturated_heterocycles(&self) -> usize {
        self.count_rings(Bonds::Saturated, Atoms::Hetero)
    }

    /// Returns the number of saturated rings of carbon atoms only, as
    /// RDKit's `CalcNumSaturatedCarbocycles`.
    pub fn saturated_carbocycles(&self) -> usize {
        self.count_rings(Bonds::Saturated, Atoms::Carbon)
    }

    /// Returns the number of rings with at least one atom that is not
    /// carbon, as RDKit's `CalcNumHeterocycles`.
    pub fn heterocycles(&self) -> usize {
        self.count_rings(Bonds::Any, Atoms::Hetero)
    }

    /// Returns the number of rings whose bonds and atoms are of the given
    /// kinds.
    fn count_rings(&self, bonds: Bonds, atoms: Atoms) -> usize {
        self.molecule
            .rings()
            .iter()
            .filter(|ring| self.ring_bonds_are(ring, bonds) && self.ring_atoms_are(ring, atoms))
            .count()
    }

    fn ring_bonds_are(&self, ring: &Ring, kind: Bonds) -> bool {
        let mut bonds = ring.bonds().iter().map(|&id| self.molecule.bond(id));
        match kind {
            Bonds::Aromatic => bonds.all(|bond| self.aromatic_bonds[bond.id()]),
            Bonds::Aliphatic => bonds.any(|bond| !self.aromatic_bonds[bond.id()]),
            Bonds::Saturated => bonds
                .all(|bond| bond.order() == BondOrder::Single && !self.aromatic_bonds[bond.id()]),
            Bonds::Any => true,
        }
    }

    fn ring_atoms_are(&self, ring: &Ring, kind: Atoms) -> bool {
        let mut elements = ring
            .atoms()
            .iter()
            .map(|&id| self.molecule.atom(id).element());
        match kind {
            Atoms::Any => true,
            // A wildcard is neither a heteroatom nor a carbon atom.
            Atoms::Hetero => elements.any(|element| element.is_some_and(|e| e != Element::Carbon)),
            Atoms::Carbon => elements.all(|element| element == Some(Element::Carbon)),
        }
    }

    /// Returns the number of atoms that can be tetrahedral stereocentres,
    /// with or without a specified configuration, as RDKit's
    /// `CalcNumAtomStereoCenters`. The atoms are those of
    /// [`CheckedMolecule::possible_stereo`](mm_core::CheckedMolecule::possible_stereo).
    pub fn stereocentres(&self) -> usize {
        self.possible_centres().count()
    }

    /// Returns the number of atoms that can be tetrahedral stereocentres
    /// and have no specified configuration, as RDKit's
    /// `CalcNumUnspecifiedAtomStereoCenters`.
    pub fn unspecified_stereocentres(&self) -> usize {
        self.possible_centres()
            .filter(|&id| self.molecule.atom(id).stereo().is_none())
            .count()
    }

    fn possible_centres(&self) -> impl Iterator<Item = AtomId> + use<> {
        let possible = self.molecule.possible_stereo();
        possible.centres().to_vec().into_iter()
    }
}

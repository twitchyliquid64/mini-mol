//! Molecular descriptors: the numeric properties that are used to filter
//! and describe small molecules, such as the molecular weight, log P, the
//! polar surface area and the counts of the rule of five.
//!
//! Each descriptor has the definition of an RDKit function, which the
//! documentation of the method names. The test `tests/rdkit.rs` compares
//! the values with RDKit for several hundred molecules.
//!
//! [`Descriptors::new`] checks a molecule once. The methods then do not
//! fail, except where a table has no value (see
//! [`Descriptors::molecular_weight`]).
//!
//! ```
//! use mm_descriptors::Descriptors;
//!
//! let aspirin = mm_parse::smiles::parse("CC(=O)Oc1ccccc1C(=O)O")?.into_molecule();
//! let d = Descriptors::new(&aspirin)?;
//! assert_eq!(d.heavy_atoms(), 13);
//! assert!((d.molecular_weight().unwrap() - 180.159).abs() < 1e-3);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! # Hydrogen atoms
//!
//! The descriptors are calculated on a copy of the molecule in which each
//! plain hydrogen atom ([`AtomRef::is_plain_hydrogen`]) is an implicit
//! hydrogen of its neighbour. RDKit reads SMILES in the same way. A
//! molecule written with explicit hydrogen atoms therefore has the same
//! descriptors as the same molecule without them.
//!
//! # Aromaticity
//!
//! A ring is aromatic by Hückel's rule
//! ([`Aromaticity::default`](mm_core::Aromaticity::default)), as in
//! the substructure search. RDKit has a different model of aromaticity.
//! The two models give different results for some rings, for example the
//! rings of azulene, and every descriptor that uses aromaticity can then
//! differ from RDKit.

mod counts;
mod crippen;
mod data;
mod entries;
mod lipinski;
mod mass;
mod qed;
mod tpsa;

use std::sync::OnceLock;

use mm_core::{
    Atom, AtomId, AtomMap, AtomRef, BondMap, Hydrogens, Molecule, MoleculeBuilder, UnknownHydrogens,
};
use mm_query::Target;

pub use crippen::Contribution;
pub use entries::{Entry, Value};
pub use qed::{QedProperties, QedWeights};
pub use tpsa::PolarAtoms;

/// A molecule prepared for the calculation of its descriptors.
#[derive(Debug, Clone)]
pub struct Descriptors {
    /// The molecule with each plain hydrogen atom folded into the count of
    /// its neighbour.
    molecule: Molecule,
    /// For each atom of the molecule that the caller gave, its atom in
    /// `molecule`. A plain hydrogen atom has none.
    folded: AtomMap<Option<AtomId>>,
    /// For each bond of `molecule`, whether it is in a ring that is
    /// aromatic by Hückel's rule.
    aromatic_bonds: BondMap<bool>,
    /// The Crippen contributions of the atoms of the input molecule,
    /// calculated when first needed.
    crippen: OnceLock<AtomMap<Contribution>>,
    /// The properties of QED, calculated when first needed.
    qed: OnceLock<Option<QedProperties>>,
}

impl Descriptors {
    /// Prepares `molecule` for the calculation of its descriptors.
    ///
    /// # Errors
    ///
    /// Returns [`UnknownHydrogens`] if the implicit hydrogen count of an
    /// atom is not known. Every descriptor needs the counts.
    /// [`Molecule::infer_hydrogens`] makes them known.
    pub fn new(molecule: &Molecule) -> Result<Descriptors, UnknownHydrogens> {
        molecule.check_hydrogens()?;
        let (folded_molecule, folded) = fold_hydrogens(molecule);
        let target = Target::new(&folded_molecule).expect("the hydrogen counts are known");
        let aromatic_bonds = folded_molecule
            .bonds()
            .map(|bond| {
                let (a, b) = bond.ends();
                target.is_aromatic_bond(a.id(), b.id())
            })
            .collect();
        Ok(Descriptors {
            molecule: folded_molecule,
            folded,
            aromatic_bonds,
            crippen: OnceLock::new(),
            qed: OnceLock::new(),
        })
    }

    /// Returns the molecule that the descriptors describe: the input with
    /// each plain hydrogen atom folded into the implicit hydrogen count of
    /// its neighbour.
    pub fn molecule(&self) -> &Molecule {
        &self.molecule
    }

    /// Returns a [`Target`] for substructure search in
    /// [`molecule`](Self::molecule).
    pub(crate) fn target(&self) -> Target<'_> {
        Target::new(&self.molecule).expect("the hydrogen counts are known")
    }

    /// Returns the number of atoms that are not hydrogen, as RDKit's
    /// `HeavyAtomCount`.
    pub fn heavy_atoms(&self) -> usize {
        self.molecule
            .atoms()
            .filter(|&atom| !is_hydrogen(atom))
            .count()
    }

    /// Returns the sum of the formal charges, as RDKit's `GetFormalCharge`.
    pub fn formal_charge(&self) -> i32 {
        self.molecule
            .atoms()
            .map(|atom| i32::from(atom.charge))
            .sum()
    }
}

/// Returns a copy of `molecule` in which each plain hydrogen atom is an
/// implicit hydrogen of its neighbour, and the map from the atoms of
/// `molecule` to the atoms of the copy.
///
/// The hydrogen counts of `molecule` must be known.
fn fold_hydrogens(molecule: &Molecule) -> (Molecule, AtomMap<Option<AtomId>>) {
    let mut builder = MoleculeBuilder::new();
    let folded = builder.append(molecule, |atom| {
        let plain = atom
            .neighbours()
            .filter(|neighbour| neighbour.is_plain_hydrogen())
            .count();
        let hydrogens = atom
            .hydrogens
            .expect("the caller checks the hydrogen counts");
        let hydrogens = u8::try_from(plain)
            .ok()
            .and_then(|plain| hydrogens.checked_add(plain))
            .expect("an atom has fewer than 256 hydrogens");
        (!atom.is_plain_hydrogen()).then_some(Atom {
            hydrogens: Some(hydrogens),
            ..*atom
        })
    });
    let copy = builder
        .build(Hydrogens::AsStated)
        .expect("a copy of a valid molecule with fewer atoms and the same bond orders");
    (copy, folded)
}

/// Returns whether `atom` is a hydrogen atom of any kind.
fn is_hydrogen(atom: AtomRef<'_>) -> bool {
    atom.element == mm_core::Element::Hydrogen
}

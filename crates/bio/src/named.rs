//! Naming part of a molecule by comparing it with the same part cut from
//! reference molecules.

use mm_algo::fragment;
use mm_core::{AtomId, Matching, Molecule, StereoMatching};

/// The parts that have names: each name with a part cut from a reference,
/// and a number that must also agree (what it counts is the caller's).
pub(crate) struct Named<T> {
    parts: Vec<(T, usize, Molecule)>,
}

impl<T: Copy> Named<T> {
    pub(crate) fn new() -> Named<T> {
        Named { parts: Vec::new() }
    }

    pub(crate) fn add(&mut self, name: T, count: usize, mol: &Molecule, atoms: &[AtomId]) {
        self.parts.push((name, count, fragment(mol, atoms)));
    }

    /// The name of the part of `mol` made of `atoms`. Stereo within the
    /// part is not compared.
    pub(crate) fn name(&self, count: usize, mol: &Molecule, atoms: &[AtomId]) -> Option<T> {
        let part = fragment(mol, atoms);
        let matching = Matching {
            stereo: StereoMatching::Ignored,
        };
        self.parts
            .iter()
            .find(|(_, n, known)| *n == count && part.is_same_molecule_with(known, matching))
            .map(|&(name, _, _)| name)
    }
}

/// Reads a reference molecule, which is written here and known to be good.
pub(crate) fn reference(smiles: &str) -> Molecule {
    mm_parse::smiles::parse(smiles)
        .unwrap_or_else(|e| panic!("reference {smiles}: {e}"))
        .into_molecule()
}

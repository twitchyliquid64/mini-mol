//! Names a part of a molecule by comparison with the same part cut from
//! reference molecules.

use mm_algo::fragment;
use mm_core::{AtomId, Matching, Molecule, StereoMatching};

/// A table of named parts. Each entry has a name, a part cut from a
/// reference molecule, and a count that must also match. The caller
/// decides what the count means. Atoms of a reference part can have
/// labels, and a matching part receives those labels.
pub(crate) struct Named<T, L = ()> {
    parts: Vec<Part<T, L>>,
}

struct Part<T, L> {
    name: T,
    count: usize,
    mol: Molecule,
    /// The label of each atom of `mol`.
    labels: Vec<Option<L>>,
}

/// Returns the atoms in the order that a fragment stores them: sorted by
/// id, without duplicates.
fn in_order(atoms: &[AtomId]) -> Vec<AtomId> {
    let mut atoms = atoms.to_vec();
    atoms.sort();
    atoms.dedup();
    atoms
}

impl<T: Copy, L: Copy> Named<T, L> {
    pub(crate) fn new() -> Named<T, L> {
        Named { parts: Vec::new() }
    }

    /// Adds the part of `mol` made of `atoms` under `name`. `labels` gives
    /// the label of each atom that has one.
    pub(crate) fn add(
        &mut self,
        name: T,
        count: usize,
        mol: &Molecule,
        atoms: &[AtomId],
        labels: &[(AtomId, L)],
    ) {
        let labels = in_order(atoms)
            .iter()
            .map(|id| labels.iter().find(|(at, _)| at == id).map(|&(_, l)| l))
            .collect();
        self.parts.push(Part {
            name,
            count,
            mol: fragment(mol, atoms),
            labels,
        });
    }

    /// Returns the name of the part of `mol` made of `atoms`. The
    /// comparison ignores stereochemistry within the part.
    pub(crate) fn name(&self, count: usize, mol: &Molecule, atoms: &[AtomId]) -> Option<T> {
        self.find(count, mol, atoms).map(|(name, _)| name)
    }

    /// Returns the name of the part of `mol` made of `atoms`, and the
    /// label that each of its atoms receives from the reference.
    pub(crate) fn find(
        &self,
        count: usize,
        mol: &Molecule,
        atoms: &[AtomId],
    ) -> Option<(T, Vec<(L, AtomId)>)> {
        let part = fragment(mol, atoms);
        let atoms = in_order(atoms);
        let matching = Matching {
            stereo: StereoMatching::Ignored,
        };
        self.parts
            .iter()
            .filter(|known| known.count == count)
            .find_map(|known| {
                let onto = part.map_onto_with(&known.mol, matching)?;
                let labels = onto
                    .values()
                    .iter()
                    .zip(&atoms)
                    .filter_map(|(to, &id)| Some((known.labels[(*to)?.index()]?, id)))
                    .collect();
                Some((known.name, labels))
            })
    }
}

/// Parses a reference molecule from SMILES.
///
/// # Panics
///
/// Panics if `smiles` does not parse. The references are constants in
/// this crate, so a failure is a bug.
pub(crate) fn reference(smiles: &str) -> Molecule {
    mm_parse::smiles::parse(smiles)
        .unwrap_or_else(|e| panic!("reference {smiles}: {e}"))
        .into_molecule()
}

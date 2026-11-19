//! Naming part of a molecule by comparing it with the same part cut from
//! reference molecules.

use mm_algo::fragment;
use mm_core::{AtomId, Matching, Molecule, StereoMatching};

/// The parts that have names: each name with a part cut from a reference,
/// and a number that must also agree (what it counts is the caller's).
/// Atoms of a reference part may have labels of their own, which a part
/// found to be the same takes on.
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

/// The atoms as a fragment holds them: in id order, each once.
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

    /// Adds the part of `mol` made of `atoms` as `name`, with `labels` on
    /// those of its atoms that have one.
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

    /// The name of the part of `mol` made of `atoms`. Stereo within the
    /// part is not compared.
    pub(crate) fn name(&self, count: usize, mol: &Molecule, atoms: &[AtomId]) -> Option<T> {
        self.find(count, mol, atoms).map(|(name, _)| name)
    }

    /// The name of the part of `mol` made of `atoms`, and the label of
    /// each of its atoms that takes one from the reference.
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

/// Reads a reference molecule, which is written here and known to be good.
pub(crate) fn reference(smiles: &str) -> Molecule {
    mm_parse::smiles::parse(smiles)
        .unwrap_or_else(|e| panic!("reference {smiles}: {e}"))
        .into_molecule()
}

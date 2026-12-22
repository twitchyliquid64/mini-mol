//! Steps that each function of this crate uses to finish its result.

use mm_core::{Atom, AtomId, AtomMap, CheckedMolecule, Hydrogens, MoleculeBuilder};

/// Builds the molecule of `builder` and infers each hydrogen count that
/// the builder does not state.
///
/// `map` gives the atom of the builder for each atom of `source`. An atom
/// with no known valences, such as a metal, gets no inferred count. It
/// keeps the count that it has in `source`.
pub(crate) fn build_with_inferred_counts(
    builder: MoleculeBuilder,
    source: &CheckedMolecule,
    map: &AtomMap<Option<AtomId>>,
) -> CheckedMolecule {
    let inferred = builder
        .build(Hydrogens::Infer)
        .expect("the builder has bonds and stereo of the source molecule only");
    let mut stated: AtomMap<Option<u8>> = AtomMap::new(&inferred, None);
    for atom in source.atoms() {
        if let Some(copy) = map[atom.id()] {
            stated[copy] = atom.hydrogens;
        }
    }
    inferred
        .with_atoms(|atom| {
            Some(Atom {
                hydrogens: atom.hydrogens.or(stated[atom.id()]),
                ..*atom
            })
        })
        .checked()
        .expect("each atom has an inferred count, a stated count, or the count of the source")
}

/// Returns a copy of `molecule` without each stated configuration that
/// gives no stereoisomer ([`CheckedMolecule::effective_stereo`]).
pub(crate) fn with_effective_stereo(molecule: &CheckedMolecule) -> CheckedMolecule {
    let effective = molecule.effective_stereo();
    molecule.without_stereo(
        |centre| !effective.centres().contains(&centre),
        |bond| !effective.bonds().contains(&bond),
    )
}

//! Rebuilds a molecule with some of its atoms changed or removed.

use mm_core::{Atom, AtomRef, Hydrogens, Molecule, MoleculeBuilder};

/// Builds a copy of `mol` from the atoms that `atom` returns.
///
/// `atom` returns the atom to put in the copy, or `None` to remove the
/// atom. The kept atoms stay in the same order. The copy has every bond
/// between two kept atoms. Stereo is kept as [`MoleculeBuilder::append`]
/// keeps it.
pub(crate) fn rebuild(mol: &Molecule, atom: impl Fn(AtomRef<'_>) -> Option<Atom>) -> Molecule {
    let mut b = MoleculeBuilder::new();
    b.append(mol, atom);
    b.build(Hydrogens::AsStated)
        .expect("every aromatic bond was given the order it had")
}

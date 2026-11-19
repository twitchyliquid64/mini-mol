//! Making a molecule over again with some of its atoms changed or left out.

use mm_core::{Atom, AtomRef, Hydrogens, Molecule, MoleculeBuilder};

/// Builds `mol` again from the atoms `atom` gives, as it gives them, in the
/// same order, with every bond between two atoms that are kept, and its
/// stereo as [`MoleculeBuilder::append`] keeps it.
pub(crate) fn rebuild(mol: &Molecule, atom: impl Fn(AtomRef<'_>) -> Option<Atom>) -> Molecule {
    let mut b = MoleculeBuilder::new();
    b.append(mol, atom);
    b.build(Hydrogens::AsStated)
        .expect("every aromatic bond was given the order it had")
}

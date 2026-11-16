//! Cutting part of a molecule out as a molecule of its own: [`fragment`].

use mm_core::{AtomId, Molecule};

use crate::rebuild::rebuild;

/// The molecule made of `atoms` and the bonds of `mol` between them.
///
/// The atoms come in the order they have in `mol`, whatever order they are
/// given in. Each is copied as it is, hydrogen count included, so an atom
/// that had a bond to an atom left out is a bond short: the cut is not
/// capped with a hydrogen. That is what lets two fragments cut the same way
/// be compared with
/// [`is_same_molecule`](mm_core::Molecule::is_same_molecule).
///
/// A tetrahedral centre or double-bond geometry is kept only if every atom
/// it is told by is among `atoms`.
///
/// # Panics
///
/// If an id is out of range, which means it came from a different molecule.
pub fn fragment(mol: &Molecule, atoms: &[AtomId]) -> Molecule {
    let mut keep = vec![false; mol.len()];
    for &id in atoms {
        keep[mol.atom(id).id().index()] = true;
    }
    rebuild(mol, |atom| keep[atom.id().index()].then_some(*atom))
}

//! Extracts part of a molecule as a new molecule: [`fragment`].

use mm_core::{AtomId, AtomMap, Molecule};

use crate::rebuild::rebuild;

/// Returns the molecule made of `atoms` and the bonds of `mol` between
/// them.
///
/// The atoms are in the order they have in `mol`, regardless of their
/// order in `atoms`. Each atom is copied unchanged, including its hydrogen
/// count. An atom that had a bond to a removed atom therefore has one bond
/// fewer: the cut is not capped with a hydrogen. As a result, two
/// fragments cut in the same way can be compared with
/// [`is_same_molecule`](mm_core::Molecule::is_same_molecule).
///
/// A tetrahedral centre or a double-bond configuration is kept only if
/// every atom that defines it is in `atoms`.
///
/// # Panics
///
/// Panics if an id is out of range. This occurs when the id comes from a
/// different molecule.
pub fn fragment(mol: &Molecule, atoms: &[AtomId]) -> Molecule {
    let mut keep = AtomMap::new(mol, false);
    for &id in atoms {
        keep[id] = true;
    }
    rebuild(mol, |atom| keep[atom.id()].then_some(*atom))
}

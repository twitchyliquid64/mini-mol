//! Removes charges from a molecule by changing hydrogen counts:
//! [`neutralise`].

use mm_core::{Atom, AtomRef, Molecule};

/// Returns `mol` with each charge removed that a change in hydrogen count
/// can remove.
///
/// A negative atom gains hydrogens and a positive atom loses them. For
/// example, a carboxylate `C(=O)[O-]` becomes the acid `C(=O)O`, and an
/// ammonium `[NH3+]` becomes the amine `N`. Zwitterionic glycine becomes
/// neutral glycine.
///
/// Only hydrogen counts and charges change, so every
/// [`AtomId`](mm_core::AtomId) refers to the same atom in the result.
///
/// These atoms keep their charge:
///
/// - a positive atom with no hydrogens to lose, such as a quaternary
///   `[N+]`;
/// - a negative atom bonded to such a positive atom, such as the oxygen of
///   a nitro group or an N-oxide (these charges are part of the bonding);
/// - an atom that would have an abnormal valence for its element after
///   the change, such as a borate `[B-]`;
/// - an isolated atom with no hydrogens, such as `[Na+]` or `[Cl-]`;
/// - an atom whose hydrogen count is unknown, or a positive atom whose
///   hydrogens are all explicit. This function does not remove explicit
///   hydrogens.
///
/// The change is formal. This function does not predict the protonation
/// state of the molecule in water.
///
/// `mm_standardise::uncharge` is a different operation, which follows the
/// `Uncharger` of RDKit. It keeps the sum of the charges at zero where an
/// atom must keep its charge. For betaine, `C[N+](C)(C)CC(=O)[O-]`, this
/// function gives the cation `C[N+](C)(C)CC(=O)O`, and `uncharge` gives the
/// zwitterion unchanged.
pub fn neutralise(mol: &Molecule) -> Molecule {
    mol.with_atoms(|atom| {
        Some(match neutral_hydrogens(atom) {
            Some(hydrogens) => Atom {
                charge: 0,
                hydrogens: Some(hydrogens),
                ..*atom
            },
            None => *atom,
        })
    })
}

/// Returns the implicit hydrogen count of `atom` after its charge is
/// removed, or `None` if the atom has no charge or keeps its charge.
fn neutral_hydrogens(atom: AtomRef<'_>) -> Option<u8> {
    let hydrogens = atom.hydrogens?;
    let charge = atom.charge;
    if charge == 0 || (atom.degree() == 0 && hydrogens == 0) {
        return None;
    }
    let by = charge.unsigned_abs();
    let neutral = if charge < 0 {
        let held = atom
            .neighbours()
            .any(|to| to.charge > 0 && neutral_hydrogens(to).is_none());
        if held {
            return None;
        }
        hydrogens.checked_add(by)?
    } else {
        hydrogens.checked_sub(by)?
    };
    let valence = atom.bond_sum().checked_add(neutral)?;
    // A wildcard has no normal valences, so it keeps its charge.
    atom.element()
        .is_some_and(|element| element.normal_valences().contains(&valence))
        .then_some(neutral)
}

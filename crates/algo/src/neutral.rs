//! Taking the charges off a molecule by moving hydrogens: [`neutralise`].

use mm_core::{Atom, AtomRef, Molecule};

use crate::rebuild::rebuild;

/// `mol` with each charge that a hydrogen accounts for taken off: a
/// negative atom gains hydrogens and a positive one loses them, so a
/// carboxylate `C(=O)[O-]` becomes the acid `C(=O)O`, and an ammonium
/// `[NH3+]` the amine `N`. Glycine written as a zwitterion comes out as
/// glycine written neutral.
///
/// Only hydrogen counts and charges change, so every
/// [`AtomId`](mm_core::AtomId) names the same atom in the result.
///
/// Left charged:
///
/// - a positive atom with no hydrogens to lose, as a quaternary `[N+]`, and
///   a negative atom bonded to one, as the oxygen of a nitro group or an
///   N-oxide: those charges are part of the bonding;
/// - an atom the change would leave with a valence that is not one of its
///   element's, as a borate `[B-]`;
/// - an atom on its own with no hydrogens: `[Na+]`, `[Cl-]`;
/// - an atom whose hydrogen count is not known, or whose hydrogens are all
///   atoms of their own, which this does not remove.
///
/// The hydrogens are moved on paper only. Nothing here asks which form a
/// molecule takes in water.
pub fn neutralise(mol: &Molecule) -> Molecule {
    rebuild(mol, |atom| {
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

/// The hydrogens `atom` has once its charge is taken off, or `None` if it
/// has no charge or keeps it.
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
            .any(|(to, _)| to.charge > 0 && neutral_hydrogens(to).is_none());
        if held {
            return None;
        }
        hydrogens.checked_add(by)?
    } else {
        hydrogens.checked_sub(by)?
    };
    let valence = atom.bond_sum().checked_add(neutral)?;
    atom.element
        .normal_valences()
        .contains(&valence)
        .then_some(neutral)
}

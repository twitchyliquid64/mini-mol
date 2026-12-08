//! Converts explicit hydrogen atoms to hydrogen counts: [`fold_hydrogens`].

use mm_core::{Atom, Hydrogens, Molecule, MoleculeBuilder, UnknownHydrogens};

/// Returns a copy of `molecule` in which each plain hydrogen atom
/// ([`AtomRef::is_plain_hydrogen`](mm_core::AtomRef::is_plain_hydrogen)) is
/// an implicit hydrogen of its neighbour.
///
/// Every operation of this crate starts with this function. The patterns of
/// the operations are then tested against the same atoms for a molecule
/// with hydrogen atoms and for one with hydrogen counts. RDKit removes the
/// same hydrogen atoms when it reads a molecule.
///
/// # Errors
///
/// Returns [`UnknownHydrogens`] if the implicit hydrogen count of an atom
/// is not known.
pub(crate) fn fold_hydrogens(molecule: &Molecule) -> Result<Molecule, UnknownHydrogens> {
    molecule.check_hydrogens()?;
    let mut builder = MoleculeBuilder::new();
    builder.append(molecule, |atom| {
        let plain = atom
            .neighbours()
            .filter(|neighbour| neighbour.is_plain_hydrogen())
            .count();
        let hydrogens = u8::try_from(plain)
            .ok()
            .and_then(|plain| atom.hydrogens?.checked_add(plain))
            .expect("the counts are known, and an atom has fewer than 256 hydrogens");
        (!atom.is_plain_hydrogen()).then_some(Atom {
            hydrogens: Some(hydrogens),
            ..*atom
        })
    });
    Ok(builder
        .build(Hydrogens::AsStated)
        .expect("a copy of a valid molecule with fewer atoms and the same bond orders"))
}

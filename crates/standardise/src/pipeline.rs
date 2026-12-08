//! The sequences of operations: [`cleanup`] and the parents.

use mm_core::{Molecule, UnknownHydrogens};

use crate::{
    StandardiseOptions, disconnect_metals, largest_fragment, normalise, reionise, uncharge,
};

/// Returns `molecule` in its standard form. This is the `Cleanup` of
/// RDKit.
///
/// The steps are, in order:
///
/// 1. Plain hydrogen atoms become hydrogen counts.
/// 2. [`disconnect_metals`].
/// 3. [`normalise`].
/// 4. [`reionise`].
///
/// There are two differences from RDKit:
///
/// - If a rule of the normalisation matches in more than one way, `Cleanup`
///   of RDKit uses the first match in the order of the input atoms. This
///   function uses the result whose canonical SMILES sorts first, as
///   [`normalise`] does, so the result does not depend on the order of the
///   atoms.
/// - `Cleanup` of RDKit then assigns the stereochemistry again and removes
///   the configuration of an atom or bond that is not a stereocentre. This
///   function does not change the configurations that the steps keep.
///
/// The operation is not idempotent for every input, and `Cleanup` of RDKit
/// is not either. [`reionise`] can move a hydrogen between two carbon acids
/// each time it is applied.
///
/// # Errors
///
/// Returns [`UnknownHydrogens`] if the implicit hydrogen count of an atom
/// is not known.
pub fn cleanup(
    molecule: &Molecule,
    options: StandardiseOptions,
) -> Result<Molecule, UnknownHydrogens> {
    let disconnected = disconnect_metals(molecule)?;
    let normalised = normalise(&disconnected, options)?;
    reionise(&normalised)
}

/// Returns the fragment parent of `molecule`: the largest component of its
/// standard form. This is the `FragmentParent` of RDKit.
///
/// The steps are [`cleanup`], then [`largest_fragment`].
///
/// # Errors
///
/// Returns [`UnknownHydrogens`] if the implicit hydrogen count of an atom
/// is not known.
pub fn fragment_parent(
    molecule: &Molecule,
    options: StandardiseOptions,
) -> Result<Molecule, UnknownHydrogens> {
    largest_fragment(&cleanup(molecule, options)?, options)
}

/// Returns the charge parent of `molecule`: its fragment parent with the
/// charges removed. This is the `ChargeParent` of RDKit.
///
/// The steps are [`fragment_parent`], then [`uncharge`], then [`cleanup`]
/// again.
///
/// # Errors
///
/// Returns [`UnknownHydrogens`] if the implicit hydrogen count of an atom
/// is not known.
pub fn charge_parent(
    molecule: &Molecule,
    options: StandardiseOptions,
) -> Result<Molecule, UnknownHydrogens> {
    let uncharged = uncharge(&fragment_parent(molecule, options)?)?;
    cleanup(&uncharged, options)
}

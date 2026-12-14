//! Groups the facts about equivalent atoms: [`distinct`].

use std::collections::HashSet;

use mm_core::AtomId;

use crate::Reactant;

/// Returns one item for each symmetry class of `atom_of(item)`.
///
/// Two atoms are in one symmetry class if an automorphism of the graph
/// maps one atom to the other ([`CanonicalRanking::class`]). The
/// automorphism does not have to keep the stated stereo configurations
/// ([`Reactant::symmetry`]). The function
/// keeps the first item of each class, in the order of `items`, and skips
/// the items that follow it in the same class.
///
/// Homotopic, enantiotopic and diastereotopic atoms are in one class. The
/// two methyl groups of 2-methylbutane are enantiotopic, and they are in
/// one class. A reaction at one of these atoms and a reaction at the other
/// give products with the same constitution. The number of items that this
/// function returns is therefore the number of products that differ in
/// constitution. A later function can divide a class into homotopic,
/// enantiotopic and diastereotopic atoms.
///
/// This is the only function of the crate that groups equivalent atoms.
/// Each perception function lists every atom.
///
/// [`CanonicalRanking::class`]: mm_core::CanonicalRanking::class
///
/// ```
/// use mm_react::{Reactant, distinct};
///
/// // The carbons of propane are in two classes: the two ends and the
/// // middle.
/// let propane = mm_parse::smiles::parse("CCC").unwrap().into_molecule();
/// let reactant = Reactant::new(&propane).unwrap();
/// let carbons = propane.atoms().map(|atom| atom.id());
/// assert_eq!(distinct(&reactant, carbons, |&atom| atom).count(), 2);
/// ```
pub fn distinct<T>(
    reactant: &Reactant,
    items: impl IntoIterator<Item = T>,
    atom_of: impl Fn(&T) -> AtomId,
) -> impl Iterator<Item = T> {
    let symmetry = reactant.symmetry();
    let mut seen = HashSet::new();
    items
        .into_iter()
        .filter(move |item| seen.insert(symmetry.class(atom_of(item))))
}

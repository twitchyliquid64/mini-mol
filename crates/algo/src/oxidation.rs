//! Finds the formal oxidation state of each atom: [`oxidation_states`].

use std::cmp::Ordering;

use mm_core::{AtomMap, AtomRef, Element, Molecule, UnknownHydrogens};

/// Returns the formal oxidation state of each atom of `mol`.
///
/// The oxidation state of an atom is the charge that the atom has if the
/// two electrons of each bond go to the more electronegative atom of the
/// bond. The electronegativity is the Pauling value
/// ([`Element::electronegativity`]). For each atom, the function starts
/// from the formal charge, then:
///
/// - adds the bond order of each bond to a more electronegative atom;
/// - subtracts the bond order of each bond to a less electronegative atom;
/// - adds nothing for a bond between two atoms of the same element, or of
///   two elements with the same electronegativity (carbon and selenium).
///   The electrons of such a bond are split evenly.
///
/// Each implicit hydrogen counts as a single bond to a hydrogen atom. An
/// explicit hydrogen atom is an ordinary bonded atom, so the two forms
/// give the same result. Hydrogen (2.20) is more electronegative than
/// phosphorus (2.19) and arsenic (2.18), so the phosphorus of phosphine is
/// +3. The textbook rule that hydrogen is +1 with a nonmetal gives -3.
/// This function does not use that rule.
///
/// An element with no Pauling electronegativity (helium, neon, argon,
/// krypton) is treated as an element with the same electronegativity as
/// its bonded atom. Its bonds add nothing. A wildcard atom is treated in
/// the same way: its bonds add nothing to it or to its bonded atom, so its
/// oxidation state is its formal charge.
///
/// The result uses the bond orders as the molecule stores them. In a ring
/// of alternating single and double bonds, the value of an atom bonded to
/// an atom of a different element therefore depends on the stored Kekulé
/// form, as at C2 of pyridine. The sum over the ring does not depend on
/// the Kekulé form.
///
/// The value of each atom is limited to the range of `i8`. No real atom
/// reaches the limits.
///
/// ```
/// use mm_algo::oxidation_states;
///
/// let mol = mm_parse::smiles::molecule("CC(=O)O").unwrap();
/// let states = oxidation_states(&mol).unwrap();
/// let values: Vec<i8> = states.iter().map(|(_, state)| *state).collect();
/// assert_eq!(values, [-3, 3, -2, -2]);
/// ```
///
/// # Errors
///
/// Returns [`UnknownHydrogens`] if the hydrogen count of any atom is
/// unknown ([`Molecule::check_hydrogens`]).
pub fn oxidation_states(mol: &Molecule) -> Result<AtomMap<i8>, UnknownHydrogens> {
    mol.check_hydrogens()?;
    Ok(mol.atoms().map(oxidation_state).collect())
}

/// Returns the oxidation state of `atom`, whose hydrogen count is known.
fn oxidation_state(atom: AtomRef<'_>) -> i8 {
    // The change in the oxidation state of `atom` for each electron pair
    // that it shares with an atom of element `other`. A wildcard has no
    // electronegativity, so its bonds add nothing.
    let share = |other: Option<Element>| -> i32 {
        let own = atom.element().and_then(Element::electronegativity);
        match own.zip(other.and_then(Element::electronegativity)) {
            Some((own, other)) => match other.partial_cmp(&own) {
                Some(Ordering::Greater) => 1,
                Some(Ordering::Less) => -1,
                Some(Ordering::Equal) | None => 0,
            },
            None => 0,
        }
    };
    let bonds: i32 = atom
        .bonds()
        .map(|(bond, to)| share(to.element()) * i32::from(bond.order().valence()))
        .sum();
    let hydrogens = share(Some(Element::Hydrogen))
        * i32::from(
            atom.hydrogens
                .expect("oxidation_states checks the hydrogen counts"),
        );
    let state = i32::from(atom.charge) + bonds + hydrogens;
    i8::try_from(state).unwrap_or(if state < 0 { i8::MIN } else { i8::MAX })
}

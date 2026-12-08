//! The [`Atom`] type: an [`Element`] with the properties of one atom of a
//! molecule.

use crate::Element;

/// One atom of a molecule.
///
/// The fields record the properties in which two atoms of the same element can
/// differ. For example, the oxygen of water and the oxygen of hydroxide are
/// both [`Element::Oxygen`], but they have different formal charges and
/// implicit hydrogen counts.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Atom {
    pub element: Element,

    /// The formal charge, in units of the elementary charge. Zero for a
    /// neutral atom. Every supported input format specifies a charge or
    /// implies zero, so this field has no "unknown" value.
    pub charge: i8,

    /// The mass number of a specific isotope (2 for deuterium, 13 for ¹³C), or
    /// `None` for the natural isotope mixture. [`Element::atomic_weight`]
    /// describes the natural mixture. `None` is the usual value and does not
    /// mean that the isotope is unknown.
    pub isotope: Option<u16>,

    /// The number of implicit hydrogens on this atom: hydrogens that are
    /// bonded to it but are not atoms of the molecule.
    ///
    /// `None` means that the count is not yet known. The source left it to be
    /// inferred from the bonds of the atom and [`Element::normal_valences`].
    /// `Some(0)` means that the atom is known to have no implicit hydrogens.
    /// For example, the SMILES `C` is methane after its hydrogens are
    /// inferred, but `[C]` is a carbon atom with no hydrogens.
    pub hydrogens: Option<u8>,
}

impl Atom {
    /// Creates a neutral atom of `element` with no specific isotope and an
    /// unknown implicit hydrogen count.
    pub const fn new(element: Element) -> Atom {
        Atom {
            element,
            charge: 0,
            isotope: None,
            hydrogens: None,
        }
    }

    /// Returns the normal valences of this atom, lowest first, adjusted for
    /// its charge.
    ///
    /// A neutral atom has the [normal valences](Element::normal_valences)
    /// of its element. A charged main-group atom has the valences of the
    /// neutral main-group element of the same period with the same number
    /// of valence electrons. For example, N⁺ has the valences of carbon, O⁻
    /// those of fluorine, and C⁻ those of nitrogen. The result is an empty
    /// slice for a charged atom that is not main-group, or if no such
    /// element exists.
    ///
    /// ```
    /// use mm_core::{Atom, Element};
    ///
    /// let ammonium = Atom { charge: 1, ..Atom::new(Element::Nitrogen) };
    /// assert_eq!(ammonium.valences(), Element::Carbon.normal_valences());
    /// ```
    pub fn valences(&self) -> &'static [u8] {
        crate::kekule::valences(self)
    }
}

impl From<Element> for Atom {
    fn from(element: Element) -> Atom {
        Atom::new(element)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn new_atoms_are_neutral_with_hydrogens_unknown() {
        let atom = Atom::new(Element::Carbon);
        assert_eq!(atom.charge, 0);
        assert_eq!(atom.isotope, None);
        assert_eq!(atom.hydrogens, None);
        assert_eq!(Atom::from(Element::Carbon), atom);
    }

    #[test]
    fn same_element_different_atoms() {
        let water = Atom {
            hydrogens: Some(2),
            ..Atom::new(Element::Oxygen)
        };
        let hydroxide = Atom {
            charge: -1,
            hydrogens: Some(1),
            ..Atom::new(Element::Oxygen)
        };
        assert_eq!(water.element, hydroxide.element);
        assert_ne!(water, hydroxide);
    }
}

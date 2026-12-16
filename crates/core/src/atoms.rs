//! The [`Atom`] type: an [`AtomKind`] with the properties of one atom of a
//! molecule.

use crate::Element;

/// What an atom is: an atom of an element, or a wildcard.
///
/// A wildcard (`*` in SMILES) is an atom of no stated element. It marks an
/// attachment point, as in the side chains of a scaffold, or an unknown
/// atom. A wildcard has no valences, so its implicit hydrogen count is
/// never inferred.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum AtomKind {
    /// A wildcard. It is the first variant, so the derived order sorts a
    /// wildcard before each element, as atomic number 0 does.
    Wildcard,
    /// An atom of the element.
    Element(Element),
}

impl AtomKind {
    /// Returns the element, or `None` for a wildcard.
    pub const fn element(self) -> Option<Element> {
        match self {
            AtomKind::Element(element) => Some(element),
            AtomKind::Wildcard => None,
        }
    }

    /// Returns the atomic number of the element, or 0 for a wildcard, as
    /// RDKit does.
    pub const fn atomic_number(self) -> u8 {
        match self {
            AtomKind::Element(element) => element.atomic_number(),
            AtomKind::Wildcard => 0,
        }
    }

    /// Returns the symbol of the element, or `*` for a wildcard.
    pub const fn symbol(self) -> &'static str {
        match self {
            AtomKind::Element(element) => element.symbol(),
            AtomKind::Wildcard => "*",
        }
    }
}

impl std::fmt::Display for AtomKind {
    /// Writes the symbol of the element, or `*` for a wildcard.
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.symbol())
    }
}

impl From<Element> for AtomKind {
    fn from(element: Element) -> AtomKind {
        AtomKind::Element(element)
    }
}

/// One atom of a molecule.
///
/// The fields record the properties in which two atoms of the same element can
/// differ. For example, the oxygen of water and the oxygen of hydroxide are
/// both [`Element::Oxygen`], but they have different formal charges and
/// implicit hydrogen counts.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Atom {
    /// The element of the atom, or a wildcard.
    pub kind: AtomKind,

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
            kind: AtomKind::Element(element),
            charge: 0,
            isotope: None,
            hydrogens: None,
        }
    }

    /// Creates a neutral wildcard atom with no isotope label and no
    /// implicit hydrogens.
    pub const fn wildcard() -> Atom {
        Atom {
            kind: AtomKind::Wildcard,
            charge: 0,
            isotope: None,
            hydrogens: Some(0),
        }
    }

    /// Returns the element of the atom, or `None` for a wildcard.
    pub const fn element(&self) -> Option<Element> {
        self.kind.element()
    }

    /// Returns `true` if the atom is an atom of `element`. A wildcard is
    /// not an atom of any element.
    pub fn is(&self, element: Element) -> bool {
        self.kind == AtomKind::Element(element)
    }

    /// Returns `true` if the atom is a wildcard.
    pub fn is_wildcard(&self) -> bool {
        self.kind == AtomKind::Wildcard
    }

    /// Returns the atomic number of the element, or 0 for a wildcard.
    pub const fn atomic_number(&self) -> u8 {
        self.kind.atomic_number()
    }

    /// Returns the symbol of the element, or `*` for a wildcard.
    pub const fn symbol(&self) -> &'static str {
        self.kind.symbol()
    }

    /// Returns the normal valences of this atom, lowest first, adjusted for
    /// its charge.
    ///
    /// A neutral atom has the [normal valences](Element::normal_valences)
    /// of its element. A charged main-group atom has the valences of the
    /// neutral main-group element of the same period with the same number
    /// of valence electrons. For example, N⁺ has the valences of carbon, O⁻
    /// those of fluorine, and C⁻ those of nitrogen. The result is an empty
    /// slice for a charged atom that is not main-group, if no such element
    /// exists, and for a wildcard.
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
        assert_eq!(water.kind, hydroxide.kind);
        assert_ne!(water, hydroxide);
    }

    #[test]
    fn a_wildcard_has_no_element() {
        let wildcard = Atom::wildcard();
        assert_eq!(wildcard.element(), None);
        assert!(wildcard.is_wildcard());
        assert!(!wildcard.is(Element::Carbon));
        assert_eq!(wildcard.atomic_number(), 0);
        assert_eq!(wildcard.symbol(), "*");
        assert_eq!(wildcard.kind.to_string(), "*");
        assert!(wildcard.valences().is_empty());
        assert_eq!(wildcard.electron_configuration(), None);
    }

    #[test]
    fn a_wildcard_sorts_before_each_element() {
        assert!(AtomKind::Wildcard < AtomKind::Element(Element::Hydrogen));
        assert!(AtomKind::Element(Element::Hydrogen) < AtomKind::Element(Element::Carbon));
    }

    #[test]
    fn an_atom_of_an_element_is_not_a_wildcard() {
        let carbon = Atom::new(Element::Carbon);
        assert_eq!(carbon.element(), Some(Element::Carbon));
        assert!(carbon.is(Element::Carbon));
        assert!(!carbon.is_wildcard());
        assert_eq!(carbon.kind.to_string(), "C");
    }
}

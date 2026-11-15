//! An atom as it sits in a molecule: an [`Element`] plus what is particular to
//! this one atom.

use crate::Element;

/// One atom of a molecule.
///
/// Two atoms of the same element differ in what is recorded here: the oxygen of
/// water and the oxygen of hydroxide are both [`Element::Oxygen`], but carry a
/// different charge and number of hydrogens.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Atom {
    pub element: Element,

    /// Formal charge, in units of the elementary charge. Zero for a neutral
    /// atom. Every format we read states a charge or implies zero, so there is
    /// no "unknown" here.
    pub charge: i8,

    /// The mass number of a specific isotope (2 for deuterium, 13 for ¹³C), or
    /// `None` for the naturally occurring mix, which is what
    /// [`Element::atomic_weight`] describes. `None` is the ordinary case, not a
    /// gap in our knowledge.
    pub isotope: Option<u16>,

    /// How many hydrogens are bonded to this atom without being atoms of the
    /// molecule in their own right. `None` means not yet known: the source
    /// left it to be inferred from the atom's bonds and
    /// [`Element::normal_valences`]. `Some(0)` is a known zero, which is not
    /// the same thing: in SMILES `C` is methane once its hydrogens are
    /// inferred, while `[C]` is a bare carbon with none.
    pub hydrogens: Option<u8>,
}

impl Atom {
    /// A neutral atom of `element`, of no particular isotope, with its
    /// hydrogens still to be inferred.
    pub const fn new(element: Element) -> Atom {
        Atom {
            element,
            charge: 0,
            isotope: None,
            hydrogens: None,
        }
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

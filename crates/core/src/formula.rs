//! Molecular formulas: how many atoms of each element a molecule has.

use std::collections::BTreeMap;
use std::fmt;

use crate::{Element, Molecule};

/// The molecular formula of a molecule. It counts both explicit hydrogen
/// atoms and implicit hydrogens ([`Atom::hydrogens`](crate::Atom::hydrogens)).
///
/// [`Display`](fmt::Display) writes the formula in Hill order: carbon, then
/// hydrogen, then the other elements alphabetically. If there is no carbon,
/// all elements are in alphabetical order. Wildcard atoms come last, as
/// `*`, as in RDKit. Examples are `C8H10N4O2`, `ClNa` and `C2H5*`. The
/// output does not include the charge; see [`Formula::charge`].
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Formula {
    counts: BTreeMap<Element, u32>,
    wildcards: u32,
    charge: i32,
}

impl Formula {
    /// Returns the formula of `molecule`. An atom with an unknown implicit
    /// hydrogen count contributes no hydrogens.
    pub fn of(molecule: &Molecule) -> Formula {
        let mut formula = Formula::default();
        for atom in molecule.atoms() {
            match atom.element() {
                Some(element) => *formula.counts.entry(element).or_default() += 1,
                None => formula.wildcards += 1,
            }
            if let Some(h) = atom.hydrogens.filter(|&h| h > 0) {
                *formula.counts.entry(Element::Hydrogen).or_default() += u32::from(h);
            }
            formula.charge += i32::from(atom.charge);
        }
        formula
    }

    /// Returns the number of atoms of `element`.
    pub fn count(&self, element: Element) -> u32 {
        self.counts.get(&element).copied().unwrap_or(0)
    }

    /// Iterates over each element in the formula and its count, in order of
    /// atomic number.
    pub fn iter(&self) -> impl Iterator<Item = (Element, u32)> + '_ {
        self.counts.iter().map(|(&element, &n)| (element, n))
    }

    /// Returns the number of wildcard atoms.
    pub fn wildcards(&self) -> u32 {
        self.wildcards
    }

    /// Returns the total formal charge.
    pub fn charge(&self) -> i32 {
        self.charge
    }

    /// Returns the molecular weight in g/mol, calculated from standard
    /// atomic weights. A wildcard atom has the weight 0, as in RDKit.
    pub fn weight(&self) -> f64 {
        self.iter()
            .map(|(element, n)| element.atomic_weight() * f64::from(n))
            .sum()
    }
}

impl fmt::Display for Formula {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let mut order: Vec<_> = self.iter().collect();
        let carbon = self.count(Element::Carbon) > 0;
        order.sort_by_key(|&(element, _)| match element {
            Element::Carbon if carbon => (0, ""),
            Element::Hydrogen if carbon => (1, ""),
            _ => (2, element.symbol()),
        });
        for (element, n) in order {
            f.write_str(element.symbol())?;
            if n > 1 {
                write!(f, "{n}")?;
            }
        }
        match self.wildcards {
            0 => Ok(()),
            1 => f.write_str("*"),
            n => write!(f, "*{n}"),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Hydrogens;
    use crate::{Atom, BondOrder, MoleculeBuilder};

    fn with_h(element: Element, hydrogens: u8) -> Atom {
        Atom {
            hydrogens: Some(hydrogens),
            ..Atom::new(element)
        }
    }

    #[test]
    fn hill_order() {
        // Chloromethane, CH3Cl: carbon first, then hydrogen, then Cl.
        let mut b = MoleculeBuilder::new();
        let c = b.add_atom(with_h(Element::Carbon, 3));
        let cl = b.add_atom(with_h(Element::Chlorine, 0));
        b.add_bond(c, cl, BondOrder::Single).unwrap();
        assert_eq!(
            b.build(Hydrogens::AsStated).unwrap().formula().to_string(),
            "CH3Cl"
        );

        // No carbon: alphabetical, hydrogen included. Ammonium chloride.
        let mut b = MoleculeBuilder::new();
        b.add_atom(Atom {
            charge: 1,
            ..with_h(Element::Nitrogen, 4)
        });
        b.add_atom(Atom {
            charge: -1,
            ..with_h(Element::Chlorine, 0)
        });
        let formula = b.build(Hydrogens::AsStated).unwrap().formula();
        assert_eq!(formula.to_string(), "ClH4N");
        assert_eq!(formula.charge(), 0);
        assert_eq!(formula.count(Element::Hydrogen), 4);
    }
}

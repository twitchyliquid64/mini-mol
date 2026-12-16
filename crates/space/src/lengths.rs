//! Typical bond lengths: [`bond_length`].
//!
//! The values are mean lengths from crystal structures of organic
//! molecules, rounded to 0.01 Å. They are good enough for a starting
//! geometry. They are not force-field parameters.

use mm_core::{Aromaticity, AtomRef, BondOrder, BondRef, Element, Hybridisation};

/// The kind of a bond, for the table of lengths.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Kind {
    Single,
    Double,
    Triple,
    /// A bond in an aromatic ring. Its length is between the lengths of a
    /// single and a double bond.
    Aromatic,
}

/// The decrease in ångströms of the length of a single bond for each end
/// that is sp2. A single bond between two conjugated atoms is shorter than
/// a single bond between two sp3 atoms: 1.47 Å and 1.53 Å for C–C.
const SP2_SHORTENING: f64 = 0.03;

/// The decrease in ångströms of the length of a single bond for each end
/// that is sp. A single bond from an alkyne carbon to an sp3 carbon is
/// 1.46 Å long.
const SP_SHORTENING: f64 = 0.05;

/// Returns the typical length of `bond` in ångströms.
///
/// The length depends on the elements at the two ends, the bond order,
/// and whether the bond is in an aromatic ring (by
/// [`Aromaticity::default`]). The table covers the common bonds between
/// hydrogen, boron, carbon, nitrogen, oxygen, fluorine, silicon,
/// phosphorus, sulfur, chlorine, bromine and iodine. A single bond to a
/// carbon, nitrogen or oxygen atom that is sp2 or sp is shorter, because
/// the bond is conjugated. For a pair that is not in the table, the length
/// is the sum of the covalent radii, decreased for a multiple bond.
///
/// A wildcard atom has no element. It gets the lengths of an sp3 carbon:
/// a bond to a wildcard is never shorter because of conjugation at the
/// wildcard.
///
/// ```
/// use mm_space::bond_length;
///
/// let ethanol = mm_parse::smiles::molecule("CCO").unwrap();
/// let lengths: Vec<f64> = ethanol.bonds().map(bond_length).collect();
/// assert_eq!(lengths, [1.53, 1.43]);
///
/// let benzene = mm_parse::smiles::molecule("C1=CC=CC=C1").unwrap();
/// assert!(benzene.bonds().all(|bond| bond_length(bond) == 1.39));
/// ```
pub fn bond_length(bond: BondRef<'_>) -> f64 {
    let (a, b) = bond.ends();
    let kind = if bond.in_aromatic_ring(Aromaticity::default()) {
        Kind::Aromatic
    } else {
        match bond.order() {
            BondOrder::Single => Kind::Single,
            BondOrder::Double => Kind::Double,
            BondOrder::Triple => Kind::Triple,
        }
    };
    let (x, y) = (length_element(a), length_element(b));
    let base = table(x, y, kind).unwrap_or_else(|| from_radii(x, y, kind));
    match kind {
        Kind::Single => base - conjugation(a) - conjugation(b),
        Kind::Double | Kind::Triple | Kind::Aromatic => base,
    }
}

/// Returns the element that sets the length of a bond to `atom`.
///
/// A wildcard atom has no element, so it gets the bond lengths of carbon.
/// A wildcard usually marks the attachment point of a carbon substituent.
/// The 2D layout calls [`bond_length`] for a molecule with a wildcard, so
/// the function must return a length for it.
fn length_element(atom: AtomRef<'_>) -> Element {
    atom.element().unwrap_or(Element::Carbon)
}

/// Returns the typical length in ångströms of a single bond from an atom
/// of `element` to a hydrogen atom.
pub(crate) fn length_to_hydrogen(element: Element) -> f64 {
    table(element, Element::Hydrogen, Kind::Single)
        .unwrap_or_else(|| from_radii(element, Element::Hydrogen, Kind::Single))
}

/// Returns the decrease in the length of a single bond that `atom` causes
/// when it is a conjugated carbon, nitrogen or oxygen atom.
fn conjugation(atom: AtomRef<'_>) -> f64 {
    let conjugable = matches!(
        atom.element(),
        Some(Element::Carbon | Element::Nitrogen | Element::Oxygen)
    );
    match (conjugable, atom.hybridisation()) {
        (true, Some(Hybridisation::Sp2)) => SP2_SHORTENING,
        (true, Some(Hybridisation::Sp)) => SP_SHORTENING,
        _ => 0.0,
    }
}

/// Returns the length of a bond of `kind` between `a` and `b` from the
/// sum of their covalent radii. A double bond is 13% shorter than a
/// single bond, a triple bond 22% shorter, and an aromatic bond 7%
/// shorter. These are the ratios for carbon.
fn from_radii(a: Element, b: Element, kind: Kind) -> f64 {
    let single = a.covalent_radius() + b.covalent_radius();
    let ratio = match kind {
        Kind::Single => 1.0,
        Kind::Double => 0.87,
        Kind::Triple => 0.78,
        Kind::Aromatic => 0.93,
    };
    single * ratio
}

/// Returns the length in ångströms of a bond of `kind` between `a` and
/// `b`, or `None` if the table has no value. The order of `a` and `b` does
/// not matter.
fn table(a: Element, b: Element, kind: Kind) -> Option<f64> {
    use Element::{
        Boron as B, Bromine as Br, Carbon as C, Chlorine as Cl, Fluorine as F, Hydrogen as H,
        Iodine as I, Nitrogen as N, Oxygen as O, Phosphorus as P, Silicon as Si, Sulfur as S,
    };
    use Kind::{Aromatic, Double, Single, Triple};

    let (a, b) = if a.atomic_number() <= b.atomic_number() {
        (a, b)
    } else {
        (b, a)
    };
    let length = match (a, b, kind) {
        // Bonds to hydrogen.
        (H, H, Single) => 0.74,
        (H, B, Single) => 1.19,
        (H, C, Single) => 1.09,
        (H, N, Single) => 1.01,
        (H, O, Single) => 0.96,
        (H, Si, Single) => 1.48,
        (H, P, Single) => 1.42,
        (H, S, Single) => 1.34,
        // Bonds from carbon.
        (B, C, Single) => 1.57,
        (C, C, Single) => 1.53,
        (C, C, Double) => 1.34,
        (C, C, Triple) => 1.20,
        (C, C, Aromatic) => 1.39,
        (C, N, Single) => 1.47,
        (C, N, Double) => 1.28,
        (C, N, Triple) => 1.16,
        (C, N, Aromatic) => 1.34,
        (C, O, Single) => 1.43,
        (C, O, Double) => 1.21,
        (C, O, Aromatic) => 1.36,
        (C, F, Single) => 1.35,
        (C, Si, Single) => 1.87,
        (C, P, Single) => 1.84,
        (C, P, Double) => 1.66,
        (C, S, Single) => 1.82,
        (C, S, Double) => 1.67,
        (C, S, Aromatic) => 1.71,
        (C, Cl, Single) => 1.77,
        (C, Br, Single) => 1.94,
        (C, I, Single) => 2.14,
        // Bonds from nitrogen.
        (N, N, Single) => 1.45,
        (N, N, Double) => 1.25,
        (N, N, Triple) => 1.10,
        (N, N, Aromatic) => 1.35,
        (N, O, Single) => 1.40,
        (N, O, Double) => 1.22,
        (N, O, Aromatic) => 1.40,
        (N, S, Single) => 1.65,
        (N, S, Double) => 1.54,
        (N, S, Aromatic) => 1.63,
        (N, P, Single) => 1.67,
        (N, P, Double) => 1.57,
        // Bonds from oxygen.
        (O, O, Single) => 1.48,
        (O, Si, Single) => 1.64,
        (O, P, Single) => 1.60,
        (O, P, Double) => 1.48,
        (O, S, Single) => 1.58,
        (O, S, Double) => 1.44,
        // Other bonds.
        (P, S, Single) => 2.10,
        (P, S, Double) => 1.95,
        (S, S, Single) => 2.05,
        _ => return None,
    };
    Some(length)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lengths(smiles: &str) -> Vec<f64> {
        let molecule = mm_parse::smiles::parse(smiles).unwrap().into_molecule();
        molecule.bonds().map(bond_length).collect()
    }

    #[test]
    fn a_conjugated_single_bond_is_shorter() {
        // Propene: CH3–CH= is sp3–sp2, and the double bond follows.
        assert_eq!(lengths("CC=C"), [1.50, 1.34]);
        // Butadiene: the middle single bond is sp2–sp2.
        assert_eq!(lengths("C=CC=C")[1], 1.47);
    }

    #[test]
    fn an_aromatic_ring_has_the_same_length_in_kekule_and_aromatic_form() {
        assert_eq!(lengths("c1ccccc1"), lengths("C1=CC=CC=C1"));
    }

    #[test]
    fn a_pair_that_is_not_in_the_table_uses_the_covalent_radii() {
        let expected = Element::Selenium.covalent_radius() * 2.0;
        assert!((lengths("[SeH][SeH]")[0] - expected).abs() < 1e-12);
    }
}

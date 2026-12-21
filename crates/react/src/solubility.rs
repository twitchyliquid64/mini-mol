//! The solubility of a salt in water: [`solubility`],
//! [`SolubilityProduct`] and [`Solubility`].

use mm_core::{Element, Group};

use crate::data::solubility::{Anion, SOLUBILITY_PRODUCTS};
use crate::ions::{Ion, PolyatomicIon};

/// The molar solubility below which a salt is insoluble, in mol/L.
///
/// "Insoluble" has no exact definition. With this limit, each salt of the
/// table of solubility products is on the side that the solubility
/// guidelines give it ([`solubility`]). The salts nearest to the limit are
/// PbCl₂ (0.016 mol/L), Ag₂SO₄ (0.014 mol/L) and PbBr₂ (0.010 mol/L),
/// which the guidelines call insoluble.
pub const INSOLUBLE_BELOW: f64 = 0.02;

/// The solubility product Ksp of a salt in water at 25 °C, with the
/// numbers of the two ions in one formula unit.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SolubilityProduct {
    value: f64,
    cations: u8,
    anions: u8,
    source: &'static str,
}

impl SolubilityProduct {
    /// Returns the solubility product of the salt of `cation` and
    /// `anion`, or `None` if the table does not have the salt.
    ///
    /// ```
    /// use mm_core::{Element, Group};
    /// use mm_react::{Ion, SolubilityProduct};
    ///
    /// let silver = Ion::monatomic(Element::Silver, 1).unwrap();
    /// let chloride = Ion::monatomic(Element::Chlorine, -1).unwrap();
    /// let ksp = SolubilityProduct::of(silver, chloride).unwrap();
    /// assert_eq!(ksp.value(), 1.6e-10);
    /// // The molar solubility of a salt of two ions is the square root.
    /// assert!((ksp.molar_solubility() - 1.6e-10_f64.sqrt()).abs() < 1e-12);
    /// ```
    pub fn of(cation: Ion, anion: Ion) -> Option<SolubilityProduct> {
        let Ion::Monatomic { element, charge } = cation else {
            return None;
        };
        let same_anion = |row: Anion| match (row, anion) {
            (Anion::Monatomic(row, size), Ion::Monatomic { element, charge }) => {
                row == element && -size == charge.get()
            }
            (Anion::Polyatomic(row), Ion::Polyatomic(ion)) => row == ion,
            _ => false,
        };
        SOLUBILITY_PRODUCTS
            .iter()
            .find(|row| row.0 == element && row.1 == charge.get() && same_anion(row.2))
            .map(|&(_, _, _, value, source)| {
                let FormulaUnit { cations, anions } = formula_unit(cation, anion);
                SolubilityProduct {
                    value,
                    cations,
                    anions,
                    source,
                }
            })
    }

    /// Returns the solubility product.
    pub const fn value(self) -> f64 {
        self.value
    }

    /// Returns the molar solubility of the salt in pure water, in mol/L,
    /// if the ions do not react with the water. For the salt MₚXₙ, the
    /// solubility s has Ksp = (p s)ᵖ (n s)ⁿ.
    pub fn molar_solubility(self) -> f64 {
        let (p, n) = (i32::from(self.cations), i32::from(self.anions));
        let factor = f64::from(p).powi(p) * f64::from(n).powi(n);
        (self.value / factor).powf(1.0 / f64::from(p + n))
    }

    /// Returns the source of the value.
    pub const fn source(self) -> &'static str {
        self.source
    }
}

/// The numbers of the cations and of the anions in one formula unit of a
/// salt.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct FormulaUnit {
    /// The number of cations.
    pub cations: u8,
    /// The number of anions.
    pub anions: u8,
}

/// Returns the numbers of `cation` and of `anion` in one formula unit of
/// their salt: the smallest numbers with no net charge. Only the sizes of
/// the charges are used, so the signs are not checked.
pub fn formula_unit(cation: Ion, anion: Ion) -> FormulaUnit {
    fn gcd(a: u8, b: u8) -> u8 {
        if b == 0 { a } else { gcd(b, a % b) }
    }
    let (positive, negative) = (
        cation.charge().unsigned_abs(),
        anion.charge().unsigned_abs(),
    );
    let divisor = gcd(positive, negative);
    FormulaUnit {
        cations: negative / divisor,
        anions: positive / divisor,
    }
}

/// Whether a salt dissolves in water.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Solubility {
    /// The salt dissolves.
    Soluble,
    /// The salt does not dissolve. The solubility product is `None` if
    /// only the solubility guidelines give this answer.
    Insoluble(Option<SolubilityProduct>),
}

/// Returns `true` if `ion` is the ion of a metal of the group `group`.
fn is_metal_of_group(ion: Ion, group: u8) -> bool {
    matches!(
        ion,
        Ion::Monatomic { element, .. }
            if element.is_metal() && Some(element.group()) == Group::new(group)
    )
}

fn is_cation_of(ion: Ion, elements: &[Element]) -> bool {
    matches!(ion, Ion::Monatomic { element, .. } if elements.contains(&element))
}

/// Returns `true` if each salt of `cation` dissolves in water: the cation
/// is the ammonium ion or the ion of a metal of group 1.
///
/// The source is OpenStax, *Chemistry 2e*, Table 4.1: "NH4+, group I
/// cations: [...] exceptions: none".
pub fn is_always_soluble(cation: Ion) -> bool {
    is_metal_of_group(cation, 1) || cation == Ion::Polyatomic(PolyatomicIon::Ammonium)
}

/// Returns the answer of the solubility guidelines for the salt of
/// `cation` and `anion`, or `None` if the guidelines do not include the
/// salt.
///
/// The source is OpenStax, *Chemistry 2e*, section 4.2, Table 4.1
/// (<https://openstax.org/books/chemistry-2e/pages/4-2-classifying-chemical-reactions>,
/// read on 2026-12-19). The rows with an ion that
/// [`particles`](crate::particles) does not recognise are not used.
fn guideline(cation: Ion, anion: Ion) -> Option<bool> {
    use Element::{Barium, Calcium, Iron, Lead, Silver, Strontium};
    use PolyatomicIon::{
        Acetate, Carbonate, HydrogenCarbonate, Hydroxide, Nitrate, Phosphate, Sulfate,
    };
    if is_always_soluble(cation) {
        return Some(true);
    }
    match anion {
        // "C2H3O2-, HCO3-, NO3-, ClO3-: exceptions: none".
        Ion::Polyatomic(Acetate | HydrogenCarbonate | Nitrate) => Some(true),
        // "SO4 2-: exceptions: compounds with Ag+, Ba2+, Ca2+, Hg2 2+, Pb2+
        // and Sr2+".
        Ion::Polyatomic(Sulfate) => Some(!is_cation_of(
            cation,
            &[Silver, Barium, Calcium, Lead, Strontium],
        )),
        // The insoluble compounds. "CO3 2-, CrO4 2-, PO4 3-, S2-:
        // exceptions: compounds with group 1 cations and NH4+". "OH-:
        // exceptions: compounds with group 1 cations and Ba2+".
        Ion::Polyatomic(Carbonate | Phosphate) => Some(false),
        Ion::Polyatomic(Hydroxide) => Some(is_cation_of(cation, &[Barium])),
        Ion::Monatomic { element, charge } => match (element, charge.get()) {
            // "Cl-, Br-, I-: exceptions: compounds with Ag+, Hg2 2+, and
            // Pb2+".
            (Element::Chlorine | Element::Bromine | Element::Iodine, -1) => {
                Some(!is_cation_of(cation, &[Silver, Lead]))
            }
            // "F-: exceptions: compounds with group 2 metal cations, Pb2+,
            // and Fe3+".
            (Element::Fluorine, -1) => {
                let group_2 = is_metal_of_group(cation, 2);
                let iron_3 = Ion::monatomic(Iron, 3) == Some(cation);
                Some(!(group_2 || iron_3 || is_cation_of(cation, &[Lead])))
            }
            (Element::Sulfur, -2) => Some(false),
            _ => None,
        },
        Ion::Polyatomic(_) => None,
    }
}

/// Returns whether the salt of `cation` and `anion` dissolves in water at
/// 25 °C, or `None` if the data do not give the answer.
///
/// A salt of the table of solubility products is insoluble if its molar
/// solubility is below [`INSOLUBLE_BELOW`]. For each other salt, the
/// solubility guidelines of OpenStax, *Chemistry 2e*, Table 4.1, give the
/// answer.
///
/// ```
/// use mm_core::{Element, Group};
/// use mm_react::{Ion, PolyatomicIon, Solubility, solubility};
///
/// let sodium = Ion::monatomic(Element::Sodium, 1).unwrap();
/// let barium = Ion::monatomic(Element::Barium, 2).unwrap();
/// let sulfate = Ion::Polyatomic(PolyatomicIon::Sulfate);
/// assert_eq!(solubility(sodium, sulfate), Some(Solubility::Soluble));
/// assert!(matches!(
///     solubility(barium, sulfate),
///     Some(Solubility::Insoluble(Some(_)))
/// ));
/// ```
pub fn solubility(cation: Ion, anion: Ion) -> Option<Solubility> {
    if !cation.is_cation() || !anion.is_anion() {
        return None;
    }
    match SolubilityProduct::of(cation, anion) {
        Some(product) if product.molar_solubility() < INSOLUBLE_BELOW => {
            Some(Solubility::Insoluble(Some(product)))
        }
        Some(_) => Some(Solubility::Soluble),
        None => guideline(cation, anion).map(|soluble| {
            if soluble {
                Solubility::Soluble
            } else {
                Solubility::Insoluble(None)
            }
        }),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ions(row: &crate::data::solubility::Row) -> (Ion, Ion) {
        let cation = Ion::monatomic(row.0, row.1).unwrap();
        let anion = match row.2 {
            Anion::Monatomic(element, size) => Ion::monatomic(element, -size).unwrap(),
            Anion::Polyatomic(ion) => Ion::Polyatomic(ion),
        };
        (cation, anion)
    }

    #[test]
    fn the_limit_puts_each_salt_of_the_table_on_the_side_of_the_guidelines() {
        for row in SOLUBILITY_PRODUCTS {
            let (cation, anion) = ions(row);
            let product = SolubilityProduct::of(cation, anion).unwrap();
            let soluble = product.molar_solubility() >= INSOLUBLE_BELOW;
            assert_eq!(guideline(cation, anion), Some(soluble), "{}", row.4);
        }
    }

    #[test]
    fn each_salt_has_one_row() {
        for (index, row) in SOLUBILITY_PRODUCTS.iter().enumerate() {
            let earlier = SOLUBILITY_PRODUCTS[..index]
                .iter()
                .any(|other| ions(other) == ions(row));
            assert!(!earlier, "{}", row.4);
        }
    }
}

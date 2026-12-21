//! The solubility of salts: the table of solubility products, the limit
//! for an insoluble salt and the solubility guidelines.

use mm_core::Element;
use mm_react::{
    FormulaUnit, INSOLUBLE_BELOW, Ion, PolyatomicIon, Solubility, SolubilityProduct, formula_unit,
    is_always_soluble, solubility,
};

fn cation(element: Element, charge: i8) -> Ion {
    Ion::monatomic(element, charge).unwrap()
}

fn halide(element: Element) -> Ion {
    Ion::monatomic(element, -1).unwrap()
}

fn polyatomic(ion: PolyatomicIon) -> Ion {
    Ion::Polyatomic(ion)
}

fn is_insoluble(cation: Ion, anion: Ion) -> bool {
    matches!(solubility(cation, anion), Some(Solubility::Insoluble(_)))
}

#[test]
fn the_salts_of_school_precipitations_are_insoluble() {
    assert!(is_insoluble(
        cation(Element::Silver, 1),
        halide(Element::Chlorine)
    ));
    assert!(is_insoluble(
        cation(Element::Lead, 2),
        halide(Element::Iodine)
    ));
    assert!(is_insoluble(
        cation(Element::Barium, 2),
        polyatomic(PolyatomicIon::Sulfate)
    ));
    assert!(is_insoluble(
        cation(Element::Copper, 2),
        polyatomic(PolyatomicIon::Hydroxide)
    ));
}

#[test]
fn each_salt_of_a_group_1_metal_or_of_ammonium_is_soluble() {
    let anions = [
        halide(Element::Chlorine),
        polyatomic(PolyatomicIon::Hydroxide),
        polyatomic(PolyatomicIon::Carbonate),
        polyatomic(PolyatomicIon::Phosphate),
    ];
    let cations = [
        cation(Element::Sodium, 1),
        cation(Element::Potassium, 1),
        polyatomic(PolyatomicIon::Ammonium),
    ];
    for cation in cations {
        assert!(is_always_soluble(cation));
        for anion in anions {
            assert_eq!(solubility(cation, anion), Some(Solubility::Soluble));
        }
    }
    assert!(!is_always_soluble(cation(Element::Silver, 1)));
    // The hydrogen ion is in group 1, but it is not the ion of a metal.
    assert!(!is_always_soluble(cation(Element::Hydrogen, 1)));
}

#[test]
fn each_nitrate_is_soluble() {
    let nitrate = polyatomic(PolyatomicIon::Nitrate);
    for cation in [
        cation(Element::Silver, 1),
        cation(Element::Lead, 2),
        cation(Element::Iron, 3),
    ] {
        assert_eq!(solubility(cation, nitrate), Some(Solubility::Soluble));
    }
}

#[test]
fn a_salt_that_the_guidelines_call_insoluble_has_no_product_without_a_row() {
    let zinc_hydroxide = solubility(
        cation(Element::Zinc, 2),
        polyatomic(PolyatomicIon::Hydroxide),
    );
    assert_eq!(zinc_hydroxide, Some(Solubility::Insoluble(None)));
}

#[test]
fn a_salt_with_no_row_and_no_guideline_has_no_answer() {
    let sulfite = polyatomic(PolyatomicIon::Sulfite);
    assert_eq!(solubility(cation(Element::Calcium, 2), sulfite), None);
}

#[test]
fn two_ions_of_the_same_sign_have_no_answer() {
    let sodium = cation(Element::Sodium, 1);
    assert_eq!(solubility(sodium, sodium), None);
    let chloride = halide(Element::Chlorine);
    assert_eq!(solubility(chloride, sodium), None);
}

#[test]
fn the_molar_solubility_uses_the_formula_unit() {
    let lead = cation(Element::Lead, 2);
    let iodide = halide(Element::Iodine);
    assert_eq!(
        formula_unit(lead, iodide),
        FormulaUnit {
            cations: 1,
            anions: 2
        }
    );
    let product = SolubilityProduct::of(lead, iodide).unwrap();
    // Ksp = s (2 s)² = 4 s³.
    let expected = (product.value() / 4.0).cbrt();
    assert!((product.molar_solubility() - expected).abs() < 1e-12);
    assert!(product.molar_solubility() < INSOLUBLE_BELOW);
    assert!(product.source().contains("PbI2"));
}

#[test]
fn the_formula_unit_has_the_smallest_numbers() {
    let phosphate = polyatomic(PolyatomicIon::Phosphate);
    assert_eq!(
        formula_unit(cation(Element::Calcium, 2), phosphate),
        FormulaUnit {
            cations: 3,
            anions: 2
        }
    );
    assert_eq!(
        formula_unit(cation(Element::Aluminium, 3), phosphate),
        FormulaUnit {
            cations: 1,
            anions: 1
        }
    );
    let sulfate = polyatomic(PolyatomicIon::Sulfate);
    assert_eq!(
        formula_unit(cation(Element::Barium, 2), sulfate),
        FormulaUnit {
            cations: 1,
            anions: 1
        }
    );
}

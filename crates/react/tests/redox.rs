//! The table of reduction potentials: its order, the activity series that
//! it gives, and the facts about the metals.

use mm_core::Element;
use mm_react::{Ion, Metal, Potential, WaterReaction, halogen_potential};

fn metal(element: Element) -> Metal {
    Metal::of(element).unwrap_or_else(|| panic!("no row for {element:?}"))
}

#[test]
fn the_metals_are_in_order_of_potential() {
    let potentials: Vec<f64> = Metal::all().map(|m| m.potential().volts()).collect();
    assert!(potentials.windows(2).all(|pair| pair[0] < pair[1]));
}

#[test]
fn each_metal_has_one_row_and_a_source() {
    let elements: Vec<Element> = Metal::all().map(Metal::element).collect();
    for (index, element) in elements.iter().enumerate() {
        assert!(!elements[..index].contains(element), "{element:?}");
        assert!(element.is_metal(), "{element:?}");
        assert!(metal(*element).source().contains("Bratsch"), "{element:?}");
    }
}

#[test]
fn the_potentials_give_the_activity_series() {
    // The series of school chemistry, the most reactive metal first.
    // Lithium has the lowest potential in water, so it comes before
    // potassium, and calcium comes before sodium.
    let series = [
        Element::Potassium,
        Element::Calcium,
        Element::Sodium,
        Element::Magnesium,
        Element::Aluminium,
        Element::Zinc,
        Element::Iron,
        Element::Tin,
        Element::Lead,
        Element::Copper,
        Element::Silver,
        Element::Gold,
    ];
    assert!(
        series
            .windows(2)
            .all(|pair| metal(pair[0]).potential() < metal(pair[1]).potential())
    );
}

#[test]
fn hydrogen_is_between_lead_and_copper() {
    assert!(metal(Element::Lead).potential() < Potential::HYDROGEN);
    assert!(metal(Element::Copper).potential() > Potential::HYDROGEN);
}

#[test]
fn a_halogen_oxidises_the_halide_of_a_heavier_halogen() {
    let potential = |element| halogen_potential(element).unwrap();
    assert!(potential(Element::Fluorine) > potential(Element::Chlorine));
    assert!(potential(Element::Chlorine) > potential(Element::Bromine));
    assert!(potential(Element::Bromine) > potential(Element::Iodine));
    assert_eq!(halogen_potential(Element::Oxygen), None);
}

#[test]
fn dilute_nitric_acid_oxidises_copper_and_silver_but_not_gold() {
    assert!(Potential::NITRATE > metal(Element::Copper).potential());
    assert!(Potential::NITRATE > metal(Element::Silver).potential());
    assert!(Potential::NITRATE < metal(Element::Gold).potential());
}

#[test]
fn the_potential_of_water_agrees_with_its_pka() {
    let from_pka = Potential::of_acid(mm_algo::Pka::new(13.996).unwrap());
    assert!((from_pka.volts() - Potential::WATER.volts()).abs() < 1e-3);
}

#[test]
fn the_metals_of_groups_1_and_2_react_with_cold_water_except_magnesium() {
    for element in [
        Element::Lithium,
        Element::Sodium,
        Element::Potassium,
        Element::Calcium,
        Element::Barium,
    ] {
        assert_eq!(metal(element).water(), WaterReaction::Cold, "{element:?}");
    }
    assert_eq!(metal(Element::Magnesium).water(), WaterReaction::Hot);
    assert_eq!(metal(Element::Zinc).water(), WaterReaction::NoReaction);
}

#[test]
fn iron_has_the_iron_2_ion_and_a_further_oxidation() {
    let iron = metal(Element::Iron);
    assert_eq!(Some(iron.ion()), Ion::monatomic(Element::Iron, 2));
    let further = iron.further_oxidation().unwrap();
    // The hydrogen ion and the copper ion stop at iron(II). Dilute nitric
    // acid does not.
    assert!(Potential::HYDROGEN < further);
    assert!(metal(Element::Copper).potential() < further);
    assert!(Potential::NITRATE > further);
    assert!(metal(Element::Zinc).further_oxidation().is_none());
}

#[test]
fn a_metal_is_found_by_its_ion() {
    let copper = Ion::monatomic(Element::Copper, 2).unwrap();
    assert_eq!(
        Metal::of_ion(copper).map(Metal::element),
        Some(Element::Copper)
    );
    let iron_3 = Ion::monatomic(Element::Iron, 3).unwrap();
    assert!(Metal::of_ion(iron_3).is_none());
}

#[test]
fn the_oxide_has_the_charge_of_the_table() {
    let oxide = |element| metal(element).oxide_ion().map(Ion::charge);
    assert_eq!(oxide(Element::Magnesium), Some(2));
    assert_eq!(oxide(Element::Aluminium), Some(3));
    assert_eq!(oxide(Element::Sodium), Some(1));
    assert_eq!(oxide(Element::Silver), None);
    assert_eq!(oxide(Element::Gold), None);
}

#[test]
fn lead_is_the_only_metal_that_does_not_react_in_water() {
    let inert: Vec<Element> = Metal::all()
        .filter(|metal| !metal.reacts_in_water())
        .map(Metal::element)
        .collect();
    assert_eq!(inert, [Element::Lead]);
}

#[test]
fn the_log_of_the_equilibrium_constant_uses_the_number_of_electrons() {
    let zinc = metal(Element::Zinc).potential();
    let copper = metal(Element::Copper).potential();
    let expected = 2.0 * (0.339 + 0.762) / 0.05916;
    assert!((copper.log_k(zinc, 2) - expected).abs() < 1e-9);
}

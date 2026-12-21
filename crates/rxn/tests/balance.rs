//! The coefficients of a reaction: the balancer, and the writers with
//! coefficients.

use mm_core::{Atom, BondOrder, Element, Hydrogens, MoleculeBuilder};
use mm_parse::smiles;
use mm_rxn::{BalanceError, Coefficient, Reaction, Species};

/// Returns the reaction of the species with the SMILES `reactants` and
/// `products`. Each SMILES is one species, also if it has several
/// components, as a salt has.
fn reaction(reactants: &[&str], products: &[&str]) -> Reaction {
    let species = |inputs: &[&str]| -> Vec<Species> {
        inputs
            .iter()
            .map(|input| Species::unmapped(smiles::molecule(input).unwrap()))
            .collect()
    };
    Reaction::new(species(reactants), Vec::new(), species(products)).unwrap()
}

/// Returns the coefficients of the reactants and of the products of the
/// balanced reaction.
///
/// # Errors
///
/// Returns the [`BalanceError`] of the balancer if it finds no
/// coefficients.
fn balanced(reactants: &[&str], products: &[&str]) -> Result<(Vec<u32>, Vec<u32>), BalanceError> {
    let found = reaction(reactants, products).balanced()?;
    assert!(found.is_balanced());
    let coefficients = |species: &[Species]| -> Vec<u32> {
        species.iter().map(|s| s.coefficient().get()).collect()
    };
    Ok((
        coefficients(found.reactants()),
        coefficients(found.products()),
    ))
}

#[test]
fn the_combustion_of_methane() {
    assert_eq!(
        balanced(&["C", "O=O"], &["O=C=O", "O"]),
        Ok((vec![1, 2], vec![1, 2]))
    );
}

#[test]
fn the_combustion_of_propane() {
    assert_eq!(
        balanced(&["CCC", "O=O"], &["O=C=O", "O"]),
        Ok((vec![1, 5], vec![3, 4]))
    );
}

#[test]
fn the_combustion_of_glucose() {
    assert_eq!(
        balanced(&["OCC1OC(O)C(O)C(O)C1O", "O=O"], &["O=C=O", "O"]),
        Ok((vec![1, 6], vec![6, 6]))
    );
}

#[test]
fn the_combustion_of_ethane_needs_a_factor_of_two() {
    assert_eq!(
        balanced(&["CC", "O=O"], &["O=C=O", "O"]),
        Ok((vec![2, 7], vec![4, 6]))
    );
}

#[test]
fn aluminium_and_oxygen_give_aluminium_oxide() {
    assert_eq!(
        balanced(&["[Al]", "O=O"], &["[Al+3].[Al+3].[O-2].[O-2].[O-2]"]),
        Ok((vec![4, 3], vec![2]))
    );
}

#[test]
fn lead_nitrate_and_potassium_iodide_give_lead_iodide() {
    let nitrate = "[O-][N+](=O)[O-]";
    assert_eq!(
        balanced(
            &[&format!("[Pb+2].{nitrate}.{nitrate}"), "[K+].[I-]"],
            &["[Pb+2].[I-].[I-]", &format!("[K+].{nitrate}")]
        ),
        Ok((vec![1, 2], vec![1, 2]))
    );
}

#[test]
fn the_charge_is_conserved() {
    // The atoms balance with one silver ion. The charge needs two.
    assert_eq!(
        balanced(&["[Zn]", "[Ag+]"], &["[Zn+2]", "[Ag]"]),
        Ok((vec![1, 2], vec![1, 2]))
    );
}

#[test]
fn a_reaction_that_loses_an_element_has_no_balance() {
    assert_eq!(
        balanced(&["C", "O=O"], &["O"]),
        Err(BalanceError::NoBalance)
    );
}

#[test]
fn a_reaction_with_two_independent_solutions_has_no_balance() {
    // Carbon and oxygen give CO and CO₂ in any ratio.
    assert_eq!(
        balanced(&["[C]", "O=O"], &["[C-]#[O+]", "O=C=O"]),
        Err(BalanceError::NotUnique)
    );
}

#[test]
fn two_equal_species_in_one_role_have_no_unique_balance() {
    assert_eq!(
        balanced(&["[H][H]", "[H][H]", "O=O"], &["O"]),
        Err(BalanceError::NotUnique)
    );
    assert_eq!(
        balanced(&["O"], &["[H][H]", "O=O", "O=O"]),
        Err(BalanceError::NotUnique)
    );
}

#[test]
fn a_product_that_must_be_a_reactant_has_no_balance() {
    // The only solution has a negative coefficient for the oxygen.
    assert_eq!(
        balanced(&["[H][H]"], &["O", "O=O"]),
        Err(BalanceError::NoBalance)
    );
}

#[test]
fn a_species_with_a_wildcard_atom_has_no_balance() {
    // The SMILES reader does not accept a wildcard atom, so the test
    // builds the molecule.
    let mut b = MoleculeBuilder::new();
    let star = b.add_atom(Atom::wildcard());
    let carbon = b.add_atom(Element::Carbon);
    b.add_bond(star, carbon, BondOrder::Single).unwrap();
    let wildcard = b.build(Hydrogens::Infer).unwrap().checked().unwrap();
    let species = |input: &str| Species::unmapped(smiles::molecule(input).unwrap());
    let found = Reaction::new(
        vec![Species::unmapped(wildcard), species("O=O")],
        Vec::new(),
        vec![species("O=C=O"), species("O")],
    )
    .unwrap();
    assert_eq!(found.balanced(), Err(BalanceError::Wildcard));
}

#[test]
fn a_reaction_with_no_species_has_no_balance() {
    assert_eq!(balanced(&[], &[]), Err(BalanceError::NoBalance));
}

#[test]
fn a_parsed_reaction_has_the_coefficient_one() {
    let parsed = Reaction::parse("C.O=O>>O=C=O.O").unwrap();
    assert!(
        parsed
            .reactants()
            .iter()
            .chain(parsed.products())
            .all(|species| species.coefficient() == Coefficient::ONE)
    );
    assert!(!parsed.is_balanced());
}

#[test]
fn the_writers_repeat_a_species_with_a_coefficient() {
    let methane = reaction(&["C", "O=O"], &["O=C=O", "O"]).balanced().unwrap();
    assert_eq!(methane.to_smiles(), "C.O=O.O=O>>O=C=O.O.O");
    assert_eq!(methane.key(), "C.O=O.O=O>>O.O.O=C=O");
}

#[test]
fn the_key_states_the_stoichiometry() {
    let unbalanced = reaction(&["C", "O=O"], &["O=C=O", "O"]);
    let methane = unbalanced.balanced().unwrap();
    assert_ne!(unbalanced.key(), methane.key());
    // Two equal species state the same stoichiometry as a coefficient of 2.
    let repeated = Reaction::parse("C.O=O.O=O>>O=C=O.O.O").unwrap();
    assert_eq!(repeated.key(), methane.key());
    assert!(repeated.is_balanced());
}

#[test]
fn only_the_first_copy_of_a_species_has_the_atom_maps() {
    let parsed = Reaction::parse("[Na:1].[OH2:2]>>[Na+:1].[OH-:2].[H][H]").unwrap();
    let found = parsed.balanced().unwrap();
    assert_eq!(
        found.to_smiles(),
        "[Na:1].[Na].[OH2:2].O>>[Na+:1].[Na+].[OH-:2].[OH-].[H][H]"
    );
    // The result is a valid reaction SMILES with the same stoichiometry.
    let again = Reaction::parse(&found.to_smiles()).unwrap();
    assert_eq!(again.key(), found.key());
    assert_eq!(
        found.to_canonical_smiles(),
        "[OH2:2].O.[Na:1].[Na]>>[H][H].[Na+:1].[Na+].[OH-:2].[OH-]"
    );
}

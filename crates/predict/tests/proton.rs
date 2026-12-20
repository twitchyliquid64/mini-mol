//! Tests of the proton-transfer rules: the products, the direction of the
//! transfer, the terms, and the order against the other rules.

use std::collections::BTreeSet;

use mm_core::CheckedMolecule;
use mm_parse::smiles;
use mm_predict::{Factor, Flask, PredictOptions, Prediction, RuleSet, Share, predict};

const PROTON_TRANSFER: &str = "proton transfer";

/// Returns the predictions of the molecules `inputs`, with no reagents and
/// no smallest share.
fn run(inputs: &[&str]) -> Vec<Prediction> {
    let molecules: Vec<CheckedMolecule> = inputs
        .iter()
        .map(|input| smiles::molecule(input).unwrap())
        .collect();
    predict(
        &Flask::new(&molecules, []),
        RuleSet::standard(),
        PredictOptions {
            min_share: Share::ZERO,
        },
    )
    .predictions
}

/// Returns the canonical SMILES of each product of `prediction`.
fn products(prediction: &Prediction) -> BTreeSet<String> {
    prediction
        .reaction
        .products()
        .iter()
        .map(|product| smiles::write_canonical(product.molecule()))
        .collect()
}

/// Returns the canonical SMILES of each molecule of `inputs`.
fn canonical(inputs: &[&str]) -> BTreeSet<String> {
    inputs
        .iter()
        .map(|input| smiles::write_canonical(&smiles::molecule(input).unwrap()))
        .collect()
}

/// Returns the proton transfers of `predictions`.
fn transfers(predictions: &[Prediction]) -> Vec<&Prediction> {
    predictions
        .iter()
        .filter(|prediction| prediction.rule == PROTON_TRANSFER)
        .collect()
}

#[test]
fn an_acid_and_hydrogen_carbonate_give_carbon_dioxide_and_water() {
    // The anilinium ion is an acid with a charge. The generator rule
    // "acid and carbonate" reads only an acid with no charge.
    let found = run(&["[NH3+]c1ccccc1.[Cl-]", "OC(=O)[O-].[Na+]"]);
    let [only] = &found[..] else {
        panic!("not one prediction: {found:?}")
    };
    assert_eq!(only.rule, PROTON_TRANSFER);
    assert_eq!(
        products(only),
        canonical(&["Nc1ccccc1", "O=C=O", "O", "[Cl-]", "[Na+]"])
    );
}

#[test]
fn a_generator_rule_replaces_the_proton_transfer_of_an_acid_and_a_salt() {
    // The two rules give the same species. The generator rule has the
    // higher score, and its reaction is a balanced equation.
    let found = run(&["OC(=O)[O-].[Na+]", "CC(=O)O"]);
    let [only] = &found[..] else {
        panic!("not one prediction: {found:?}")
    };
    assert_eq!(only.rule, "acid and carbonate");
    assert_eq!(
        products(only),
        canonical(&["CC(=O)[O-]", "O=C=O", "O", "[Na+]"])
    );
}

#[test]
fn an_amine_and_a_carboxylic_acid_give_a_salt() {
    let found = run(&["CCN(CC)CC", "CC(=O)O"]);
    let [only] = &found[..] else {
        panic!("not one prediction: {found:?}")
    };
    assert_eq!(only.rule, PROTON_TRANSFER);
    assert_eq!(products(only), canonical(&["CC(=O)[O-]", "CC[NH+](CC)CC"]));
}

#[test]
fn an_ammonium_ion_gives_its_hydrogen_to_hydroxide() {
    let found = run(&["CC[NH3+].[Cl-]", "[OH-].[Na+]"]);
    let [only] = &found[..] else {
        panic!("not one prediction: {found:?}")
    };
    assert_eq!(products(only), canonical(&["CCN", "O", "[Cl-]", "[Na+]"]));
}

#[test]
fn a_carbonate_removes_the_hydrogen_of_a_phenol() {
    let found = run(&["Oc1ccccc1", "[O-]C(=O)[O-].[K+].[K+]"]);
    let [only] = &transfers(&found)[..] else {
        panic!("not one proton transfer: {found:?}")
    };
    assert_eq!(
        products(only),
        canonical(&["[O-]c1ccccc1", "OC(=O)[O-]", "[K+]"])
    );
}

#[test]
fn the_hydrogen_does_not_go_to_the_stronger_acid() {
    // Carbonic acid (6.35) is a stronger acid than phenol (9.95), so
    // hydrogen carbonate does not remove the hydrogen of a phenol.
    assert!(transfers(&run(&["Oc1ccccc1", "OC(=O)[O-].[Na+]"])).is_empty());
    // Water (14.0) is a stronger acid than ethanol (15.5).
    assert!(transfers(&run(&["CCO", "[OH-].[Na+]"])).is_empty());
}

#[test]
fn a_proton_transfer_has_a_pka_term_and_a_fast_equilibrium_term() {
    let found = run(&["CCN(CC)CC", "CC(=O)O"]);
    let factors: Vec<Factor> = found[0].terms.iter().map(|term| term.factor).collect();
    assert_eq!(factors, [Factor::PkaDifference, Factor::FastEquilibrium]);
}

#[test]
fn a_smaller_pka_difference_gives_a_lower_score() {
    // Triethylamine and acetic acid: 10.6 − 4.76. Triethylamine and
    // phenol: 10.6 − 9.95.
    let acid = run(&["CCN(CC)CC", "CC(=O)O"])[0].score;
    let phenol = run(&["CCN(CC)CC", "Oc1ccccc1"])[0].score;
    assert!(phenol < acid, "{phenol} and {acid}");
}

#[test]
fn another_rule_comes_before_a_proton_transfer() {
    // The acylation by the acyl chloride does not go back. The salt of
    // the amine and the acetic acid is a fast equilibrium, so it does not
    // decide the product.
    let found = run(&["CCCN", "CC(=O)O", "CC(=O)Cl"]);
    assert_eq!(found[0].rule, "N-acylation");
    let [salt] = &transfers(&found)[..] else {
        panic!("not one proton transfer: {found:?}")
    };
    assert!(salt.share.value() < 1e-6);
}

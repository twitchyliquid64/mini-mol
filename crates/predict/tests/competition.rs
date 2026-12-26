//! Tests of the competitions: the outcomes that divide one total of shares
//! because they use a common molecule of the flask.

mod common;

use common::{canonical, conditions, molecules, rows};
use mm_predict::{
    Condition, Flask, PredictOptions, Predicted, Prediction, Probability, RuleSet, Share, predict,
};

/// Returns the result of `predict` for the molecules `inputs` with the
/// conditions `conditions`, with no smallest share.
fn run(inputs: &str, conditions: &[Condition]) -> Predicted {
    let molecules = molecules(inputs);
    let flask = Flask::new(&molecules, []).meeting(conditions.iter().copied());
    predict(
        &flask,
        RuleSet::standard(),
        PredictOptions {
            min_share: Share::ZERO,
        },
    )
}

/// Returns the predictions of `predicted` in the competition `index`.
fn of(predicted: &Predicted, index: usize) -> Vec<&Prediction> {
    predicted
        .predictions
        .iter()
        .filter(|prediction| prediction.competition == index)
        .collect()
}

/// Returns the sum of the shares of `predictions`.
fn total(predictions: &[&Prediction]) -> f64 {
    predictions.iter().map(|p| p.share.value()).sum()
}

#[test]
fn a_metal_and_an_acid_do_not_compete_with_a_combustion() {
    let predicted = run("[Zn] Cl CCC O=O", &[Condition::Ignition]);
    assert_eq!(predicted.competitions.len(), 2, "{predicted:?}");
    let metal = predicted
        .predictions
        .iter()
        .find(|p| p.rule == "metal and acid")
        .unwrap();
    assert_eq!(metal.share, Share::ONE);
    assert_eq!(predicted.competitions[metal.competition].molecules, [0, 1]);
    let combustion = of(&predicted, 1 - metal.competition);
    let shares: Vec<f64> = combustion.iter().map(|p| p.share.value()).collect();
    let [complete, incomplete] = shares[..] else {
        panic!("not two combustions: {shares:?}")
    };
    assert!((complete - 0.909).abs() < 0.001, "{complete}");
    assert!((incomplete - 0.091).abs() < 0.001, "{incomplete}");
}

#[test]
fn a_common_metal_joins_two_outcomes_in_one_competition() {
    let predicted = run("[Zn] [Cu+2].[O-]S(=O)(=O)[O-] [Ag+].[O-][N+](=O)[O-]", &[]);
    assert_eq!(predicted.competitions.len(), 1, "{predicted:?}");
    assert!(predicted.predictions.len() >= 2);
    assert!((total(&of(&predicted, 0)) - 1.0).abs() < 1e-9);
}

#[test]
fn a_flask_with_one_reaction_has_one_competition_and_the_share_1() {
    let predicted = run("[Zn] Cl", &[]);
    assert_eq!(predicted.competitions.len(), 1);
    assert_eq!(predicted.competitions[0].molecules, [0, 1]);
    let [only] = &predicted.predictions[..] else {
        panic!("not one prediction: {predicted:?}")
    };
    assert_eq!(only.share, Share::ONE);
    assert_eq!(only.competition, 0);
}

#[test]
fn an_acylation_and_a_proton_transfer_are_one_competition() {
    let predicted = run("CCCN CC(=O)O CC(=O)Cl", &[]);
    assert_eq!(predicted.competitions.len(), 1, "{predicted:?}");
    assert_eq!(predicted.predictions[0].rule, "N-acylation");
}

#[test]
fn the_shares_of_each_competition_sum_to_1() {
    let predicted = run("[Zn] Cl CCC O=O", &[Condition::Ignition]);
    for index in 0..predicted.competitions.len() {
        assert!((total(&of(&predicted, index)) - 1.0).abs() < 1e-9);
    }
}

#[test]
fn the_competitions_are_in_the_order_of_their_first_prediction() {
    let predicted = run("[Zn] Cl CCC O=O", &[Condition::Ignition]);
    let firsts: Vec<usize> = predicted.predictions.iter().map(|p| p.competition).fold(
        Vec::new(),
        |mut order, competition| {
            if !order.contains(&competition) {
                order.push(competition);
            }
            order
        },
    );
    assert_eq!(
        firsts,
        (0..predicted.competitions.len()).collect::<Vec<_>>()
    );
}

/// Returns the reactants of the predictions of a flask that match no
/// molecule of the flask, as `SMILES (rule)`.
fn unmatched(inputs: &str, reagents: &str, given: &str) -> Vec<String> {
    let (inputs, reagents) = (molecules(inputs), molecules(reagents));
    let flask = Flask::new(&inputs, &reagents).meeting(conditions(given));
    let canonical: Vec<String> = inputs
        .iter()
        .map(mm_parse::smiles::write_canonical)
        .collect();
    predict(
        &flask,
        RuleSet::standard(),
        PredictOptions {
            min_share: Share::ZERO,
        },
    )
    .predictions
    .iter()
    .flat_map(|prediction| {
        prediction
            .reaction
            .reactants()
            .iter()
            .map(|reactant| reactant.canonical_smiles())
            .filter(|smiles| !canonical.contains(smiles))
            .map(|smiles| format!("{smiles} ({})", prediction.rule))
            .collect::<Vec<_>>()
    })
    .collect()
}

#[test]
fn each_reactant_of_each_prediction_is_a_molecule_of_the_flask() {
    let school =
        rows(include_str!("data/school.tsv")).flat_map(|row| unmatched(row[1], row[2], row[3]));
    let inorganic =
        rows(include_str!("data/inorganic.tsv")).flat_map(|row| unmatched(row[1], "-", row[2]));
    let failures: Vec<String> = school.chain(inorganic).collect();
    assert!(failures.is_empty(), "{failures:?}");
}

/// Returns the first prediction of the molecules `inputs`.
fn first(inputs: &str) -> Prediction {
    run(inputs, &[]).predictions.into_iter().next().unwrap()
}

#[test]
fn a_neutralisation_comes_before_an_sn2_reaction() {
    let found = first("[Na+].[OH-] CC(=O)O CCBr");
    assert_eq!(found.rule, "neutralisation");
    assert!(found.share.value() > 0.99, "{}", found.share);
}

#[test]
fn a_halogen_displacement_comes_before_an_addition_to_an_alkene() {
    assert_eq!(first("ClCl [K+].[Br-] C=C").rule, "halogen displacement");
}

#[test]
fn an_acid_neutralises_a_dissolved_base_before_it_dissolves_a_metal() {
    let found = first("[Zn] Cl [Na+].[OH-]");
    assert_eq!(found.rule, "neutralisation");
    assert!(found.share.value() > 0.99, "{}", found.share);
}

#[test]
fn zinc_reduces_silver_ions_before_copper_ions() {
    let predicted = run("[Zn] [Cu+2].[O-]S(=O)(=O)[O-] [Ag+].[O-][N+](=O)[O-]", &[]);
    let first = &predicted.predictions[0];
    let silver = canonical("[Ag]");
    assert!(
        first
            .reaction
            .products()
            .iter()
            .any(|product| product.canonical_smiles() == silver),
        "{first:?}"
    );
    assert!(
        (0.75..=0.90).contains(&first.share.value()),
        "{}",
        first.share
    );
}

#[test]
fn silver_iodide_has_a_larger_share_than_silver_chloride() {
    let predicted = run("[Ag+].[O-][N+](=O)[O-] [Na+].[Cl-] [Na+].[I-]", &[]);
    let share = |solid: &str| {
        let solid = canonical(solid);
        predicted
            .predictions
            .iter()
            .find(|p| {
                p.reaction
                    .products()
                    .iter()
                    .any(|product| product.canonical_smiles() == solid)
            })
            .unwrap_or_else(|| panic!("no outcome gives {solid}"))
            .share
            .value()
    };
    assert!(share("[Ag+].[I-]") > share("[Ag+].[Cl-]"));
}

#[test]
fn the_smallest_share_applies_inside_a_competition() {
    let molecules = molecules("[Zn] Cl CCC O=O");
    let flask = Flask::new(&molecules, []).meeting([Condition::Ignition]);
    let options = PredictOptions {
        min_share: Share::new(0.5).unwrap(),
    };
    let predicted = predict(&flask, RuleSet::standard(), options);
    // The metal and acid (1.0) and the complete combustion (0.909) stay.
    // The incomplete combustion (0.091) goes, and the competitions stay.
    let rules: Vec<&str> = predicted.predictions.iter().map(|p| p.rule).collect();
    assert_eq!(rules, ["metal and acid", "combustion"]);
    assert_eq!(predicted.competitions.len(), 2);
    assert!(predicted.predictions[1].share.value() > 0.9);
}

#[test]
fn equal_molecules_of_the_flask_are_in_one_competition() {
    // The two copies of the acid have the same canonical SMILES, so the
    // outcomes of the zinc with each copy are one competition.
    let predicted = run("[Zn] Cl Cl", &[]);
    assert_eq!(predicted.competitions.len(), 1, "{predicted:?}");
    assert_eq!(predicted.competitions[0].molecules, [0, 1, 2]);
}

#[test]
fn the_probability_of_a_product_is_the_listed_probability_times_its_share() {
    let molecules = ["NCC(C)N", "CC(=O)O"].map(common::molecule);
    let reagents = [common::molecule("CCN=C=NCCCN(C)C")];
    let options = PredictOptions {
        min_share: Share::ZERO,
    };
    let found = predict(
        &Flask::new(&molecules, &reagents),
        RuleSet::standard(),
        options,
    );
    let listed = found.competitions[0].listed.unwrap();
    let sum: f64 = found
        .products()
        .map(|product| found.probability(product).unwrap().value())
        .sum();
    // The proton transfers have the rest of the shares.
    assert!((sum - listed.value()).abs() < 1e-3, "{sum} {listed}");
    let transfer = found.predictions.iter().find(|p| p.is_equilibrium());
    assert_eq!(found.probability(transfer.unwrap()), None);
}

#[test]
fn a_generator_rule_has_no_probability() {
    let molecules = ["[Zn]", "Cl"].map(common::molecule);
    let found = predict(
        &Flask::new(&molecules, &[]),
        RuleSet::standard(),
        PredictOptions::default(),
    );
    assert_eq!(found.competitions[0].listed, None);
    assert_eq!(found.competitions[0].unlisted(), None);
    assert_eq!(found.probability(&found.predictions[0]), None);
}

#[test]
fn a_product_with_a_low_probability_is_not_claimed() {
    // The only outcome is the addition of HCl, with a share of 1 and a low
    // listed probability.
    let found = run("CC(C)=C Cl", &[]);
    let first = found.first_product().unwrap();
    assert_eq!(first.rule, "addition of HCl");
    assert!(first.share >= Share::AMBIGUOUS);
    assert!(found.probability(first).unwrap() < Probability::LEAST_CLAIM);
    assert!(found.claim().is_none());
}

#[test]
fn a_product_of_a_generator_rule_is_claimed_with_no_probability() {
    let found = run("[Zn] Cl", &[]);
    assert_eq!(found.claim().unwrap().rule, "metal and acid");
}

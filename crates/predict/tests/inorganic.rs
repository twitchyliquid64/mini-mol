//! The inorganic reactions of school chemistry in
//! `tests/data/inorganic.tsv`. For each flask, the first prediction has
//! the expected rule, coefficients, products and states, or there is no
//! prediction.

use mm_core::CheckedMolecule;
use mm_parse::smiles;
use mm_predict::{Condition, Flask, PredictOptions, Prediction, RuleSet, State, predict};
use mm_rxn::Species;

const CASES: &str = include_str!("data/inorganic.tsv");

/// Returns the molecules of a column.
fn molecules(column: &str) -> Vec<CheckedMolecule> {
    column
        .split(' ')
        .map(|part| smiles::molecule(part).unwrap_or_else(|e| panic!("{part}: {e}")))
        .collect()
}

/// Returns the conditions of a column, or none for `-`.
fn conditions(column: &str) -> Vec<Condition> {
    column
        .split(' ')
        .filter(|part| *part != "-")
        .map(|part| part.parse().unwrap_or_else(|e| panic!("{e}")))
        .collect()
}

fn canonical(input: &str) -> String {
    smiles::write_canonical(&smiles::molecule(input).unwrap_or_else(|e| panic!("{input}: {e}")))
}

/// Returns the text of one species: the coefficient and the canonical
/// SMILES.
fn species(species: &Species) -> String {
    let molecule = smiles::write_canonical(species.molecule());
    format!("{} {molecule}", species.coefficient())
}

/// Returns the reactants of a prediction as a column writes them.
fn reactants(prediction: &Prediction) -> String {
    prediction
        .reaction
        .reactants()
        .iter()
        .map(species)
        .collect::<Vec<_>>()
        .join(" + ")
}

/// Returns the products of a prediction, each with its state, in sorted
/// order.
fn products(prediction: &Prediction) -> Vec<String> {
    let mut found: Vec<String> = prediction
        .reaction
        .products()
        .iter()
        .zip(&prediction.states)
        .map(|(product, state)| {
            let state = state.map_or("?", State::symbol);
            format!("{} {state}", species(product))
        })
        .collect();
    found.sort();
    found
}

/// Returns a column of species with each SMILES in canonical form. Each
/// species is `coefficient SMILES` and then, if `states`, the state.
fn expected(column: &str) -> Vec<String> {
    column
        .split(" + ")
        .map(|part| {
            let fields: Vec<&str> = part.split(' ').collect();
            match fields[..] {
                [coefficient, molecule] => format!("{coefficient} {}", canonical(molecule)),
                [coefficient, molecule, state] => {
                    format!("{coefficient} {} {state}", canonical(molecule))
                }
                _ => panic!("not a species: {part}"),
            }
        })
        .collect()
}

/// Returns the difference between the first prediction and the row, or
/// `None` if they agree.
fn difference(predictions: &[Prediction], rule: &str, left: &str, right: &str) -> Option<String> {
    let Some(first) = predictions.first() else {
        return (rule != "-").then(|| "no prediction".to_owned());
    };
    if rule == "-" {
        return Some(format!("a prediction of {}", first.rule));
    }
    let mut wanted = expected(right);
    wanted.sort();
    let found = format!(
        "{}: {} -> {}",
        first.rule,
        reactants(first),
        products(first).join(" + ")
    );
    let agrees = first.rule == rule
        && reactants(first) == expected(left).join(" + ")
        && products(first) == wanted
        && first.reaction.is_balanced();
    (!agrees).then_some(found)
}

#[test]
fn the_first_prediction_of_each_flask_is_the_balanced_equation() {
    let rules = RuleSet::standard();
    let rows: Vec<&str> = CASES
        .lines()
        .filter(|line| !line.starts_with('#') && !line.is_empty())
        .collect();
    assert!(!rows.is_empty());
    let failures: Vec<String> = rows
        .iter()
        .filter_map(|line| {
            let [rule, inputs, given, left, right, _reason] =
                line.split('\t').collect::<Vec<_>>()[..]
            else {
                panic!("not six columns: {line}")
            };
            let inputs = molecules(inputs);
            let flask = Flask::new(&inputs, &[]).meeting(conditions(given));
            let predictions = predict(&flask, rules, PredictOptions::default()).predictions;
            difference(&predictions, rule, left, right).map(|found| format!("{line}\n{found}"))
        })
        .collect();
    assert!(failures.is_empty(), "\n{}", failures.join("\n\n"));
}

/// Returns the first prediction for the molecules of `inputs`.
fn first(inputs: &str) -> Prediction {
    let inputs = molecules(inputs);
    let flask = Flask::new(&inputs, &[]);
    predict(&flask, RuleSet::standard(), PredictOptions::default())
        .predictions
        .into_iter()
        .next()
        .expect("the flask has a prediction")
}

#[test]
fn ammonia_from_an_ammonium_salt_and_a_base_is_a_gas() {
    let prediction = first("[NH4+].[Cl-] [Na+].[OH-]");
    assert_eq!(prediction.rule, "proton transfer");
    assert!(products(&prediction).contains(&"1 N g".to_owned()));
}

#[test]
fn carbon_dioxide_from_a_hydrogen_carbonate_and_an_acid_is_a_gas() {
    let prediction = first("Cl [Na+].OC(=O)[O-]");
    assert_eq!(prediction.rule, "proton transfer");
    assert!(products(&prediction).contains(&"1 O=C=O g".to_owned()));
}

/// Returns the predictions for a fuel and oxygen, with ignition.
fn burn(fuel: &str) -> Vec<Prediction> {
    let inputs = molecules(&format!("{fuel} O=O"));
    let flask = Flask::new(&inputs, &[]).meeting([Condition::Ignition]);
    predict(&flask, RuleSet::standard(), PredictOptions::default()).predictions
}

#[test]
fn incomplete_combustion_is_the_second_outcome_with_a_lower_score() {
    let predictions = burn("CCC");
    let [complete, incomplete] = &predictions[..] else {
        panic!("not two predictions: {}", predictions.len())
    };
    assert!(complete.score > incomplete.score);
    assert!(products(complete).contains(&"3 O=C=O g".to_owned()));
    // 2 C₃H₈ + 7 O₂ → 6 CO + 8 H₂O.
    assert_eq!(reactants(incomplete), "2 CCC + 7 O=O");
    assert_eq!(products(incomplete), ["6 [C-]#[O+] g", "8 O l"]);
    assert!(incomplete.reaction.is_balanced());
}

#[test]
fn a_fuel_with_no_carbon_has_only_the_complete_combustion() {
    assert_eq!(burn("[H][H]").len(), 1);
}

//! The simple reactions of school chemistry in `tests/data/school.tsv`.
//! For each flask, the first prediction has the expected rule and
//! product, or there is no prediction.

use mm_core::CheckedMolecule;
use mm_parse::smiles;
use mm_predict::{Condition, Flask, PredictOptions, Prediction, RuleSet, predict};

const CASES: &str = include_str!("data/school.tsv");

/// Returns the molecules of a column, or none for `-`.
fn molecules(column: &str) -> Vec<CheckedMolecule> {
    column
        .split(' ')
        .filter(|part| *part != "-")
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

fn canonical(molecule: &CheckedMolecule) -> String {
    smiles::write_canonical(molecule)
}

/// Returns one line for each prediction: the share, the rule and the
/// products.
fn describe(predictions: &[Prediction]) -> String {
    predictions
        .iter()
        .map(|p| {
            let products: Vec<String> = p
                .reaction
                .products()
                .iter()
                .map(|s| canonical(s.molecule()))
                .collect();
            format!("{:.3} {} {}", p.share, p.rule, products.join("."))
        })
        .collect::<Vec<_>>()
        .join("\n")
}

/// Returns `true` if `predictions` agree with the row: no prediction if
/// `rule` is `-`, or else a first prediction of `rule` that has the
/// product `expected`.
fn agrees(predictions: &[Prediction], rule: &str, expected: &str) -> bool {
    if rule == "-" {
        return predictions.is_empty();
    }
    let expected = canonical(&smiles::molecule(expected).unwrap());
    predictions.first().is_some_and(|first| {
        first.rule == rule
            && first
                .reaction
                .products()
                .iter()
                .any(|s| canonical(s.molecule()) == expected)
    })
}

#[test]
fn the_first_prediction_of_each_flask_is_the_school_product() {
    let rules = RuleSet::standard();
    let rows: Vec<&str> = CASES
        .lines()
        .filter(|line| !line.starts_with('#') && !line.is_empty())
        .collect();
    assert_eq!(rows.len(), 70);
    let failures: Vec<String> = rows
        .iter()
        .filter_map(|line| {
            let [rule, inputs, reagents, given, expected, _reason] =
                line.split('\t').collect::<Vec<_>>()[..]
            else {
                panic!("not six columns: {line}")
            };
            let inputs = molecules(inputs);
            let reagents = molecules(reagents);
            let flask = Flask::new(&inputs, &reagents).meeting(conditions(given));
            let predictions = predict(&flask, rules, PredictOptions::default()).predictions;
            (!agrees(&predictions, rule, expected))
                .then(|| format!("{line}\n{}", describe(&predictions)))
        })
        .collect();
    assert!(failures.is_empty(), "\n{}", failures.join("\n\n"));
}

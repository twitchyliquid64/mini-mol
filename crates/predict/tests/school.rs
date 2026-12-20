//! The simple reactions of school chemistry in `tests/data/school.tsv`.
//! For each flask, the first prediction has the expected rule and
//! product, or there is no prediction.

mod common;

use common::{conditions, describe, molecule, molecules, rows};
use mm_predict::{EQUILIBRIUM_RULES, Flask, PredictOptions, Predicted, RuleSet, predict};

const CASES: &str = include_str!("data/school.tsv");

/// Returns `true` if `predicted` agrees with the row: no prediction if
/// `rule` is `-`, or else a prediction of `rule` that has the product
/// `expected`. If `rule` is an equilibrium ([`EQUILIBRIUM_RULES`]), that
/// prediction is the first prediction. Otherwise it is the first product
/// ([`Predicted::first_product`]).
fn agrees(predicted: &Predicted, rule: &str, expected: &str) -> bool {
    if rule == "-" {
        return predicted.is_empty();
    }
    let expected = molecule(expected);
    let first = if EQUILIBRIUM_RULES.contains(&rule) {
        predicted.predictions.first()
    } else {
        predicted.first_product()
    };
    first.is_some_and(|first| first.rule == rule && first.has_product(&expected))
}

#[test]
fn the_first_prediction_of_each_flask_is_the_school_product() {
    let rules = RuleSet::standard();
    let rows: Vec<Vec<&str>> = rows(CASES).collect();
    assert!(!rows.is_empty());
    let failures: Vec<String> = rows
        .iter()
        .filter_map(|row| {
            let [rule, inputs, reagents, given, expected, _reason] = row[..] else {
                panic!("not six columns: {row:?}")
            };
            let inputs = molecules(inputs);
            let reagents = molecules(reagents);
            let flask = Flask::new(&inputs, &reagents).meeting(conditions(given));
            let predicted = predict(&flask, rules, PredictOptions::default());
            (!agrees(&predicted, rule, expected))
                .then(|| format!("{}\n{}", row.join("\t"), describe(&predicted.predictions)))
        })
        .collect();
    assert!(failures.is_empty(), "\n{}", failures.join("\n\n"));
}

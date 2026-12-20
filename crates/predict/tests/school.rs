//! The simple reactions of school chemistry in `tests/data/school.tsv`.
//! For each flask, the first prediction has the expected rule and
//! product, or there is no prediction.

mod common;

use common::{conditions, describe, molecule, molecules, rows};
use mm_predict::{Flask, PredictOptions, Prediction, RuleSet, predict};

const CASES: &str = include_str!("data/school.tsv");

/// Returns `true` if `predictions` agree with the row: no prediction if
/// `rule` is `-`, or else a first prediction of `rule` that has the
/// product `expected`.
fn agrees(predictions: &[Prediction], rule: &str, expected: &str) -> bool {
    if rule == "-" {
        return predictions.is_empty();
    }
    let expected = molecule(expected);
    predictions
        .first()
        .is_some_and(|first| first.rule == rule && first.has_product(&expected))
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
            let predictions = predict(&flask, rules, PredictOptions::default()).predictions;
            (!agrees(&predictions, rule, expected))
                .then(|| format!("{}\n{}", row.join("\t"), describe(&predictions)))
        })
        .collect();
    assert!(failures.is_empty(), "\n{}", failures.join("\n\n"));
}

//! Measured product ratios of `tests/data/selectivity.tsv`: the log₁₀ of
//! the predicted ratio of two products is within [`TOLERANCE`] of the log₁₀
//! of the measured ratio.
//!
//! The other tests check the first prediction. This test checks the
//! values of the shares.

mod common;

use common::{assert_listed_differences, canonical, conditions, molecules, rows};
use mm_predict::{Flask, PredictOptions, Prediction, RuleSet, Share, predict};

const ROWS: &str = include_str!("data/selectivity.tsv");

/// The largest difference between the predicted and the measured log₁₀ of
/// a ratio. A difference of 0.5 is a factor of about 3 in the ratio.
const TOLERANCE: f64 = 0.5;

/// The rows with a larger difference: the last column of the row, and the
/// reason.
const DIFFERENCES: &[(&str, &str)] = &[];

/// Returns the sum of the shares of the predictions that have the product
/// `product`.
fn share_of(predictions: &[Prediction], product: &str) -> f64 {
    let product = canonical(product);
    predictions
        .iter()
        .filter(|prediction| {
            prediction
                .reaction
                .products()
                .iter()
                .any(|species| species.canonical_smiles() == product)
        })
        .map(|prediction| prediction.share.value())
        .sum()
}

/// Returns the log₁₀ of the ratio `a:b`.
fn log_ratio(text: &str) -> f64 {
    let (a, b) = text
        .split_once(':')
        .unwrap_or_else(|| panic!("not a ratio: {text}"));
    let number = |part: &str| -> f64 { part.parse().unwrap_or_else(|e| panic!("{part}: {e}")) };
    (number(a) / number(b)).log10()
}

#[test]
fn the_predicted_ratios_are_near_the_measured_ratios() {
    let rules = RuleSet::standard();
    let rows: Vec<Vec<&str>> = rows(ROWS).collect();
    assert_eq!(rows.len(), 29);
    let results: Vec<(&str, f64, f64)> = rows
        .iter()
        .map(|row| {
            let [inputs, reagents, given, a, b, measured, name] = row[..] else {
                panic!("not seven columns: {row:?}")
            };
            let (inputs, reagents) = (molecules(inputs), molecules(reagents));
            let flask = Flask::new(&inputs, &reagents).meeting(conditions(given));
            let options = PredictOptions {
                min_share: Share::ZERO,
            };
            let predictions = predict(&flask, rules, options).predictions;
            let (share_a, share_b) = (share_of(&predictions, a), share_of(&predictions, b));
            assert!(share_a > 0.0, "{name}: no prediction has {a}");
            assert!(share_b > 0.0, "{name}: no prediction has {b}");
            (name, (share_a / share_b).log10(), log_ratio(measured))
        })
        .collect();
    let mean = results
        .iter()
        .map(|(_, predicted, measured)| (predicted - measured).abs())
        .sum::<f64>()
        / 29.0;
    println!("the mean difference of the log₁₀ of a ratio: {mean:.2}");
    assert_listed_differences(&results, TOLERANCE, DIFFERENCES);
}

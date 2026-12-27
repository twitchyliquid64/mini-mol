//! Measured rates of one reaction in two solvents, of
//! `tests/data/solvents.tsv`: the difference of the scores of the reaction
//! in the two solvents is within [`TOLERANCE`] of the log₁₀ of the measured
//! ratio of the rates.

mod common;

use common::{assert_listed_differences, molecules, rows};
use mm_core::CheckedMolecule;
use mm_predict::{Factor, Flask, PredictOptions, Prediction, RuleSet, Share, predict};
use mm_react::{Conditions, Solvent};

const ROWS: &str = include_str!("data/solvents.tsv");

/// The largest difference between the predicted and the measured log₁₀ of
/// a ratio of two rates.
const TOLERANCE: f64 = 1.5;

/// The rows with a larger difference: the name, and the reason.
const DIFFERENCES: &[(&str, &str)] = &[
    (
        "azide, methanol to water",
        "predicted −0.69, measured +0.85: water donates stronger hydrogen bonds than \
         methanol, but it is also much more polar, and the term uses only the hydrogen bonds",
    ),
    (
        "chloride, methanol to N,N-dimethylformamide",
        "predicted +4.26, measured +6.08: the term comes from rates with carbocations, \
         and the rate with iodomethane changes more",
    ),
];

/// Returns the first prediction of `rule` for `molecules` in the solvent
/// with the name `solvent`, or with no solvent.
fn first(molecules: &[CheckedMolecule], rule: &str, solvent: Option<&str>) -> Prediction {
    let solvent = solvent.map(|name| {
        Solvent::named(name).unwrap_or_else(|| panic!("{name} is not in the table of solvents"))
    });
    let flask = Flask::new(molecules, []).with_conditions(Conditions {
        solvent,
        ..Conditions::default()
    });
    let options = PredictOptions {
        min_share: Share::ZERO,
    };
    predict(&flask, RuleSet::standard(), options)
        .predictions
        .into_iter()
        .find(|prediction| prediction.rule == rule)
        .unwrap_or_else(|| panic!("no prediction of {rule}"))
}

#[test]
fn the_change_of_a_rate_with_the_solvent_is_near_the_measured_change() {
    let results: Vec<(&str, f64, f64)> = rows(ROWS)
        .map(|row| {
            let [inputs, rule, from, to, measured, name] = row[..] else {
                panic!("not six columns: {row:?}")
            };
            let inputs = molecules(inputs);
            let score = |solvent: &str| first(&inputs, rule, Some(solvent)).score;
            (name, score(to) - score(from), measured.parse().unwrap())
        })
        .collect();
    assert_eq!(results.len(), 6);
    assert_listed_differences(&results, TOLERANCE, DIFFERENCES);
}

#[test]
fn a_flask_with_no_solvent_has_no_solvent_term() {
    let inputs = molecules("CCCCBr [N-]=[N+]=[N-].[Na+]");
    let has_term = |solvent: Option<&str>| {
        first(&inputs, "SN2 substitution", solvent)
            .terms
            .iter()
            .any(|term| term.factor == Factor::Solvent)
    };
    assert!(!has_term(None));
    assert!(has_term(Some("DMSO")));
}

#[test]
fn a_neutral_nucleophile_has_no_solvent_term() {
    let inputs = molecules("CCCCBr CCCN");
    let alkylation = first(&inputs, "amine alkylation", Some("methanol"));
    assert!(
        alkylation
            .terms
            .iter()
            .all(|term| term.factor != Factor::Solvent)
    );
}

#[test]
fn an_anion_with_no_measured_values_has_no_solvent_term() {
    let inputs = molecules("CCCCCl [Na+].[I-]");
    let exchange = first(&inputs, "SN2 substitution", Some("methanol"));
    assert!(
        exchange
            .terms
            .iter()
            .all(|term| term.factor != Factor::Solvent)
    );
}

#[test]
fn a_solvent_with_no_measured_ionising_power_gives_an_ionisation_no_term() {
    let inputs = molecules("CC(C)(C)Cl O");
    let has_term = |solvent: &str| {
        first(&inputs, "SN1 substitution", Some(solvent))
            .terms
            .iter()
            .any(|term| term.factor == Factor::Solvent)
    };
    assert!(has_term("water"));
    assert!(!has_term("DMSO"));
}

#[test]
fn the_base_of_an_elimination_has_the_term_of_the_nucleophile() {
    let inputs = molecules("CC(C)Br CC[O-].[Na+]");
    let term = |rule: &str| {
        first(&inputs, rule, Some("ethanol"))
            .terms
            .iter()
            .find(|term| term.factor == Factor::Solvent)
            .map(|term| term.value)
    };
    assert!(term("SN2 substitution").is_some_and(|value| value < 0.0));
    assert_eq!(term("SN2 substitution"), term("E2 elimination"));
}

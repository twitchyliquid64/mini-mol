//! The textbook cases of `tests/data/cases.tsv`: the first prediction of
//! each flask has the expected rule and product.

mod common;

use common::{describe, molecule, molecules, rows};
use mm_predict::{Flask, PredictOptions, RuleSet, predict};

const CASES: &str = include_str!("data/cases.tsv");

#[test]
fn the_first_prediction_of_each_case_is_the_textbook_product() {
    let rules = RuleSet::standard();
    let rows: Vec<Vec<&str>> = rows(CASES).collect();
    assert_eq!(rows.len(), 66);
    let failures: Vec<String> = rows
        .iter()
        .filter_map(|row| {
            let [rule, inputs, reagents, expected, _reason] = row[..] else {
                panic!("not five columns: {row:?}")
            };
            let inputs = molecules(inputs);
            let reagents = molecules(reagents);
            let flask = Flask::new(&inputs, &reagents);
            let predictions = predict(&flask, rules, PredictOptions::default()).predictions;
            let expected = molecule(expected);
            let found = predictions
                .first()
                .is_some_and(|first| first.rule == rule && first.has_product(&expected));
            (!found).then(|| format!("{}\n{}", row.join("\t"), describe(&predictions)))
        })
        .collect();
    assert!(failures.is_empty(), "\n{}", failures.join("\n\n"));
}

#[test]
fn sodium_borohydride_does_not_reduce_an_ester() {
    let ester = molecule("CCOC(=O)c1ccccc1");
    let borohydride = molecule("[BH4-].[Na+]");
    let flask = Flask::new([&ester], [&borohydride]);
    assert!(predict(&flask, RuleSet::standard(), PredictOptions::default()).is_empty());
}

#[test]
fn a_mitsunobu_reaction_inverts_the_carbon_of_the_alcohol() {
    let molecules = molecules("Oc1ccccc1 C[C@H](O)CC");
    let reagents = common::molecules("P(c1ccccc1)(c1ccccc1)c1ccccc1 CCOC(=O)N=NC(=O)OCC");
    let flask = Flask::new(&molecules, &reagents);
    let predicted = predict(&flask, RuleSet::standard(), PredictOptions::default());
    let product = predicted.predictions[0].reaction.products()[0].canonical_smiles();
    assert_eq!(product, common::canonical("C[C@@H](Oc1ccccc1)CC"));
}

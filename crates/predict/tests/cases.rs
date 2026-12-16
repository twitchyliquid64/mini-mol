//! The textbook cases of `tests/data/cases.tsv`: the first prediction of
//! each flask has the expected rule and product.

use mm_core::CheckedMolecule;
use mm_parse::smiles;
use mm_predict::{Flask, PredictOptions, Prediction, RuleSet, predict};

const CASES: &str = include_str!("data/cases.tsv");

fn molecules(column: &str) -> Vec<CheckedMolecule> {
    column
        .split(' ')
        .filter(|part| *part != "-")
        .map(|part| smiles::molecule(part).unwrap_or_else(|e| panic!("{part}: {e}")))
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

#[test]
fn the_first_prediction_of_each_case_is_the_textbook_product() {
    let rules = RuleSet::standard();
    let rows: Vec<&str> = CASES
        .lines()
        .filter(|line| !line.starts_with('#') && !line.is_empty())
        .collect();
    assert_eq!(rows.len(), 33);
    let failures: Vec<String> = rows
        .iter()
        .filter_map(|line| {
            let [rule, inputs, reagents, expected, _reason] =
                line.split('\t').collect::<Vec<_>>()[..]
            else {
                panic!("not five columns: {line}")
            };
            let inputs = molecules(inputs);
            let reagents = molecules(reagents);
            let input_refs: Vec<&CheckedMolecule> = inputs.iter().collect();
            let reagent_refs: Vec<&CheckedMolecule> = reagents.iter().collect();
            let flask = Flask {
                molecules: &input_refs,
                reagents: &reagent_refs,
                conditions: Default::default(),
            };
            let predictions = predict(&flask, &rules, PredictOptions::default());
            let expected = canonical(&smiles::molecule(expected).unwrap());
            let found = predictions.first().is_some_and(|first| {
                first.rule == rule
                    && first
                        .reaction
                        .products()
                        .iter()
                        .any(|s| canonical(s.molecule()) == expected)
            });
            (!found).then(|| format!("{line}\n{}", describe(&predictions)))
        })
        .collect();
    assert!(failures.is_empty(), "\n{}", failures.join("\n\n"));
}

#[test]
fn sodium_borohydride_does_not_reduce_an_ester() {
    let ester = smiles::molecule("CCOC(=O)c1ccccc1").unwrap();
    let borohydride = smiles::molecule("[BH4-].[Na+]").unwrap();
    let flask = Flask {
        molecules: &[&ester],
        reagents: &[&borohydride],
        conditions: Default::default(),
    };
    assert!(predict(&flask, &RuleSet::standard(), PredictOptions::default()).is_empty());
}

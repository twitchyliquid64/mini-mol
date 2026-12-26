//! The common scale of the scores: each rule on the reference sites of its
//! terms, with its usual reagents, has the score 0 for one site, before the
//! reference rate and the fitted rate of the rule.

mod common;

use common::{canonical, molecule};
use mm_core::CheckedMolecule;
use mm_predict::{Factor, Flask, PredictOptions, Prediction, RuleSet, Share, predict};

/// Returns the predictions of the molecules `inputs` with the reagents
/// `reagents`, with no smallest share.
fn run(inputs: &[&str], reagents: &[&str]) -> Vec<Prediction> {
    let read = |list: &[&str]| -> Vec<CheckedMolecule> {
        list.iter().map(|input| molecule(input)).collect()
    };
    let (molecules, reagents) = (read(inputs), read(reagents));
    let flask = Flask::new(&molecules, &reagents);
    predict(
        &flask,
        RuleSet::standard(),
        PredictOptions {
            min_share: Share::ZERO,
        },
    )
    .predictions
}

/// Returns the score for one site of the prediction of `rule` that has
/// `product`, relative to the reference rate of the rule: the score
/// without the terms for the number of equivalent sites, for the reference
/// rate and for the fitted rate. A reference site is one site, and benzene
/// has six.
fn score(predictions: &[Prediction], rule: &str, product: &str) -> f64 {
    let product = canonical(product);
    predictions
        .iter()
        .find(|p| {
            p.rule == rule
                && p.reaction
                    .products()
                    .iter()
                    .any(|s| s.canonical_smiles() == product)
        })
        .unwrap_or_else(|| panic!("no {rule} to {product}"))
        .terms
        .iter()
        .filter(|term| {
            !matches!(
                term.factor,
                Factor::EquivalentSites | Factor::ReferenceRate | Factor::FittedRate
            )
        })
        .map(|term| term.value)
        .sum()
}

#[test]
fn each_reference_reaction_has_the_score_0() {
    let cases = [
        (
            run(
                &["CC(=O)O", "NCCC"],
                &[
                    "CN(C)C(=[N+](C)C)On1nnc2cccnc21.F[P-](F)(F)(F)(F)F",
                    "CCN(C(C)C)C(C)C",
                ],
            ),
            "amide coupling",
            "CC(=O)NCCC",
        ),
        (
            run(&["CC(C)=O"], &["[BH4-].[Na+]"]),
            "carbonyl reduction",
            "CC(C)O",
        ),
        (
            run(&["CC(=O)OCC"], &["[Li+].[AlH4-]"]),
            "ester reduction",
            "CCO",
        ),
        (run(&["C=CC", "Br"], &[]), "addition of HBr", "CC(C)Br"),
        (
            run(&["c1ccccc1", "BrBr"], &["Br[Fe](Br)Br"]),
            "aromatic bromination",
            "Brc1ccccc1",
        ),
        (
            run(
                &["Brc1ccccc1", "OB(O)c1ccccc1"],
                &[
                    "[Pd].P(c1ccccc1)(c1ccccc1)c1ccccc1",
                    "[K+].[K+].[O-]C([O-])=O",
                ],
            ),
            "Suzuki coupling",
            "c1ccc(cc1)-c1ccccc1",
        ),
    ];
    for (predictions, rule, product) in cases {
        let value = score(&predictions, rule, product);
        assert!(value.abs() < 1e-9, "{rule}: {value}");
    }
}

#[test]
fn a_strong_hydride_donor_reduces_a_ketone_before_an_ester() {
    let predictions = run(&["CCOC(=O)CCC(C)=O"], &["[Li+].[AlH4-]"]);
    let first = &predictions[0];
    assert_eq!(first.rule, "carbonyl reduction");
    assert!(
        first
            .terms
            .iter()
            .any(|term| term.factor == Factor::HydrideDonor && term.value > 0.0)
    );
}

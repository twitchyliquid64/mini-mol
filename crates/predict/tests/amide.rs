//! Tests of the amide coupling rule through `predict`.

use mm_core::CheckedMolecule;
use mm_parse::smiles;
use mm_predict::{Factor, Flask, PredictOptions, Prediction, RuleSet, Share, predict};

/// EDC, a carbodiimide coupling agent.
const EDC: &str = "CCN=C=NCCCN(C)C";

/// Returns the predictions for a flask of `inputs` with EDC as the
/// reagent.
fn run(inputs: &[&str], options: PredictOptions) -> Vec<Prediction> {
    let molecules: Vec<CheckedMolecule> = inputs
        .iter()
        .map(|input| smiles::molecule(input).unwrap())
        .collect();
    let edc = smiles::molecule(EDC).unwrap();
    let flask = Flask::new(&molecules, [&edc]);
    predict(&flask, RuleSet::standard(), options).predictions
}

/// Returns the canonical SMILES of the first product of each prediction.
fn products(predictions: &[Prediction]) -> Vec<String> {
    predictions
        .iter()
        .map(|p| smiles::write_canonical(p.reaction.products()[0].molecule()))
        .collect()
}

fn canonical(input: &str) -> String {
    smiles::write_canonical(&smiles::molecule(input).unwrap())
}

#[test]
fn the_less_hindered_amine_of_a_diamine_is_acylated_first() {
    let predictions = run(&["NCC(C)N", "CC(=O)O"], PredictOptions::default());
    assert_eq!(
        products(&predictions),
        [canonical("CC(=O)NCC(C)N"), canonical("CC(=O)NC(C)CN")]
    );
    assert!(
        predictions[0].share.value() > 0.8,
        "{}",
        predictions[0].share
    );
}

#[test]
fn the_steric_term_states_the_reason() {
    let predictions = run(&["NCC(C)N", "CC(=O)O"], PredictOptions::default());
    let steric = |p: &Prediction| {
        p.terms
            .iter()
            .find(|term| term.factor == Factor::StericHindrance)
            .unwrap()
            .value
    };
    let nucleophile = |p: &Prediction| {
        p.terms
            .iter()
            .find(|term| term.factor == Factor::Nucleophile)
            .unwrap()
            .value
    };
    assert_eq!(nucleophile(&predictions[0]), nucleophile(&predictions[1]));
    assert!(steric(&predictions[0]) > steric(&predictions[1]));
    assert_eq!(
        predictions[0].score,
        predictions[0].terms.iter().map(|t| t.value).sum::<f64>()
    );
}

#[test]
fn an_amine_is_acylated_before_an_aniline() {
    let predictions = run(&["Nc1ccc(CN)cc1", "CC(=O)O"], PredictOptions::default());
    assert_eq!(products(&predictions)[0], canonical("CC(=O)NCc1ccc(N)cc1"));
    assert!(predictions[0].share.value() > 0.99);
}

#[test]
fn the_order_of_the_flask_does_not_change_the_prediction() {
    let options = PredictOptions {
        min_share: Share::ZERO,
    };
    assert_eq!(
        run(&["NCC(C)N", "CC(=O)O"], options),
        run(&["CC(=O)O", "NCC(C)N"], options)
    );
}

#[test]
fn the_shares_of_all_outcomes_sum_to_one() {
    let predictions = run(
        &["NCC(C)N", "CC(=O)O", "OC(=O)c1ccccc1"],
        PredictOptions {
            min_share: Share::ZERO,
        },
    );
    // Four amide couplings, and four proton transfers from an acid to an
    // amine.
    assert_eq!(predictions.len(), 8);
    let total: f64 = predictions.iter().map(|p| p.share.value()).sum();
    assert!((total - 1.0).abs() < 1e-12);
    assert!(predictions.windows(2).all(|w| w[0].share >= w[1].share));
}

#[test]
fn a_small_share_is_removed() {
    let all = run(
        &["NCC(C)N", "CC(=O)O"],
        PredictOptions {
            min_share: Share::ZERO,
        },
    );
    let kept = run(
        &["NCC(C)N", "CC(=O)O"],
        PredictOptions {
            min_share: Share::new(0.5).unwrap(),
        },
    );
    // Two amide couplings and two proton transfers. Only the amide
    // coupling at the less hindered nitrogen has a share above 0.5.
    assert_eq!(all.len(), 4);
    assert_eq!(kept.len(), 1);
}

#[test]
fn the_nitrogen_of_an_amide_or_a_sulfonamide_is_not_acylated() {
    assert!(run(&["CC(N)=O", "CC(=O)O"], PredictOptions::default()).is_empty());
    assert!(run(&["CS(N)(=O)=O", "CC(=O)O"], PredictOptions::default()).is_empty());
    assert!(run(&["c1cc[nH]c1", "CC(=O)O"], PredictOptions::default()).is_empty());
}

#[test]
fn a_flask_with_no_acid_has_no_prediction() {
    assert!(run(&["NCC", "CCO"], PredictOptions::default()).is_empty());
}

#[test]
fn an_acid_and_an_amine_give_a_salt_without_a_coupling_agent() {
    let molecules = [
        smiles::molecule("CC(=O)O").unwrap(),
        smiles::molecule("NCC").unwrap(),
    ];
    let flask = Flask::new(&molecules, []);
    let predicted = predict(&flask, RuleSet::standard(), PredictOptions::default());
    assert_eq!(predicted.predictions[0].rule, "proton transfer");
    assert!(
        predicted
            .unmet
            .iter()
            .any(|unmet| unmet.rule == "amide coupling")
    );
}

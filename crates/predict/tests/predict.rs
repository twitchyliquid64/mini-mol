//! Tests of `predict`: the terms of each kind of site, the shares, the
//! smallest share, the removal of equal reactions, the order of equal
//! scores and the text of a term.

use mm_core::CheckedMolecule;
use mm_parse::smiles;
use mm_predict::{
    Factor, Flask, NAMED_REACTIONS, PredictOptions, Prediction, Requirements, Rule, RuleSet, Sites,
    Term, predict,
};
use mm_rxn::Transform;

/// Returns the predictions of the molecules `inputs` with the reagents
/// `reagents` under `rules`, with no smallest share.
fn run_with(inputs: &[&str], reagents: &[&str], rules: &RuleSet) -> Vec<Prediction> {
    let read = |list: &[&str]| -> Vec<CheckedMolecule> {
        list.iter()
            .map(|input| smiles::molecule(input).unwrap())
            .collect()
    };
    let (molecules, reagents) = (read(inputs), read(reagents));
    let molecules: Vec<&CheckedMolecule> = molecules.iter().collect();
    let reagents: Vec<&CheckedMolecule> = reagents.iter().collect();
    predict(
        &Flask::new(&molecules, &reagents),
        rules,
        PredictOptions { min_share: 0.0 },
    )
}

/// Returns the predictions under the standard rules, with no smallest
/// share.
fn run(inputs: &[&str], reagents: &[&str]) -> Vec<Prediction> {
    run_with(inputs, reagents, &RuleSet::standard())
}

/// Returns the factors of the terms of the first prediction of `rule`.
fn factors(predictions: &[Prediction], rule: &str) -> Vec<Factor> {
    predictions
        .iter()
        .find(|p| p.rule == rule)
        .unwrap_or_else(|| panic!("no prediction of {rule}"))
        .terms
        .iter()
        .map(|term| term.factor)
        .collect()
}

fn canonical(input: &str) -> String {
    smiles::write_canonical(&smiles::molecule(input).unwrap())
}

/// Returns the canonical SMILES of the first product of `prediction`.
fn product(prediction: &Prediction) -> String {
    smiles::write_canonical(prediction.reaction.products()[0].molecule())
}

/// Returns the forward rule of the named reaction `name`.
fn named_rule(name: &str) -> Rule {
    NAMED_REACTIONS
        .iter()
        .find(|named| named.name == name)
        .unwrap()
        .rule()
}

#[test]
fn a_nucleophile_site_has_a_nucleophile_and_a_steric_term() {
    let found = run(&["CC(=O)O", "CC(C)N"], &[]);
    assert_eq!(
        factors(&found, "amide coupling"),
        [Factor::Nucleophile, Factor::StericHindrance]
    );
}

#[test]
fn a_substitution_has_a_nucleophile_a_steric_and_a_leaving_group_term() {
    let found = run(&["CCCBr", "CC[O-].[Na+]"], &[]);
    assert_eq!(
        factors(&found, "SN2 substitution"),
        [
            Factor::Nucleophile,
            Factor::StericHindrance,
            Factor::LeavingGroup
        ]
    );
}

#[test]
fn an_elimination_has_a_base_an_alkene_and_a_leaving_group_term() {
    let found = run(&["CC(C)Br", "CC[O-].[Na+]"], &[]);
    assert_eq!(
        factors(&found, "E2 elimination"),
        [
            Factor::Base,
            Factor::AlkeneSubstitution,
            Factor::LeavingGroup
        ]
    );
}

#[test]
fn an_addition_has_a_pi_site_and_a_substitution_term() {
    let found = run(&["CC=C", "Br"], &[]);
    assert_eq!(
        factors(&found, "addition of HBr"),
        [Factor::PiSite, Factor::PiSubstitution]
    );
}

#[test]
fn an_aromatic_substitution_has_a_directing_a_steric_and_a_pi_site_term() {
    let found = run(&["COc1ccccc1", "BrBr"], &[]);
    assert_eq!(
        factors(&found, "aromatic bromination"),
        [Factor::Directing, Factor::StericHindrance, Factor::PiSite]
    );
}

#[test]
fn a_cross_coupling_has_a_halogen_term() {
    let found = run(&["Brc1ccccc1", "OB(O)c1ccccc1"], &[]);
    assert_eq!(factors(&found, "Suzuki coupling"), [Factor::Halogen]);
}

#[test]
fn a_cross_coupling_uses_the_iodide_before_the_bromide() {
    let found = run(&["Brc1ccc(I)cc1", "OB(O)c1ccccc1"], &[]);
    let first = found.iter().find(|p| p.rule == "Suzuki coupling").unwrap();
    assert_eq!(product(first), canonical("Brc1ccc(-c2ccccc2)cc1"));
}

#[test]
fn a_reduction_has_an_electrophile_term_and_a_term_for_a_strong_hydride_donor() {
    let weak = run(&["CC(C)=O"], &["[BH4-].[Na+]"]);
    assert_eq!(factors(&weak, "carbonyl reduction"), [Factor::Electrophile]);
    let strong = run(&["CC(C)=O"], &["[Li+].[AlH4-]"]);
    assert_eq!(
        factors(&strong, "carbonyl reduction"),
        [Factor::Electrophile, Factor::HydrideDonor]
    );
}

#[test]
fn an_unscored_rule_has_no_terms_and_the_score_0() {
    let found = run(&["CC(C)(C)OC(=O)NCc1ccccc1"], &["OC(=O)C(F)(F)F"]);
    let deprotection = found.iter().find(|p| p.rule == "Boc deprotection").unwrap();
    assert!(deprotection.terms.is_empty());
    assert_eq!(deprotection.score, 0.0);
}

#[test]
fn the_ratio_of_two_shares_is_ten_to_the_difference_of_the_scores() {
    let found = run(&["NCC(C)N", "CC(=O)O"], &[]);
    let [first, second] = &found[..] else {
        panic!("not two predictions: {found:?}")
    };
    let ratio = first.share / second.share;
    let expected = 10f64.powf(first.score - second.score);
    assert!(
        (ratio - expected).abs() < 1e-9 * expected,
        "{ratio} {expected}"
    );
}

#[test]
fn the_smallest_share_removes_predictions_but_does_not_change_the_others() {
    let inputs = ["NCC(C)N", "CC(=O)O"];
    let all = run(&inputs, &[]);
    let molecules: Vec<CheckedMolecule> = inputs
        .iter()
        .map(|input| smiles::molecule(input).unwrap())
        .collect();
    let molecules: Vec<&CheckedMolecule> = molecules.iter().collect();
    let min_share = (all[0].share + all[1].share) / 2.0;
    let kept = predict(
        &Flask::new(&molecules, &[]),
        &RuleSet::standard(),
        PredictOptions { min_share },
    );
    assert_eq!(kept, all[..1]);
}

#[test]
fn two_rules_that_give_one_reaction_keep_the_higher_score() {
    let forward = || Transform::parse("[CX3:1](=[O:2])[OX2H1].[NX3;H2:3]>>[C:1](=[O:2])[N:3]");
    let scored = Rule::new(
        "scored",
        forward().unwrap(),
        Requirements::none(),
        Sites::Nucleophile { nucleophile: 3 },
    )
    .unwrap();
    let unscored = Rule::new(
        "unscored",
        forward().unwrap(),
        Requirements::none(),
        Sites::Unscored,
    )
    .unwrap();
    // Isopropylamine is more hindered than the reference propylamine, so
    // its scored outcome has a negative score. Methylamine is less
    // hindered, so its scored outcome has a positive score.
    for (amine, rule) in [("CC(C)N", "unscored"), ("CN", "scored")] {
        let alone = run_with(
            &[amine, "CC(=O)O"],
            &[],
            &RuleSet::from_iter([scored.clone()]),
        );
        let both = run_with(
            &[amine, "CC(=O)O"],
            &[],
            &RuleSet::from_iter([scored.clone(), unscored.clone()]),
        );
        assert_eq!(both.len(), 1, "{amine}");
        assert_eq!(both[0].rule, rule, "{amine}");
        assert_eq!(both[0].score, alone[0].score.max(0.0), "{amine}");
    }
}

#[test]
fn outcomes_with_equal_scores_are_in_the_order_of_their_reaction_keys() {
    // The two methyl esters of the diester give two outcomes. The ester
    // hydrolysis has no terms, so both have the score 0.
    let rules = RuleSet::from_iter([named_rule("ester hydrolysis")]);
    for inputs in [["COC(=O)CC(C)C(=O)OC"], ["COC(=O)C(C)CC(=O)OC"]] {
        let found = run_with(&inputs, &["[Li+].[OH-]"], &rules);
        assert_eq!(found.len(), 2);
        assert_eq!(found[0].share, found[1].share);
        let keys: Vec<String> = found.iter().map(|p| p.reaction.key()).collect();
        let mut sorted = keys.clone();
        sorted.sort();
        assert_eq!(keys, sorted);
    }
}

#[test]
fn a_term_is_written_with_two_decimals_and_no_negative_zero() {
    let written = |value| {
        Term {
            factor: Factor::StericHindrance,
            value,
        }
        .to_string()
    };
    assert_eq!(written(-0.78), "steric hindrance -0.78");
    assert_eq!(written(-0.004), "steric hindrance +0.00");
    assert_eq!(written(-0.0), "steric hindrance +0.00");
}

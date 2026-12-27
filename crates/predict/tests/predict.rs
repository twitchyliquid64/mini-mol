//! Tests of `predict`: the terms of each kind of site, the shares, the
//! smallest share, the removal of equal reactions, the order of equal
//! scores, the text of a term, the notes about the reagents and the
//! generator rules.

mod common;

use common::{canonical, molecule};
use mm_core::CheckedMolecule;
use mm_parse::smiles;
use mm_predict::{
    Condition, Factor, Flask, Generated, Generator, NAMED_REACTIONS, Need, PredictOptions,
    Predicted, Prediction, RateModel, ReactantReagent, Requirements, Rule, RuleSet, Share, State,
    Template, Term, predict,
};
use mm_react::{Conditions, Solvent};
use mm_rxn::{Reaction, Species, Transform};

/// Returns the predictions of the molecules `inputs` with the reagents
/// `reagents` under `rules`, with no smallest share.
fn run_with(inputs: &[&str], reagents: &[&str], rules: &RuleSet) -> Vec<Prediction> {
    let read = |list: &[&str]| -> Vec<CheckedMolecule> {
        list.iter().map(|input| molecule(input)).collect()
    };
    let (molecules, reagents) = (read(inputs), read(reagents));
    predict(
        &Flask::new(&molecules, &reagents),
        rules,
        PredictOptions {
            min_share: Share::ZERO,
        },
    )
    .predictions
}

/// Returns the predictions under the standard rules, with no smallest
/// share.
fn run(inputs: &[&str], reagents: &[&str]) -> Vec<Prediction> {
    run_with(inputs, reagents, RuleSet::standard())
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
        .into()
}

#[test]
fn a_nucleophile_site_has_a_nucleophile_and_a_steric_term() {
    let found = run(&["CC(=O)O", "CC(C)N"], &["CCN=C=NCCCN(C)C"]);
    assert_eq!(
        factors(&found, "amide coupling"),
        [
            Factor::Nucleophile,
            Factor::StericHindrance,
            Factor::ReferenceRate
        ]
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
    let found = run(&["CCCBr", "CC[O-].[Na+]"], &[]);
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
fn equivalent_sites_have_a_statistical_term() {
    // 2-Bromopropane has two equivalent β carbons.
    let found = run(&["CC(C)Br", "CC[O-].[Na+]"], &[]);
    let elimination = found.iter().find(|p| p.rule == "E2 elimination").unwrap();
    let term = elimination
        .terms
        .iter()
        .find(|term| term.factor == Factor::EquivalentSites)
        .expect("two β carbons give the term");
    assert!((term.value - 2f64.log10()).abs() < 1e-12);
    // The substitution has one site, so it does not have the term.
    assert!(!factors(&found, "SN2 substitution").contains(&Factor::EquivalentSites));
    // The two carbons of ethane are two sites of a radical halogenation.
    // The two atoms of Br₂ are not, so the term is log₁₀ 2 and not log₁₀ 4.
    let molecules = [molecule("CC"), molecule("BrBr")];
    let flask = Flask::new(&molecules, []).meeting([Condition::Light]);
    let options = PredictOptions {
        min_share: Share::ZERO,
    };
    let found = predict(&flask, RuleSet::standard(), options).predictions;
    let halogenation = found
        .iter()
        .find(|p| p.rule == "radical halogenation")
        .expect("light starts the radical halogenation");
    let term = halogenation
        .terms
        .iter()
        .find(|term| term.factor == Factor::EquivalentSites)
        .expect("the two carbons give the term");
    assert!((term.value - 2f64.log10()).abs() < 1e-12);
}

#[test]
fn the_chlorination_of_isobutane_gives_the_textbook_ratio() {
    // Nine primary hydrogens with the relative rate 1, and one tertiary
    // hydrogen with the relative rate 5.1: 64% and 36%.
    let molecules = [molecule("CC(C)C"), molecule("ClCl")];
    let flask = Flask::new(&molecules, []).meeting([Condition::Light]);
    let found = predict(&flask, RuleSet::standard(), PredictOptions::default()).predictions;
    let share = |product: &str| {
        found
            .iter()
            .find(|p| self::product(p) == canonical(product))
            .unwrap_or_else(|| panic!("no {product}"))
            .share
            .value()
    };
    assert!((share("CC(C)CCl") - 0.638).abs() < 0.005);
    assert!((share("CC(C)(C)Cl") - 0.362).abs() < 0.005);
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
    let found = run(&["COc1ccccc1", "BrBr"], &["Br[Fe](Br)Br"]);
    assert_eq!(
        factors(&found, "aromatic bromination"),
        [Factor::Directing, Factor::StericHindrance, Factor::PiSite]
    );
}

#[test]
fn a_cross_coupling_has_a_halogen_term() {
    let found = run(
        &["Brc1ccccc1", "OB(O)c1ccccc1"],
        &[
            "[Pd].P(c1ccccc1)(c1ccccc1)c1ccccc1",
            "[K+].[K+].[O-]C([O-])=O",
        ],
    );
    assert_eq!(factors(&found, "Suzuki coupling"), [Factor::Halogen]);
}

#[test]
fn a_cross_coupling_uses_the_iodide_before_the_bromide() {
    let found = run(
        &["Brc1ccc(I)cc1", "OB(O)c1ccccc1"],
        &[
            "[Pd].P(c1ccccc1)(c1ccccc1)c1ccccc1",
            "[K+].[K+].[O-]C([O-])=O",
        ],
    );
    let first = found.iter().find(|p| p.rule == "Suzuki coupling").unwrap();
    assert_eq!(product(first), canonical("Brc1ccc(-c2ccccc2)cc1"));
}

#[test]
fn palladium_is_a_hydrogenation_catalyst_only_with_no_ligand_in_the_flask() {
    let has_hydrogenation = |reagents: &[&str]| {
        run(&["C=Cc1ccccc1"], reagents)
            .iter()
            .any(|prediction| prediction.rule == "alkene hydrogenation")
    };
    assert!(has_hydrogenation(&["[Pd]"]));
    // With triphenylphosphine as a separate reagent, the palladium is a
    // complex for a cross-coupling.
    assert!(!has_hydrogenation(&[
        "[Pd]",
        "P(c1ccccc1)(c1ccccc1)c1ccccc1"
    ]));
    // Hydrogen gas still gives a hydrogenation.
    assert!(has_hydrogenation(&[
        "[Pd]",
        "P(c1ccccc1)(c1ccccc1)c1ccccc1",
        "[H][H]"
    ]));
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
fn an_unscored_rule_has_only_the_term_of_no_rate_model_and_its_fitted_rate() {
    let found = run(&["CC(C)(C)OC(=O)NCc1ccccc1"], &["OC(=O)C(F)(F)F"]);
    assert_eq!(
        factors(&found, "Boc deprotection"),
        [Factor::NoRateModel, Factor::FittedRate]
    );
    let deprotection = found.iter().find(|p| p.rule == "Boc deprotection").unwrap();
    assert_eq!(deprotection.score, deprotection.kinetics.fitted_rate);
}

#[test]
fn a_rule_of_a_conjugate_base_has_the_fraction_that_the_base_deprotonates() {
    let value = |reagent: &str| {
        run(&["CCCCBr", "Oc1ccccc1"], &[reagent])
            .iter()
            .find(|prediction| prediction.rule == "Williamson ether synthesis")
            .and_then(|prediction| {
                prediction
                    .terms
                    .iter()
                    .find(|term| term.factor == Factor::Deprotonation)
                    .map(|term| term.value)
            })
    };
    // Sodium hydride deprotonates all of the phenol.
    assert!(value("[Na+].[H-]").is_some_and(|value| value.abs() < 1e-6));
    // The pKa of the hydrogen carbonate ion, 10.33, is near that of
    // phenol, 9.95: potassium carbonate deprotonates about 60 %.
    let carbonate = value("[K+].[K+].[O-]C([O-])=O");
    assert!(carbonate.is_some_and(|value| (value + 0.22).abs() < 0.01));
    // Triethylamine is a moderate base with nearly the same pKa.
    let amine = value("CCN(CC)CC");
    assert!(amine.is_some_and(|value| value < 0.0 && value > carbonate.unwrap()));
}

#[test]
fn the_ratio_of_two_shares_is_ten_to_the_difference_of_the_scores() {
    // The two amide couplings come first. The proton transfers follow.
    let found = run(&["NCC(C)N", "CC(=O)O"], &["CCN=C=NCCCN(C)C"]);
    let [first, second, ..] = &found[..] else {
        panic!("fewer than two predictions: {found:?}")
    };
    let ratio = first.share.value() / second.share.value();
    let expected = 10f64.powf(first.score - second.score);
    assert!(
        (ratio - expected).abs() < 1e-9 * expected,
        "{ratio} {expected}"
    );
}

#[test]
fn the_smallest_share_removes_predictions_but_does_not_change_the_others() {
    let inputs = ["NCC(C)N", "CC(=O)O"];
    let all = run(&inputs, &["CCN=C=NCCCN(C)C"]);
    let molecules: Vec<CheckedMolecule> = inputs
        .iter()
        .map(|input| smiles::molecule(input).unwrap())
        .collect();
    let edc = molecule("CCN=C=NCCCN(C)C");
    let min_share = Share::new((all[0].share.value() + all[1].share.value()) / 2.0).unwrap();
    let kept = predict(
        &Flask::new(&molecules, [&edc]),
        RuleSet::standard(),
        PredictOptions { min_share },
    );
    assert_eq!(kept.predictions, all[..1]);
}

#[test]
fn two_rules_that_give_one_reaction_keep_the_higher_score() {
    let forward = || Transform::parse("[CX3:1](=[O:2])[OX2H1].[NX3;H2:3]>>[C:1](=[O:2])[N:3]");
    let scored: Rule = Template::new(
        "scored",
        forward().unwrap(),
        Requirements::none(),
        RateModel::Nucleophile { nucleophile: 3 },
    )
    .unwrap()
    .into();
    let unscored: Rule = Template::new(
        "unscored",
        forward().unwrap(),
        Requirements::none(),
        RateModel::Unscored,
    )
    .unwrap()
    .into();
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

/// Returns the result of `predict` for the molecules `inputs` and the
/// reagents `reagents` under the standard rules.
fn predicted(inputs: &[&str], reagents: &[&str]) -> Predicted {
    let read = |list: &[&str]| -> Vec<CheckedMolecule> {
        list.iter().map(|input| molecule(input)).collect()
    };
    let (molecules, reagents) = (read(inputs), read(reagents));
    predict(
        &Flask::new(&molecules, &reagents),
        RuleSet::standard(),
        PredictOptions::default(),
    )
}

#[test]
fn only_hydroxide_hydrolyses_an_ester() {
    let ester = "CCCC(=O)OC";
    let with = |reagent: &str| predicted(&[ester], &[reagent]);
    let hydrolysed = |found: &Predicted| {
        found
            .predictions
            .iter()
            .any(|prediction| prediction.rule == "ester hydrolysis")
    };
    assert!(hydrolysed(&with("[Na+].[OH-]")));
    assert!(hydrolysed(&with("O.[Li+].[OH-]")));
    // An alkoxide exchanges the alkoxy group. It does not hydrolyse the
    // ester, and the result names the missing hydroxide.
    let methoxide = with("[Na+].C[O-]");
    assert!(!hydrolysed(&methoxide));
    let unmet = methoxide
        .unmet
        .iter()
        .find(|unmet| unmet.rule == "ester hydrolysis")
        .unwrap();
    assert_eq!(unmet.needs, [Need::Hydroxide]);
}

#[test]
fn a_hydride_donor_among_the_molecules_is_named_as_the_missing_reagent() {
    let found = predicted(&["CC(C)=O", "[BH4-].[Na+]"], &[]);
    assert!(found.is_empty());
    let unmet = &found.unmet[0];
    assert_eq!(unmet.rule, "carbonyl reduction");
    assert_eq!(
        unmet.needs[0].to_string(),
        "a moderate or strong hydride donor"
    );
    assert_eq!(unmet.as_reagents, [1]);
}

#[test]
fn a_reagent_that_a_rule_consumes_is_named() {
    let found = predicted(&["C=CC"], &["Br"]);
    assert!(found.is_empty());
    assert_eq!(
        found.reactant_reagents,
        [ReactantReagent {
            reagent: 0,
            rules: vec!["addition of HBr"],
        }]
    );
    // The same molecule among the molecules reacts.
    assert_eq!(
        predicted(&["C=CC", "Br"], &[]).predictions[0].rule,
        "addition of HBr"
    );
}

#[test]
fn a_solvent_among_the_reagents_is_not_a_reagent_with_no_role() {
    let found = predicted(&["C=CC", "Br"], &["[Ar]", "ClCCl", "CCCCCC"]);
    assert_eq!(found.inert_reagents, [0]);
}

#[test]
fn the_solvent_of_the_conditions_comes_before_a_solvent_among_the_reagents() {
    let (bromide, dmso) = (molecule("CCBr"), molecule("CS(C)=O"));
    let ethanol = Solvent::named("ethanol");
    let flask = Flask::new([&bromide], [&dmso]).with_conditions(Conditions {
        solvent: ethanol,
        ..Conditions::default()
    });
    assert_eq!(flask.solvent(), ethanol);
}

#[test]
fn a_reagent_with_no_role_is_named() {
    let found = predicted(&["C=CC", "Br"], &["[Ar]"]);
    assert_eq!(found.inert_reagents, [0]);
    assert!(found.reactant_reagents.is_empty());
    assert!(!found.is_empty());
}

#[test]
fn the_counterions_and_the_leaving_group_are_products() {
    let found = run(&["CCCBr", "CC[O-].[Na+]"], &[]);
    let substitution = found.iter().find(|p| p.rule == "SN2 substitution").unwrap();
    let mut products: Vec<String> = substitution
        .reaction
        .products()
        .iter()
        .map(|s| smiles::write_canonical(s.molecule()))
        .collect();
    products.sort();
    let mut expected: Vec<String> = ["CCCOCC", "[Br-]", "[Na+]"]
        .iter()
        .map(|input| canonical(input))
        .collect();
    expected.sort();
    assert_eq!(products, expected);
}

/// A generator for the tests: each molecule of the flask that is a salt
/// with a sodium ion gives its ions, as one species, with a fixed term.
fn sodium_salts(flask: &Flask<'_>) -> Vec<Generated> {
    flask
        .molecules
        .iter()
        .filter(|molecule| smiles::write_canonical(molecule).contains("[Na+]"))
        .map(|&molecule| {
            let species = || Species::unmapped(molecule.clone());
            Generated {
                reaction: Reaction::new(vec![species()], Vec::new(), vec![species()]).unwrap(),
                terms: vec![Term {
                    factor: Factor::NoRateModel,
                    value: -1.5,
                }],
            }
        })
        .collect()
}

/// Returns the result of the molecules `inputs` and the reagents
/// `reagents` under one rule: the generator [`sodium_salts`] with the
/// requirements `requires`.
fn generate(inputs: &[&str], reagents: &[&str], requires: Requirements) -> Predicted {
    let read = |list: &[&str]| -> Vec<CheckedMolecule> {
        list.iter().map(|input| molecule(input)).collect()
    };
    let (molecules, reagents) = (read(inputs), read(reagents));
    let rules = RuleSet::from_iter([Generator::new("sodium salts", requires, sodium_salts).into()]);
    predict(
        &Flask::new(&molecules, &reagents),
        &rules,
        PredictOptions::default(),
    )
}

#[test]
fn a_generator_gives_its_reactions_with_their_terms() {
    let found = generate(&["[Na+].[Cl-]", "CCO"], &[], Requirements::none());
    let [only] = &found.predictions[..] else {
        panic!("{found:?}")
    };
    assert_eq!(only.rule, "sodium salts");
    assert_eq!(only.score, -1.5);
    assert_eq!(only.share.value(), 1.0);
    assert_eq!(only.terms.len(), 1);
}

#[test]
fn the_reaction_of_a_generator_gets_no_spectator_ions() {
    let found = generate(&["[Na+].[Cl-]"], &[], Requirements::none());
    // The generator states the ions in its product. A second copy of the
    // ions as spectator ions is an error.
    assert_eq!(
        found.predictions[0].reaction.key(),
        "[Na+].[Cl-]>>[Na+].[Cl-]"
    );
}

#[test]
fn a_generator_that_needs_a_condition_is_unmet_only_if_it_gives_a_reaction() {
    let heat = || Requirements {
        conditions: vec![Condition::Heat],
        ..Requirements::none()
    };
    let salt = generate(&["[Na+].[Cl-]"], &[], heat());
    assert!(salt.is_empty());
    assert_eq!(salt.unmet.len(), 1);
    assert_eq!(salt.unmet[0].rule, "sodium salts");
    assert_eq!(salt.unmet[0].conditions, [Condition::Heat]);
    let ethanol = generate(&["CCO"], &[], heat());
    assert!(ethanol.is_empty());
    assert!(ethanol.unmet.is_empty());
}

#[test]
fn a_generator_does_not_read_the_reagents() {
    let found = generate(&["CCO"], &["[Na+].[Cl-]"], Requirements::none());
    assert!(found.is_empty());
    assert!(found.reactant_reagents.is_empty());
}

#[test]
fn each_product_of_a_prediction_has_a_state() {
    // Hydrochloric acid and sodium hydrogen carbonate.
    let found = run(&["Cl", "OC(=O)[O-].[Na+]"], &[]);
    let first = &found[0];
    let states: Vec<(String, Option<State>)> = first
        .reaction
        .products()
        .iter()
        .map(|product| smiles::write_canonical(product.molecule()))
        .zip(first.product_states())
        .collect();
    assert_eq!(
        states,
        [
            ("[Na+]".to_owned(), Some(State::Aqueous)),
            ("[Cl-]".to_owned(), Some(State::Aqueous)),
            ("O=C=O".to_owned(), Some(State::Gas)),
            ("O".to_owned(), Some(State::Liquid)),
        ]
    );
    // An organic product has no state.
    let amide = run(&["CC(=O)O", "CCN"], &["CCN=C=NCCCN(C)C"]);
    assert_eq!(amide[0].product_states(), [None, Some(State::Liquid)]);
}

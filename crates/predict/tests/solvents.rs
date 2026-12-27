//! Tests of the solvent of a flask.
//!
//! - Measured rates of one reaction in two solvents, of
//!   `tests/data/solvents.tsv`: the difference of the scores of the
//!   reaction in the two solvents is within [`TOLERANCE`] of the log₁₀ of
//!   the measured ratio of the rates.
//! - The solvent as a reactant: a rule can consume the solvent that the
//!   conditions state.

mod common;

use common::{assert_listed_differences, molecules, rows};
use mm_core::CheckedMolecule;
use mm_predict::{
    Condition, Factor, Flask, PredictOptions, Predicted, Prediction, RuleSet, Share, predict,
};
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

/// Returns the predictions of `inputs` with `reagents` in the solvent with
/// the name `solvent`, or with no solvent, in a flask with `conditions`.
fn in_solvent(
    inputs: &str,
    reagents: &str,
    solvent: Option<&str>,
    conditions: &[Condition],
) -> Predicted {
    let (inputs, reagents) = (molecules(inputs), molecules(reagents));
    let flask = Flask::new(&inputs, &reagents)
        .with_conditions(Conditions {
            solvent: solvent.and_then(Solvent::named),
            ..Conditions::default()
        })
        .meeting(conditions.iter().copied());
    let options = PredictOptions {
        min_share: Share::ZERO,
    };
    predict(&flask, RuleSet::standard(), options)
}

/// Returns the rule of each prediction of `found`.
fn rules_of(found: &Predicted) -> Vec<&'static str> {
    found.predictions.iter().map(|p| p.rule).collect()
}

#[test]
fn a_grignard_reagent_in_ethanol_gives_the_alkane_and_not_the_alcohol() {
    let in_ether = in_solvent("C[Mg]Br CC(C)=O", "-", Some("diethyl ether"), &[]);
    assert_eq!(in_ether.predictions[0].rule, "Grignard addition");
    let in_ethanol = in_solvent("C[Mg]Br CC(C)=O", "-", Some("ethanol"), &[]);
    let first = &in_ethanol.predictions[0];
    assert_eq!(first.rule, "protonation of a Grignard reagent");
    assert!(first.share.value() > 0.9);
}

#[test]
fn the_hydrolysis_of_an_acyl_chloride_in_water_competes_with_the_amide() {
    let dry = in_solvent("CC(=O)Cl CCN", "-", None, &[]);
    assert_eq!(rules_of(&dry), ["N-acylation"]);
    let wet = in_solvent("CC(=O)Cl CCN", "-", Some("water"), &[]);
    assert_eq!(rules_of(&wet), ["N-acylation", "O-acylation"]);
    let hydrolysis = &wet.predictions[1];
    assert_eq!(hydrolysis.competition, wet.predictions[0].competition);
    assert!(hydrolysis.share.value() > 0.0);
    // The term of the solvent in excess: log₁₀ of 55.4 mol/L.
    let excess = hydrolysis
        .terms
        .iter()
        .find(|term| term.factor == Factor::SolventExcess)
        .map(|term| term.value);
    assert!(excess.is_some_and(|value| (value - 1.74).abs() < 0.01));
}

#[test]
fn a_solvent_that_no_rule_consumes_adds_no_prediction() {
    let none = in_solvent("CCCCBr CCCN", "-", None, &[]);
    let hexane = in_solvent("CCCCBr CCCN", "-", Some("hexane"), &[]);
    assert_eq!(rules_of(&hexane), rules_of(&none));
    assert_eq!(hexane.predictions[0].score, none.predictions[0].score);
}

#[test]
fn a_solvent_among_the_reagents_is_not_consumed() {
    let found = in_solvent("CC(=O)Cl CCN", "O", None, &[]);
    assert_eq!(rules_of(&found), ["N-acylation"]);
}

/// Returns the value of the term with the factor `factor` of the first
/// prediction of `found` by the rule `rule`.
fn term_of(found: &Predicted, rule: &str, factor: Factor) -> Option<f64> {
    found
        .predictions
        .iter()
        .find(|prediction| prediction.rule == rule)?
        .terms
        .iter()
        .find(|term| term.factor == factor)
        .map(|term| term.value)
}

#[test]
fn a_weak_base_gives_little_of_the_alkoxide_of_the_solvent() {
    // Caesium carbonate deprotonates little of the ethanol, so the amine
    // wins over the ethoxide ion.
    let carbonate = "[Cs+].[Cs+].[O-]C([O-])=O";
    let arene = "Fc1ccc(cc1)[N+](=O)[O-] CCCN";
    let found = in_solvent(arene, carbonate, Some("ethanol"), &[]);
    let by_alkoxide = "nucleophilic aromatic substitution by an alkoxide";
    assert_eq!(
        rules_of(&found),
        ["nucleophilic aromatic substitution", by_alkoxide]
    );
    assert!(found.predictions[1].share.value() < 0.05);
    // log₁₀ of √K / (1 + √K), with log₁₀ K = 10.33 − 15.5.
    let fraction = term_of(&found, by_alkoxide, Factor::Deprotonation);
    assert!(fraction.is_some_and(|value| (value + 2.59).abs() < 0.01));
}

#[test]
fn a_strong_base_gives_the_alkoxide_of_the_solvent() {
    let ether = "Williamson ether synthesis from an alcohol";
    let found = in_solvent("CCCCBr", "[Na+].[H-]", Some("ethanol"), &[]);
    assert_eq!(rules_of(&found), [ether]);
    // Sodium hydride deprotonates all of the ethanol.
    let fraction = term_of(&found, ether, Factor::Deprotonation);
    assert!(fraction.is_some_and(|value| value.abs() < 1e-6));
    assert!(term_of(&found, ether, Factor::SolventExcess).is_some());
}

#[test]
fn an_outcome_of_the_solvent_alone_is_not_a_prediction() {
    // Sulfuric acid and heat dehydrate an alcohol, but ethanol is here the
    // solvent and not a molecule of the flask.
    let acid = "OS(=O)(=O)O";
    let found = in_solvent("CCCCCC", acid, Some("ethanol"), &[Condition::Heat]);
    assert!(found.predictions.is_empty(), "{:?}", rules_of(&found));
    let as_molecule = in_solvent("CCO", acid, Some("ethanol"), &[Condition::Heat]);
    assert!(rules_of(&as_molecule).contains(&"alcohol dehydration"));
}

#[test]
fn two_outcomes_that_share_only_the_solvent_do_not_compete() {
    let found = in_solvent("CC(C)(C)Cl CC(=O)Cl", "-", Some("water"), &[]);
    let competition = |rule: &str| {
        found
            .predictions
            .iter()
            .find(|prediction| prediction.rule == rule)
            .map(|prediction| prediction.competition)
    };
    let (ionisation, hydrolysis) = (competition("SN1 substitution"), competition("O-acylation"));
    assert!(ionisation.is_some() && hydrolysis.is_some());
    assert_ne!(ionisation, hydrolysis);
}

#[test]
fn a_borohydride_is_lost_to_methanol_at_the_measured_rate() {
    let found = in_solvent("CC(C)=O", "[BH4-].[Na+]", Some("methanol"), &[]);
    assert_eq!(
        rules_of(&found),
        ["carbonyl reduction", "methanolysis of a borohydride"]
    );
    let (reduction, loss) = (&found.predictions[0], &found.predictions[1]);
    assert_eq!(loss.lost_reagent, Some(0));
    // log₁₀ of 1.31 × 10⁻³ s⁻¹, relative to 10⁻³ s⁻¹.
    assert!((loss.score - 0.117).abs() < 0.01, "{}", loss.score);
    // The loss is a competition by itself: it does not take a share from
    // the reduction.
    assert_eq!(reduction.lost_reagent, None);
    assert_ne!(reduction.competition, loss.competition);
    assert!((reduction.share.value() - 1.0).abs() < 1e-9);
    assert!(found.competitions[loss.competition].molecules.is_empty());
}

#[test]
fn a_borohydride_is_lost_to_ethanol_more_slowly_than_to_methanol() {
    let score = |solvent: &str| {
        in_solvent("CC(C)=O", "[BH4-].[Na+]", Some(solvent), &[])
            .predictions
            .iter()
            .find(|prediction| prediction.lost_reagent.is_some())
            .map(|prediction| prediction.score)
    };
    let (methanol, ethanol) = (score("methanol").unwrap(), score("ethanol").unwrap());
    // 1.31 × 10⁻³ s⁻¹ and 2.9 × 10⁻⁶ s⁻¹: a ratio of 450.
    assert!((methanol - ethanol - 2.65).abs() < 0.02);
    // No measured rate: no loss.
    assert_eq!(score("isopropanol"), None);
    assert_eq!(score("THF"), None);
}

#[test]
fn a_reagent_is_lost_only_to_the_solvent_of_the_conditions() {
    let none = in_solvent("CC(C)=O", "[BH4-].[Na+]", None, &[]);
    assert_eq!(rules_of(&none), ["carbonyl reduction"]);
    let as_reagent = in_solvent("CC(C)=O", "[BH4-].[Na+] CO", None, &[]);
    assert_eq!(rules_of(&as_reagent), ["carbonyl reduction"]);
}

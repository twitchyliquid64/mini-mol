//! The inorganic reactions of school chemistry in
//! `tests/data/inorganic.tsv`. For each flask, the first prediction has
//! the expected rule, coefficients, products and states, or there is no
//! prediction.

use mm_core::CheckedMolecule;
use mm_parse::smiles;
use mm_predict::{
    Condition, Equation, Factor, Flask, PredictOptions, Prediction, RuleSet, State, predict,
};
use mm_rxn::Species;

const CASES: &str = include_str!("data/inorganic.tsv");

/// Returns the molecules of a column.
fn molecules(column: &str) -> Vec<CheckedMolecule> {
    column
        .split(' ')
        .map(|part| smiles::molecule(part).unwrap_or_else(|e| panic!("{part}: {e}")))
        .collect()
}

/// Returns the conditions of a column, or none for `-`.
fn conditions(column: &str) -> Vec<Condition> {
    column
        .split(' ')
        .filter(|part| *part != "-")
        .map(|part| part.parse().unwrap_or_else(|e| panic!("{e}")))
        .collect()
}

fn canonical(input: &str) -> String {
    smiles::write_canonical(&smiles::molecule(input).unwrap_or_else(|e| panic!("{input}: {e}")))
}

/// Returns the text of one species: the coefficient and the canonical
/// SMILES.
fn species(species: &Species) -> String {
    let molecule = smiles::write_canonical(species.molecule());
    format!("{} {molecule}", species.coefficient())
}

/// Returns the reactants of a prediction as a column writes them.
fn reactants(prediction: &Prediction) -> String {
    prediction
        .reaction
        .reactants()
        .iter()
        .map(species)
        .collect::<Vec<_>>()
        .join(" + ")
}

/// Returns the products of a prediction, each with its state, in sorted
/// order.
fn products(prediction: &Prediction) -> Vec<String> {
    let mut found: Vec<String> = prediction
        .reaction
        .products()
        .iter()
        .zip(prediction.product_states())
        .map(|(product, state)| {
            let state = state.map_or("?", State::symbol);
            format!("{} {state}", species(product))
        })
        .collect();
    found.sort();
    found
}

/// Returns a column of species with each SMILES in canonical form. Each
/// species is `coefficient SMILES` and then, if `states`, the state.
fn expected(column: &str) -> Vec<String> {
    column
        .split(" + ")
        .map(|part| {
            let fields: Vec<&str> = part.split(' ').collect();
            match fields[..] {
                [coefficient, molecule] => format!("{coefficient} {}", canonical(molecule)),
                [coefficient, molecule, state] => {
                    format!("{coefficient} {} {state}", canonical(molecule))
                }
                _ => panic!("not a species: {part}"),
            }
        })
        .collect()
}

/// Returns the difference between the first prediction and the row, or
/// `None` if they agree.
fn difference(predictions: &[Prediction], rule: &str, left: &str, right: &str) -> Option<String> {
    let Some(first) = predictions.first() else {
        return (rule != "-").then(|| "no prediction".to_owned());
    };
    if rule == "-" {
        return Some(format!("a prediction of {}", first.rule));
    }
    let mut wanted = expected(right);
    wanted.sort();
    let found = format!(
        "{}: {} -> {}",
        first.rule,
        reactants(first),
        products(first).join(" + ")
    );
    let agrees = first.rule == rule
        && reactants(first) == expected(left).join(" + ")
        && products(first) == wanted
        && first.reaction.is_balanced();
    (!agrees).then_some(found)
}

#[test]
fn the_first_prediction_of_each_flask_is_the_balanced_equation() {
    let rules = RuleSet::standard();
    let rows: Vec<&str> = CASES
        .lines()
        .filter(|line| !line.starts_with('#') && !line.is_empty())
        .collect();
    assert!(!rows.is_empty());
    let failures: Vec<String> = rows
        .iter()
        .filter_map(|line| {
            let [rule, inputs, given, left, right, _reason] =
                line.split('\t').collect::<Vec<_>>()[..]
            else {
                panic!("not six columns: {line}")
            };
            let inputs = molecules(inputs);
            let flask = Flask::new(&inputs, &[]).meeting(conditions(given));
            let predictions = predict(&flask, rules, PredictOptions::default()).predictions;
            difference(&predictions, rule, left, right).map(|found| format!("{line}\n{found}"))
        })
        .collect();
    assert!(failures.is_empty(), "\n{}", failures.join("\n\n"));
}

/// Returns the first prediction for the molecules of `inputs`.
fn first(inputs: &str) -> Prediction {
    let inputs = molecules(inputs);
    let flask = Flask::new(&inputs, &[]);
    predict(&flask, RuleSet::standard(), PredictOptions::default())
        .predictions
        .into_iter()
        .next()
        .expect("the flask has a prediction")
}

#[test]
fn ammonia_from_an_ammonium_salt_and_a_base_is_a_gas() {
    let prediction = first("[NH4+].[Cl-] [Na+].[OH-]");
    assert_eq!(prediction.rule, "proton transfer");
    assert!(products(&prediction).contains(&"1 N g".to_owned()));
}

#[test]
fn carbon_dioxide_from_a_hydrogen_carbonate_and_an_acid_is_a_gas() {
    let prediction = first("Cl [Na+].OC(=O)[O-]");
    assert_eq!(prediction.rule, "acid and carbonate");
    assert!(products(&prediction).contains(&"1 O=C=O g".to_owned()));
}

/// Returns the predictions for a fuel and oxygen, with ignition.
fn burn(fuel: &str) -> Vec<Prediction> {
    let inputs = molecules(&format!("{fuel} O=O"));
    let flask = Flask::new(&inputs, &[]).meeting([Condition::Ignition]);
    predict(&flask, RuleSet::standard(), PredictOptions::default()).predictions
}

#[test]
fn incomplete_combustion_is_the_second_outcome_with_a_lower_score() {
    let predictions = burn("CCC");
    let [complete, incomplete] = &predictions[..] else {
        panic!("not two predictions: {}", predictions.len())
    };
    assert!(complete.score > incomplete.score);
    assert!(products(complete).contains(&"3 O=C=O g".to_owned()));
    // 2 C₃H₈ + 7 O₂ → 6 CO + 8 H₂O.
    assert_eq!(reactants(incomplete), "2 CCC + 7 O=O");
    assert_eq!(products(incomplete), ["6 [C-]#[O+] g", "8 O l"]);
    assert!(incomplete.reaction.is_balanced());
}

#[test]
fn a_fuel_with_no_carbon_has_only_the_complete_combustion() {
    assert_eq!(burn("[H][H]").len(), 1);
}

/// Returns the factors and the score of a prediction.
fn factors(prediction: &Prediction) -> Vec<Factor> {
    prediction.terms.iter().map(|term| term.factor).collect()
}

#[test]
fn a_redox_reaction_in_water_has_a_term_from_the_potentials() {
    let prediction = first("[Zn] [Cu+2].[O-]S(=O)(=O)[O-]");
    assert_eq!(
        factors(&prediction),
        [Factor::CellPotential, Factor::SurfaceReaction]
    );
    // ΔE° is 1.10 V, so the driving force is 0.1 × 1.10 / 0.05916 = 1.86.
    // The zinc is a solid, so the fixed term is +4.
    assert!(
        (prediction.terms[0].value - 1.86).abs() < 0.01,
        "{prediction:?}"
    );
    assert!((prediction.score - 5.86).abs() < 0.01, "{prediction:?}");
}

#[test]
fn a_small_difference_of_potential_gives_a_lower_score() {
    let lead_nitrate = "[Pb+2].[O-][N+](=O)[O-].[O-][N+](=O)[O-]";
    let tin = first(&format!("[Sn] {lead_nitrate}"));
    let zinc = first(&format!("[Zn] {lead_nitrate}"));
    // Tin and lead differ by 0.015 V, so the driving force is near 0.
    assert!(tin.score < 4.0 + 0.1);
    assert!(zinc.score > tin.score);
}

#[test]
fn a_precipitation_has_a_term_from_the_solubility_product() {
    let silver_chloride = first("[Ag+].[O-][N+](=O)[O-] [Na+].[Cl-]");
    assert_eq!(
        factors(&silver_chloride),
        [Factor::Solubility, Factor::IonicReaction]
    );
    // AgCl is about 1500 times less soluble than the limit: 0.1 × 3.2.
    assert!(silver_chloride.score > 8.0 + 0.3);
    // PbCl₂ is near the limit for an insoluble salt.
    let lead_chloride = first("[Pb+2].[O-][N+](=O)[O-].[O-][N+](=O)[O-] [Na+].[Cl-]");
    assert!(lead_chloride.score < 8.0 + 0.05);
}

#[test]
fn two_precipitates_have_one_solubility_term_each() {
    let prediction = first("[Ba+2].[OH-].[OH-] [Cu+2].[O-]S(=O)(=O)[O-]");
    assert_eq!(
        factors(&prediction),
        [
            Factor::Solubility,
            Factor::Solubility,
            Factor::IonicReaction
        ]
    );
}

#[test]
fn sulfur_dioxide_from_a_sulfite_has_a_term_from_the_pka_values() {
    let prediction = first("[Na+].[Na+].[O-]S(=O)[O-] Cl");
    assert_eq!(
        factors(&prediction),
        [Factor::PkaDifference, Factor::IonicReaction]
    );
}

#[test]
fn a_complete_combustion_has_the_score_0() {
    let predictions = burn("C");
    assert_eq!(factors(&predictions[0]), [Factor::NoRateModel]);
    assert_eq!(predictions[0].score, 0.0);
    assert_eq!(factors(&predictions[1]), [Factor::IncompleteCombustion]);
    assert_eq!(predictions[1].score, -1.0);
}

/// Returns the molecules of a column, or none for `-`.
fn optional_molecules(column: &str) -> Vec<CheckedMolecule> {
    if column == "-" {
        return Vec::new();
    }
    molecules(column)
}

/// Returns the highest score of a prediction of a template rule in the
/// flask of `inputs` and `reagents` with the conditions `given`, or `None`
/// if the flask has no such prediction.
fn highest_template_score(inputs: &str, reagents: &str, given: &str) -> Option<f64> {
    let (inputs, reagents) = (molecules(inputs), optional_molecules(reagents));
    let flask = Flask::new(&inputs, &reagents).meeting(conditions(given));
    let options = PredictOptions {
        min_share: mm_predict::Share::ZERO,
    };
    predict(&flask, RuleSet::standard(), options)
        .predictions
        .iter()
        .filter(|prediction| prediction.equation == Equation::Partial)
        .map(|prediction| prediction.score)
        .reduce(f64::max)
}

#[test]
fn each_template_outcome_is_slower_than_a_reaction_of_ions_in_water() {
    // The fixed term of a reaction of ions in water is `IONIC_REACTION`
    // (+8) in `score.rs`. Each template outcome must be at least 1 below
    // it. A fast template outcome, such as phenol with bromine (+6.2), can
    // be above `SURFACE_REACTION` (+4). The user accepted this on
    // 2026-12-19.
    let rows = |table: &'static str| {
        table
            .lines()
            .filter(|line| !line.starts_with('#') && !line.is_empty())
            .map(|line| line.split('\t').collect::<Vec<_>>())
    };
    let school =
        rows(include_str!("data/school.tsv")).map(|row| (row[1], row[2], row[3], row.join("\t")));
    let cases =
        rows(include_str!("data/cases.tsv")).map(|row| (row[1], row[2], "-", row.join("\t")));
    let fast: Vec<String> = school
        .chain(cases)
        .filter_map(|(inputs, reagents, given, line)| {
            let score = highest_template_score(inputs, reagents, given)?;
            (score >= 8.0 - 1.0).then(|| format!("{score:.2}: {line}"))
        })
        .collect();
    assert!(fast.is_empty(), "\n{}", fast.join("\n"));
}

#[test]
fn a_reaction_with_a_solid_reactant_has_the_surface_term() {
    let fixed = |inputs: &str| {
        factors(&first(inputs))
            .into_iter()
            .filter(|&factor| matches!(factor, Factor::SurfaceReaction | Factor::IonicReaction))
            .collect::<Vec<_>>()
    };
    assert_eq!(fixed("[Zn] Cl"), [Factor::SurfaceReaction]);
    assert_eq!(fixed("[Ca+2].[O-]C(=O)[O-] Cl"), [Factor::SurfaceReaction]);
    assert_eq!(
        fixed("[Ag+].[O-][N+](=O)[O-] [Na+].[Cl-]"),
        [Factor::IonicReaction]
    );
    assert_eq!(fixed("[Na+].[OH-] Cl"), [Factor::IonicReaction]);
}

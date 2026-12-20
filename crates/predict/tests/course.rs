//! The courses of the flasks of `tests/data/course.tsv`: the contents at
//! the end, the number of rounds, and the conservation of each element.

use std::collections::BTreeMap;

use mm_core::{CheckedMolecule, Element};
use mm_parse::smiles;
use mm_predict::{
    Amount, Condition, Course, CourseOptions, Equation, Flask, Mixture, NEGLIGIBLE, RuleSet, State,
    course,
};

const CASES: &str = include_str!("data/course.tsv");

/// The largest difference between an amount of the table and an amount
/// of the course.
const TOLERANCE: f64 = 1e-6;

/// Returns the mixture of a column of `amount:SMILES` and a column of
/// conditions.
fn mixture(molecules: &str, given: &str) -> Mixture {
    let contents = molecules
        .split(' ')
        .map(|part| {
            let (amount, input) = part.split_once(':').unwrap_or_else(|| panic!("{part}"));
            let molecule = smiles::molecule(input).unwrap_or_else(|e| panic!("{input}: {e}"));
            (molecule, amount.parse::<Amount>().unwrap())
        })
        .collect();
    let conditions: Vec<Condition> = given
        .split(' ')
        .filter(|part| *part != "-")
        .map(|part| part.parse().unwrap())
        .collect();
    Mixture {
        contents,
        reagents: Vec::new(),
        conditions: Flask::default().meeting(conditions).conditions,
    }
}

/// One content, as the table writes it: the canonical SMILES, the state
/// symbol or `?`, and whether it left the flask.
type Key = (String, String, bool);

/// Returns the contents of a column, each with its amount.
fn expected(column: &str) -> Vec<(Key, f64)> {
    column
        .split(" + ")
        .map(|part| {
            let fields: Vec<&str> = part.split(' ').collect();
            let (amount, input, state, left) = match fields[..] {
                [amount, input, state] => (amount, input, state, false),
                [amount, input, state, "left"] => (amount, input, state, true),
                _ => panic!("not a content: {part}"),
            };
            let molecule = smiles::molecule(input).unwrap_or_else(|e| panic!("{input}: {e}"));
            let key = (smiles::write_canonical(&molecule), state.to_owned(), left);
            (key, amount.parse().unwrap())
        })
        .collect()
}

/// Returns the contents of `found` with an amount of at least
/// [`TOLERANCE`].
fn found_contents(found: &Course) -> Vec<(Key, f64)> {
    found
        .contents
        .iter()
        .filter(|content| content.amount.value() >= TOLERANCE)
        .map(|content| {
            let state = content.state.map_or("?", State::symbol).to_owned();
            let key = (
                smiles::write_canonical(&content.molecule),
                state,
                content.left,
            );
            (key, content.amount.value())
        })
        .collect()
}

/// Returns a description of each difference between `found` and `wanted`.
fn differences(found: &[(Key, f64)], wanted: &[(Key, f64)]) -> Vec<String> {
    let missing = wanted.iter().filter_map(|(key, amount)| {
        let other = found.iter().find(|(other, _)| other == key);
        match other {
            None => Some(format!("missing {key:?} {amount}")),
            Some((_, other)) if (other - amount).abs() > TOLERANCE => {
                Some(format!("{key:?}: {other} and not {amount}"))
            }
            Some(_) => None,
        }
    });
    let extra = found
        .iter()
        .filter(|(key, _)| wanted.iter().all(|(other, _)| other != key))
        .map(|(key, amount)| format!("extra {key:?} {amount}"));
    missing.chain(extra).collect()
}

/// Returns the rows of the table, each as its columns.
fn rows() -> Vec<Vec<&'static str>> {
    CASES
        .lines()
        .filter(|line| !line.starts_with('#') && !line.is_empty())
        .map(|line| line.split('\t').collect())
        .collect()
}

/// Returns the course of a row.
fn run(row: &[&str]) -> Course {
    course(
        &mixture(row[0], row[1]),
        RuleSet::standard(),
        CourseOptions::default(),
    )
}

#[test]
fn each_course_ends_with_the_contents_of_the_table() {
    let rows = rows();
    assert!(!rows.is_empty());
    let failures: Vec<String> = rows
        .iter()
        .filter_map(|row| {
            let [_, _, contents, rounds, _] = row[..] else {
                panic!("not five columns: {row:?}")
            };
            let found = run(row);
            let mut problems = differences(&found_contents(&found), &expected(contents));
            let rounds: usize = rounds.parse().unwrap();
            if found.rounds.len() != rounds {
                problems.push(format!("{} rounds and not {rounds}", found.rounds.len()));
            }
            if !found.complete {
                problems.push("not complete".to_owned());
            }
            (!problems.is_empty())
                .then(|| format!("{}\n  {}", row.join("\t"), problems.join("\n  ")))
        })
        .collect();
    assert!(failures.is_empty(), "\n{}", failures.join("\n\n"));
}

/// Returns the amount of each element in `portions`.
fn elements<'a>(
    portions: impl IntoIterator<Item = (&'a CheckedMolecule, f64)>,
) -> BTreeMap<Element, f64> {
    portions
        .into_iter()
        .fold(BTreeMap::new(), |mut totals, (molecule, amount)| {
            molecule.formula().iter().for_each(|(element, count)| {
                *totals.entry(element).or_insert(0.0) += f64::from(count) * amount;
            });
            totals
        })
}

/// Returns `true` if each prediction that runs in `found` is a balanced
/// equation.
fn only_balanced(found: &Course) -> bool {
    found.rounds.iter().all(|round| {
        round
            .predicted
            .predictions
            .iter()
            .zip(&round.extents)
            .all(|(prediction, &extent)| {
                extent <= NEGLIGIBLE || prediction.equation == Equation::Balanced
            })
    })
}

#[test]
fn each_element_is_conserved_if_each_reaction_is_balanced() {
    let checked: Vec<String> = rows()
        .iter()
        .filter_map(|row| {
            let found = run(row);
            if !only_balanced(&found) {
                return None;
            }
            let given = mixture(row[0], row[1]);
            let before = elements(
                given
                    .contents
                    .iter()
                    .map(|(molecule, amount)| (molecule, amount.value())),
            );
            let after = elements(
                found
                    .contents
                    .iter()
                    .map(|content| (&content.molecule, content.amount.value())),
            );
            before.iter().for_each(|(element, amount)| {
                let other = after.get(element).copied().unwrap_or(0.0);
                assert!(
                    (amount - other).abs() < TOLERANCE,
                    "{}: {element:?} {amount} and {other}",
                    row[0]
                );
            });
            assert_eq!(before.len(), after.len(), "{}", row[0]);
            Some(row[0].to_owned())
        })
        .collect();
    // Each row but the ester and the row with no reaction has only
    // balanced equations.
    assert!(checked.len() >= 7, "{checked:?}");
}

#[test]
fn a_flask_with_no_reaction_keeps_its_contents() {
    let found = run(&["2:CCO 1:CCC", "-"]);
    assert!(found.rounds.is_empty());
    assert!(found.complete);
    let amounts: Vec<f64> = found.contents.iter().map(|c| c.amount.value()).collect();
    assert_eq!(amounts, [2.0, 1.0]);
}

#[test]
fn a_molecule_given_twice_is_one_content() {
    let found = run(&["1:CCO 0.5:OCC", "-"]);
    let [only] = &found.contents[..] else {
        panic!("not one content: {:?}", found.contents)
    };
    assert_eq!(only.amount.value(), 1.5);
}

#[test]
fn a_course_that_is_stopped_early_is_not_complete() {
    let given = mixture(
        "1:[Zn] 1:[Cu+2].[O-]S(=O)(=O)[O-] 2:[Ag+].[O-][N+](=O)[O-]",
        "-",
    );
    let found = course(&given, RuleSet::standard(), CourseOptions { max_rounds: 1 });
    assert_eq!(found.rounds.len(), 1);
    assert!(!found.complete);
}

#[test]
fn each_extent_is_the_share_times_the_extent_of_its_competition() {
    let found = run(&[
        "1:[Zn] 1:[Cu+2].[O-]S(=O)(=O)[O-] 2:[Ag+].[O-][N+](=O)[O-]",
        "-",
    ]);
    let first = &found.rounds[0];
    // The zinc is used up: 1 mol divides by the shares.
    let total: f64 = first.extents.iter().sum();
    assert!((total - 1.0).abs() < 1e-9, "{:?}", first.extents);
    first
        .predicted
        .predictions
        .iter()
        .zip(&first.extents)
        .for_each(|(prediction, extent)| {
            assert!((extent - prediction.share.value()).abs() < 1e-9);
        });
}

#[test]
fn a_gas_that_the_user_gives_stays_in_the_flask() {
    // The oxygen is in excess, so some of it is left. It does not leave
    // the flask.
    let found = run(&["1:CCC 5:O=O", "ignition"]);
    let oxygen = smiles::molecule("O=O").unwrap();
    let left = found
        .contents
        .iter()
        .find(|content| content.molecule.is_same_molecule(&oxygen))
        .unwrap();
    assert!(!left.left);
}

#[test]
fn a_proton_transfer_does_not_run_in_a_course() {
    // An amine and a carboxylic acid have only a proton transfer, a fast
    // equilibrium.
    let found = run(&["1:CCN(CC)CC 1:CC(=O)O", "-"]);
    assert!(found.rounds.is_empty());
    assert!(found.complete);
}

#[test]
fn a_reagent_is_not_used_up_and_is_not_in_the_contents() {
    let mut given = mixture("1:CC(C)=O", "-");
    given.reagents = vec![smiles::molecule("[BH4-].[Na+]").unwrap()];
    let found = course(&given, RuleSet::standard(), CourseOptions::default());
    assert_eq!(found.rounds.len(), 1, "{found:?}");
    let alcohol = smiles::molecule("CC(C)O").unwrap();
    let product = found
        .contents
        .iter()
        .find(|content| content.molecule.is_same_molecule(&alcohol))
        .unwrap_or_else(|| panic!("no alcohol: {:?}", found.contents));
    assert!((product.amount.value() - 1.0).abs() < 1e-9);
    let borohydride = smiles::molecule("[BH4-]").unwrap();
    assert!(
        found
            .contents
            .iter()
            .all(|content| !content.molecule.is_same_molecule(&borohydride))
    );
}

#[test]
fn a_rule_that_needs_heat_runs_in_a_heated_course_only() {
    let cold = run(&["1:[Mg] 3:O", "-"]);
    assert!(cold.rounds.is_empty());
    let hot = run(&["1:[Mg] 3:O", "heat"]);
    let rules: Vec<&str> = hot
        .rounds
        .iter()
        .map(|round| round.predicted.predictions[0].rule)
        .collect();
    // Round 1 gives Mg²⁺ and hydroxide ions in water. They form solid
    // Mg(OH)₂ in round 2.
    assert_eq!(rules, ["metal and hot water", "precipitation"]);
    let found = found_contents(&hot);
    let wanted = expected("1 [Mg+2].[OH-].[OH-] s + 1 [H][H] g left + 1 O l");
    assert!(differences(&found, &wanted).is_empty(), "{found:?}");
}

#[test]
fn the_contents_are_in_order_of_amount_then_smiles() {
    let found = run(&["1:[Zn] 3:Cl", "-"]);
    let keys: Vec<(f64, String)> = found
        .contents
        .iter()
        .map(|c| (c.amount.value(), smiles::write_canonical(&c.molecule)))
        .collect();
    let mut sorted = keys.clone();
    sorted.sort_by(|a, b| b.0.total_cmp(&a.0).then_with(|| a.1.cmp(&b.1)));
    assert_eq!(keys, sorted);
}

/// Returns the course of `molecules`, a column of `amount:SMILES`, heated
/// with sulfuric acid as a reagent.
fn heated_with_acid(molecules: &str) -> Course {
    let mixture = Mixture {
        reagents: vec![smiles::molecule("OS(=O)(=O)O").unwrap()],
        ..mixture(molecules, "heat")
    };
    course(&mixture, RuleSet::standard(), CourseOptions::default())
}

/// Returns the amount of the molecule `input` in the contents of `found`,
/// or 0 if the contents do not have it.
fn amount_of(found: &Course, input: &str) -> f64 {
    let molecule = smiles::molecule(input).unwrap();
    found
        .contents
        .iter()
        .find(|content| content.molecule.is_same_molecule(&molecule))
        .map_or(0.0, |content| content.amount.value())
}

#[test]
fn an_esterification_stops_at_its_equilibrium() {
    // K = 4 and equal amounts: x² / (1 − x)² = 4, so x = 2/3. The
    // dehydration of the ethanol has a share of about 0.001, so the amount
    // is within 0.002 of 2/3.
    let found = heated_with_acid("1:CC(=O)O 1:CCO");
    assert!(found.complete, "{} rounds", found.rounds.len());
    let ester = amount_of(&found, "CCOC(C)=O");
    assert!((ester - 2.0 / 3.0).abs() < 2e-3, "{ester}");
    // The reaction quotient at the end is K.
    let quotient =
        ester * amount_of(&found, "O") / (amount_of(&found, "CC(=O)O") * amount_of(&found, "CCO"));
    assert!((quotient - 4.0).abs() < 0.01, "{quotient}");
}

#[test]
fn an_excess_of_the_alcohol_moves_the_equilibrium_to_the_ester() {
    // K = 4 with 3 mol of ethanol: x² / ((1 − x)(3 − x)) = 4, so
    // x = (8 − √28) / 3 = 0.903.
    let found = heated_with_acid("1:CC(=O)O 3:CCO");
    assert!(found.complete);
    let ester = amount_of(&found, "CCOC(C)=O");
    assert!((ester - (8.0 - 28f64.sqrt()) / 3.0).abs() < 5e-3, "{ester}");
}

#[test]
fn the_hydrolysis_of_an_ester_reaches_the_same_equilibrium() {
    // K = 1/4 with 10 mol of water: x² / ((1 − x)(10 − x)) = 1/4, so
    // x = (−11 + √241) / 6 = 0.754.
    let found = heated_with_acid("1:CCOC(C)=O 10:O");
    assert!(found.complete);
    let acid = amount_of(&found, "CC(=O)O");
    assert!((acid - (241f64.sqrt() - 11.0) / 6.0).abs() < 5e-3, "{acid}");
}

#[test]
fn an_alkene_that_is_a_gas_leaves_and_the_dehydration_is_complete() {
    let found = heated_with_acid("1:CCO");
    assert!(found.complete);
    let ethene = found
        .contents
        .iter()
        .find(|content| {
            content
                .molecule
                .is_same_molecule(&smiles::molecule("C=C").unwrap())
        })
        .expect("the ethene is in the contents");
    assert!(ethene.left);
    assert!((ethene.amount.value() - 1.0).abs() < TOLERANCE);
}

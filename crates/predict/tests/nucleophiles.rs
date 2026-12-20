//! Measured relative rates of `tests/data/nucleophiles.tsv`: the score of
//! the substitution of a methyl group by a nucleophile, relative to the
//! bromide ion, against the Swain–Scott nucleophilicity n.
//!
//! The measured substrate is bromomethane. The flask of the test has methyl
//! methanesulfonate, because the model lets a halide ion substitute a
//! sulfonate and does not let it substitute a bromide. The term of the
//! leaving group is the same in each row, so it does not change a
//! difference of two scores.
//!
//! The nucleophile term comes from the Mayr parameter N, which is measured
//! in an organic solvent for most anions. The value n is measured in
//! water, where a small anion with a concentrated charge has strong
//! hydrogen bonds. The rows of [`DIFFERENCES`] show this limit.

use mm_core::CheckedMolecule;
use mm_parse::smiles;
use mm_predict::{Flask, PredictOptions, RuleSet, Share, predict};

const ROWS: &str = include_str!("data/nucleophiles.tsv");

/// The nucleophile that the scores are relative to.
const REFERENCE: &str = "bromide";

/// The largest difference between the predicted and the measured log₁₀ of
/// a relative rate.
const TOLERANCE: f64 = 1.5;

/// The rows with a larger difference: the name, and the reason.
const DIFFERENCES: &[(&str, &str)] = &[
    (
        "phenoxide",
        "predicted +1.7, measured −0.4: water solvates the oxygen anion",
    ),
    (
        "hydroxide",
        "predicted +3.0, measured +0.3: water solvates the hydroxide ion strongly",
    ),
    (
        "aniline",
        "predicted −1.9, measured +0.6: the Mayr N of a neutral amine is low \
         on the scale of the anions",
    ),
    (
        "thiocyanate",
        "predicted +3.7, measured +0.9: the estimate of a sulfur anion is too high",
    ),
    (
        "hydrosulfide",
        "predicted +6.0, measured +1.2: the estimate of a sulfur anion is too high",
    ),
];

/// Returns the score of the first prediction in which `nucleophile`
/// substitutes the sulfonate of methyl methanesulfonate.
fn score(rules: &RuleSet, nucleophile: &str) -> f64 {
    let molecules: Vec<CheckedMolecule> = ["COS(C)(=O)=O", nucleophile]
        .iter()
        .map(|input| smiles::molecule(input).unwrap_or_else(|e| panic!("{input}: {e}")))
        .collect();
    let options = PredictOptions {
        min_share: Share::ZERO,
    };
    predict(&Flask::new(&molecules, []), rules, options)
        .predictions
        .iter()
        .find(|prediction| matches!(prediction.rule, "SN2 substitution" | "amine alkylation"))
        .unwrap_or_else(|| panic!("no substitution by {nucleophile}"))
        .score
}

#[test]
fn the_relative_rates_of_nucleophiles_are_near_the_swain_scott_values() {
    let rules = RuleSet::standard();
    let rows: Vec<(f64, f64, &str)> = ROWS
        .lines()
        .filter(|line| !line.starts_with('#') && !line.is_empty())
        .map(|line| {
            let [nucleophile, n, name] = line.split('\t').collect::<Vec<_>>()[..] else {
                panic!("not three columns: {line}")
            };
            (score(rules, nucleophile), n.parse().unwrap(), name)
        })
        .collect();
    assert_eq!(rows.len(), 11);
    let &(reference_score, reference_n, _) = rows
        .iter()
        .find(|(_, _, name)| *name == REFERENCE)
        .expect("the table has the reference nucleophile");
    let results: Vec<(&str, f64, f64)> = rows
        .iter()
        .map(|&(score, n, name)| (name, score - reference_score, n - reference_n))
        .collect();
    results.iter().for_each(|(name, predicted, measured)| {
        println!("{predicted:+.2} predicted, {measured:+.2} measured: {name}");
    });
    let listed = |name: &str| DIFFERENCES.iter().any(|(other, _)| *other == name);
    let differs = |predicted: f64, measured: f64| (predicted - measured).abs() > TOLERANCE;
    let unlisted: Vec<String> = results
        .iter()
        .filter(|&&(name, predicted, measured)| differs(predicted, measured) && !listed(name))
        .map(|(name, predicted, measured)| {
            format!("{name}: predicted {predicted:+.2}, measured {measured:+.2}")
        })
        .collect();
    let agree: Vec<&str> = results
        .iter()
        .filter(|&&(name, predicted, measured)| !differs(predicted, measured) && listed(name))
        .map(|(name, _, _)| *name)
        .collect();
    assert!(unlisted.is_empty(), "\n{}", unlisted.join("\n"));
    assert!(
        agree.is_empty(),
        "rows of DIFFERENCES that agree: {agree:?}"
    );
}

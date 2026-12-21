//! Helpers that the integration tests of `mm-predict` share.

// Each test file is its own crate and uses only some of these helpers.
// The helpers that a file does not use would give a warning.
#![allow(dead_code)]

use mm_core::CheckedMolecule;
use mm_parse::smiles;
use mm_predict::{Condition, Prediction};

/// Returns the molecules of a column of SMILES separated by spaces. A `-`
/// gives no molecule.
///
/// # Panics
///
/// Panics if a SMILES is not valid.
pub fn molecules(column: &str) -> Vec<CheckedMolecule> {
    column
        .split(' ')
        .filter(|part| *part != "-")
        .map(|part| smiles::molecule(part).unwrap_or_else(|e| panic!("{part}: {e}")))
        .collect()
}

/// Returns the molecule of the SMILES `input`.
///
/// # Panics
///
/// Panics if `input` is not valid.
pub fn molecule(input: &str) -> CheckedMolecule {
    smiles::molecule(input).unwrap_or_else(|e| panic!("{input}: {e}"))
}

/// Returns the canonical SMILES of the SMILES `input`.
///
/// # Panics
///
/// Panics if `input` is not valid.
pub fn canonical(input: &str) -> String {
    smiles::write_canonical(&molecule(input))
}

/// Returns the canonical SMILES of `molecule` with no stereo.
pub fn flat(molecule: &CheckedMolecule) -> String {
    smiles::write_canonical(&molecule.without_stereo(|_| true, |_| true))
}

/// Returns the conditions of a column separated by spaces. A `-` gives
/// no condition.
///
/// # Panics
///
/// Panics if a condition is not valid.
pub fn conditions(column: &str) -> Vec<Condition> {
    column
        .split(' ')
        .filter(|part| *part != "-")
        .map(|part| part.parse().unwrap_or_else(|e| panic!("{part}: {e}")))
        .collect()
}

/// Returns the rows of a table of tab-separated values, each as its
/// columns. Comment lines (`#`) and empty lines are not rows.
pub fn rows(table: &str) -> impl Iterator<Item = Vec<&str>> {
    table
        .lines()
        .filter(|line| !line.starts_with('#') && !line.is_empty())
        .map(|line| line.split('\t').collect())
}

/// Returns one line for each prediction: the share, the rule and the
/// canonical SMILES of the products.
pub fn describe<'a>(predictions: impl IntoIterator<Item = &'a Prediction>) -> String {
    predictions
        .into_iter()
        .map(|p| {
            let products: Vec<String> = p
                .reaction
                .products()
                .iter()
                .map(|s| s.canonical_smiles())
                .collect();
            format!("{:.3} {} {}", p.share, p.rule, products.join("."))
        })
        .collect::<Vec<_>>()
        .join("\n")
}

/// Compares predicted values with measured values. Each result is a name,
/// a predicted value and a measured value. The results that differ by
/// more than `tolerance` must be the names of `listed`, which are pairs of
/// a name and a reason.
///
/// # Panics
///
/// Panics if a result differs by more than `tolerance` and is not
/// listed, or if a listed result does not differ.
pub fn assert_listed_differences(
    results: &[(&str, f64, f64)],
    tolerance: f64,
    listed: &[(&str, &str)],
) {
    results.iter().for_each(|(name, predicted, measured)| {
        println!("{predicted:+.2} predicted, {measured:+.2} measured: {name}");
    });
    let is_listed = |name: &str| listed.iter().any(|(other, _)| *other == name);
    let differs = |predicted: f64, measured: f64| (predicted - measured).abs() > tolerance;
    let unlisted: Vec<String> = results
        .iter()
        .filter(|&&(name, predicted, measured)| differs(predicted, measured) && !is_listed(name))
        .map(|(name, predicted, measured)| {
            format!("{name}: predicted {predicted:+.2}, measured {measured:+.2}")
        })
        .collect();
    let agree: Vec<&str> = results
        .iter()
        .filter(|&&(name, predicted, measured)| !differs(predicted, measured) && is_listed(name))
        .map(|(name, _, _)| *name)
        .collect();
    assert!(unlisted.is_empty(), "\n{}", unlisted.join("\n"));
    assert!(agree.is_empty(), "listed differences that agree: {agree:?}");
}

/// Compares `now` with the snapshot file `tests/data/{name}`. With the
/// environment variable `MM_BLESS` set, writes `now` to the file instead.
///
/// # Panics
///
/// Panics if the file does not exist or differs from `now`, or if
/// `MM_BLESS` is set and the file cannot be written.
pub fn assert_snapshot(name: &str, now: &str) {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data")
        .join(name);
    if std::env::var_os("MM_BLESS").is_some() {
        std::fs::write(&path, now).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
        return;
    }
    let kept = std::fs::read_to_string(&path)
        .unwrap_or_else(|_| panic!("no snapshot {name}: run with MM_BLESS=1 to write it"));
    let changed: Vec<String> = kept
        .lines()
        .map(Some)
        .chain(std::iter::repeat(None))
        .zip(now.lines().map(Some).chain(std::iter::repeat(None)))
        .take_while(|pair| *pair != (None, None))
        .filter(|(was, is)| was != is)
        .map(|(was, is)| format!("was: {}\nnow: {}", was.unwrap_or("-"), is.unwrap_or("-")))
        .collect();
    assert!(
        changed.is_empty(),
        "the snapshot {name} has changed; if it is meant, MM_BLESS=1 keeps it.\n{}",
        changed.join("\n")
    );
}

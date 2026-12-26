//! Helpers that the integration tests of `mm-predict` share.

// Each test file is its own crate and uses only some of these helpers.
// The helpers that a file does not use would give a warning.
#![allow(dead_code)]

use std::sync::atomic::{AtomicUsize, Ordering};

use mm_core::CheckedMolecule;
use mm_parse::smiles;
use mm_predict::{Condition, Flask, PredictOptions, Prediction, RuleSet, Share, predict};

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

/// One reaction of a file of reactions that no rule selects, such as
/// `uspto_unselected.tsv`, that `mm-parse` reads.
pub struct Unselected<'a> {
    pub id: &'a str,
    pub molecules: Vec<CheckedMolecule>,
    pub reagents: Vec<CheckedMolecule>,
    pub product: CheckedMolecule,
}

/// Returns the molecules of a column, or `None` if one is not valid.
pub fn read(column: &str) -> Option<Vec<CheckedMolecule>> {
    column
        .split(' ')
        .filter(|part| *part != "-")
        // A molecule that `mm-parse` does not read is counted, not reported:
        // [`unselected`] returns the number of all the rows.
        .map(|part| smiles::molecule(part).ok())
        .collect()
}

/// Returns the rows of `table` that `mm-parse` reads, and the number of
/// rows of `table`.
pub fn unselected(table: &str) -> (Vec<Unselected<'_>>, usize) {
    let lines: Vec<Vec<&str>> = rows(table).collect();
    let read_rows = lines
        .iter()
        .filter_map(|row| {
            let [id, _rule, inputs, reagents, product] = row[..] else {
                panic!("not five columns: {row:?}")
            };
            Some(Unselected {
                id,
                molecules: read(inputs)?,
                reagents: read(reagents)?,
                product: smiles::molecule(product).ok()?,
            })
        })
        .collect();
    (read_rows, lines.len())
}

/// The claim of a flask ([`Predicted::claim`](mm_predict::Predicted::claim)):
/// its first prediction that is not an equilibrium, if its share and its
/// probability are large enough, compared with the recorded product.
#[derive(Debug, Clone)]
pub enum Claim {
    /// The flask has no prediction, only equilibria, or a first product
    /// with a share below `Share::AMBIGUOUS` or a probability below
    /// `Probability::LEAST_CLAIM`.
    None,
    /// The first product is the recorded product.
    Right(Prediction),
    /// The first product is not the recorded product, but a prediction of
    /// the flask with the main product of the first product added has it,
    /// and no prediction of the flask without it has it ([`is_first_step`]).
    /// The record is a longer reaction, and the first product is its first
    /// step.
    FirstStep(Prediction),
    /// The first product is not the recorded product, and is not a first
    /// step.
    Wrong(Prediction),
}

impl Claim {
    /// Returns the claimed prediction, or `None` for no claim.
    pub fn prediction(&self) -> Option<&Prediction> {
        match self {
            Claim::None => None,
            Claim::Right(first) | Claim::FirstStep(first) | Claim::Wrong(first) => Some(first),
        }
    }
}

/// Returns the claim of the flask of `row`. An equilibrium and an
/// uncertain first product make no claim.
pub fn classify(row: &Unselected<'_>, rules: &RuleSet) -> Claim {
    let flask = Flask::new(&row.molecules, &row.reagents);
    let first = predict(&flask, rules, PredictOptions::default())
        .claim()
        .cloned();
    match first {
        None => Claim::None,
        Some(first) if first.has_product(&row.product) => Claim::Right(first),
        Some(first) if is_first_step(row, &first, rules) => Claim::FirstStep(first),
        Some(first) => Claim::Wrong(first),
    }
}

/// Returns `true` if `first` is the first step of the recorded reaction of
/// `row`: a prediction of the flask with the main product of `first` added
/// to the molecules has the recorded product, and no prediction of the
/// flask without it does. If the flask without it gives the recorded
/// product, that product is another outcome of the same step, and `first`
/// is not a step towards it. The main product is the first product of the
/// reaction.
pub fn is_first_step(row: &Unselected<'_>, first: &Prediction, rules: &RuleSet) -> bool {
    let gives = |molecules: Vec<&CheckedMolecule>, min_share: Share| {
        let flask = Flask::new(molecules, &row.reagents);
        predict(&flask, rules, PredictOptions { min_share })
            .predictions
            .iter()
            .any(|prediction| prediction.has_product(&row.product))
    };
    let main = first.reaction.products()[0].molecule();
    let with_main = row.molecules.iter().chain([main]).collect();
    gives(with_main, PredictOptions::default().min_share)
        && !gives(row.molecules.iter().collect(), Share::ZERO)
}

/// Returns `f` of each of `rows`, in order. Each thread of the machine takes
/// the next row when it is free, because a large file takes more than a
/// minute on one thread and some rows take much longer than others.
pub fn map_rows<'a, T: Send>(
    rows: &[Unselected<'a>],
    f: impl Fn(&Unselected<'a>) -> T + Sync,
) -> Vec<T> {
    let threads = std::thread::available_parallelism().map_or(1, |n| n.get());
    let next = AtomicUsize::new(0);
    let (f, next) = (&f, &next);
    let mut found: Vec<(usize, T)> = std::thread::scope(|scope| {
        let handles: Vec<_> = (0..threads)
            .map(|_| {
                scope.spawn(move || {
                    std::iter::from_fn(|| {
                        let index = next.fetch_add(1, Ordering::Relaxed);
                        rows.get(index).map(|row| (index, f(row)))
                    })
                    .collect::<Vec<_>>()
                })
            })
            .collect();
        handles
            .into_iter()
            .flat_map(|handle| handle.join().expect("a thread of the test does not panic"))
            .collect()
    });
    found.sort_unstable_by_key(|(index, _)| *index);
    found.into_iter().map(|(_, value)| value).collect()
}

/// Returns the claim of each of `rows` under `rules`.
pub fn classify_all(rows: &[Unselected<'_>], rules: &RuleSet) -> Vec<Claim> {
    map_rows(rows, |row| classify(row, rules))
}

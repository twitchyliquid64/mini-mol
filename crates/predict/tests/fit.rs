//! The fit of a rate for each rule to reactions of patents.
//!
//! A share is the probability of a multinomial logit model: `10^score / Σ
//! 10^score` over the outcomes of a competition. One constant for each rule
//! can therefore be fitted by maximum likelihood to the recorded products.
//!
//! A row is informative if its flask lets the recorded product compete with
//! an outcome of another rule ([`Informative`]). The other rows do not
//! depend on the constants of the rules.

mod common;

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::LN_10;

use common::{Unselected, map_rows, unselected};
use mm_predict::{Flask, Kinetics, NAMED_REACTIONS, PredictOptions, Rule, RuleSet, Share, predict};

const UNSELECTED: &str = include_str!("data/uspto_unselected.tsv");

/// Returns the text of `tests/data/uspto_fit.tsv`: 20000 reactions that no
/// rule selects, with no row of another file of reactions. Only this file
/// gives fitted values. The file is large, so the test binary does not
/// include it.
///
/// # Panics
///
/// Panics if the file cannot be read.
fn fit_table() -> String {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/uspto_fit.tsv");
    std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

/// The smallest number of informative rows of a rule with a fitted rate.
const FEWEST_ROWS: usize = 20;

/// One outcome of the choice set of a row.
#[derive(Debug, Clone, PartialEq)]
struct Choice {
    rule: &'static str,
    /// The score of the outcome without its fitted rate.
    offset: f64,
    /// Whether the outcome has the recorded product.
    is_winner: bool,
}

/// A row whose choice set compares the rule of the recorded product with
/// another rule. The choice set has the products of the flask in the
/// competition of the first product that is the recorded product.
#[derive(Debug, Clone, PartialEq)]
struct Informative<'a> {
    id: &'a str,
    choices: Vec<Choice>,
}

impl Informative<'_> {
    /// Returns the rules of the choice set.
    fn rules(&self) -> BTreeSet<&'static str> {
        self.choices.iter().map(|choice| choice.rule).collect()
    }

    /// Returns the rule of the recorded product.
    fn winner(&self) -> &'static str {
        self.choices
            .iter()
            .find(|choice| choice.is_winner)
            .expect("an informative row has a winner")
            .rule
    }
}

/// What a row says about the rates of the rules.
enum Evidence<'a> {
    /// No product of the flask is the recorded product.
    NoWinner,
    /// Outcomes of two rules have the recorded product. The row does not
    /// say which rule is faster.
    TwoRules,
    /// All the products of the competition are of one rule.
    OneRule,
    Informative(Informative<'a>),
}

/// Returns the standard rules with no fitted rate. If two rules give one
/// reaction, `predict` keeps the outcome with the higher score. The fitted
/// rates would therefore change the choice sets of the next fit.
fn unfitted_rules() -> RuleSet {
    RuleSet::standard()
        .iter()
        .cloned()
        .map(|rule| match rule {
            Rule::Template(template) => {
                let kinetics = Kinetics {
                    fitted_rate: 0.0,
                    ..template.kinetics()
                };
                template.with_kinetics(kinetics).into()
            }
            generator @ Rule::Generator(_) => generator,
        })
        .collect()
}

/// Returns the evidence of `row` under `rules`.
fn evidence<'a>(row: &Unselected<'a>, rules: &RuleSet) -> Evidence<'a> {
    let flask = Flask::new(&row.molecules, &row.reagents);
    let options = PredictOptions {
        min_share: Share::ZERO,
    };
    let predicted = predict(&flask, rules, options);
    let products: Vec<_> = predicted
        .products()
        .map(|product| (product, product.has_product(&row.product)))
        .collect();
    let Some((first, _)) = products.iter().find(|(_, is_winner)| *is_winner) else {
        return Evidence::NoWinner;
    };
    if products
        .iter()
        .any(|(product, is_winner)| *is_winner && product.rule != first.rule)
    {
        return Evidence::TwoRules;
    }
    let choices: Vec<Choice> = products
        .iter()
        .filter(|(product, _)| product.competition == first.competition)
        .map(|&(product, is_winner)| Choice {
            rule: product.rule,
            offset: product.score,
            is_winner,
        })
        .collect();
    if choices.iter().all(|choice| choice.rule == first.rule) {
        return Evidence::OneRule;
    }
    Evidence::Informative(Informative {
        id: row.id,
        choices,
    })
}

/// The evidence of a file of rows.
struct Evidences<'a> {
    /// The number of rows that `mm-parse` reads.
    rows: usize,
    /// The number of rows with a winner.
    with_winner: usize,
    /// The number of rows with winners of two rules.
    two_rules: usize,
    informative: Vec<Informative<'a>>,
}

impl Evidences<'_> {
    /// Returns the evidence of the rows of `table`. The informative rows
    /// are in the order of the file.
    fn of(table: &str) -> Evidences<'_> {
        let (rows, _) = unselected(table);
        let rules = unfitted_rules();
        let found = map_rows(&rows, |row| evidence(row, &rules));
        let count = |wanted: fn(&Evidence<'_>) -> bool| found.iter().filter(|e| wanted(e)).count();
        Evidences {
            rows: rows.len(),
            with_winner: count(|e| !matches!(e, Evidence::NoWinner)),
            two_rules: count(|e| matches!(e, Evidence::TwoRules)),
            informative: found
                .into_iter()
                .filter_map(|e| match e {
                    Evidence::Informative(row) => Some(row),
                    _ => None,
                })
                .collect(),
        }
    }
}

/// Returns the number of the informative rows of each rule: the rows whose
/// choice set has an outcome of the rule.
fn rows_of_rules(rows: &[Informative<'_>]) -> BTreeMap<&'static str, usize> {
    rows.iter()
        .flat_map(Informative::rules)
        .fold(BTreeMap::new(), |mut counts, rule| {
            *counts.entry(rule).or_default() += 1;
            counts
        })
}

/// The largest part of the gradient at the end of a fit.
const TOLERANCE: f64 = 1e-6;

/// The largest number of iterations of a fit.
const MOST_ITERATIONS: usize = 100_000;

/// Returns the share of each outcome of `choices` under the fitted rates
/// `rates`: `10^(offset + rate) / Σ 10^(offset + rate)`. A rule with no
/// value in `rates` has the rate 0.
fn shares(choices: &[Choice], rates: &BTreeMap<&str, f64>) -> Vec<f64> {
    let scores: Vec<f64> = choices
        .iter()
        .map(|choice| choice.offset + rates.get(choice.rule).copied().unwrap_or(0.0))
        .collect();
    let top = scores.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let weights: Vec<f64> = scores.iter().map(|score| 10f64.powf(score - top)).collect();
    let total: f64 = weights.iter().sum();
    weights.iter().map(|weight| weight / total).collect()
}

/// Returns the sum over `rows` of the natural logarithm of the share of the
/// recorded product.
fn log_likelihood(rows: &[Informative<'_>], rates: &BTreeMap<&str, f64>) -> f64 {
    rows.iter()
        .map(|row| {
            shares(&row.choices, rates)
                .iter()
                .zip(&row.choices)
                .filter(|(_, choice)| choice.is_winner)
                .map(|(share, _)| share)
                .sum::<f64>()
                .ln()
        })
        .sum()
}

/// Returns the gradient of the objective of [`fit`] at `rates`, for each
/// rule of `rates`.
fn gradient(
    rows: &[Informative<'_>],
    rates: &BTreeMap<&'static str, f64>,
    sd: f64,
) -> BTreeMap<&'static str, f64> {
    let penalty = rates
        .iter()
        .map(|(&rule, rate)| (rule, -rate / (sd * sd)))
        .collect();
    // For each row, the rule of the winner gets ln 10, and each outcome
    // takes ln 10 times its share from its rule.
    rows.iter()
        .flat_map(|row| {
            shares(&row.choices, rates)
                .into_iter()
                .zip(&row.choices)
                .map(|(share, choice)| (choice.rule, -share))
                .chain([(row.winner(), 1.0)])
        })
        .fold(penalty, |mut sums: BTreeMap<_, f64>, (rule, part)| {
            if let Some(sum) = sums.get_mut(rule) {
                *sum += LN_10 * part;
            }
            sums
        })
}

/// Returns the fitted rate of each rule that has [`FEWEST_ROWS`] or more of
/// `rows` and that is not in `fixed`, in log₁₀ units. The rate of another
/// rule is 0.
///
/// The fit maximises the sum of the log-likelihood of the recorded products
/// and of the penalty `−Σ rate² / (2·sd²)`. The winners of a row are of one
/// rule, so the objective is concave and has one maximum. The method is
/// gradient ascent. Each iteration starts with the step 1, and halves the
/// step until the gradient at the new point has no part against the step.
/// The objective is concave, so it then increases. The values of the
/// objective are not compared, because near the maximum they differ by less
/// than their rounding error.
///
/// # Panics
///
/// Panics if the gradient does not come below [`TOLERANCE`] in
/// [`MOST_ITERATIONS`] iterations.
fn fit(rows: &[Informative<'_>], sd: f64, fixed: &[&str]) -> BTreeMap<&'static str, f64> {
    let start: BTreeMap<&'static str, f64> = rows_of_rules(rows)
        .into_iter()
        .filter(|(rule, count)| *count >= FEWEST_ROWS && !fixed.contains(rule))
        .map(|(rule, _)| (rule, 0.0))
        .collect();
    std::iter::successors(Some(start), |rates| {
        let uphill = gradient(rows, rates, sd);
        if uphill.values().all(|part| part.abs() < TOLERANCE) {
            return None;
        }
        std::iter::successors(Some(1.0), |step| Some(step / 2.0))
            .map(|step| -> BTreeMap<&'static str, f64> {
                rates
                    .iter()
                    .map(|(rule, rate)| (*rule, rate + step * uphill[rule]))
                    .collect()
            })
            .find(|next| {
                let slope: f64 = gradient(rows, next, sd)
                    .iter()
                    .map(|(rule, part)| part * uphill[rule])
                    .sum();
                slope >= 0.0
            })
    })
    .take(MOST_ITERATIONS)
    .last()
    .filter(|rates| {
        gradient(rows, rates, sd)
            .values()
            .all(|part| part.abs() < TOLERANCE)
    })
    .expect("the fit of a concave objective converges")
}

#[test]
fn the_fit_gives_the_ratio_of_the_winners_of_two_rules() {
    let rows: Vec<Informative<'_>> = (0..100)
        .map(|index| Informative {
            id: "",
            choices: ["A", "B"]
                .map(|rule| Choice {
                    rule,
                    offset: 0.0,
                    is_winner: (rule == "A") == (index < 90),
                })
                .to_vec(),
        })
        .collect();
    let rates = fit(&rows, 100.0, &[]);
    let difference = rates["A"] - rates["B"];
    assert!((difference - 9f64.log10()).abs() < 0.01, "{difference}");
}

#[test]
fn a_rule_with_few_rows_has_no_fitted_rate() {
    let row = Informative {
        id: "",
        choices: vec![
            Choice {
                rule: "A",
                offset: 0.0,
                is_winner: true,
            },
            Choice {
                rule: "B",
                offset: 0.0,
                is_winner: false,
            },
        ],
    };
    assert!(fit(&vec![row; FEWEST_ROWS - 1], 1.0, &[]).is_empty());
}

/// Prints the counts of the rows of `table`, and the number of rows of each
/// pair of rules: the rule of the recorded product and another rule.
fn print_pairs(name: &str, table: &str) {
    let found = Evidences::of(table);
    println!(
        "{name}: {} rows, {} with a winner, {} informative, {} skipped with winners of two rules",
        found.rows,
        found.with_winner,
        found.informative.len(),
        found.two_rules
    );
    let pairs: BTreeMap<(&str, &str), usize> = found
        .informative
        .iter()
        .flat_map(|row| {
            let winner = row.winner();
            row.rules()
                .into_iter()
                .filter(move |&rule| rule != winner)
                .map(move |rule| (winner, rule))
        })
        .fold(BTreeMap::new(), |mut counts, pair| {
            *counts.entry(pair).or_default() += 1;
            counts
        });
    println!("rows\twinner\tother");
    pairs
        .iter()
        .for_each(|((winner, other), rows)| println!("{rows}\t{winner}\t{other}"));
    println!("rows\trule, with {FEWEST_ROWS} or more informative rows");
    rows_of_rules(&found.informative)
        .iter()
        .filter(|&(_, &rows)| rows >= FEWEST_ROWS)
        .for_each(|(rule, rows)| println!("{rows}\t{rule}"));
}

#[test]
#[ignore = "prints the counts of the informative rows"]
fn the_rule_pairs_of_the_informative_rows() {
    print_pairs("uspto_unselected.tsv", UNSELECTED);
    print_pairs("uspto_fit.tsv", &fit_table());
}

/// The standard deviations of the penalty that the cross-validation
/// compares, in rising order.
const DEVIATIONS: [f64; 4] = [0.5, 1.0, 2.0, 4.0];

/// The number of folds of the cross-validation.
const FOLDS: usize = 5;

/// The rules with the fitted rate 0, because a fitted value breaks a
/// textbook test that compares them:
///
/// - The SN2 substitution and the E2 elimination: `cases.tsv`,
///   `selectivity.tsv` and `course.tsv`. The patents record the
///   substitution of a flask in which the elimination also occurs.
/// - The amine alkylation and the SN2 substitution: `nucleophiles.tsv`.
/// - The acylations, the amide coupling and the reductive amination:
///   `inorganic.rs`. Their outcomes must be slower than a reaction of ions
///   in water, which has no fitted rate.
/// - The carbonyl reduction and the ester reduction: `cases.tsv`.
const FIXED: &[&str] = &[
    "SN2 substitution",
    "E2 elimination",
    "amine alkylation",
    "N-acylation",
    "O-acylation",
    "amide coupling",
    "reductive amination",
    "carbonyl reduction",
    "ester reduction",
];

/// Returns the sum of the log-likelihood of each fold of `rows` under the
/// rates that the other folds give, with no penalty. Fold `k` has the rows
/// with the index `i` where `i mod FOLDS = k`.
fn cross_validated(rows: &[Informative<'_>], sd: f64) -> f64 {
    (0..FOLDS)
        .map(|fold| {
            let part = |wanted: bool| -> Vec<Informative<'_>> {
                rows.iter()
                    .enumerate()
                    .filter(|(index, _)| (index % FOLDS == fold) == wanted)
                    .map(|(_, row)| row.clone())
                    .collect()
            };
            log_likelihood(&part(true), &fit(&part(false), sd, FIXED))
        })
        .sum()
}

/// Prints the cross-validated log-likelihood of each of [`DEVIATIONS`],
/// chooses the best one, and compares the fitted rates of all rows with
/// `uspto_fit.txt`. If two values are equal, the smaller deviation is
/// chosen.
#[test]
#[ignore = "fits the rates of the rules; it takes more than a minute"]
fn the_fitted_rates_of_the_rules() {
    let table = fit_table();
    let mut rows = Evidences::of(&table).informative;
    rows.sort_by_key(|row| row.id);
    println!("{:.3} with no fit", log_likelihood(&rows, &BTreeMap::new()));
    let sums = DEVIATIONS.map(|sd| (sd, cross_validated(&rows, sd)));
    sums.iter()
        .for_each(|(sd, sum)| println!("{sum:.3} with sd {sd}"));
    let (sd, _) = sums
        .into_iter()
        .reduce(|best, next| if next.1 > best.1 { next } else { best })
        .expect("there are four deviations");
    let counts = rows_of_rules(&rows);
    let lines: String = fit(&rows, sd, FIXED)
        .iter()
        .map(|(rule, rate)| format!("{rule}\t{rate:.2}\t{}\n", counts[rule]))
        .collect();
    let text = format!(
        "# The fitted rate of each rule on uspto_fit.tsv, with sd {sd}: the rule, the\n\
         # rate in log10 units and the number of informative rows. The ignored test\n\
         # the_fitted_rates_of_the_rules writes this file with MM_BLESS=1.\n{lines}"
    );
    println!("{text}");
    common::assert_snapshot("uspto_fit.txt", &text);
}

#[test]
fn the_fitted_rates_are_equal_to_the_fit_file() {
    let fitted: BTreeMap<&str, f64> = common::rows(include_str!("data/uspto_fit.txt"))
        .map(|row| {
            let [rule, rate, _rows] = row[..] else {
                panic!("not three columns: {row:?}")
            };
            (rule, rate.parse().expect("each rate is a number"))
        })
        .collect();
    let named: BTreeMap<&str, f64> = NAMED_REACTIONS
        .iter()
        .map(|named| (named.name, named.kinetics.fitted_rate))
        .filter(|(rule, rate)| *rate != 0.0 || fitted.contains_key(rule))
        .collect();
    assert_eq!(named, fitted);
}

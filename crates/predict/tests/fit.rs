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

use common::{Claim, Unselected, classify_all, is_first_step, map_rows, unselected};
use mm_predict::{
    Flask, Kinetics, NAMED_REACTIONS, NamedReaction, PredictOptions, Probability, Rule, RuleSet,
    Share, predict,
};
use mm_react::{Conditions, ReagentRole, reagent};
use mm_rxn::Transform;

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
    assert_block(Block::Rates, &text);
}

/// The blocks of `uspto_fit.txt`, in order. A blank line separates them.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Block {
    /// The fitted rate of each rule.
    Rates,
    /// The listed fraction of each rule.
    Listed,
    /// The listed fraction of each rule that has too few rows of
    /// `uspto_fit.tsv`, from a larger sample.
    Sample,
}

const FIT: &str = include_str!("data/uspto_fit.txt");

/// Returns the text of `block` in the text `file` of `uspto_fit.txt`. It is
/// empty if the file does not have the block.
fn block(file: &str, block: Block) -> &str {
    file.split("\n\n").nth(block as usize).unwrap_or("")
}

/// Compares `block` of `uspto_fit.txt` with `now`. With `MM_BLESS` set,
/// writes `now` as the block, and keeps the other blocks.
fn assert_block(changed: Block, now: &str) {
    let text = [Block::Rates, Block::Listed, Block::Sample]
        .map(|part| {
            let text = if part == changed {
                now
            } else {
                block(FIT, part)
            };
            text.trim_end().to_owned()
        })
        .join("\n\n");
    common::assert_snapshot("uspto_fit.txt", &format!("{}\n", text.trim_end()));
}

/// The number of rows of the mean listed fraction that the listed fraction
/// of a rule has in addition to its own rows. It moves the value of a rule
/// with few rows towards the mean.
const PRIOR_ROWS: f64 = 10.0;

/// The first product of a row, compared with the recorded product.
struct First {
    rule: &'static str,
    share: f64,
    /// Whether the predictions list the recorded product: a product in the
    /// competition of the first product has it, or the first product is a
    /// first step.
    is_listed: bool,
    /// Whether the first product has the recorded product, or is a first
    /// step.
    is_right: bool,
}

/// Returns the first product of `row`, or `None` if the flask has no
/// product.
fn first_of(row: &Unselected<'_>) -> Option<First> {
    let rules = RuleSet::standard();
    let flask = Flask::new(&row.molecules, &row.reagents);
    let options = PredictOptions {
        min_share: Share::ZERO,
    };
    let predicted = predict(&flask, rules, options);
    let first = predicted.first_product()?;
    let is_product = first.has_product(&row.product);
    let is_other = predicted
        .products()
        .filter(|product| product.competition == first.competition)
        .any(|product| product.has_product(&row.product));
    let is_step = !is_other && is_first_step(row, first, rules);
    Some(First {
        rule: first.rule,
        share: first.share.value(),
        is_listed: is_other || is_step,
        is_right: is_product || is_step,
    })
}

/// The number of listed rows and the number of rows of each rule.
type ListedCounts = BTreeMap<&'static str, (usize, usize)>;

/// Returns the counts of the rules of `found`.
fn listed_counts(found: &[First]) -> ListedCounts {
    found.iter().fold(BTreeMap::new(), |mut counts, first| {
        let (k, n): &mut (usize, usize) = counts.entry(first.rule).or_default();
        *k += usize::from(first.is_listed);
        *n += 1;
        counts
    })
}

/// Returns the listed fraction `(k + 10·mean) / (n + 10)` of a rule.
fn listed_value((k, n): (usize, usize), mean: f64) -> f64 {
    (k as f64 + PRIOR_ROWS * mean) / (n as f64 + PRIOR_ROWS)
}

/// Returns the line of `rule` in the listed block of `uspto_fit.txt`: the
/// rule, `(k + 10·mean) / (n + 10)`, `k` and `n`.
fn listed_line(rule: &str, (k, n): (usize, usize), mean: f64) -> String {
    let value = listed_value((k, n), mean);
    format!("{rule}\t{value:.2}\t{k}\t{n}")
}

/// Compares the listed fraction of each rule with `uspto_fit.txt`. `n` is
/// the number of rows whose first product is of the rule, and `k` is the
/// number of these rows that are listed. The mean is `Σk / Σn`. The value
/// of a rule is `(k + 10·mean) / (n + 10)`. A rule with few rows, and a
/// generator rule, have no value.
#[test]
#[ignore = "counts the listed rows of the fit file; it takes more than a minute"]
fn the_listed_fraction_of_the_rules() {
    let table = fit_table();
    let (rows, _) = unselected(&table);
    let found: Vec<First> = map_rows(&rows, first_of).into_iter().flatten().collect();
    let counts = listed_counts(&found);
    let (k, n) = counts
        .values()
        .fold((0, 0), |(k, n), (more_k, more_n)| (k + more_k, n + more_n));
    let mean = k as f64 / n as f64;
    let lines: String = counts
        .iter()
        .filter(|&(rule, (_, n))| *n >= FEWEST_ROWS && NamedReaction::by_name(rule).is_some())
        .map(|(rule, counts)| listed_line(rule, *counts, mean) + "\n")
        .collect();
    let text = format!(
        "# The listed fraction of each rule on uspto_fit.tsv: the rule, the fraction,\n\
         # the number of listed rows and the number of rows. The first row is the\n\
         # mean. The ignored test the_listed_fraction_of_the_rules writes this block\n\
         # with MM_BLESS=1.\n\
         mean\t{mean:.2}\t{k}\t{n}\n{lines}"
    );
    println!("{text}");
    assert_block(Block::Listed, &text);
}

/// Returns `true` if the reagents of `row` meet the needs of the rule `name`
/// and its forward template gives an outcome from the molecules of `row`. The
/// rule gives no prediction of another row.
fn matches(row: &Unselected<'_>, name: &str) -> bool {
    let template = RuleSet::standard()
        .by_name(name)
        .and_then(Rule::as_template)
        .unwrap_or_else(|| panic!("no template rule {name}"));
    let roles: Vec<ReagentRole> = row
        .reagents
        .iter()
        .flat_map(|molecule| reagent(molecule).roles().to_vec())
        .collect();
    let molecules: Vec<_> = row.molecules.iter().collect();
    template.requires().met_by(&roles, &Conditions::default())
        && template
            .forward()
            .run_unordered(&molecules)
            .next()
            .is_some()
}

/// Returns the names of the rules of the environment variable `MM_RULES`,
/// which separates them by commas.
fn named_rules() -> Vec<String> {
    std::env::var("MM_RULES")
        .expect("MM_RULES has the names of the rules")
        .split(',')
        .map(str::to_owned)
        .collect()
}

/// Returns the text of the file with the path in the environment variable
/// `MM_ROWS`, or of `default` if the variable is not set. The file has the
/// columns of `uspto_fit.tsv`. Use a large sample of `uspto_sample.py` with a
/// new seed to measure a rule that has few rows in the files of this crate.
fn rows_table(default: impl FnOnce() -> String) -> String {
    std::env::var_os("MM_ROWS").map_or_else(default, |path| {
        std::fs::read_to_string(&path)
            .unwrap_or_else(|e| panic!("{}: {e}", std::path::Path::new(&path).display()))
    })
}

/// Returns the rows of `table` that the template of one of the rules `names`
/// matches.
fn matched_rows<'a>(table: &'a str, names: &[String]) -> Vec<Unselected<'a>> {
    let (rows, _) = unselected(table);
    let matched = map_rows(&rows, |row| names.iter().any(|name| matches(row, name)));
    rows.into_iter()
        .zip(matched)
        .filter_map(|(row, matched)| matched.then_some(row))
        .collect()
}

/// Prints the right claims (with the first steps) and the claims with and
/// without the rules of `MM_RULES`, on the rows of `uspto_heldout.tsv` that
/// the template of such a rule matches. No other row can change if a rule is
/// added. The differences are therefore the effect of the rules on the whole
/// file. It prints only counts, because the rows of this file are not read.
/// `MM_ROWS` replaces the file ([`rows_table`]).
#[test]
#[ignore = "prints the effect of the rules of MM_RULES on the held-out file"]
fn the_effect_of_some_rules_on_the_held_out_sample() {
    let names = named_rules();
    let table = rows_table(|| HELDOUT.to_owned());
    let rows = matched_rows(&table, &names);
    let without: RuleSet = RuleSet::standard()
        .iter()
        .filter(|rule| !names.iter().any(|name| name == rule.name()))
        .cloned()
        .collect();
    [("without", &without), ("with", RuleSet::standard())]
        .into_iter()
        .for_each(|(name, rules)| {
            let claims = classify_all(&rows, rules);
            let count = |wanted: fn(&Claim) -> bool| claims.iter().filter(|c| wanted(c)).count();
            let wrong = count(|claim| matches!(claim, Claim::Wrong(_)));
            let all = count(|claim| !matches!(claim, Claim::None));
            println!("{name}\t{} right of {all} claims", all - wrong);
        });
}

/// Prints the line of [`the_listed_fraction_of_the_rules`] for each rule
/// that the environment variable `MM_RULES` names, separated by commas. It
/// runs only the rows that the template of such a rule matches, because no
/// other row has a first product of the rule. The mean is the value of
/// `uspto_fit.txt`. Use it to give a new rule its value before the fractions of
/// all the rules are calculated again. Each line also has the number of right
/// claims (with the first steps) and the number of claims of the rule, if it
/// has the listed fraction of the line. `MM_ROWS` replaces the file
/// ([`rows_table`]).
#[test]
#[ignore = "prints the listed fraction of the rules of MM_RULES"]
fn the_listed_fraction_of_some_rules() {
    let names = named_rules();
    let table = rows_table(fit_table);
    let rows = matched_rows(&table, &names);
    let found: Vec<First> = map_rows(&rows, first_of).into_iter().flatten().collect();
    let counts = listed_counts(&found);
    let mean = Probability::MEAN_LISTED.value();
    names.iter().for_each(|name| {
        let count = counts.get(name.as_str()).copied().unwrap_or_default();
        let listed = listed_value(count, mean);
        let claims: Vec<&First> = found
            .iter()
            .filter(|first| first.rule == name)
            .filter(|first| first.share >= Share::AMBIGUOUS.value())
            .filter(|first| listed * first.share >= Probability::LEAST_CLAIM.value())
            .collect();
        let right = claims.iter().filter(|first| first.is_right).count();
        println!(
            "{}\t{right} of {} claims",
            listed_line(name, count, mean),
            claims.len()
        );
    });
}

/// Prints the number of rows that each draft template covers: the template
/// gives the recorded product from the molecules of the row. The environment
/// variable `MM_TEMPLATES` has the path of a file with the format of
/// `templates.tsv`. For `uspto_fit.tsv`, it prints only the count. For
/// `uspto_unselected.tsv`, it also prints the identifiers. A new rule needs
/// [`FEWEST_ROWS`] rows of `uspto_fit.tsv`.
#[test]
#[ignore = "prints the rows that the templates of MM_TEMPLATES cover"]
fn the_rows_that_draft_templates_cover() {
    let path = std::env::var("MM_TEMPLATES").expect("MM_TEMPLATES has the path of the templates");
    let drafts = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let drafts: Vec<(&str, Transform)> = common::rows(&drafts)
        .map(|row| {
            let [name, forward] = row[..] else {
                panic!("not two columns: {row:?}")
            };
            let transform = Transform::parse(forward).unwrap_or_else(|e| panic!("{name}: {e}"));
            (name, transform)
        })
        .collect();
    let covered = |table: &str| -> Vec<(String, Vec<bool>)> {
        let (rows, _) = unselected(table);
        map_rows(&rows, |row| {
            let molecules: Vec<_> = row.molecules.iter().collect();
            let product = common::flat(&row.product);
            let covers = drafts
                .iter()
                .map(|(_, forward)| {
                    forward.run_unordered(&molecules).any(|outcome| {
                        outcome
                            .reaction()
                            .products()
                            .iter()
                            .any(|species| common::flat(species.molecule()) == product)
                    })
                })
                .collect();
            (row.id.to_owned(), covers)
        })
    };
    let fit = covered(&fit_table());
    let first = covered(UNSELECTED);
    println!("fit\tfirst\ttemplate");
    drafts.iter().enumerate().for_each(|(index, (name, _))| {
        let ids: Vec<&str> = first
            .iter()
            .filter(|(_, covers)| covers[index])
            .map(|(id, _)| id.as_str())
            .collect();
        let rows = fit.iter().filter(|(_, covers)| covers[index]).count();
        println!("{rows}\t{}\t{name}\t{}", ids.len(), ids.join(" "));
    });
}

#[test]
fn the_fitted_rates_are_equal_to_the_fit_file() {
    let fitted: BTreeMap<&str, f64> = common::rows(block(FIT, Block::Rates))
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

/// 4000 reactions that no fit and no rule uses. Do not read its rows: use
/// only its counts. `tests/uspto.rs` describes the file.
const HELDOUT: &str = include_str!("data/uspto_heldout.tsv");

/// The number of bins of the calibration. All have the same width.
const BINS: usize = 5;

/// Returns the listed fraction of each rule in `uspto_fit.txt`.
fn listed_fractions() -> BTreeMap<&'static str, f64> {
    [Block::Listed, Block::Sample]
        .into_iter()
        .flat_map(|part| common::rows(block(FIT, part)))
        .map(|row| {
            let [rule, fraction, _listed, _rows] = row[..] else {
                panic!("not four columns: {row:?}")
            };
            (rule, fraction.parse().expect("each fraction is a number"))
        })
        .collect()
}

/// Returns the probability of the first product of `row`
/// ([`Predicted::probability`](mm_predict::Predicted::probability)), and
/// whether that product is right: it has the recorded product, or it is a
/// first step. Returns `None` if the flask has no product or the product has
/// no probability.
fn stated(row: &Unselected<'_>) -> Option<(f64, bool)> {
    let rules = RuleSet::standard();
    let flask = Flask::new(&row.molecules, &row.reagents);
    let options = PredictOptions {
        min_share: Share::ZERO,
    };
    let predicted = predict(&flask, rules, options);
    let first = predicted.first_product()?;
    let probability = predicted.probability(first)?;
    let is_right = first.has_product(&row.product) || is_first_step(row, first, rules);
    Some((probability.value(), is_right))
}

/// Compares the probability of the first products of the held-out file with
/// the fraction of them that is right, in each bin of the probability.
#[test]
fn the_probability_is_calibrated_on_the_held_out_sample() {
    let (rows, _) = unselected(HELDOUT);
    let stated: Vec<(f64, bool)> = map_rows(&rows, stated).into_iter().flatten().collect();
    let lines: String = (0..BINS)
        .map(|bin| {
            let part: Vec<&(f64, bool)> = stated
                .iter()
                .filter(|(p, _)| ((p * BINS as f64) as usize).min(BINS - 1) == bin)
                .collect();
            let bounds = [bin, bin + 1].map(|edge| edge as f64 / BINS as f64);
            let count = part.len();
            if count == 0 {
                return format!("{:.1}-{:.1}\t0\t-\t-\n", bounds[0], bounds[1]);
            }
            let mean = part.iter().map(|(p, _)| p).sum::<f64>() / count as f64;
            let right = part.iter().filter(|(_, right)| *right).count() as f64 / count as f64;
            format!(
                "{:.1}-{:.1}\t{count}\t{mean:.3}\t{right:.3}\n",
                bounds[0], bounds[1]
            )
        })
        .collect();
    common::assert_snapshot(
        "uspto_heldout_calibration.txt",
        &format!(
            "# The calibration of the probability of the first product on\n\
             # uspto_heldout.tsv: the bin, the number of rows, the mean probability and\n\
             # the fraction of right rows. MM_BLESS=1 writes this file.\n{lines}"
        ),
    );
}

#[test]
fn the_listed_probabilities_are_equal_to_the_fit_file() {
    let named: BTreeMap<&str, f64> = NAMED_REACTIONS
        .iter()
        .filter_map(|named| Some((named.name, named.listed?.value())))
        .collect();
    let mut fractions = listed_fractions();
    // The mean is not the value of a rule.
    let mean = fractions.remove("mean").expect("the file has the mean");
    assert_eq!(mean, Probability::MEAN_LISTED.value());
    assert_eq!(named, fractions);
}

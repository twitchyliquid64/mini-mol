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

use common::{Unselected, map_rows, unselected};
use mm_predict::{Flask, PredictOptions, RuleSet, Share, predict};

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

/// Returns the evidence of `row` under the standard rules.
fn evidence<'a>(row: &Unselected<'a>) -> Evidence<'a> {
    let flask = Flask::new(&row.molecules, &row.reagents);
    let options = PredictOptions {
        min_share: Share::ZERO,
    };
    let predicted = predict(&flask, RuleSet::standard(), options);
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
        let found = map_rows(&rows, evidence);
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

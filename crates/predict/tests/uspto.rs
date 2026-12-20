//! Validation on a sample of the USPTO reactions of Lowe:
//! `tests/data/uspto.tsv`, selected by `tests/data/uspto_sample.py`.
//!
//! Each row is a reaction from a patent that a forward rule can give. The
//! mapped reactants are the molecules of the flask. The other reactants and
//! the agents are the reagents.
//!
//! The test measures two things separately:
//!
//! - Whether the recorded reagents meet the [`Requirements`] of the rule
//!   of the row. Patents often omit a reagent (the hydrogen of a
//!   hydrogenation, the base of an alkylation), or write it in a form that
//!   [`mm_react::reagent`] does not recognise.
//! - The rank of the recorded product. If the recorded reagents do not
//!   meet the requirements, the flask also gets the usual reagents of the
//!   rule, so that the rank measures the scores and not the reagents. The
//!   rank is the position of the first prediction that has the recorded
//!   product. Products are compared with no stereo, because the rules do
//!   not predict stereoselectivity and the script selects the rows with no
//!   stereo.
//!
//! The test fails if one of the three counts decreases, or if the rows
//! that do not have rank 1 differ from [`MISSES`].
//!
//! The rules select the rows of that sample, so its counts do not measure
//! how many reactions the rules cover. `tests/data/uspto_unselected.tsv`
//! has 1000 reactions that the script takes with no use of the rules. The
//! last test measures the coverage on them: see [`Coverage`].
//!
//! [`Requirements`]: mm_predict::Requirements

use std::collections::BTreeMap;

use mm_core::CheckedMolecule;
use mm_parse::smiles;
use mm_predict::{
    Condition, Flask, NAMED_REACTIONS, PredictOptions, Prediction, RuleSet, Share, predict,
};
use mm_react::{ReagentRole, reagent};

const SAMPLE: &str = include_str!("data/uspto.tsv");
const SCRIPT: &str = include_str!("data/uspto_sample.py");

/// The number of rows in which the recorded reagents meet the
/// requirements of the rule. Increase it when the reagents improve. A rule
/// that needs a new reagent lowers it: most rows record no coupling agent
/// and no catalyst.
const RECOGNISED: usize = 315;

/// The number of rows in which the first prediction has the recorded
/// product. Increase it when the rules improve.
const TOP_1: usize = 573;

/// The number of rows in which one of the first three predictions has
/// the recorded product. Increase it when the rules improve.
const TOP_3: usize = 606;

/// The rows in which the first prediction does not have the recorded
/// product: the identifier and the reason.
const MISSES: &[(&str, &str)] = &[
    (
        "US09260414B2:1727694",
        "Pd and the carbonate also enable the Buchwald–Hartwig amination of the aniline; the cross-couplings have only the halogen term, so they tie",
    ),
    (
        "US08987295B2:1597431",
        "the HCl of the work-up enables the Boc deprotection, which ties with the ester hydrolysis: both have no rate model",
    ),
    (
        "US05811431:418682",
        "the HCl of the work-up enables the Boc deprotection, which ties with the ester hydrolysis: both have no rate model",
    ),
    (
        "US09226500B2:1712742",
        "the HCl of EDC hydrochloride enables the Boc deprotection, which has no terms and the score 0",
    ),
    (
        "US07371860B2:837236",
        "the record has the primary amine; the model prefers the secondary amine",
    ),
    (
        "US07393848B2:843788",
        "two bromines on one heteroarene; the halogen term does not order two positions of one halogen",
    ),
    (
        "US08227475B2:1212598",
        "two methyl esters; the ester hydrolysis has no terms, so they tie",
    ),
    (
        "US05639772:373998",
        "a hydroxide among the reagents enables the ester hydrolysis, which has no terms and the score 0",
    ),
    (
        "US07064124B2:727917",
        "the aryl acetate is reduced and the quinone is kept; the model reduces a C=O of the quinone",
    ),
    (
        "US07244730B2:796861",
        "a hydroxide among the reagents enables the ester hydrolysis, which has no terms and the score 0 (Pd(OH)2 is written with hydroxide ions)",
    ),
    (
        "US07998956B2:1100782",
        "the benzoate is reduced and the lactam is kept; the model prefers the lactam",
    ),
    (
        "US04886814:203770",
        "diborane reduces the amide and keeps the ester; borane has no hydride role, so the test adds LiAlH4, which reduces both",
    ),
    (
        "US08026370B2:1116607",
        "the amide is reduced and the carboxylic acid is kept; LiAlH4 reduces both",
    ),
    (
        "US06579883B1:608598",
        "the acid is activated with ethyl chloroformate and reduced with NaBH4; no rule for it, so the test adds LiAlH4, which reduces the lactam",
    ),
    (
        "US04510331:130457",
        "the anti-Markovnikov product; the record states no peroxide",
    ),
    (
        "US04668739:161056",
        "a radical addition with benzoyl peroxide gives the anti-Markovnikov product; no rule for it",
    ),
    (
        "US05006570:229365",
        "the anti-Markovnikov product; the record states no peroxide",
    ),
    (
        "US08785460B2:1488801",
        "the record has the secondary alcohol of an N-allyl group; the model has the primary alcohol",
    ),
    (
        "US09040538B2:1619825",
        "the record has the secondary alcohol of a vinyl thiazole (Markovnikov)",
    ),
    (
        "US03944672:3548",
        "the record has the indole ring; the directing model prefers the phenyl ring, and the record is not in the first three",
    ),
    (
        "US06774126B2:656641",
        "a primary bromide with two groups on the next carbon and ethoxide: the model prefers the E2 elimination, as for isobutyl bromide",
    ),
    (
        "US05955487:447631",
        "a 2-arylbenzofuran reacts at C3; the model gives C4 almost the same score",
    ),
    (
        "US04165372:58772",
        "isovanillin: the record has the position between the OH and the CHO; the model prefers the position ortho to the OMe",
    ),
    (
        "US04709095:168186",
        "the record has the hindered position ortho to the OH; the model prefers the other ortho position",
    ),
    (
        "US05627196:369879",
        "benzothiophene reacts at C3; the model prefers C2",
    ),
    (
        "US06150388:491953",
        "the record has the ortho product of a trifluoroacetanilide; the model prefers para",
    ),
    (
        "US08809368B2:1498877",
        "4-methoxyacetanilide: the two positions have nearly equal shares (0.51 and 0.49)",
    ),
    (
        "US04728662:171503",
        "the record has the fluorophenyl ring; the model prefers the benzisoxazole ring",
    ),
    (
        "US04766133:179054",
        "a pyridine N-oxide reacts at C4; the model has no term for the N-oxide",
    ),
    (
        "US05003103:228625",
        "3,4-difluorobenzoic acid: the record has the position ortho to the COOH; the model prefers the position meta to it",
    ),
    (
        "US05726126:400479",
        "the record has the position ortho to the fluorine; the model treats the N-aryl uracil as an activating group",
    ),
    (
        "US07173038B1:768805",
        "the record has the position ortho to the ester; the model prefers the position ortho to the alkoxy group",
    ),
    (
        "US09145375B2:1672587",
        "two positions with nearly equal shares (0.54 and 0.47)",
    ),
    (
        "US08492390B2:1344895",
        "azide is a weak base; the E2 base term uses the nucleophile score, not the basicity",
    ),
];

/// One reaction of the sample.
struct Row<'a> {
    id: &'a str,
    rule: &'a str,
    molecules: Vec<CheckedMolecule>,
    /// The recorded reagents, and the usual reagents of the rule if the
    /// recorded reagents do not meet its requirements.
    reagents: Vec<CheckedMolecule>,
    /// Whether the recorded reagents meet the requirements of the rule.
    recognised: bool,
    /// The conditions that the rule needs. A patent records the heating
    /// or the light only in its text, so the flask has them.
    conditions: &'static [Condition],
    product: String,
}

fn molecules<'a>(column: &'a str) -> impl Iterator<Item = CheckedMolecule> + 'a {
    column
        .split(' ')
        .filter(|part| *part != "-")
        .map(|part| smiles::molecule(part).unwrap_or_else(|e| panic!("{part}: {e}")))
}

fn rows() -> Vec<Row<'static>> {
    SAMPLE
        .lines()
        .filter(|line| !line.starts_with('#') && !line.is_empty())
        .map(|line| {
            let [id, rule, inputs, reagents, product] = line.split('\t').collect::<Vec<_>>()[..]
            else {
                panic!("not five columns: {line}")
            };
            let named = NAMED_REACTIONS
                .iter()
                .find(|named| named.name == rule)
                .unwrap_or_else(|| panic!("no rule {rule}"));
            let recorded: Vec<CheckedMolecule> = molecules(reagents).collect();
            let roles: Vec<ReagentRole> = recorded
                .iter()
                .flat_map(|molecule| reagent(molecule).roles().to_vec())
                .collect();
            let conditions = named.needs_conditions;
            let recognised = named.rule().requires().unmet_needs(&roles).next().is_none();
            let usual = named
                .reagents
                .iter()
                .filter(|_| !recognised)
                .filter_map(|usual| usual.smiles)
                .map(|usual| smiles::molecule(usual).unwrap());
            Row {
                id,
                rule,
                molecules: molecules(inputs).collect(),
                reagents: recorded.into_iter().chain(usual).collect(),
                recognised,
                conditions,
                product: flat(&smiles::molecule(product).unwrap()),
            }
        })
        .collect()
}

/// Returns the canonical SMILES of `molecule` with no stereo.
fn flat(molecule: &CheckedMolecule) -> String {
    smiles::write_canonical(&molecule.without_stereo(|_| true, |_| true))
}

/// Returns the predictions of the flask of `row`, with no smallest share.
fn predictions(row: &Row<'_>, rules: &RuleSet) -> Vec<Prediction> {
    let flask = Flask::new(&row.molecules, &row.reagents).meeting(row.conditions.iter().copied());
    predict(
        &flask,
        rules,
        PredictOptions {
            min_share: Share::ZERO,
        },
    )
    .predictions
}

/// Returns the position, from 1, of the first prediction that has
/// `product`, or `None`.
fn rank(predictions: &[Prediction], product: &str) -> Option<usize> {
    predictions
        .iter()
        .position(|p| {
            p.reaction
                .products()
                .iter()
                .any(|s| flat(s.molecule()) == product)
        })
        .map(|index| index + 1)
}

#[test]
fn the_script_has_the_forward_template_of_each_rule() {
    let lines = SCRIPT
        .lines()
        .filter(|line| line.starts_with("    (\"") && line.contains("\", r\""))
        .count();
    assert_eq!(lines, NAMED_REACTIONS.len());
    NAMED_REACTIONS.iter().for_each(|named| {
        let line = format!("    (\"{}\", r\"{}\"),", named.name, named.forward);
        assert!(SCRIPT.contains(&line), "not in the script: {line}");
    });
}

#[test]
fn the_accuracy_on_the_sample_does_not_decrease() {
    let rules = RuleSet::standard();
    let rows = rows();
    let ranks: Vec<(&Row<'_>, Option<usize>)> = rows
        .iter()
        .map(|row| (row, rank(&predictions(row, rules), &row.product)))
        .collect();

    // For each rule: the number of rows, of rows with rank 1, and of rows
    // with recognised reagents.
    let mut by_rule: BTreeMap<&str, (usize, usize, usize)> = BTreeMap::new();
    ranks.iter().for_each(|(row, rank)| {
        let entry = by_rule.entry(row.rule).or_default();
        entry.0 += 1;
        entry.1 += usize::from(*rank == Some(1));
        entry.2 += usize::from(row.recognised);
    });
    let summary: String = by_rule
        .iter()
        .map(|(rule, (rows, first, recognised))| {
            format!("{rule}: {first} of {rows} first, {recognised} recognised\n")
        })
        .collect();

    let top_1 = ranks.iter().filter(|(_, rank)| *rank == Some(1)).count();
    let top_3 = ranks
        .iter()
        .filter(|(_, rank)| rank.is_some_and(|rank| rank <= 3))
        .count();
    let recognised = rows.iter().filter(|row| row.recognised).count();
    let below_3: Vec<String> = ranks
        .iter()
        .filter(|(_, rank)| rank.is_none_or(|rank| rank > 3))
        .map(|(row, rank)| format!("{} {} rank {rank:?}", row.id, row.rule))
        .collect();
    println!(
        "{} rows; recognised {recognised}, top-1 {top_1}, top-3 {top_3}\n{summary}\nnot in the first three: {below_3:?}",
        rows.len()
    );

    let unlisted: Vec<String> = ranks
        .iter()
        .filter(|(row, rank)| *rank != Some(1) && !MISSES.iter().any(|(id, _)| *id == row.id))
        .map(|(row, rank)| {
            let found = predictions(row, rules)
                .iter()
                .take(3)
                .map(|p| {
                    let products: Vec<String> = p
                        .reaction
                        .products()
                        .iter()
                        .map(|s| smiles::write_canonical(s.molecule()))
                        .collect();
                    format!("  {:.3} {} {}", p.share, p.rule, products.join("."))
                })
                .collect::<Vec<_>>()
                .join("\n");
            let reagents: Vec<String> = row.reagents.iter().map(smiles::write_canonical).collect();
            format!(
                "{} {} rank {rank:?}, wanted {}\n  reagents {}\n{found}",
                row.id,
                row.rule,
                row.product,
                reagents.join(" ")
            )
        })
        .collect();
    let fixed: Vec<&str> = MISSES
        .iter()
        .filter(|(id, _)| {
            ranks
                .iter()
                .any(|(row, rank)| row.id == *id && *rank == Some(1))
        })
        .map(|(id, _)| *id)
        .collect();
    let unknown: Vec<&str> = MISSES
        .iter()
        .filter(|(id, _)| !rows.iter().any(|row| row.id == *id))
        .map(|(id, _)| *id)
        .collect();
    let problems: Vec<String> = [
        (!unlisted.is_empty()).then(|| format!("misses not in MISSES:\n{}", unlisted.join("\n"))),
        (!fixed.is_empty()).then(|| format!("rows in MISSES now have rank 1: {fixed:?}")),
        (!unknown.is_empty()).then(|| format!("rows in MISSES not in the sample: {unknown:?}")),
    ]
    .into_iter()
    .flatten()
    .collect();
    assert!(problems.is_empty(), "{}", problems.join("\n\n"));
    assert!(
        recognised >= RECOGNISED,
        "recognised decreased: {recognised} < {RECOGNISED}"
    );
    assert!(top_1 >= TOP_1, "top-1 decreased: {top_1} < {TOP_1}");
    assert!(top_3 >= TOP_3, "top-3 decreased: {top_3} < {TOP_3}");
}

const UNSELECTED: &str = include_str!("data/uspto_unselected.tsv");

/// The counts of [`UNSELECTED`], the 1000 reactions that no rule selects.
/// Each count is a number of rows. Increase a count when the rules
/// improve. The test fails if a count differs.
#[derive(Debug, PartialEq, Eq)]
struct Coverage {
    /// The rows in which `mm-parse` reads each molecule.
    read: usize,
    /// The rows in which the forward template of a rule gives the
    /// recorded product from the mapped reactants.
    covered: usize,
    /// The rows in which a prediction has the recorded product. The flask
    /// has only the recorded reagents.
    predicted: usize,
    /// The rows in which the first prediction has the recorded product.
    /// The flask has only the recorded reagents.
    first: usize,
    /// The rows in which the first prediction has the recorded product,
    /// if the flask also gets the usual reagents of a rule that covers the
    /// row. This is the measure of [`TOP_1`].
    first_with_usual_reagents: usize,
    /// As `first_with_usual_reagents`, for one of the first three
    /// predictions.
    first_three_with_usual_reagents: usize,
}

const COVERAGE: Coverage = Coverage {
    read: 1000,
    covered: 328,
    predicted: 205,
    first: 194,
    first_with_usual_reagents: 311,
    first_three_with_usual_reagents: 326,
};

/// The result of one row of [`UNSELECTED`]: the names of the rules that
/// cover it, the rank with the recorded reagents, and the best rank with
/// the usual reagents of a rule.
type Covered = (Vec<&'static str>, Option<usize>, Option<usize>);

/// One reaction of [`UNSELECTED`] that `mm-parse` reads.
struct Unselected {
    molecules: Vec<CheckedMolecule>,
    reagents: Vec<CheckedMolecule>,
    product: String,
}

/// Returns the molecules of a column, or `None` if one is not valid.
fn read(column: &str) -> Option<Vec<CheckedMolecule>> {
    column
        .split(' ')
        .filter(|part| *part != "-")
        // A molecule that `mm-parse` does not read is counted, not reported:
        // `Coverage::read` has the number of rows without one.
        .map(|part| smiles::molecule(part).ok())
        .collect()
}

/// Returns the named reactions whose forward template gives the product
/// of `row` from its molecules.
fn covering(row: &Unselected) -> Vec<&'static mm_predict::NamedReaction> {
    let molecules: Vec<&CheckedMolecule> = row.molecules.iter().collect();
    NAMED_REACTIONS
        .iter()
        .filter(|named| {
            named
                .rule()
                .forward()
                .run_unordered(&molecules)
                .any(|outcome| {
                    outcome
                        .reaction()
                        .products()
                        .iter()
                        .any(|species| flat(species.molecule()) == row.product)
                })
        })
        .collect()
}

/// Returns the rank of the product of `row` in a flask with the recorded
/// reagents, the reagents `usual` and the conditions `conditions`.
fn rank_with(
    row: &Unselected,
    usual: &[CheckedMolecule],
    conditions: &[Condition],
    rules: &RuleSet,
) -> Option<usize> {
    let reagents: Vec<&CheckedMolecule> = row.reagents.iter().chain(usual).collect();
    let flask = Flask::new(&row.molecules, reagents).meeting(conditions.iter().copied());
    let options = PredictOptions {
        min_share: Share::ZERO,
    };
    rank(&predict(&flask, rules, options).predictions, &row.product)
}

#[test]
fn the_rules_cover_a_part_of_the_reactions_that_no_rule_selects() {
    let rules = RuleSet::standard();
    let lines: Vec<&str> = UNSELECTED
        .lines()
        .filter(|line| !line.starts_with('#') && !line.is_empty())
        .collect();
    assert_eq!(lines.len(), 1000);
    let rows: Vec<Unselected> = lines
        .iter()
        .filter_map(|line| {
            let [_id, _rule, inputs, reagents, product] = line.split('\t').collect::<Vec<_>>()[..]
            else {
                panic!("not five columns: {line}")
            };
            Some(Unselected {
                molecules: read(inputs)?,
                reagents: read(reagents)?,
                product: flat(&smiles::molecule(product).ok()?),
            })
        })
        .collect();
    let results: Vec<Covered> = rows
        .iter()
        .map(|row| {
            let covering = covering(row);
            let recorded = covering
                .iter()
                .filter_map(|named| rank_with(row, &[], named.needs_conditions, rules))
                .min();
            let usual = covering
                .iter()
                .filter_map(|named| {
                    let usual: Vec<CheckedMolecule> = named
                        .reagents
                        .iter()
                        .filter_map(|usual| usual.smiles)
                        .map(|usual| smiles::molecule(usual).unwrap())
                        .collect();
                    rank_with(row, &usual, named.needs_conditions, rules)
                })
                .min();
            let names = covering.iter().map(|named| named.name).collect();
            (names, recorded, recorded.into_iter().chain(usual).min())
        })
        .collect();
    let count =
        |wanted: &dyn Fn(&Covered) -> bool| results.iter().filter(|result| wanted(result)).count();
    let found = Coverage {
        read: rows.len(),
        covered: count(&|(names, _, _)| !names.is_empty()),
        predicted: count(&|(_, recorded, _)| recorded.is_some()),
        first: count(&|(_, recorded, _)| *recorded == Some(1)),
        first_with_usual_reagents: count(&|(_, _, usual)| *usual == Some(1)),
        first_three_with_usual_reagents: count(&|(_, _, usual)| usual.is_some_and(|r| r <= 3)),
    };
    // The number of rows that each rule is the first to cover.
    let by_rule: BTreeMap<&str, usize> = results
        .iter()
        .filter_map(|(names, _, _)| names.first())
        .fold(BTreeMap::new(), |mut counts, name| {
            *counts.entry(*name).or_default() += 1;
            counts
        });
    by_rule
        .iter()
        .for_each(|(name, rows)| println!("{rows:4}  {name}"));
    println!("{found:#?}");
    assert_eq!(found, COVERAGE);
}

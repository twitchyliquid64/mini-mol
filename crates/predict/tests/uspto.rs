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

mod common;

use std::collections::BTreeMap;

use common::{flat, molecule, molecules, rows};
use mm_core::CheckedMolecule;
use mm_parse::smiles;
use mm_predict::{
    Condition, Flask, NAMED_REACTIONS, PredictOptions, Prediction, RuleSet, Share, predict,
};
use mm_react::{ReagentRole, reagent};

const SAMPLE: &str = include_str!("data/uspto.tsv");

/// The number of rows in which the recorded reagents meet the
/// requirements of the rule. Increase it when the reagents improve. A rule
/// that needs a new reagent lowers it: most rows record no coupling agent
/// and no catalyst.
const RECOGNISED: usize = 355;

/// The number of rows in which the first prediction has the recorded
/// product. Increase it when the rules improve.
const TOP_1: usize = 572;

/// The number of rows in which one of the first three predictions has
/// the recorded product. Increase it when the rules improve.
const TOP_3: usize = 606;

/// The rows in which the first prediction does not have the recorded
/// product: the identifier and the reason.
const MISSES: &[(&str, &str)] = &[
    (
        "US04966904:220856",
        "the record writes sodium borohydride as borane and sodium; borane is a strong hydride donor, so the reduction of the aldehyde comes first",
    ),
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
    product: CheckedMolecule,
}

fn sample() -> Vec<Row<'static>> {
    rows(SAMPLE)
        .map(|row| {
            let [id, rule, inputs, reagents, product] = row[..] else {
                panic!("not five columns: {row:?}")
            };
            let named = NAMED_REACTIONS
                .iter()
                .find(|named| named.name == rule)
                .unwrap_or_else(|| panic!("no rule {rule}"));
            let recorded = molecules(reagents);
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
                .map(molecule);
            Row {
                id,
                rule,
                molecules: molecules(inputs),
                reagents: recorded.into_iter().chain(usual).collect(),
                recognised,
                conditions,
                product: molecule(product),
            }
        })
        .collect()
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
fn rank(predictions: &[Prediction], product: &CheckedMolecule) -> Option<usize> {
    predictions
        .iter()
        .position(|p| p.has_product(product))
        .map(|index| index + 1)
}

/// Returns the text of `data/templates.tsv`: a comment line, then the name
/// and the forward template of each of the [`NAMED_REACTIONS`], in order,
/// separated by a tab. `uspto_sample.py` reads it.
fn templates() -> String {
    let rows: String = NAMED_REACTIONS
        .iter()
        .map(|named| format!("{}\t{}\n", named.name, named.forward))
        .collect();
    format!(
        "# The forward templates of NAMED_REACTIONS. The test \
         the_template_file_is_equal_to_the_table writes this file with MM_BLESS=1.\n{rows}"
    )
}

/// The path of the template file that `uspto_sample.py` reads.
fn templates_path() -> std::path::PathBuf {
    std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/templates.tsv")
}

#[test]
fn the_template_file_is_equal_to_the_table() {
    let now = templates();
    if std::env::var_os("MM_BLESS").is_some() {
        std::fs::write(templates_path(), now).expect("the template file can be written");
        return;
    }
    let kept = std::fs::read_to_string(templates_path())
        .expect("no template file: run with MM_BLESS=1 to write it");
    assert!(
        kept == now,
        "the templates of NAMED_REACTIONS have changed; MM_BLESS=1 writes the file again"
    );
}

#[test]
fn the_accuracy_on_the_sample_does_not_decrease() {
    let rules = RuleSet::standard();
    let rows = sample();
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
                flat(&row.product),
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
    covered: 401,
    predicted: 297,
    first: 280,
    first_with_usual_reagents: 379,
    first_three_with_usual_reagents: 399,
};

/// The result of one row of [`UNSELECTED`]: the names of the rules that
/// cover it, the rank with the recorded reagents, and the best rank with
/// the usual reagents of a rule.
type Covered = (Vec<&'static str>, Option<usize>, Option<usize>);

/// One reaction of a file of reactions that no rule selects, such as
/// [`UNSELECTED`], that `mm-parse` reads.
struct Unselected<'a> {
    id: &'a str,
    molecules: Vec<CheckedMolecule>,
    reagents: Vec<CheckedMolecule>,
    product: CheckedMolecule,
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
fn covering(row: &Unselected<'_>) -> Vec<&'static mm_predict::NamedReaction> {
    let molecules: Vec<&CheckedMolecule> = row.molecules.iter().collect();
    let product = flat(&row.product);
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
                        .any(|species| flat(species.molecule()) == product)
                })
        })
        .collect()
}

/// Returns the rank of the product of `row` in a flask with the recorded
/// reagents, the reagents `usual` and the conditions `conditions`.
fn rank_with(
    row: &Unselected<'_>,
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

/// Returns the rows of `table` that `mm-parse` reads, and the number of
/// rows of `table`.
fn unselected(table: &str) -> (Vec<Unselected<'_>>, usize) {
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

#[test]
fn the_rules_cover_a_part_of_the_reactions_that_no_rule_selects() {
    let rules = RuleSet::standard();
    let (rows, lines) = unselected(UNSELECTED);
    assert_eq!(lines, 1000);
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
                        .map(molecule)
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

/// The class of the claim of a flask: its first prediction that is not an
/// equilibrium, if the flask is not ambiguous.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Class {
    /// The flask has no prediction, only equilibria, or a first product
    /// with a share below `Share::AMBIGUOUS`.
    None,
    /// The first product is the recorded product.
    Right,
    /// The first product is not the recorded product, but a prediction of
    /// the flask with the main product of the first product added has it.
    /// The record is a longer reaction, and the first product is its first
    /// step.
    FirstStep,
    /// The first product is not the recorded product, and is not a first
    /// step.
    Wrong,
}

/// The number of rows of each [`Class`] in a file of reactions that no rule
/// selects.
#[derive(Debug, Default, PartialEq, Eq)]
struct Precision {
    none: usize,
    right: usize,
    first_step: usize,
    wrong: usize,
}

impl Precision {
    /// Returns the number of right claims divided by the number of claims.
    /// A first step is a right claim.
    fn value(&self) -> f64 {
        let right = self.right + self.first_step;
        right as f64 / (right + self.wrong) as f64
    }
}

/// The precision on [`UNSELECTED`]. The flask has the recorded reagents
/// only, no conditions, and the default options of `predict`. A claim is a
/// row with a prediction. The precision is `(right + first_step) / claims`.
/// Change a count only in a step that changes the predictions, and give
/// the reason in the commit message.
const PRECISION: Precision = Precision {
    none: 656,
    right: 266,
    first_step: 8,
    wrong: 70,
};

/// The rule of the first prediction of each claim on [`UNSELECTED`], with
/// the number of right claims, of first steps and of wrong claims.
const PRECISION_BY_RULE: &[(&str, usize, usize, usize)] = &[
    ("Boc deprotection", 15, 1, 4),
    ("Buchwald–Hartwig amination", 2, 0, 0),
    ("Cbz deprotection", 1, 1, 0),
    ("E2 elimination", 0, 0, 1),
    ("Fischer esterification", 2, 0, 0),
    ("Friedel–Crafts alkylation", 0, 0, 2),
    ("Grignard addition", 2, 0, 2),
    ("Grignard addition to an ester", 0, 2, 0),
    ("N-acylation", 41, 1, 10),
    ("N-alkylation of a pyrrole", 2, 0, 0),
    ("O-acylation", 3, 0, 2),
    ("SN1 substitution", 0, 0, 2),
    ("SN2 substitution", 4, 0, 1),
    ("Steglich esterification", 2, 0, 0),
    ("Suzuki coupling", 3, 0, 2),
    ("Williamson ether synthesis", 18, 0, 3),
    ("addition of HCl", 0, 0, 1),
    ("alkene hydrogenation", 6, 0, 3),
    ("alkyl halide from an alcohol and HX", 0, 0, 1),
    ("alkyl halide from an alcohol and SOCl2 or PX", 1, 0, 1),
    ("amide coupling", 28, 0, 1),
    ("amide reduction", 3, 0, 0),
    ("amine alkylation", 12, 0, 7),
    ("aromatic bromination of an activated ring", 1, 0, 1),
    ("aromatic nitration", 2, 0, 0),
    ("benzyl ester hydrogenolysis", 2, 0, 0),
    ("benzyl ether hydrogenolysis", 1, 0, 0),
    ("carbonyl reduction", 8, 0, 2),
    ("carboxylic acid reduction", 2, 0, 0),
    ("dihydroxylation", 0, 0, 1),
    ("epoxide opening by an amine", 4, 0, 1),
    ("ester hydrolysis", 25, 0, 8),
    ("ester reduction", 4, 1, 0),
    ("halogen addition", 0, 0, 1),
    ("nitro reduction", 9, 1, 2),
    ("nucleophilic aromatic substitution", 27, 0, 5),
    ("nucleophilic aromatic substitution by an alkoxide", 6, 0, 1),
    ("oxidation to a ketone", 2, 0, 0),
    ("oxidation to an aldehyde", 2, 0, 0),
    ("reductive amination", 5, 0, 0),
    ("sulfonamide formation", 13, 0, 2),
    ("urea from an isocyanate", 8, 1, 3),
];

/// 4000 reactions that no rule selects, with a different seed from
/// [`UNSELECTED`] and with no row of [`UNSELECTED`] or of [`SAMPLE`]. Change
/// a rule only from the wrong rows of [`UNSELECTED`]. Do not read the rows
/// of this file: use only its counts, so that they measure the rules on
/// reactions that did not shape them.
const HELDOUT: &str = include_str!("data/uspto_heldout.tsv");

/// The precision on [`HELDOUT`], as [`PRECISION`] on [`UNSELECTED`].
const PRECISION_HELDOUT: Precision = Precision {
    none: 2617,
    right: 1036,
    first_step: 36,
    wrong: 309,
};

/// The result of one row: its class, and the first prediction if there is
/// one.
type Classified = (Class, Option<Prediction>);

/// Returns the class of the claim of `row`
/// ([`Predicted::claim`](mm_predict::Predicted::claim)), and that
/// prediction. An equilibrium and an ambiguous flask make no claim.
fn classify(row: &Unselected<'_>, rules: &RuleSet) -> Classified {
    let flask = Flask::new(&row.molecules, &row.reagents);
    let first = predict(&flask, rules, PredictOptions::default())
        .claim()
        .cloned();
    let class = match &first {
        None => Class::None,
        Some(first) if first.has_product(&row.product) => Class::Right,
        Some(first) if is_first_step(row, first, rules) => Class::FirstStep,
        Some(_) => Class::Wrong,
    };
    (class, first)
}

/// Returns `true` if a prediction of the flask of `row`, with the main
/// product of `first` added to the molecules, has the recorded product.
/// The main product is the first product of the reaction.
fn is_first_step(row: &Unselected<'_>, first: &Prediction, rules: &RuleSet) -> bool {
    let main = first.reaction.products()[0].molecule();
    let molecules: Vec<&CheckedMolecule> = row.molecules.iter().chain([main]).collect();
    let flask = Flask::new(molecules, &row.reagents);
    predict(&flask, rules, PredictOptions::default())
        .predictions
        .iter()
        .any(|prediction| prediction.has_product(&row.product))
}

/// Returns the class of each of `rows` under `rules`. The rows are divided
/// among the threads of the machine, because a large file takes more than a
/// minute on one thread.
fn classify_all(rows: &[Unselected<'_>], rules: &RuleSet) -> Vec<Classified> {
    let threads = std::thread::available_parallelism().map_or(1, |n| n.get());
    let chunk = rows.len().div_ceil(threads).max(1);
    std::thread::scope(|scope| {
        let handles: Vec<_> = rows
            .chunks(chunk)
            .map(|part| {
                scope.spawn(move || {
                    part.iter()
                        .map(|row| classify(row, rules))
                        .collect::<Vec<_>>()
                })
            })
            .collect();
        handles
            .into_iter()
            .flat_map(|handle| handle.join().expect("a thread of the test does not panic"))
            .collect()
    })
}

/// The rows of a file of reactions that no rule selects, each with its
/// class.
struct Measured<'a> {
    /// The number of rows of the file, with the rows that `mm-parse` does
    /// not read.
    lines: usize,
    rows: Vec<Unselected<'a>>,
    classes: Vec<Classified>,
}

impl Measured<'_> {
    /// Returns the classes of the rows of `table` under the standard rules.
    fn of(table: &str) -> Measured<'_> {
        let (rows, lines) = unselected(table);
        let classes = classify_all(&rows, RuleSet::standard());
        Measured {
            lines,
            rows,
            classes,
        }
    }

    /// Returns the number of rows of each class.
    fn precision(&self) -> Precision {
        let count = |wanted: Class| {
            self.classes
                .iter()
                .filter(|(class, _)| *class == wanted)
                .count()
        };
        Precision {
            none: count(Class::None),
            right: count(Class::Right),
            first_step: count(Class::FirstStep),
            wrong: count(Class::Wrong),
        }
    }

    /// Returns the rule of each first prediction, with the number of right
    /// claims, of first steps and of wrong claims, in the order of the rule
    /// names.
    fn by_rule(&self) -> Vec<(&'static str, usize, usize, usize)> {
        self.classes
            .iter()
            .filter_map(|(class, first)| first.as_ref().map(|first| (*class, first.rule)))
            .fold(BTreeMap::new(), |mut counts, (class, rule)| {
                let entry: &mut (usize, usize, usize) = counts.entry(rule).or_default();
                match class {
                    Class::Right => entry.0 += 1,
                    Class::FirstStep => entry.1 += 1,
                    Class::Wrong => entry.2 += 1,
                    Class::None => {}
                }
                counts
            })
            .into_iter()
            .map(|(rule, (right, first_step, wrong))| (rule, right, first_step, wrong))
            .collect()
    }

    /// Prints the totals and the counts of each rule.
    fn report(&self, name: &str) {
        let precision = self.precision();
        println!(
            "{name}: {} rows, {} read; {precision:?}; precision {:.3}",
            self.lines,
            self.rows.len(),
            precision.value()
        );
        println!("right  first  wrong  rule");
        self.by_rule()
            .iter()
            .for_each(|(rule, right, first_step, wrong)| {
                println!("{right:5}  {first_step:5}  {wrong:5}  {rule}");
            });
    }

    /// Prints each wrong row: the identifier, the recorded product, the
    /// molecules, the reagents and the first product.
    fn print_wrong(&self) {
        self.rows
            .iter()
            .zip(&self.classes)
            .filter(|(_, (class, _))| *class == Class::Wrong)
            .for_each(|(row, (_, first))| {
                let smiles = |list: &[CheckedMolecule]| {
                    list.iter()
                        .map(smiles::write_canonical)
                        .collect::<Vec<_>>()
                        .join(" ")
                };
                println!(
                    "wrong {} wanted {}\n  molecules {}\n  reagents {}\n  {}",
                    row.id,
                    flat(&row.product),
                    smiles(&row.molecules),
                    smiles(&row.reagents),
                    common::describe(first)
                );
            });
    }
}

#[test]
fn the_precision_of_the_first_prediction_does_not_change() {
    let measured = Measured::of(UNSELECTED);
    measured.print_wrong();
    measured.report("uspto_unselected.tsv");
    assert_eq!(measured.precision(), PRECISION);
    assert_eq!(measured.by_rule(), PRECISION_BY_RULE);
}

#[test]
fn the_precision_on_the_held_out_sample_does_not_change() {
    let measured = Measured::of(HELDOUT);
    assert_eq!(measured.lines, 4000);
    measured.report("uspto_heldout.tsv");
    assert_eq!(measured.precision(), PRECISION_HELDOUT);
}

/// The thresholds of the precision of a rule for the tradeoff table. A rule
/// with a lower precision on [`UNSELECTED`] leaves the rules.
const RULE_THRESHOLDS: [f64; 4] = [0.6, 0.7, 0.8, 0.9];

/// The thresholds of the share of the first product for the tradeoff
/// table, above `Share::AMBIGUOUS`. A flask with a lower share makes no
/// claim.
const SHARE_THRESHOLDS: [f64; 2] = [0.75, 0.9];

/// The smallest number of claims on [`UNSELECTED`] that a rule must have to
/// leave the rules. A rule with fewer claims stays.
const FEWEST_CLAIMS: usize = 10;

/// The largest number of heavy atoms of the product of a straightforward
/// synthesis.
const STRAIGHTFORWARD_ATOMS: usize = 40;

/// Returns `true` if `row` is a straightforward synthesis: one or two
/// molecules in the flask, and a product of at most
/// [`STRAIGHTFORWARD_ATOMS`] heavy atoms.
fn is_straightforward(row: &Unselected<'_>) -> bool {
    let heavy = row
        .product
        .atoms()
        .filter(|atom| !atom.is(mm_core::Element::Hydrogen))
        .count();
    (1..=2).contains(&row.molecules.len()) && heavy <= STRAIGHTFORWARD_ATOMS
}

/// Returns one line of the tradeoff table: the policy, the number of
/// claims, the number of right claims (with the first steps) and the
/// precision. A claim is a row whose first product has a share of at least
/// `least_share`.
fn tradeoff_line(policy: &str, classes: &[&Classified], least_share: f64) -> String {
    let claims: Vec<Class> = classes
        .iter()
        .filter_map(|(class, first)| {
            first
                .as_ref()
                .filter(|first| first.share.value() >= least_share)
                .map(|_| *class)
        })
        .collect();
    let right = claims
        .iter()
        .filter(|class| matches!(class, Class::Right | Class::FirstStep))
        .count();
    format!(
        "| {policy} | {} | {right} | {:.3} |",
        claims.len(),
        right as f64 / claims.len() as f64
    )
}

/// Prints the claims, the right claims and the precision on [`HELDOUT`] for
/// each policy: no policy, the removal of each rule whose precision on
/// [`UNSELECTED`] is below a threshold, no claim for an ambiguous flask, and
/// each pair of the two. The precision of a rule comes from [`UNSELECTED`],
/// so that the table measures each policy on rows that did not choose it.
/// The second table is for the straightforward syntheses only. The user
/// decides from these tables whether a rule leaves the standard rules.
#[test]
#[ignore = "prints the tradeoff table of the plan; it takes about a minute"]
fn the_tradeoff_of_precision_and_claims() {
    let first = Measured::of(UNSELECTED);
    let precision_of: Vec<(&str, usize, f64)> = first
        .by_rule()
        .into_iter()
        .map(|(rule, right, first_step, wrong)| {
            let claims = right + first_step + wrong;
            (rule, claims, (right + first_step) as f64 / claims as f64)
        })
        .collect();
    let (rows, _) = unselected(HELDOUT);
    let policies: Vec<(String, Vec<Classified>)> = [None]
        .into_iter()
        .chain(RULE_THRESHOLDS.map(Some))
        .map(|threshold| {
            let dropped: Vec<&str> = precision_of
                .iter()
                .filter(|&&(_, claims, precision)| {
                    threshold.is_some_and(|t| claims >= FEWEST_CLAIMS && precision < t)
                })
                .map(|&(rule, _, _)| rule)
                .collect();
            let rules: RuleSet = RuleSet::standard()
                .iter()
                .filter(|rule| !dropped.contains(&rule.name()))
                .cloned()
                .collect();
            let name = threshold.map_or("none".to_owned(), |t| {
                format!("below {t} ({})", dropped.join(", "))
            });
            (name, classify_all(&rows, &rules))
        })
        .collect();
    let table = |title: &str, keep: &dyn Fn(&Unselected<'_>) -> bool| {
        println!("\n{title}\n");
        println!("| rules dropped | ambiguous below | claims | right | precision |");
        println!("|---|---|---|---|---|");
        policies.iter().for_each(|(name, classes)| {
            let kept: Vec<&Classified> = rows
                .iter()
                .zip(classes)
                .filter(|(row, _)| keep(row))
                .map(|(_, classified)| classified)
                .collect();
            [None]
                .into_iter()
                .chain(SHARE_THRESHOLDS.map(Some))
                .for_each(|share| {
                    let policy = format!(
                        "{name} | {}",
                        share.map_or_else(
                            || Share::AMBIGUOUS.value().to_string(),
                            |share| share.to_string()
                        )
                    );
                    println!("{}", tradeoff_line(&policy, &kept, share.unwrap_or(0.0)));
                });
        });
    };
    println!("the precision of each rule on uspto_unselected.tsv:");
    precision_of.iter().for_each(|(rule, claims, precision)| {
        println!("{precision:.3} of {claims:3} claims: {rule}");
    });
    table("uspto_heldout.tsv, all rows", &|_| true);
    table(
        "uspto_heldout.tsv, straightforward syntheses",
        &is_straightforward,
    );
}

/// Prints the identifier of each row of [`UNSELECTED`] with no claim, and
/// its state: `listed` if a prediction of its flask has the recorded
/// product, `unmet` if the template of a rule gives the product but the
/// flask does not meet the needs of the rule, and `uncovered` if no
/// template gives the product. An `unmet` row also has the rules and their
/// unmet needs. `tests/data/uspto_coverage.py` reads the output and groups
/// the uncovered rows by their changed bonds.
#[test]
#[ignore = "prints the rows with no claim for uspto_coverage.py"]
fn the_rows_with_no_claim() {
    let measured = Measured::of(UNSELECTED);
    measured
        .rows
        .iter()
        .zip(&measured.classes)
        .filter(|(_, (class, _))| *class == Class::None)
        .for_each(|(row, _)| {
            let flask = Flask::new(&row.molecules, &row.reagents);
            let predicted = predict(&flask, RuleSet::standard(), PredictOptions::default());
            let listed = predicted
                .predictions
                .iter()
                .any(|prediction| prediction.has_product(&row.product));
            let rules: Vec<&str> = covering(row).iter().map(|named| named.name).collect();
            let unmet: Vec<String> = predicted
                .unmet
                .iter()
                .filter(|unmet| rules.contains(&unmet.rule))
                .map(|unmet| {
                    let needs: Vec<String> = unmet
                        .needs
                        .iter()
                        .map(ToString::to_string)
                        .chain(unmet.conditions.iter().map(ToString::to_string))
                        .collect();
                    format!("{} needs {}", unmet.rule, needs.join(" and "))
                })
                .collect();
            let state = match (listed, rules.is_empty()) {
                (true, _) => "listed",
                (false, false) => "unmet",
                (false, true) => "uncovered",
            };
            println!(
                "{}\t{state}\t{}\t{}",
                row.id,
                rules.join(", "),
                unmet.join("; ")
            );
        });
}

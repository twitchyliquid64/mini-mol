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
//! [`Requirements`]: mm_predict::Requirements

use std::collections::BTreeMap;

use mm_core::CheckedMolecule;
use mm_parse::smiles;
use mm_predict::{Flask, NAMED_REACTIONS, PredictOptions, Prediction, RuleSet, predict};
use mm_react::{ReagentRole, reagent};

const SAMPLE: &str = include_str!("data/uspto.tsv");
const SCRIPT: &str = include_str!("data/uspto_sample.py");

/// The number of rows in which the recorded reagents meet the
/// requirements of the rule. Increase it when the reagents improve.
const RECOGNISED: usize = 468;

/// The number of rows in which the first prediction has the recorded
/// product. Increase it when the rules improve.
const TOP_1: usize = 561;

/// The number of rows in which one of the first three predictions has
/// the recorded product. Increase it when the rules improve.
const TOP_3: usize = 607;

/// The rows in which the first prediction does not have the recorded
/// product: the identifier and the reason.
const MISSES: &[(&str, &str)] = &[
    (
        "US04186135:63571",
        "the carboxylic acid needs a coupling reagent, which has no reagent role, so the amide coupling ties with the sulfonamide formation",
    ),
    (
        "US07297796B2:813800",
        "the carboxylic acid needs a coupling reagent, which has no reagent role, so the amide coupling ties with the sulfonamide formation",
    ),
    (
        "US07371860B2:837236",
        "the record has the primary amine; the model prefers the secondary amine",
    ),
    (
        "US08183234B2:1193077",
        "the carboxylic acid needs a coupling reagent, which has no reagent role, so the amide coupling ties with the sulfonamide formation",
    ),
    (
        "US08093229B2:1146451",
        "no reagents are recorded; the amide coupling needs a coupling reagent, which has no reagent role",
    ),
    (
        "US07393848B2:843788",
        "two bromines on one heteroarene; the halogen term does not order two positions of one halogen",
    ),
    (
        "US08653091B2:1424832",
        "two N-H nitrogens; the cross-coupling term does not score the amine",
    ),
    (
        "US08669251B2:1432516",
        "3,5-dibromopyridin-2-one: the bromine next to the C=O reacts; the halogen term does not order two positions of one halogen",
    ),
    (
        "US08729072B2:1460843",
        "3,5-dibromopyridin-2-one: the bromine next to the C=O reacts; the halogen term does not order two positions of one halogen",
    ),
    (
        "US07192974B2:776566",
        "the molecule also has an aryl iodide; the Sonogashira coupling needs a palladium catalyst, which has no reagent role",
    ),
    (
        "US07803822B2:1016248",
        "the molecule also has an aryl iodide; the Sonogashira coupling needs a palladium catalyst, which has no reagent role",
    ),
    (
        "US08367713B2:1281811",
        "the molecule also has an aryl iodide; the Sonogashira coupling needs a palladium catalyst, which has no reagent role",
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
        "US06797708B2:662033",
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
        "the record has the indole ring; the directing model prefers the phenyl ring",
    ),
    (
        "US04107307:44688",
        "a fused heteroaromatic ring system; the directing model has no values for its positions",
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
        "US07820662B2:1024338",
        "a fused heteroaromatic ring system; the directing model has no values for its positions",
    ),
    (
        "US08501736B2:1349108",
        "isoquinolin-6-ol: the record has the position ortho to the OH; the model prefers the pyridine ring",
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
        "US04772744:180516",
        "the record has the position para to one aryloxy group; the model prefers the position between the two",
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
        "US06656926B2:628685",
        "a 5-methoxyindole: the record has C4; the model prefers C6",
    ),
    (
        "US06987116B2:709299",
        "a 2-alkylthiophene reacts at C5; the model prefers C3",
    ),
    (
        "US07173038B1:768805",
        "the record has the position ortho to the ester; the model prefers the position ortho to the alkoxy group",
    ),
    ("US07479495B2:877292", "two positions with equal shares"),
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
            let recognised = named.rule().requires().met_by(&roles);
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
                product: flat(&smiles::molecule(product).unwrap()),
            }
        })
        .collect()
}

/// Returns the canonical SMILES of `molecule` with no stereo.
fn flat(molecule: &CheckedMolecule) -> String {
    let flat = molecule
        .without_stereo(|_| true, |_| true)
        .checked()
        .unwrap();
    smiles::write_canonical(&flat)
}

/// Returns the predictions of the flask of `row`, with no smallest share.
fn predictions(row: &Row<'_>, rules: &RuleSet) -> Vec<Prediction> {
    let molecules: Vec<&CheckedMolecule> = row.molecules.iter().collect();
    let reagents: Vec<&CheckedMolecule> = row.reagents.iter().collect();
    let flask = Flask {
        molecules: &molecules,
        reagents: &reagents,
        conditions: Default::default(),
    };
    predict(&flask, rules, PredictOptions { min_share: 0.0 })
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
        .map(|row| (row, rank(&predictions(row, &rules), &row.product)))
        .collect();

    // The number of rows and of first predictions for each rule.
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
    println!(
        "{} rows; recognised {recognised}, top-1 {top_1}, top-3 {top_3}\n{summary}",
        rows.len()
    );

    let unlisted: Vec<String> = ranks
        .iter()
        .filter(|(row, rank)| *rank != Some(1) && !MISSES.iter().any(|(id, _)| *id == row.id))
        .map(|(row, rank)| {
            let found = predictions(row, &rules)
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
    assert!(
        unlisted.is_empty(),
        "misses not in MISSES:\n{}",
        unlisted.join("\n")
    );
    assert!(
        fixed.is_empty(),
        "rows in MISSES now have rank 1: {fixed:?}"
    );
    assert!(
        unknown.is_empty(),
        "rows in MISSES not in the sample: {unknown:?}"
    );
    assert!(
        recognised >= RECOGNISED,
        "recognised decreased: {recognised} < {RECOGNISED}"
    );
    assert!(top_1 >= TOP_1, "top-1 decreased: {top_1} < {TOP_1}");
    assert!(top_3 >= TOP_3, "top-3 decreased: {top_3} < {TOP_3}");
}

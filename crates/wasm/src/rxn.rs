//! Reactions for JavaScript: [`transform`] and [`reaction_search`].

use mm_core::Molecule;
use mm_draw::SvgStyle;
use mm_parse::smiles;
use mm_rxn::{
    ParseError, QueryParseError, Reaction, ReactionQuery, ReactionTarget, Transform,
    TransformParseError,
};

use crate::Json;
use crate::report::{parse_error, smiles_error};

/// The largest number of outcomes that [`transform`] returns.
pub const MAX_OUTCOMES: usize = 100;

/// Returns the report for an error that has no position in `input`.
fn plain_error(input: &str, message: String, part: &'static str) -> Json {
    Json::object([
        ("ok", false.into()),
        ("input", input.into()),
        ("error", Json::object([("message", message.into())])),
        ("in", part.into()),
    ])
}

/// Returns the report for an error at a position of the SMARTS `pattern`.
fn smarts_error(pattern: &str, e: &mm_parse::smarts::Error) -> Json {
    let mut report = parse_error(pattern, e.kind.to_string(), e.offset, e.pointed(pattern));
    report.push("in", "smarts");
    report
}

/// Parses `pattern` as a reaction SMARTS and runs it as a transform on
/// the molecules of `reactants`, which has one SMILES on each line.
///
/// The return value is a JSON object. If `ok` is `true`, `outcomes` lists
/// each outcome: `products` has the canonical SMILES and a drawing of each
/// product, `reaction` is the reaction SMILES of the outcome, with an
/// atom map on each atom that comes from a reactant, and `scheme` is a
/// drawing of the reaction, with the atoms and bonds that it changes
/// highlighted. `truncated` is `true`
/// if there are more than [`MAX_OUTCOMES`] outcomes and only the first are
/// listed.
///
/// If `ok` is `false`, `in` is `"smarts"`, `"smiles"` or `"transform"`,
/// and `error` gives the reason. For `"smarts"` and `"smiles"` it also
/// gives the position of the error.
///
/// ```
/// let found = mm_wasm::transform("[C:1][OH]>>[C:1]Br", "CCO").to_string();
/// assert!(found.starts_with(r#"{"ok":true,"outcomes":[{"products":[{"smiles":"CCBr","#));
/// ```
pub fn transform(pattern: &str, reactants: &str) -> Json {
    let pattern = pattern.trim();
    let transform = match Transform::parse(pattern) {
        Ok(transform) => transform,
        Err(TransformParseError::Smarts(e)) => return smarts_error(pattern, &e),
        Err(TransformParseError::Transform(e)) => {
            return plain_error(pattern, e.to_string(), "transform");
        }
    };
    let lines = reactants.lines().map(str::trim).filter(|l| !l.is_empty());
    let parsed: Result<Vec<Molecule>, Json> = lines
        .map(|line| {
            smiles::parse(line)
                .map(smiles::Smiles::into_molecule)
                .map_err(|e| {
                    let mut report = smiles_error(line, &e);
                    report.push("in", "smiles");
                    report
                })
        })
        .collect();
    let molecules = match parsed {
        Ok(molecules) => molecules,
        Err(report) => return report,
    };
    let refs: Vec<&Molecule> = molecules.iter().collect();
    let outcomes = match transform.run(&refs) {
        Ok(outcomes) => outcomes,
        Err(e) => return plain_error(pattern, e.to_string(), "transform"),
    };
    // The drawing has no background, so the page background is visible
    // behind it.
    let style = SvgStyle {
        background: None,
        ..SvgStyle::default()
    };
    let found: Vec<Json> = outcomes
        .take(MAX_OUTCOMES + 1)
        .map(|outcome| {
            let products = outcome.products().iter().map(|product| {
                let drawing = mm_draw::svg_with(&mm_layout::layout(product.molecule()), &style);
                Json::object([
                    ("smiles", product.canonical_smiles().into()),
                    ("svg", drawing.into()),
                ])
            });
            Json::object([
                ("products", Json::Array(products.collect())),
                ("reaction", outcome.to_canonical_smiles().into()),
                ("scheme", crate::scheme::reaction_svg(&outcome).into()),
            ])
        })
        .collect();
    let truncated = found.len() > MAX_OUTCOMES;
    Json::object([
        ("ok", true.into()),
        (
            "outcomes",
            Json::Array(found.into_iter().take(MAX_OUTCOMES).collect()),
        ),
        ("truncated", truncated.into()),
    ])
}

/// Parses `pattern` as a reaction SMARTS and `input` as a reaction SMILES,
/// and counts the places where the pattern occurs in the reaction.
///
/// The return value is a JSON object. If `ok` is `true`, `matches` is the
/// number of matches, `canonical` is the canonical reaction SMILES, `key`
/// is the canonical reaction SMILES without atom maps, and `centre` lists
/// the atom maps of the atoms that the reaction changes.
///
/// If `ok` is `false`, `in` is `"smarts"`, `"smiles"`, `"query"` or
/// `"reaction"`, and `error` gives the reason. For `"smarts"` and
/// `"smiles"` it also gives the position of the error.
///
/// ```
/// let pattern = "[C:1][OH]>>[C:1]Br";
/// let found = mm_wasm::reaction_search(pattern, "[CH3:1]O.Br>>[CH3:1]Br.O").to_string();
/// assert!(found.starts_with(r#"{"ok":true,"matches":1,"#));
/// ```
pub fn reaction_search(pattern: &str, input: &str) -> Json {
    let pattern = pattern.trim();
    let input = input.trim();
    let query = match ReactionQuery::parse(pattern) {
        Ok(query) => query,
        Err(QueryParseError::Smarts(e)) => return smarts_error(pattern, &e),
        Err(QueryParseError::Query(e)) => return plain_error(pattern, e.to_string(), "query"),
    };
    let reaction = match Reaction::parse(input) {
        Ok(reaction) => reaction,
        Err(ParseError::Smiles(e)) => {
            let mut report = smiles_error(input, &e);
            report.push("in", "smiles");
            return report;
        }
        Err(ParseError::Reaction(e)) => return plain_error(input, e.to_string(), "reaction"),
    };
    let matches = query.matches(&ReactionTarget::new(&reaction)).count();
    let centre = reaction.centre();
    Json::object([
        ("ok", true.into()),
        ("matches", matches.into()),
        ("canonical", reaction.to_canonical_smiles().into()),
        ("key", reaction.key().into()),
        (
            "centre",
            Json::array(centre.atoms().iter().map(|map| map.get())),
        ),
    ])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn each_outcome_has_its_products_and_its_reaction() {
        let report = transform("[C:1][OH]>>[C:1]Br", "OCC(C)O\n").to_string();
        assert_eq!(report.matches(r#""products":"#).count(), 2);
        assert!(
            report.contains(r#""reaction":"[CH3:4][CH:3]([OH:5])[CH2:2][OH:1]>>"#),
            "{report}"
        );
        assert!(report.ends_with(r#""truncated":false}"#), "{report}");
    }

    #[test]
    fn the_reactants_are_one_on_each_line() {
        let amide = "[C:1](=[O:2])[OH].[NX3;H2:3]>>[C:1](=[O:2])[N:3]";
        let report = transform(amide, "CC(=O)O\nNCC").to_string();
        assert!(report.contains(r#""smiles":"CCNC(C)=O""#), "{report}");
    }

    #[test]
    fn an_error_names_the_string_that_is_wrong() {
        let report = transform("[C:1>>C", "C").to_string();
        assert!(report.contains(r#""in":"smarts""#), "{report}");
        let report = transform("[C:1][OH]>>[C:1]Br", "C(").to_string();
        assert!(report.contains(r#""in":"smiles""#), "{report}");
        let report = transform("[C:1]>>[C:1][*]", "C").to_string();
        assert!(report.contains(r#""in":"transform""#), "{report}");
        let report = transform("[C:1][OH].[N:2]>>[C:1][N:2]", "CO").to_string();
        assert!(report.contains("2 reactant templates"), "{report}");
    }

    #[test]
    fn a_search_gives_the_count_and_the_centre() {
        let report = reaction_search(
            "[C:1][OH]>>[C:1]Br",
            "[CH3:1][CH2:2]O.Br>>[CH3:1][CH2:2]Br.O",
        )
        .to_string();
        assert_eq!(
            report,
            r#"{"ok":true,"matches":1,"canonical":"Br.[CH3:1][CH2:2]O>>[CH3:1][CH2:2]Br.O","key":"Br.CCO>>CCBr.O","centre":[2]}"#
        );
        let report = reaction_search("C>>C", "[CH4:1].[CH4:1]>>C").to_string();
        assert!(report.contains(r#""in":"reaction""#), "{report}");
    }
}

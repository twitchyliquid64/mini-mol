//! Reaction prediction for JavaScript: [`prediction`], with the rules of
//! [`RuleSet::standard`].

use mm_core::CheckedMolecule;
use mm_draw::SvgStyle;
use mm_parse::smiles;
use mm_predict::{Flask, PredictOptions, Prediction, RuleSet, predict};

use crate::Json;
use crate::report::smiles_error;

/// The largest number of predictions that [`prediction`] returns.
pub const MAX_PREDICTIONS: usize = 20;

/// Parses each line of `input` that is not empty as SMILES. Text after
/// the SMILES on a line, such as a name, is ignored.
fn molecules(input: &str, part: &'static str) -> Result<Vec<CheckedMolecule>, Json> {
    input
        .lines()
        .filter_map(|line| line.split_whitespace().next())
        .map(|text| {
            smiles::molecule(text).map_err(|e| {
                let mut report = smiles_error(text, &e);
                report.push("in", part);
                report
            })
        })
        .collect()
}

/// Returns the report of one prediction.
fn prediction_json(prediction: &Prediction, style: &SvgStyle) -> Json {
    let products = prediction.reaction.products().iter().map(|product| {
        let drawing = mm_draw::svg_with(&mm_layout::layout(product.molecule()), style);
        Json::object([
            ("smiles", product.canonical_smiles().into()),
            ("svg", drawing.into()),
        ])
    });
    let terms = prediction.terms.iter().map(|term| {
        Json::object([
            ("factor", term.factor.name().into()),
            ("value", term.value.into()),
        ])
    });
    Json::object([
        ("rule", prediction.rule.into()),
        ("share", prediction.share.into()),
        ("score", prediction.score.into()),
        ("terms", Json::array(terms)),
        ("products", Json::array(products)),
        ("reaction", prediction.reaction.to_canonical_smiles().into()),
        (
            "scheme",
            crate::scheme::reaction_svg(&prediction.reaction).into(),
        ),
    ])
}

/// Predicts the products of the molecules of `molecules` with the reagents
/// of `reagents`. Each has one SMILES on each line.
///
/// The return value is a JSON object. If `ok` is `true`, `predictions`
/// lists at most [`MAX_PREDICTIONS`] predictions with a share of at least
/// `min_share`, the largest share first. Each has the `rule`, the `share`
/// from 0 to 1, the `score` (an estimate of the log₁₀ of the relative
/// rate), the `terms` of the score (each a `factor` and a `value`), the
/// `products` (the canonical SMILES and a drawing of each), the `reaction`
/// SMILES with atom maps, and a `scheme`: a drawing of the reaction.
///
/// If `ok` is `false`, `in` is `"molecules"` or `"reagents"`, and `error`
/// gives the reason that the SMILES could not be parsed and the position
/// of the error.
///
/// ```
/// let found = mm_wasm::prediction("NCC(C)N\nCC(=O)O", "", 0.01).to_string();
/// assert!(found.starts_with(r#"{"ok":true,"predictions":[{"rule":"amide coupling","#));
/// ```
pub fn prediction(molecules_text: &str, reagents_text: &str, min_share: f64) -> Json {
    let parsed = molecules(molecules_text, "molecules")
        .and_then(|found| Ok((found, molecules(reagents_text, "reagents")?)));
    let (found, reagents) = match parsed {
        Ok(parsed) => parsed,
        Err(report) => return report,
    };
    let found: Vec<&CheckedMolecule> = found.iter().collect();
    let reagents: Vec<&CheckedMolecule> = reagents.iter().collect();
    let flask = Flask {
        molecules: &found,
        reagents: &reagents,
        conditions: Default::default(),
    };
    let predictions = predict(&flask, &RuleSet::standard(), PredictOptions { min_share });
    // The drawing has no background, so the page background is visible
    // behind it.
    let style = SvgStyle {
        background: None,
        ..SvgStyle::default()
    };
    Json::object([
        ("ok", true.into()),
        (
            "predictions",
            Json::array(
                predictions
                    .iter()
                    .take(MAX_PREDICTIONS)
                    .map(|p| prediction_json(p, &style)),
            ),
        ),
        ("truncated", (predictions.len() > MAX_PREDICTIONS).into()),
    ])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_less_hindered_amine_is_first_and_has_its_terms() {
        let report = prediction("NCC(C)N\nCC(=O)O", "", 0.01).to_string();
        assert!(
            report.contains(r#""factor":"steric hindrance""#),
            "{report}"
        );
        let first = report.find("CC(=O)NCC(C)N").unwrap();
        let second = report.find("CC(=O)NC(C)CN").unwrap();
        assert!(first < second, "{report}");
    }

    #[test]
    fn a_reagent_selects_the_rules() {
        let ketone = "CCOC(=O)CCC(C)=O";
        let without = prediction(ketone, "", 0.01).to_string();
        let with = prediction(ketone, "[BH4-].[Na+]", 0.01).to_string();
        assert!(without.contains(r#""predictions":[]"#), "{without}");
        assert!(with.contains(r#""rule":"carbonyl reduction""#), "{with}");
    }

    #[test]
    fn a_bad_reagent_is_an_error_of_the_reagents() {
        let report = prediction("CCO", "C(", 0.01).to_string();
        assert!(report.contains(r#""in":"reagents""#), "{report}");
    }
}

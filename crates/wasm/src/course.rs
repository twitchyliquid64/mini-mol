//! The course of a flask for JavaScript: [`flask_course`], with the rules
//! of [`RuleSet::standard`].

use mm_core::CheckedMolecule;
use mm_draw::SvgStyle;
use mm_parse::smiles;
use mm_predict::{
    Amount, Condition, CourseOptions, Flask, Mixture, RuleSet, State, course, split_amount,
};

use mm_react::{Conditions, Solvent};

use crate::Json;
use crate::predict::prediction_json;
use crate::report::{plain_error, smiles_error, smiles_lines};

/// Returns the molecules of `input`, one on each line, each with its
/// amount, or the report of the first line that is not an amount and a
/// SMILES. Text after the first word of a line is ignored.
fn amount_lines(input: &str) -> Result<Vec<(CheckedMolecule, Amount)>, Json> {
    input
        .lines()
        .filter_map(|line| line.split_whitespace().next())
        .map(|text| {
            let (amount, rest) =
                split_amount(text).map_err(|e| plain_error(text, e.to_string(), "molecules"))?;
            let molecule = smiles::molecule(rest).map_err(|e| {
                let mut report = smiles_error(rest, &e);
                report.push("part", "molecules");
                report
            })?;
            Ok((molecule, amount))
        })
        .collect()
}

/// Follows the molecules of `molecules` with the reagents of `reagents`,
/// in a flask with the conditions `conditions`, through at most
/// `max_rounds` rounds ([`mm_predict::course`]). The molecules have one on
/// each line, each as a SMILES with an optional amount in moles and a
/// colon before it: `2:Cl` is 2 mol of HCl, and `Cl` is 1 mol. The
/// reagents have one SMILES on each line. Text after the first word of a
/// line is ignored. `solvent` is the solvent of each round.
///
/// The return value is a JSON object. If `ok` is `true`, `rounds` lists
/// each round. A round has `predictions`: each prediction of the round
/// with an extent above [`mm_predict::NEGLIGIBLE`], with the members that
/// [`prediction`](crate::prediction) gives and `extent`, the number of
/// moles of the reaction that runs. `contents` lists the contents at the
/// end, the largest amount first: the canonical `smiles`, the `amount` in
/// moles, the `state` (`"s"`, `"l"`, `"g"`, `"aq"` or `null`), `left`
/// (`true` for a gas that formed and left the flask) and a drawing as
/// `svg`. `complete` is `false` if the course stopped at `max_rounds` and
/// a further round still has a reaction. `solvent` is the name of the
/// solvent `solvent`, or `null` if the flask has none.
///
/// If `ok` is `false`, `part` is `"molecules"` or `"reagents"`, and `error`
/// gives the reason.
///
/// ```
/// let found = mm_wasm::flask_course("[Zn]\n3:Cl", "", &[], None, 8).to_string();
/// assert!(found.starts_with(r#"{"ok":true,"rounds":[{"predictions":[{"rule":"metal and acid","#));
/// ```
pub fn flask_course(
    molecules: &str,
    reagents: &str,
    conditions: &[Condition],
    solvent: Option<Solvent>,
    max_rounds: usize,
) -> Json {
    let parsed =
        amount_lines(molecules).and_then(|found| Ok((found, smiles_lines(reagents, "reagents")?)));
    let (contents, reagents) = match parsed {
        Ok(parsed) => parsed,
        Err(report) => return report,
    };
    let mixture = Mixture {
        contents,
        reagents,
        conditions: Flask::default()
            .with_conditions(Conditions {
                solvent,
                ..Conditions::default()
            })
            .meeting(conditions.iter().copied())
            .conditions,
    };
    let found = course(&mixture, RuleSet::standard(), CourseOptions { max_rounds });
    // The drawing has no background, so the page background is visible
    // behind it.
    let style = SvgStyle {
        background: None,
        ..SvgStyle::default()
    };
    let rounds = found.rounds.iter().map(|round| {
        let predictions = round.predictions_that_run().map(|found| {
            let mut report = prediction_json(&found.prediction, &style);
            report.push("extent", found.extent);
            report
        });
        Json::object([("predictions", Json::array(predictions))])
    });
    let contents = found.contents.iter().map(|content| {
        let drawing = mm_draw::svg_with(&mm_layout::layout(&content.molecule), &style);
        Json::object([
            ("smiles", smiles::write_canonical(&content.molecule).into()),
            ("amount", content.amount.value().into()),
            ("state", content.state().map(State::symbol).into()),
            ("left", content.has_left().into()),
            ("svg", drawing.into()),
        ])
    });
    Json::object([
        ("ok", true.into()),
        ("rounds", Json::array(rounds)),
        ("contents", Json::array(contents)),
        ("complete", found.complete.into()),
        ("solvent", solvent.map(Solvent::name).into()),
    ])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_report_has_each_round_and_the_contents_at_the_end() {
        let report = flask_course(
            "[Zn]\n[Cu+2].[O-]S(=O)(=O)[O-]\n2:[Ag+].[O-][N+](=O)[O-]",
            "",
            &[],
            None,
            8,
        )
        .to_string();
        assert_eq!(report.matches(r#"{"predictions":"#).count(), 2, "{report}");
        assert!(report.contains(r#""extent":"#), "{report}");
        assert!(
            report.contains(r#"{"smiles":"[Ag]","amount":2,"state":"s","left":false,"svg":"#),
            "{report}"
        );
        assert!(
            report.ends_with(r#""complete":true,"solvent":null}"#),
            "{report}"
        );
    }

    #[test]
    fn a_gas_that_forms_has_left_set() {
        let report = flask_course("[Zn]\n3:Cl", "", &[], None, 8).to_string();
        assert!(
            report.contains(r#"{"smiles":"[H][H]","amount":1,"state":"g","left":true,"#),
            "{report}"
        );
    }

    #[test]
    fn a_course_stopped_early_is_not_complete() {
        let report = flask_course(
            "[Zn]\n[Cu+2].[O-]S(=O)(=O)[O-]\n2:[Ag+].[O-][N+](=O)[O-]",
            "",
            &[],
            None,
            1,
        )
        .to_string();
        assert!(
            report.ends_with(r#""complete":false,"solvent":null}"#),
            "{report}"
        );
    }

    #[test]
    fn a_bad_amount_or_smiles_is_an_error_of_the_molecules() {
        for input in ["2x:Cl", "2:C(", "C("] {
            let report = flask_course(input, "", &[], None, 8).to_string();
            assert!(report.contains(r#""ok":false"#), "{report}");
            assert!(report.contains(r#""part":"molecules""#), "{report}");
        }
    }
}

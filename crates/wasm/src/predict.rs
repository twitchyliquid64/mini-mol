//! Reaction prediction for JavaScript: [`prediction`], with the rules of
//! [`RuleSet::standard`].

use mm_draw::SvgStyle;
use mm_predict::{
    Condition, Equation, Flask, PredictOptions, Prediction, Probability, RuleSet, Share, State,
    predict,
};
use mm_react::{Conditions, Solvent};
use mm_rxn::Species;

use crate::Json;
use crate::report::smiles_lines;

/// The largest number of predictions that [`prediction`] returns.
pub const MAX_PREDICTIONS: usize = 20;

/// Returns the text of `state` after a species in a scheme, such as
/// `(aq)`.
fn state_text(state: Option<State>) -> Option<&'static str> {
    state.map(|state| match state {
        State::Solid => "(s)",
        State::Liquid => "(l)",
        State::Gas => "(g)",
        State::Aqueous => "(aq)",
    })
}

/// Returns the first fields of the report of one species: its canonical
/// SMILES, its coefficient and the symbol of its state.
fn species_fields(species: &Species, state: Option<State>) -> [(&'static str, Json); 3] {
    [
        ("smiles", species.canonical_smiles().into()),
        ("coefficient", species.coefficient().get().into()),
        ("state", state.map(State::symbol).into()),
    ]
}

/// Returns the report of one prediction.
pub(crate) fn prediction_json(prediction: &Prediction, style: &SvgStyle) -> Json {
    let reactant_states = prediction.reactant_states();
    let product_states = prediction.product_states();
    let reactants = prediction
        .reaction
        .reactants()
        .iter()
        .zip(&reactant_states)
        .map(|(reactant, state)| Json::object(species_fields(reactant, *state)));
    let products = prediction
        .reaction
        .products()
        .iter()
        .zip(&product_states)
        .map(|(product, state)| {
            let drawing = mm_draw::svg_with(&mm_layout::layout(product.molecule()), style);
            let [smiles, coefficient, state] = species_fields(product, *state);
            Json::object([smiles, coefficient, state, ("svg", drawing.into())])
        });
    let terms = prediction.terms.iter().map(|term| {
        Json::object([
            ("factor", term.factor.name().into()),
            ("value", term.value.into()),
        ])
    });
    // Only a balanced equation has the states in its scheme. The scheme of
    // a template rule shows the change of the molecules.
    let balanced = prediction.equation == Equation::Balanced;
    let texts = |states: &[Option<State>]| -> Vec<Option<&'static str>> {
        states
            .iter()
            .map(|state| state_text(state.filter(|_| balanced)))
            .collect()
    };
    let scheme = crate::scheme::reaction_svg_with_states(
        &prediction.reaction,
        &texts(&reactant_states),
        &texts(&product_states),
    );
    Json::object([
        ("rule", prediction.rule.into()),
        ("share", prediction.share.value().into()),
        ("competition", prediction.competition.into()),
        ("score", prediction.score.into()),
        ("terms", Json::array(terms)),
        ("reactants", Json::array(reactants)),
        ("products", Json::array(products)),
        ("balanced", balanced.into()),
        ("equilibrium", prediction.is_equilibrium().into()),
        ("lostReagent", prediction.lost_reagent.into()),
        ("equation", prediction.equation_text().into()),
        ("reaction", prediction.reaction.to_canonical_smiles().into()),
        ("scheme", scheme.into()),
    ])
}

/// Returns `null` if the flask is not ambiguous
/// ([`mm_predict::Predicted::is_ambiguous`] with [`Share::AMBIGUOUS`]).
/// Otherwise returns an object with the `share` of the first product and
/// the first two `products`, each with its `rule` and the SMILES of its
/// main product as `smiles`.
fn ambiguity(predicted: &mm_predict::Predicted) -> Json {
    let Some(first) = predicted
        .first_product()
        .filter(|_| predicted.is_ambiguous(Share::AMBIGUOUS))
    else {
        return Json::Null;
    };
    let products = predicted.products().take(2).map(|prediction| {
        let main = prediction
            .reaction
            .products()
            .first()
            .map(|product| product.canonical_smiles());
        Json::object([("rule", prediction.rule.into()), ("smiles", main.into())])
    });
    Json::object([
        ("share", first.share.value().into()),
        ("products", Json::array(products)),
    ])
}

/// Predicts the products of the molecules of `molecules` with the reagents
/// of `reagents`, in a flask with the conditions `conditions` and the
/// solvent `solvent`. The molecules and the reagents have one SMILES on
/// each line. Text after the SMILES on a line, such as a name, is ignored.
///
/// The return value is a JSON object. If `ok` is `true`, `predictions`
/// lists at most [`MAX_PREDICTIONS`] predictions with a share of at least
/// `min_share`: the predictions that form a product, the highest score
/// first, and then the equilibria
/// ([`mm_predict::Prediction::is_equilibrium`]). Each has the `rule`, the `share`
/// from 0 to 1 inside its competition, the index of its `competition` in
/// `competitions`, the `score` (an estimate of the log₁₀ of the relative
/// rate), the `terms` of the score (each a `factor` and a `value`), the
/// `reactants` and the `products` (the canonical SMILES, the
/// `coefficient` and the `state` of each, `"s"`, `"l"`, `"g"`, `"aq"` or
/// `null`, and for a product a drawing), `balanced` (`true` if the
/// reaction is a balanced equation, which a generator rule gives),
/// `equilibrium` (`true` for an equilibrium, which is not a product), the
/// `equation` as text, the `reaction` SMILES with atom maps, and a
/// `scheme`: a drawing of the reaction. The scheme of a balanced equation
/// has the state after each species. `probability` is the probability that
/// the prediction has the recorded product of a patent reaction, or `null`
/// ([`mm_predict::Predicted::probability`]).
/// `competitions` lists each competition: the outcomes that use a common
/// molecule of the flask, directly or through other outcomes
/// ([`mm_predict::Competition`]). Each has `molecules`, the indices of its
/// molecules in rising order, and `unlisted`, the probability of a product
/// that no rule lists, or `null`
/// ([`mm_predict::Competition::unlisted`]). The shares of each competition sum to 1.
/// `truncated` is `true` if more than [`MAX_PREDICTIONS`] predictions have
/// a share of at least `min_share` and only the first are listed.
/// `ambiguous` is `null`, or, if the first product has a share below
/// [`Share::AMBIGUOUS`], its `share` and the first two `products`, each
/// with its `rule` and `smiles`.
/// `claimed` is `true` if the model claims the first product
/// ([`mm_predict::Predicted::claim`]).
/// `unmet` lists each rule that matches the molecules but needs a reagent
/// or a condition that the flask does not have: its `rule`, its `needs` as
/// text, the names of the missing `conditions`, and `asReagents`, the
/// indices of the molecules that meet a need as a reagent. `inertReagents` has the indices of the reagents with no role.
/// `reactantReagents` lists each reagent that a rule consumes if it is a
/// molecule: its index as `reagent`, and the names of the `rules`
/// ([`mm_predict::Predicted`]). `solvent` is the name of the solvent, or
/// `null` if the flask has none.
///
/// If `ok` is `false`, `part` is `"molecules"` or `"reagents"`, and `error`
/// gives the reason that the SMILES could not be parsed and the position
/// of the error.
///
/// ```
/// let min_share = mm_predict::Share::new(0.01).unwrap();
/// let found = mm_wasm::prediction("NCC(C)N\nCC(=O)O", "CCN=C=NCCCN(C)C", &[], None, min_share).to_string();
/// assert!(found.starts_with(r#"{"ok":true,"predictions":[{"rule":"amide coupling","#));
/// ```
pub fn prediction(
    molecules: &str,
    reagents: &str,
    conditions: &[Condition],
    solvent: Option<Solvent>,
    min_share: Share,
) -> Json {
    let parsed = smiles_lines(molecules, "molecules")
        .and_then(|found| Ok((found, smiles_lines(reagents, "reagents")?)));
    let (molecules, reagents) = match parsed {
        Ok(parsed) => parsed,
        Err(report) => return report,
    };
    let flask = Flask::new(&molecules, &reagents)
        .with_conditions(Conditions {
            solvent,
            ..Conditions::default()
        })
        .meeting(conditions.iter().copied());
    let predicted = predict(&flask, RuleSet::standard(), PredictOptions { min_share });
    // The predictions that form a product come first, and the equilibria
    // follow. The partition keeps the order inside each group.
    let (equilibria, products): (Vec<&Prediction>, Vec<&Prediction>) = predicted
        .predictions
        .iter()
        .partition(|prediction| prediction.is_equilibrium());
    let predictions: Vec<&Prediction> = products.into_iter().chain(equilibria).collect();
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
            Json::array(predictions.iter().take(MAX_PREDICTIONS).map(|p| {
                let mut report = prediction_json(p, &style);
                let probability = predicted.probability(p).map(Probability::value);
                report.push("probability", probability);
                report
            })),
        ),
        (
            "competitions",
            Json::array(predicted.competitions.iter().map(|competition| {
                Json::object([
                    (
                        "molecules",
                        Json::array(competition.molecules.iter().copied()),
                    ),
                    (
                        "unlisted",
                        competition.unlisted().map(Probability::value).into(),
                    ),
                ])
            })),
        ),
        ("truncated", (predictions.len() > MAX_PREDICTIONS).into()),
        ("ambiguous", ambiguity(&predicted)),
        ("claimed", predicted.claim().is_some().into()),
        (
            "unmet",
            Json::array(predicted.unmet.iter().map(|unmet| {
                Json::object([
                    ("rule", unmet.rule.into()),
                    (
                        "needs",
                        Json::array(unmet.needs.iter().map(|need| need.to_string())),
                    ),
                    (
                        "conditions",
                        Json::array(unmet.conditions.iter().map(|c| c.name())),
                    ),
                    ("asReagents", Json::array(unmet.as_reagents.iter().copied())),
                ])
            })),
        ),
        (
            "inertReagents",
            Json::array(predicted.inert_reagents.iter().copied()),
        ),
        (
            "reactantReagents",
            Json::array(predicted.reactant_reagents.iter().map(|consumed| {
                Json::object([
                    ("reagent", consumed.reagent.into()),
                    ("rules", Json::array(consumed.rules.iter().copied())),
                ])
            })),
        ),
        ("solvent", solvent.map(Solvent::name).into()),
    ])
}

#[cfg(test)]
mod tests {
    use super::*;

    fn share(value: f64) -> Share {
        Share::new(value).unwrap()
    }

    #[test]
    fn the_less_hindered_amine_is_first_and_has_its_terms() {
        let report = prediction(
            "NCC(C)N\nCC(=O)O",
            "CCN=C=NCCCN(C)C",
            &[],
            None,
            share(0.01),
        )
        .to_string();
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
        let without = prediction(ketone, "", &[], None, share(0.01)).to_string();
        let with = prediction(ketone, "[BH4-].[Na+]", &[], None, share(0.01)).to_string();
        assert!(without.contains(r#""predictions":[]"#), "{without}");
        assert!(with.contains(r#""rule":"carbonyl reduction""#), "{with}");
    }

    #[test]
    fn the_report_lists_the_rules_that_need_a_reagent_and_the_misplaced_reagents() {
        let report = prediction("CC(C)=O\n[BH4-].[Na+]", "Br", &[], None, share(0.01)).to_string();
        assert!(
            report.contains(r#""unmet":[{"rule":"carbonyl reduction","#),
            "{report}"
        );
        assert!(report.contains(r#""asReagents":[1]"#), "{report}");
        let report = prediction("C=CC", "Br\n[Ar]", &[], None, share(0.01)).to_string();
        assert!(report.contains(r#""inertReagents":[1]"#), "{report}");
        assert!(
            report.contains(r#""reactantReagents":[{"reagent":0,"rules":["addition of HBr"]}]"#),
            "{report}"
        );
    }

    #[test]
    fn a_rule_that_needs_a_condition_runs_only_with_it() {
        let dark = prediction("C\nClCl", "", &[], None, share(0.01)).to_string();
        assert!(dark.contains(r#""predictions":[]"#), "{dark}");
        assert!(dark.contains(r#""conditions":["light"]"#), "{dark}");
        let lit = prediction("C\nClCl", "", &[Condition::Light], None, share(0.01)).to_string();
        assert!(lit.contains(r#""rule":"radical halogenation""#), "{lit}");
    }

    #[test]
    fn an_inorganic_prediction_has_coefficients_states_and_the_equation() {
        let report = prediction("[Zn]\nCl", "", &[], None, share(0.01)).to_string();
        assert!(report.contains(r#""rule":"metal and acid""#), "{report}");
        assert!(
            report.contains(r#""reactants":[{"smiles":"[Zn]","coefficient":1,"state":"s"},{"smiles":"Cl","coefficient":2,"state":null}]"#),
            "{report}"
        );
        assert!(
            report.contains(r#"{"smiles":"[H][H]","coefficient":1,"state":"g","svg":"#),
            "{report}"
        );
        assert!(report.contains(r#""balanced":true"#), "{report}");
        assert!(
            report
                .contains(r#""equation":"[Zn](s) + 2 Cl -> [Zn+2](aq) + 2 [Cl-](aq) + [H][H](g)""#),
            "{report}"
        );
        // The scheme has the state after each species that has one.
        assert_eq!(report.matches("(aq)</tspan>").count(), 2, "{report}");
    }

    #[test]
    fn the_scheme_of_a_template_rule_has_no_states() {
        let report = prediction(
            "NCC(C)N\nCC(=O)O",
            "CCN=C=NCCCN(C)C",
            &[],
            None,
            share(0.01),
        )
        .to_string();
        assert!(report.contains(r#""balanced":false"#), "{report}");
        assert!(!report.contains("(l)</tspan>"), "{report}");
    }

    #[test]
    fn a_flask_with_no_favourable_reaction_has_no_predictions() {
        for flask in ["[Cu]\nCl", "[Na+].[Cl-]\n[K+].[O-][N+](=O)[O-]"] {
            let report = prediction(flask, "", &[], None, share(0.01)).to_string();
            assert!(report.contains(r#""predictions":[]"#), "{report}");
        }
    }

    #[test]
    fn a_combustion_runs_only_with_ignition() {
        let cold = prediction("CCC\nO=O", "", &[], None, share(0.01)).to_string();
        assert!(cold.contains(r#""predictions":[]"#), "{cold}");
        assert!(cold.contains(r#""conditions":["ignition"]"#), "{cold}");
        let lit = prediction("CCC\nO=O", "", &[Condition::Ignition], None, share(0.01)).to_string();
        assert!(
            lit.contains(r#""equation":"CCC(g) + 5 O=O(g) -> 3 O=C=O(g) + 4 O(l)""#),
            "{lit}"
        );
    }

    #[test]
    fn each_prediction_names_its_competition() {
        let report = prediction(
            "[Zn]\nCl\nCCC\nO=O",
            "",
            &[Condition::Ignition],
            None,
            share(0.01),
        )
        .to_string();
        assert!(
            report.contains(r#""competitions":[{"molecules":[0,1],"unlisted":null},{"molecules":[2,3],"unlisted":null}]"#),
            "{report}"
        );
        assert!(
            report.contains(r#""rule":"metal and acid","share":1,"competition":0,"#),
            "{report}"
        );
    }

    #[test]
    fn the_equilibria_follow_the_products_and_are_marked() {
        let report =
            prediction("CC(=O)O\nNCC", "CCN=C=NCCCN(C)C", &[], None, share(0.0)).to_string();
        let coupling = report
            .find(r#""rule":"amide coupling""#)
            .expect("the report has the amide coupling");
        let transfer = report
            .find(r#""rule":"proton transfer""#)
            .expect("the report has the proton transfer");
        assert!(coupling < transfer, "{report}");
        assert!(
            report.contains(r#""balanced":false,"equilibrium":true,"#),
            "{report}"
        );
        assert!(
            report.contains(r#""balanced":false,"equilibrium":false,"#),
            "{report}"
        );
    }

    #[test]
    fn a_product_and_an_unlisted_product_have_a_probability() {
        let report =
            prediction("CC(=O)O\nNCC", "CCN=C=NCCCN(C)C", &[], None, share(0.0)).to_string();
        assert!(report.contains(r#""probability":0.8"#), "{report}");
        // The proton transfer is an equilibrium.
        assert!(report.contains(r#""probability":null"#), "{report}");
        assert!(report.contains(r#""unlisted":0.12"#), "{report}");
        assert!(report.contains(r#""claimed":true"#), "{report}");
        let low = prediction("CC(C)=C\nCl", "", &[], None, share(0.0)).to_string();
        assert!(low.contains(r#""ambiguous":null,"claimed":false"#), "{low}");
    }

    #[test]
    fn an_ambiguous_flask_names_its_first_two_products() {
        let report = prediction(
            "COc1ccc(NC(C)=O)cc1\nO[N+](=O)[O-]",
            "OS(=O)(=O)O",
            &[],
            None,
            share(0.01),
        )
        .to_string();
        assert!(report.contains(r#""ambiguous":{"share":0.5"#), "{report}");
        let named = report.matches(r#"{"rule":"aromatic nitration","smiles":"#);
        assert_eq!(named.count(), 2, "{report}");
        let clear = prediction(
            "NCC(C)N\nCC(=O)O",
            "CCN=C=NCCCN(C)C",
            &[],
            None,
            share(0.01),
        );
        assert!(clear.to_string().contains(r#""ambiguous":null"#), "{clear}");
    }

    #[test]
    fn a_bad_reagent_is_an_error_of_the_reagents() {
        let report = prediction("CCO", "C(", &[], None, share(0.01)).to_string();
        assert!(report.contains(r#""part":"reagents""#), "{report}");
    }

    #[test]
    fn a_prediction_below_the_smallest_share_is_not_listed() {
        let all = prediction(
            "NCC(C)N\nCC(=O)O",
            "CCN=C=NCCCN(C)C",
            &[],
            None,
            share(0.01),
        )
        .to_string();
        let first =
            prediction("NCC(C)N\nCC(=O)O", "CCN=C=NCCCN(C)C", &[], None, share(0.5)).to_string();
        // Each prediction has one share. The other members have none.
        assert_eq!(all.matches(r#""share":"#).count(), 2, "{all}");
        assert_eq!(first.matches(r#""share":"#).count(), 1, "{first}");
    }

    #[test]
    fn only_the_first_predictions_are_listed_if_there_are_more() {
        // Five amines and five acids give 25 amide couplings.
        let molecules = "NC\nNCC\nNCCC\nNCCCC\nNCCCCC\n\
                         OC(=O)C\nOC(=O)CC\nOC(=O)CCC\nOC(=O)CCCC\nOC(=O)CCCCC";
        let report = prediction(molecules, "CCN=C=NCCCN(C)C", &[], None, Share::ZERO).to_string();
        // Each prediction has one competition. No other object has one.
        assert_eq!(
            report.matches(r#""competition":"#).count(),
            MAX_PREDICTIONS,
            "{report}"
        );
        assert!(report.contains(r#""truncated":true,"#), "{report}");
    }
}

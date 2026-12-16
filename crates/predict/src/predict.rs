//! The [`predict`] function: the possible products of a flask, in order of
//! likelihood.

use std::collections::HashSet;

use mm_core::CheckedMolecule;
use mm_react::{Conditions, ReagentRole, reagent};
use mm_rxn::Reaction;

use crate::rule::Rule;
use crate::rules::RuleSet;
use crate::score::{Perceived, Term, terms};

/// The contents of a flask: the molecules that can react, the reagents
/// and the conditions.
#[derive(Debug, Clone, Copy)]
pub struct Flask<'a> {
    /// The molecules that can react, in any order. A rule can use any of
    /// them for any of its reactant templates, but each molecule only
    /// once in one outcome.
    pub molecules: &'a [&'a CheckedMolecule],
    /// The reagents. Their roles select the rules that run.
    pub reagents: &'a [&'a CheckedMolecule],
    /// The conditions of the reaction.
    pub conditions: Conditions,
}

/// One possible outcome of a flask.
#[derive(Debug, Clone, PartialEq)]
pub struct Prediction {
    /// The reaction.
    pub reaction: Reaction,
    /// The name of the rule that gives the reaction.
    pub rule: &'static str,
    /// The sum of the terms: an estimate of the log₁₀ of the relative
    /// rate. A score can be compared only with the scores of the same
    /// flask.
    pub score: f64,
    /// The fraction of the product that this outcome gives, from 0 to 1:
    /// `10^score / Σ 10^score` over the outcomes of the flask.
    pub share: f64,
    /// The terms of the score.
    pub terms: Vec<Term>,
}

/// The options of [`predict`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PredictOptions {
    /// The smallest share of a prediction that [`predict`] returns. The
    /// shares are calculated over all outcomes first.
    pub min_share: f64,
}

impl Default for PredictOptions {
    /// Returns the options with a smallest share of 0.01.
    fn default() -> PredictOptions {
        PredictOptions { min_share: 0.01 }
    }
}

/// Returns the possible outcomes of `flask` under the rules of `rules`, in
/// order of share, the largest first.
///
/// A rule runs only if the reagents of the flask meet its
/// [`Requirements`](crate::Requirements). Each rule runs on the molecules
/// in any order ([`mm_rxn::Transform::run_unordered`]). If two rules give
/// the same reaction, the outcome with the higher score is kept.
///
/// ```
/// use mm_parse::smiles;
/// use mm_predict::{Flask, PredictOptions, RuleSet, predict};
///
/// // 1,2-Diaminopropane and acetic acid. The NH₂ on the CH₂ is less
/// // hindered than the NH₂ on the CH.
/// let diamine = smiles::molecule("NCC(C)N").unwrap();
/// let acid = smiles::molecule("CC(=O)O").unwrap();
/// let flask = Flask {
///     molecules: &[&diamine, &acid],
///     reagents: &[],
///     conditions: Default::default(),
/// };
/// let predictions = predict(&flask, &RuleSet::standard(), PredictOptions::default());
/// let first = &predictions[0];
/// assert_eq!(first.rule, "amide coupling");
/// let product = smiles::write_canonical(first.reaction.products()[0].molecule());
/// assert_eq!(product, smiles::write_canonical(&smiles::molecule("CC(=O)NCC(C)N").unwrap()));
/// assert!(first.share > 0.5);
/// ```
pub fn predict(flask: &Flask<'_>, rules: &RuleSet, options: PredictOptions) -> Vec<Prediction> {
    let roles: Vec<ReagentRole> = flask
        .reagents
        .iter()
        .flat_map(|&molecule| reagent(molecule).roles().to_vec())
        .collect();
    let perceived = Perceived::of(flask.molecules, &roles);
    let found: Vec<Prediction> = rules
        .iter()
        .filter(|rule| rule.requires().met_by(&roles))
        .flat_map(|rule| outcomes(rule, flask.molecules, &perceived))
        .collect();
    // The higher score of two equal reactions comes first, and is kept.
    // Scores that are equal after rounding are in the order of the key of
    // their reactions. Without this rule, the order of two outcomes with
    // equal scores depends on the last bits of the scores, which can
    // differ between platforms.
    let mut keyed: Vec<(String, Prediction)> = found
        .into_iter()
        .map(|prediction| (prediction.reaction.key(), prediction))
        .collect();
    keyed.sort_by(|(a_key, a), (b_key, b)| {
        rounded(b.score)
            .total_cmp(&rounded(a.score))
            .then_with(|| a_key.cmp(b_key))
    });
    let mut seen = HashSet::new();
    let found: Vec<Prediction> = keyed
        .into_iter()
        .filter(|(key, _)| seen.insert(key.clone()))
        .map(|(_, prediction)| prediction)
        .collect();

    let top = found.first().map_or(0.0, |best| best.score);
    let weights: Vec<f64> = found.iter().map(|p| 10f64.powf(p.score - top)).collect();
    let total: f64 = weights.iter().sum();
    found
        .into_iter()
        .zip(weights)
        .map(|(prediction, weight)| Prediction {
            share: weight / total,
            ..prediction
        })
        .filter(|prediction| prediction.share >= options.min_share)
        .collect()
}

/// Returns `score` rounded to a multiple of 10⁻⁹, so that two scores that
/// differ only in their last bits are equal.
fn rounded(score: f64) -> f64 {
    (score * 1e9).round()
}

/// Returns the outcomes of one rule, each with its score and terms. The
/// shares are not yet known and are 0.
fn outcomes<'a>(
    rule: &'a Rule,
    molecules: &'a [&'a CheckedMolecule],
    perceived: &'a Perceived,
) -> impl Iterator<Item = Prediction> + 'a {
    rule.forward().run_unordered(molecules).map(move |outcome| {
        let terms = terms(rule.sites(), &outcome, molecules, perceived);
        Prediction {
            score: terms.iter().map(|term| term.value).sum(),
            reaction: outcome.into_reaction(),
            rule: rule.name(),
            share: 0.0,
            terms,
        }
    })
}

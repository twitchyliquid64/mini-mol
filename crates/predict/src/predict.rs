//! The [`predict`] function: the possible products of a flask, in order of
//! likelihood.

use std::collections::HashSet;

use mm_core::CheckedMolecule;
use mm_react::{ReagentRole, reagent};
use mm_rxn::Reaction;

use crate::rule::Rule;
use crate::rules::RuleSet;
use crate::score::{Perceived, Term, terms};
use crate::share::Share;

/// The contents of a flask: the molecules that can react and the reagents.
///
/// The flask has no conditions, such as the solvent or the temperature,
/// because no rule uses them.
#[derive(Debug, Clone, Default)]
pub struct Flask<'a> {
    /// The molecules that can react, in any order. A rule can use any of
    /// them for any of its reactant templates, but each molecule only
    /// once in one outcome.
    pub molecules: Vec<&'a CheckedMolecule>,
    /// The reagents. Their roles select the rules that run.
    pub reagents: Vec<&'a CheckedMolecule>,
}

impl<'a> Flask<'a> {
    /// Returns a flask with `molecules` and `reagents`.
    pub fn new(
        molecules: impl IntoIterator<Item = &'a CheckedMolecule>,
        reagents: impl IntoIterator<Item = &'a CheckedMolecule>,
    ) -> Flask<'a> {
        Flask {
            molecules: molecules.into_iter().collect(),
            reagents: reagents.into_iter().collect(),
        }
    }
}

/// One possible outcome of a flask.
#[derive(Debug, Clone, PartialEq)]
pub struct Prediction {
    /// The reaction.
    pub reaction: Reaction,
    /// The name of the rule that gives the reaction.
    pub rule: &'static str,
    /// The sum of the terms: an estimate of the log₁₀ of the rate of the
    /// reaction relative to the reaction of the same rule on its reference
    /// sites. The crate documentation describes the scale.
    pub score: f64,
    /// The fraction of the product that this outcome gives:
    /// `10^score / Σ 10^score` over the outcomes of the flask.
    pub share: Share,
    /// The terms of the score.
    pub terms: Vec<Term>,
}

/// The options of [`predict`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PredictOptions {
    /// The smallest share of a prediction that [`predict`] returns. The
    /// shares are calculated over all outcomes first.
    pub min_share: Share,
}

impl Default for PredictOptions {
    /// Returns the options with a smallest share of 0.01.
    fn default() -> PredictOptions {
        PredictOptions {
            min_share: Share::new(0.01).expect("0.01 is from 0 to 1"),
        }
    }
}

/// Returns the possible outcomes of `flask` under the rules of `rules`, in
/// order of share, the largest first.
///
/// A rule runs only if the reagents of the flask meet its
/// [`Requirements`](crate::Requirements). Each rule runs on the molecules
/// in any order ([`mm_rxn::Transform::run_unordered`]). If two rules give
/// the same reaction, the outcome with the higher score is kept. Outcomes
/// with equal scores are in the order of their [`Reaction::key`].
///
/// ```
/// use mm_parse::smiles;
/// use mm_predict::{Flask, PredictOptions, RuleSet, predict};
///
/// // 1,2-Diaminopropane and acetic acid. The NH₂ on the CH₂ is less
/// // hindered than the NH₂ on the CH.
/// let diamine = smiles::molecule("NCC(C)N").unwrap();
/// let acid = smiles::molecule("CC(=O)O").unwrap();
/// let flask = Flask::new([&diamine, &acid], []);
/// let predictions = predict(&flask, RuleSet::standard(), PredictOptions::default());
/// let first = &predictions[0];
/// assert_eq!(first.rule, "amide coupling");
/// let product = smiles::write_canonical(first.reaction.products()[0].molecule());
/// assert_eq!(product, smiles::write_canonical(&smiles::molecule("CC(=O)NCC(C)N").unwrap()));
/// assert!(first.share.value() > 0.5);
/// ```
pub fn predict(flask: &Flask<'_>, rules: &RuleSet, options: PredictOptions) -> Vec<Prediction> {
    let roles: Vec<ReagentRole> = flask
        .reagents
        .iter()
        .flat_map(|&molecule| reagent(molecule).roles().to_vec())
        .collect();
    let perceived = Perceived::of(&flask.molecules, &roles);
    let found: Vec<Prediction> = rules
        .iter()
        .filter(|rule| rule.requires().met_by(&roles))
        .flat_map(|rule| outcomes(rule, &flask.molecules, &perceived))
        .collect();
    // Sort by score, the highest first, so that the first outcome of each
    // reaction has the highest score. Scores that are equal after rounding
    // are in the order of the keys of their reactions. Without the
    // rounding, the order of two outcomes with equal scores depends on the
    // last bits of the scores, and these can differ between platforms.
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
        .filter_map(|(key, prediction)| seen.insert(key).then_some(prediction))
        .collect();

    let top = found.first().map_or(0.0, |best| best.score);
    let weights: Vec<f64> = found.iter().map(|p| 10f64.powf(p.score - top)).collect();
    let total: f64 = weights.iter().sum();
    found
        .into_iter()
        .zip(weights)
        .map(|(prediction, weight)| Prediction {
            share: Share::new(weight / total).expect("each weight is at most the total"),
            ..prediction
        })
        .filter(|prediction| prediction.share >= options.min_share)
        .collect()
}

/// Returns `score` in units of 10⁻⁹, rounded to an integer. Two scores
/// that differ only in their last bits give the same value.
fn rounded(score: f64) -> f64 {
    (score * 1e9).round()
}

/// Returns the outcomes of one rule, each with its score and terms. The
/// share of each outcome is 0, because the shares need all the outcomes of
/// the flask. [`predict`] sets them.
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
            share: Share::ZERO,
            terms,
        }
    })
}

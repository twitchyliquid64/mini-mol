//! Reaction prediction: the possible products of a flask, in order of
//! likelihood, each with the reasons for its position.
//!
//! A [`Rule`] is a forward [`Transform`](mm_rxn::Transform), the reagents
//! that the reaction needs, and the template atoms that its score uses.
//! [`predict`] runs each rule whose reagents are in the [`Flask`] on the
//! molecules in any order. It scores each outcome with the facts of
//! [`mm_react`], and returns the outcomes in order of share.
//!
//! # The score
//!
//! The score of an outcome is an estimate of the log₁₀ of its relative
//! rate. It is a sum of [`Term`]s, so each prediction states its reasons.
//! A score can be compared only with the scores of the same flask. The
//! share of an outcome is `10^score / Σ 10^score` over all outcomes of the
//! flask.
//!
//! - The nucleophile term is the estimate of Mayr's N that the site score
//!   of [`mm_react::reactive_sites`] gives, times a typical sensitivity
//!   (0.6).
//! - The steric term uses the substitution of each saturated carbon bonded
//!   to the nucleophile. It separates the two nitrogens of
//!   1,2-diaminopropane, which have the same site score.
//!
//! A rule with [`Sites::Unscored`] has no terms, so its outcomes have the
//! score 0.
//!
//! # The named reactions
//!
//! [`NAMED_REACTIONS`] is a table of 13 common reactions. Each has a
//! forward transform, written by hand, for prediction, and a
//! retrosynthetic transform for routes. It also has the reagent roles that
//! the forward rule needs, the usual reagents and the conditions.
//! [`RuleSet::standard`] has the forward rule of each.

mod named;
mod predict;
mod rule;
mod rules;
mod score;

pub use named::{NAMED_REACTIONS, NamedReaction, Reagent};
pub use predict::{Flask, PredictOptions, Prediction, predict};
pub use rule::{Need, Requirements, Rule, RuleError, Sites};
pub use rules::RuleSet;
pub use score::{Factor, Term};

//! [`PredictedCost`]: the cost of a step of a route from the probability of
//! its product in a prediction.

use mm_core::CheckedMolecule;
use mm_parse::smiles;
use mm_query::{MatchOptions, Query, Stereo, Target};
use mm_react::Conditions;
use mm_rxn::{Cost, RouteStep, Species, StepCost};

use crate::named::{NAMED_REACTIONS, NamedReaction};
use crate::predict::{Flask, PredictOptions, flat, predict};
use crate::probability::Probability;
use crate::rule::{Rule, Template};
use crate::rules::RuleSet;
use crate::share::Share;

/// What [`PredictedCost`] does with a step that no named reaction makes,
/// such as a step of a [`TransformSet`](mm_rxn::TransformSet) or of a
/// [`ReactionLibrary`](mm_rxn::ReactionLibrary).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Unpredicted {
    /// The step is not feasible, so the route search does not use it.
    Infeasible,
    /// The step costs the same as a predicted step with this share, for a
    /// rule with no listed probability ([`Probability::MEAN_LISTED`]).
    Share(Share),
}

/// The cost model of the route search that uses prediction
/// ([`mm_rxn::routes_with_cost`]).
///
/// The cost of a step is `1 − ln(listed × share)`. `share` is the share of
/// the wanted product when the reactants of the step react. `listed` is the
/// probability that the flask gives a listed product
/// ([`Competition::listed`](crate::Competition::listed)). A rule with no
/// value has [`Probability::MEAN_LISTED`], so that it is not cheaper than a
/// rule with a value. A step with the probability 1 costs 1, as in
/// [`mm_rxn::UnitCost`]. A step with the probability 0.1 costs 3.3. A step
/// with a competing site, or of a rule with frequent side reactions,
/// therefore costs more.
///
/// If the label of the step is the name of a named reaction, as for the
/// steps of [`NamedSteps`](crate::NamedSteps), the model uses that named
/// reaction only. Otherwise it tries each named reaction whose forward
/// rule makes the products of the step from its reactants. For each, it
/// predicts the flask of the reactants with the usual reagents of that
/// reaction, in its usual solvent
/// ([`NamedReaction::usual_solvent`]) and in a flask that meets the
/// conditions that the reaction needs, and it uses the largest probability. All the rules of the set
/// compete in each prediction.
///
/// A step whose label names a named reaction is not feasible if the
/// forward rule of that reaction does not make it, or if its probability is too
/// small to be different from 0 as an `f64`. A step that no named reaction
/// makes gets the cost of the [`Unpredicted`] setting. The default is the
/// cost of a share of 0.5: the model does not know the step, so it neither
/// prefers it nor removes it.
///
/// ```
/// use mm_predict::{PredictedCost, Probability, Unpredicted};
/// use mm_rxn::{Reaction, RouteStep, StepCost};
///
/// // No named reaction makes an ether from two alcohols.
/// let step = RouteStep::new(Reaction::parse("CCO.CO>>CCOC")?);
/// let half = PredictedCost::standard().cost(&step).unwrap();
/// let probability = 0.5 * Probability::MEAN_LISTED.value();
/// assert!((half.value() - (1.0 - probability.ln())).abs() < 1e-12);
/// let strict = PredictedCost::standard().with_unpredicted(Unpredicted::Infeasible);
/// assert_eq!(strict.cost(&step), None);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone)]
pub struct PredictedCost {
    /// The rules that compete in each prediction.
    rules: &'static RuleSet,
    /// Each named reaction, with its forward rule and its usual reagents.
    usual: Vec<Usual>,
    /// The cost of a step that no named reaction makes.
    unpredicted: Unpredicted,
}

/// A named reaction, its forward rule in the rule set, and the usual
/// reagents that have a SMILES.
#[derive(Debug, Clone)]
struct Usual {
    named: &'static NamedReaction,
    rule: &'static Template,
    reagents: Vec<CheckedMolecule>,
}

impl PredictedCost {
    /// Returns the model with the rules of [`RuleSet::standard`], the
    /// reagents of the [`NAMED_REACTIONS`], and the cost of a share of 0.5
    /// for a step that no named reaction makes.
    ///
    /// The function reads each reagent SMILES. Make the model once and use
    /// it for all the steps of a search.
    pub fn standard() -> PredictedCost {
        let rules = RuleSet::standard();
        let usual = NAMED_REACTIONS
            .iter()
            .map(|named| Usual {
                named,
                rule: rules
                    .by_name(named.name)
                    .and_then(Rule::as_template)
                    .expect("the standard rule set has the forward rule of each named reaction"),
                reagents: named
                    .reagents
                    .iter()
                    .filter_map(|reagent| reagent.smiles)
                    .map(|input| {
                        smiles::molecule(input).expect("each reagent SMILES of the table is valid")
                    })
                    .collect(),
            })
            .collect();
        PredictedCost {
            rules,
            usual,
            unpredicted: Unpredicted::Share(Share::new(0.5).expect("0.5 is from 0 to 1")),
        }
    }

    /// Returns the model with `unpredicted` as the cost of a step that no
    /// named reaction makes.
    pub fn with_unpredicted(self, unpredicted: Unpredicted) -> PredictedCost {
        PredictedCost {
            unpredicted,
            ..self
        }
    }

    /// Returns the largest probability of a prediction that makes each
    /// product of `step`, or `None` if no named reaction makes them. A
    /// prediction must have each configuration that a product of `step`
    /// states. It can also have a configuration that the product does not
    /// state. If the
    /// label of `step` names a named reaction, only that reaction is tried.
    /// The probability is the share times the listed probability of the
    /// competition, or times [`Probability::MEAN_LISTED`] if the competition
    /// has no value.
    ///
    /// ```
    /// use mm_predict::PredictedCost;
    /// use mm_rxn::{Reaction, RouteStep};
    ///
    /// let step = RouteStep::new(Reaction::parse("CC(=O)O.NCC>>CC(=O)NCC")?);
    /// assert!(PredictedCost::standard().probability(&step).unwrap().value() > 0.8);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn probability(&self, step: &RouteStep) -> Option<Probability> {
        let reaction = &step.reaction;
        let reactants: Vec<&CheckedMolecule> =
            reaction.reactants().iter().map(Species::molecule).collect();
        let wanted: Vec<Wanted> = reaction
            .products()
            .iter()
            .map(|species| Wanted::new(species.molecule()))
            .collect();
        let makes = |products: &[Species]| {
            wanted.iter().all(|wanted| {
                products
                    .iter()
                    .any(|species| wanted.agrees_with(species.molecule()))
            })
        };
        let named = named_of(step);
        self.usual
            .iter()
            .filter(|usual| named.is_none_or(|named| named.name == usual.named.name))
            .filter(|usual| {
                usual
                    .rule
                    .forward()
                    .run_unordered(&reactants)
                    .any(|outcome| makes(outcome.reaction().products()))
            })
            .filter_map(|usual| {
                let flask = Flask::new(reactants.iter().copied(), &usual.reagents)
                    .with_conditions(Conditions {
                        solvent: usual.named.usual_solvent(),
                        ..Conditions::default()
                    })
                    .meeting(usual.named.needs_conditions.iter().copied());
                let options = PredictOptions {
                    min_share: Share::ZERO,
                };
                let predicted = predict(&flask, self.rules, options);
                predicted
                    .predictions
                    .iter()
                    .filter(|prediction| makes(prediction.reaction.products()))
                    .map(|prediction| {
                        predicted.competitions[prediction.competition]
                            .listed
                            .unwrap_or(Probability::MEAN_LISTED)
                            .of_share(prediction.share)
                    })
                    .max_by(|a, b| a.value().total_cmp(&b.value()))
            })
            .max_by(|a, b| a.value().total_cmp(&b.value()))
    }
}

/// Returns the named reaction that the label of `step` names, if it names
/// one.
fn named_of(step: &RouteStep) -> Option<&'static NamedReaction> {
    step.label().and_then(NamedReaction::by_name)
}

/// Returns the cost of a step with the probability `probability`:
/// `1 − ln(probability)`, or `None` if that is not finite.
fn cost_of(probability: Probability) -> Option<Cost> {
    Cost::of_step(1.0 - probability.value().ln())
}

/// A product of a step that a prediction must make.
struct Wanted {
    /// The canonical SMILES with no stereo.
    flat: String,
    /// The product as a query. It has the stereo of the product.
    query: Query,
}

impl Wanted {
    fn new(molecule: &CheckedMolecule) -> Wanted {
        Wanted {
            flat: flat(molecule),
            query: Query::from_molecule(molecule),
        }
    }

    /// Returns `true` if `made` is the product. Each configuration that the
    /// product states must be in `made`. A configuration that only `made` has
    /// is accepted: a target with no geometry at its double bond does not
    /// exclude the trans alkene that the reaction makes.
    fn agrees_with(&self, made: &CheckedMolecule) -> bool {
        let options = MatchOptions {
            stereo: Stereo::Checked,
            ..MatchOptions::default()
        };
        flat(made) == self.flat
            && self
                .query
                .matches(&Target::new(made), options)
                .next()
                .is_some()
    }
}

impl StepCost for PredictedCost {
    /// Returns `1 − ln(p)` for the probability p of
    /// [`PredictedCost::probability`].
    /// If no named reaction makes the step, returns `None` if the label of
    /// the step names a named reaction, and the cost of the
    /// [`Unpredicted`] setting otherwise.
    fn cost(&self, step: &RouteStep) -> Option<Cost> {
        match (self.probability(step), named_of(step), self.unpredicted) {
            (Some(probability), _, _) => cost_of(probability),
            (None, Some(_), _) | (None, None, Unpredicted::Infeasible) => None,
            (None, None, Unpredicted::Share(share)) => {
                cost_of(Probability::MEAN_LISTED.of_share(share))
            }
        }
    }
}

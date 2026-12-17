//! [`PredictedCost`]: the cost of a step of a route from the share of its
//! product in a prediction.

use mm_core::CheckedMolecule;
use mm_parse::smiles;
use mm_rxn::{Cost, Reaction, Species, StepCost};

use crate::named::NAMED_REACTIONS;
use crate::predict::{Flask, PredictOptions, predict};
use crate::rules::RuleSet;
use crate::share::Share;

/// The cost model of the route search that uses prediction
/// ([`mm_rxn::routes_with_cost`]).
///
/// The cost of a step is `1 − ln(share)`. `share` is the share of the
/// wanted product when the reactants of the step react. A step with a
/// share of 1 costs 1, as in [`mm_rxn::UnitCost`]. A step with a share of
/// 0.1 costs 3.3. A step with a competing site therefore costs more.
///
/// The model tries each named reaction whose forward rule makes the
/// products of the step from its reactants. For each, it predicts the
/// flask of the reactants with the usual reagents of that reaction. It
/// uses the largest share. All the rules of the set compete in each
/// prediction. A step is not feasible if no named reaction makes it, or
/// if its share is too small to be different from 0 as an `f64`.
#[derive(Debug, Clone)]
pub struct PredictedCost {
    /// The forward rule of each named reaction, in the order of
    /// [`NAMED_REACTIONS`].
    rules: &'static RuleSet,
    /// The usual reagents of each named reaction that have a SMILES, in
    /// the same order as `rules`.
    reagents: Vec<Vec<CheckedMolecule>>,
}

impl PredictedCost {
    /// Returns the model with the rules of [`RuleSet::standard`] and the
    /// reagents of the [`NAMED_REACTIONS`].
    ///
    /// The function reads each forward template and each reagent SMILES.
    /// Make the model once and use it for all the steps of a search.
    pub fn standard() -> PredictedCost {
        let reagents = NAMED_REACTIONS
            .iter()
            .map(|named| {
                named
                    .reagents
                    .iter()
                    .filter_map(|reagent| reagent.smiles)
                    .map(|input| {
                        smiles::molecule(input).expect("each reagent SMILES of the table is valid")
                    })
                    .collect()
            })
            .collect();
        PredictedCost {
            rules: RuleSet::standard(),
            reagents,
        }
    }

    /// Returns the largest share of a prediction that makes each product of
    /// `step`, or `None` if no named reaction makes them.
    pub fn share(&self, step: &Reaction) -> Option<Share> {
        let reactants: Vec<&CheckedMolecule> =
            step.reactants().iter().map(Species::molecule).collect();
        let wanted: Vec<String> = step.products().iter().map(canonical).collect();
        let makes = |products: &[Species]| {
            let made: Vec<String> = products.iter().map(canonical).collect();
            wanted.iter().all(|key| made.contains(key))
        };
        self.rules
            .iter()
            .zip(&self.reagents)
            .filter(|(rule, _)| {
                rule.forward()
                    .run_unordered(&reactants)
                    .any(|outcome| makes(outcome.reaction().products()))
            })
            .filter_map(|(_, reagents)| {
                let flask = Flask::new(reactants.iter().copied(), reagents);
                let options = PredictOptions {
                    min_share: Share::ZERO,
                };
                predict(&flask, self.rules, options)
                    .into_iter()
                    .filter(|prediction| makes(prediction.reaction.products()))
                    .map(|prediction| prediction.share)
                    .max_by(|a, b| a.value().total_cmp(&b.value()))
            })
            .max_by(|a, b| a.value().total_cmp(&b.value()))
    }
}

/// Returns the canonical SMILES of the molecule of `species`.
fn canonical(species: &Species) -> String {
    smiles::write_canonical(species.molecule())
}

impl StepCost for PredictedCost {
    /// Returns `1 − ln(share)` for the share of [`PredictedCost::share`].
    fn cost(&self, step: &Reaction) -> Option<Cost> {
        self.share(step)
            .and_then(|share| Cost::of_step(1.0 - share.value().ln()))
    }
}

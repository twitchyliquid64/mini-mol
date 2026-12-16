//! [`PredictedCost`]: the cost of a step of a route from the share of its
//! product in a prediction.

use mm_core::CheckedMolecule;
use mm_parse::smiles;
use mm_rxn::{Cost, Reaction, StepCost};

use crate::named::NAMED_REACTIONS;
use crate::predict::{Flask, PredictOptions, predict};
use crate::rule::Rule;
use crate::rules::RuleSet;

/// The cost model of the route search that uses prediction
/// ([`mm_rxn::routes_with_cost`]).
///
/// The cost of a step is `1 − ln(share)`, where `share` is the share of the
/// wanted product when the reactants of the step react. A step with a
/// share of 1 costs 1, as in [`mm_rxn::UnitCost`]. A step with a share of
/// 0.1 costs 3.3. A step with a competing site therefore costs more.
///
/// For each named reaction whose forward rule makes the products of the
/// step from its reactants, the model predicts the flask of the reactants
/// with the usual reagents of that reaction, and uses the largest share.
/// All the rules of the set compete in each prediction. A step that no
/// named reaction makes is not feasible.
#[derive(Debug, Clone)]
pub struct PredictedCost {
    rules: RuleSet,
    /// The forward rule of each named reaction, with its usual reagents
    /// that have a SMILES.
    named: Vec<(Rule, Vec<CheckedMolecule>)>,
}

impl PredictedCost {
    /// Returns the model with the rules of [`RuleSet::standard`] and the
    /// reagents of the [`NAMED_REACTIONS`].
    pub fn standard() -> PredictedCost {
        let named = NAMED_REACTIONS
            .iter()
            .map(|named| {
                let reagents = named
                    .reagents
                    .iter()
                    .filter_map(|reagent| reagent.smiles)
                    .map(|input| {
                        smiles::molecule(input).expect("each reagent SMILES of the table is valid")
                    })
                    .collect();
                (named.rule(), reagents)
            })
            .collect();
        PredictedCost {
            rules: RuleSet::standard(),
            named,
        }
    }

    /// Returns the largest share of a prediction that makes each product of
    /// `step`, or `None` if no named reaction makes them.
    pub fn share(&self, step: &Reaction) -> Option<f64> {
        let reactants: Vec<&CheckedMolecule> = step
            .reactants()
            .iter()
            .map(|species| species.molecule())
            .collect();
        let wanted: Vec<String> = step
            .products()
            .iter()
            .map(|species| smiles::write_canonical(species.molecule()))
            .collect();
        let makes = |products: &[mm_rxn::Species]| {
            let made: Vec<String> = products
                .iter()
                .map(|species| smiles::write_canonical(species.molecule()))
                .collect();
            wanted.iter().all(|key| made.contains(key))
        };
        self.named
            .iter()
            .filter(|(rule, _)| {
                rule.forward()
                    .run_unordered(&reactants)
                    .any(|outcome| makes(outcome.reaction().products()))
            })
            .filter_map(|(_, reagents)| {
                let reagents: Vec<&CheckedMolecule> = reagents.iter().collect();
                let flask = Flask {
                    molecules: &reactants,
                    reagents: &reagents,
                    conditions: Default::default(),
                };
                predict(&flask, &self.rules, PredictOptions { min_share: 0.0 })
                    .into_iter()
                    .filter(|prediction| makes(prediction.reaction.products()))
                    .map(|prediction| prediction.share)
                    .max_by(f64::total_cmp)
            })
            .max_by(f64::total_cmp)
    }
}

impl StepCost for PredictedCost {
    /// Returns `1 − ln(share)` for the share of [`PredictedCost::share`].
    fn cost(&self, step: &Reaction) -> Option<Cost> {
        self.share(step)
            .and_then(|share| Cost::of_step(1.0 - share.ln()))
    }
}

//! [`NamedSteps`]: the retrosynthetic steps of the named reactions, for the
//! route search of `mm-rxn`.

use mm_core::CheckedMolecule;
use mm_rxn::{RouteStep, StepSource, Transform};

use crate::named::{NAMED_REACTIONS, NamedReaction};

/// The step source of the [`NAMED_REACTIONS`] for
/// [`mm_rxn::routes_with_cost`]. A step is a retrosynthetic transform of
/// a named reaction applied to a molecule.
///
/// The label of each step is the [`name`](NamedReaction::name) of its named
/// reaction. [`NamedReaction::by_name`] returns the named reaction of a
/// label. [`PredictedCost`](crate::PredictedCost) uses the label to predict
/// the step with the forward rule of the same named reaction.
///
/// ```
/// use mm_parse::smiles;
/// use mm_predict::{NamedSteps, PredictedCost};
/// use mm_rxn::{RouteOptions, Stock};
///
/// let target = smiles::molecule("CC(=O)NCc1ccccc1").unwrap();
/// let stock = [smiles::molecule("CC(=O)O").unwrap(), smiles::molecule("NCc1ccccc1").unwrap()];
/// let found = mm_rxn::routes_with_cost(
///     &target,
///     &NamedSteps::new(),
///     &PredictedCost::standard(),
///     &Stock::from_molecules(&stock),
///     RouteOptions::default(),
/// );
/// assert_eq!(found[0].steps()[0].label(), Some("amide coupling"));
/// ```
#[derive(Debug, Clone)]
pub struct NamedSteps {
    transforms: Vec<(&'static NamedReaction, Transform)>,
}

impl NamedSteps {
    /// Returns the source with the retrosynthetic transforms of the named
    /// reactions.
    pub fn new() -> NamedSteps {
        let transforms = NAMED_REACTIONS
            .iter()
            .flat_map(|named| {
                named
                    .retro_transforms()
                    .map(move |transform| (named, transform))
            })
            .collect();
        NamedSteps { transforms }
    }
}

impl Default for NamedSteps {
    /// Returns [`NamedSteps::new`].
    fn default() -> NamedSteps {
        NamedSteps::new()
    }
}

impl StepSource for NamedSteps {
    fn steps(&self, product: &CheckedMolecule) -> Vec<RouteStep> {
        self.transforms
            .iter()
            .flat_map(|(named, transform)| {
                transform
                    .run(&[product])
                    .expect("each retrosynthetic transform has one reactant template")
                    .map(|outcome| {
                        RouteStep::labelled(outcome.into_reaction().reversed(), named.name)
                    })
            })
            .collect()
    }
}

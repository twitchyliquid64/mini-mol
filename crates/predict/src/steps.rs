//! [`NamedSteps`]: the retrosynthetic steps of the named reactions, for the
//! route search of `mm-rxn`.

use std::cell::RefCell;
use std::collections::HashMap;

use mm_core::CheckedMolecule;
use mm_rxn::{Reaction, StepSource, Transform};

use crate::named::{NAMED_REACTIONS, NamedReaction};

/// The step source of the [`NAMED_REACTIONS`] for
/// [`mm_rxn::routes_with_cost`]. A step is the retrosynthetic transform of
/// a named reaction applied to a molecule.
///
/// The source records the named reaction of each step that it gives.
/// [`name_of`](Self::name_of) returns it for a reaction of a route. Use
/// the source with [`PredictedCost`](crate::PredictedCost) to rank the
/// routes by the predicted share of each step.
///
/// The record uses a [`RefCell`], so the source is not [`Sync`]. Make one
/// source for each search.
///
/// ```
/// use mm_parse::smiles;
/// use mm_predict::{NamedSteps, PredictedCost};
/// use mm_rxn::{RouteOptions, Stock};
///
/// let target = smiles::molecule("CC(=O)NCc1ccccc1").unwrap();
/// let stock = [smiles::molecule("CC(=O)O").unwrap(), smiles::molecule("NCc1ccccc1").unwrap()];
/// let steps = NamedSteps::new();
/// let found = mm_rxn::routes_with_cost(
///     &target,
///     &steps,
///     &PredictedCost::standard(),
///     &Stock::from_molecules(&stock),
///     RouteOptions::default(),
/// );
/// let reaction = found[0].reactions()[0];
/// assert_eq!(steps.name_of(reaction).map(|named| named.name), Some("amide coupling"));
/// ```
#[derive(Debug)]
pub struct NamedSteps {
    transforms: Vec<(&'static NamedReaction, Transform)>,
    /// The named reaction of each step given so far, by the canonical
    /// reaction SMILES of the step.
    made_by: RefCell<HashMap<String, &'static NamedReaction>>,
}

impl NamedSteps {
    /// Returns the source with the retrosynthetic transform of each named
    /// reaction that has one.
    pub fn new() -> NamedSteps {
        let transforms = NAMED_REACTIONS
            .iter()
            .filter_map(|named| Some((named, named.retro_transform()?)))
            .collect();
        NamedSteps {
            transforms,
            made_by: RefCell::new(HashMap::new()),
        }
    }

    /// Returns the named reaction that gave `reaction`, or `None` if this
    /// source did not give it.
    pub fn name_of(&self, reaction: &Reaction) -> Option<&'static NamedReaction> {
        self.made_by
            .borrow()
            .get(&reaction.to_canonical_smiles())
            .copied()
    }
}

impl Default for NamedSteps {
    /// Returns [`NamedSteps::new`].
    fn default() -> NamedSteps {
        NamedSteps::new()
    }
}

impl StepSource for NamedSteps {
    fn steps(&self, product: &CheckedMolecule) -> Vec<Reaction> {
        let steps: Vec<(&'static NamedReaction, Reaction)> = self
            .transforms
            .iter()
            .flat_map(|(named, transform)| {
                transform
                    .run(&[product])
                    .expect("each retrosynthetic transform has one reactant template")
                    .map(move |outcome| (*named, outcome.into_reaction().reversed()))
            })
            .collect();
        let mut made_by = self.made_by.borrow_mut();
        steps
            .into_iter()
            .map(|(named, reaction)| {
                made_by.insert(reaction.to_canonical_smiles(), named);
                reaction
            })
            .collect()
    }
}

//! The combustion generator: a fuel and oxygen, with ignition.
//!
//! The fuel is a molecule of the elements C, H, O, N and S only. Complete
//! combustion gives CO₂, H₂O, N₂ and SO₂. The balancer gives the
//! coefficients.
//!
//! The rule needs [`Condition::Ignition`]. A flask with oxygen and no
//! ignition gives no combustion, so the rule does not compete with the
//! organic rules in each flask that has oxygen.
//!
//! # Limits
//!
//! The flask has no amounts, so the model does not know whether the oxygen
//! is enough. A fuel with carbon has a second outcome, the incomplete
//! combustion to carbon monoxide, with a lower score
//! ([`Factor::IncompleteCombustion`]). The model does not give soot.
//! The complete combustion has the term [`Factor::NoRateModel`], so its
//! score is 0.
//! Nitrogen always gives N₂, and not an oxide of nitrogen.

use std::sync::LazyLock;

use mm_core::{CheckedMolecule, Element};
use mm_parse::smiles;

use crate::predict::Flask;
use crate::redox::{generated, pairs};
use crate::rule::{Condition, Generated, Generator, Requirements, Rule};
use crate::score::{Factor, NO_RATE_MODEL, Term};

/// The term of an incomplete combustion ([`Factor::IncompleteCombustion`]).
const INCOMPLETE_COMBUSTION: f64 = -1.0;

/// Returns the combustion rule.
pub(crate) fn rules() -> impl Iterator<Item = Rule> {
    let requires = Requirements {
        conditions: vec![Condition::Ignition],
        ..Requirements::none()
    };
    std::iter::once(Generator::new("combustion", requires, combustion).into())
}

/// The molecules that the generator makes or compares with.
struct Known {
    oxygen: CheckedMolecule,
    carbon_dioxide: CheckedMolecule,
    carbon_monoxide: CheckedMolecule,
    water: CheckedMolecule,
    nitrogen: CheckedMolecule,
    sulfur_dioxide: CheckedMolecule,
}

static KNOWN: LazyLock<Known> = LazyLock::new(|| {
    let read = |input: &str| smiles::molecule(input).expect("each SMILES of the table is valid");
    Known {
        oxygen: read("O=O"),
        carbon_dioxide: read("O=C=O"),
        carbon_monoxide: read("[C-]#[O+]"),
        water: read("O"),
        nitrogen: read("N#N"),
        sulfur_dioxide: read("O=S=O"),
    }
});

/// The numbers of atoms of a fuel.
struct Fuel {
    carbon: u32,
    hydrogen: u32,
    oxygen: u32,
    nitrogen: u32,
    sulfur: u32,
}

impl Fuel {
    /// Returns the numbers of atoms of `molecule`, or `None` if the
    /// molecule is not a fuel. A fuel has one component, no charge, only
    /// the elements C, H, O, N and S, and it needs oxygen to burn.
    fn of(molecule: &CheckedMolecule) -> Option<Fuel> {
        let formula = molecule.formula();
        let allowed = [
            Element::Carbon,
            Element::Hydrogen,
            Element::Oxygen,
            Element::Nitrogen,
            Element::Sulfur,
        ];
        let plain = formula.charge() == 0
            && formula.wildcards() == 0
            && mm_algo::components(molecule).len() == 1
            && formula
                .iter()
                .all(|(element, _)| allowed.contains(&element));
        let fuel = Fuel {
            carbon: formula.count(Element::Carbon),
            hydrogen: formula.count(Element::Hydrogen),
            oxygen: formula.count(Element::Oxygen),
            nitrogen: formula.count(Element::Nitrogen),
            sulfur: formula.count(Element::Sulfur),
        };
        (plain && fuel.needs_oxygen()).then_some(fuel)
    }

    /// Returns `true` if the complete combustion uses oxygen. For
    /// CₓHᵧO_zN_wS_v, the number of O₂ molecules is x + y/4 − z/2 + v. So
    /// CO₂, H₂O, N₂ and SO₂ are not fuels.
    fn needs_oxygen(&self) -> bool {
        4 * self.carbon + self.hydrogen + 4 * self.sulfur > 2 * self.oxygen
    }

    /// Returns the products of the combustion, with `carbon_oxide` as the
    /// product of the carbon.
    fn products(&self, carbon_oxide: &CheckedMolecule) -> Vec<CheckedMolecule> {
        [
            (self.carbon, carbon_oxide),
            (self.hydrogen, &KNOWN.water),
            (self.nitrogen, &KNOWN.nitrogen),
            (self.sulfur, &KNOWN.sulfur_dioxide),
        ]
        .into_iter()
        .filter(|&(count, _)| count > 0)
        .map(|(_, product)| product.clone())
        .collect()
    }
}

/// A fuel and oxygen give CO₂, H₂O, N₂ and SO₂. A fuel with carbon also
/// gives a second outcome with CO in place of CO₂.
fn combustion(flask: &Flask<'_>) -> Vec<Generated> {
    pairs(flask)
        .filter(|(_, oxygen)| KNOWN.oxygen.is_same_molecule(oxygen))
        .filter_map(|(molecule, oxygen)| Some((molecule, oxygen, Fuel::of(molecule)?)))
        .flat_map(|(molecule, oxygen, fuel)| {
            let complete = generated(
                &[molecule, oxygen],
                fuel.products(&KNOWN.carbon_dioxide),
                vec![NO_RATE_MODEL],
            );
            // The incomplete combustion of a fuel such as CO or CH₂O₂ uses
            // no oxygen. The balancer then finds no equation.
            let incomplete = (fuel.carbon > 0)
                .then(|| {
                    generated(
                        &[molecule, oxygen],
                        fuel.products(&KNOWN.carbon_monoxide),
                        vec![Term {
                            factor: Factor::IncompleteCombustion,
                            value: INCOMPLETE_COMBUSTION,
                        }],
                    )
                })
                .flatten();
            complete.into_iter().chain(incomplete)
        })
        .collect()
}

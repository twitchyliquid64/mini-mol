//! The score of an outcome: a sum of named terms, each an estimate of a
//! part of the log₁₀ of a relative rate.

use std::fmt;

use mm_core::{AtomId, AtomMap, CheckedMolecule, Element};
use mm_react::{Carbon, Reactant, ReactiveSites, Substitution, carbons, reactive_sites};
use mm_rxn::Outcome;

use crate::rule::Sites;

/// One part of the score of a prediction, in units of log₁₀ of a relative
/// rate.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Term {
    /// What the term measures.
    pub factor: Factor,
    /// The value of the term.
    pub value: f64,
}

impl fmt::Display for Term {
    /// Writes the name of the factor and the value, for example
    /// `steric hindrance -0.78`.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{} {:+.2}", self.factor.name(), self.value)
    }
}

/// What a [`Term`] measures.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Factor {
    /// The strength of the nucleophile site, from the score of
    /// [`mm_react::reactive_sites`].
    Nucleophile,
    /// The steric hindrance at the nucleophile site, from the substitution
    /// of the saturated carbons bonded to it.
    StericHindrance,
}

impl Factor {
    /// Returns the name of the factor, for example `nucleophile`.
    pub const fn name(self) -> &'static str {
        match self {
            Factor::Nucleophile => "nucleophile",
            Factor::StericHindrance => "steric hindrance",
        }
    }
}

/// The lowest value of Mayr's N that a nucleophile score of 0 stands for.
/// [`mm_react::reactive_sites`] uses the same scale.
const N_LEAST: f64 = -8.0;

/// The range of Mayr's N that the nucleophile score from 0 to 1 covers.
const N_SPAN: f64 = 30.0;

/// The nucleophile-specific sensitivity `s` of Mayr's equation
/// `log k = s (N + E)`. A typical value for an amine is 0.6. It converts a
/// difference of N into a difference of log₁₀ of the rate.
const SENSITIVITY: f64 = 0.6;

/// The facts of the molecules of a flask that the scores use. Each is
/// found once for each molecule.
pub(crate) struct Perceived {
    molecules: Vec<Facts>,
}

struct Facts {
    sites: ReactiveSites,
    carbons: AtomMap<Option<Carbon>>,
}

impl Perceived {
    pub(crate) fn of(molecules: &[&CheckedMolecule]) -> Perceived {
        let molecules = molecules
            .iter()
            .map(|&molecule| {
                let reactant = Reactant::new(molecule);
                Facts {
                    sites: reactive_sites(&reactant),
                    carbons: carbons(&reactant),
                }
            })
            .collect();
        Perceived { molecules }
    }
}

/// Returns the terms of the score of `outcome`, an outcome of a rule with
/// the sites `sites`. `molecules` are the molecules that the rule ran on.
pub(crate) fn terms(
    sites: Sites,
    outcome: &Outcome,
    molecules: &[&CheckedMolecule],
    perceived: &Perceived,
) -> Vec<Term> {
    match sites {
        Sites::Unscored => Vec::new(),
        Sites::Nucleophile { nucleophile } => {
            let found = outcome
                .atom_of(nucleophile)
                .expect("Rule::new checks that a template atom has the class");
            let facts = &perceived.molecules[found.molecule];
            let molecule = molecules[found.molecule];
            vec![
                Term {
                    factor: Factor::Nucleophile,
                    value: nucleophile_term(&facts.sites, found.atom),
                },
                Term {
                    factor: Factor::StericHindrance,
                    value: steric_term(molecule, &facts.carbons, found.atom),
                },
            ]
        }
    }
}

/// Returns the nucleophile term of `atom`: the estimate of Mayr's N that
/// its score gives, times [`SENSITIVITY`]. An atom that is not a listed
/// nucleophile gets the lowest value of the scale.
fn nucleophile_term(sites: &ReactiveSites, atom: AtomId) -> f64 {
    let score = sites
        .nucleophiles
        .iter()
        .find(|site| site.atom == atom)
        .map_or(0.0, |site| site.score);
    SENSITIVITY * (N_LEAST + N_SPAN * score)
}

/// Returns the steric term of the nucleophile `atom`: the sum, over the
/// saturated carbons bonded to it, of a change of N for the substitution
/// of the carbon, times [`SENSITIVITY`].
///
/// The changes of N come from the measured values for the amines in water
/// (Brotzel, Chu and Mayr, *J. Org. Chem.* 2007, **72**, 3679):
/// methylamine 13.9, propylamine 13.3, isopropylamine 12.0 and
/// tert-butylamine 10.5. Propylamine is the reference.
/// The score of [`mm_react::reactive_sites`] does not include this
/// effect.
fn steric_term(molecule: &CheckedMolecule, carbons: &AtomMap<Option<Carbon>>, atom: AtomId) -> f64 {
    let change = molecule
        .atom(atom)
        .neighbours()
        .filter(|to| to.is(Element::Carbon))
        .filter_map(|to| carbons[to.id()].and_then(Carbon::saturated))
        .map(|saturated| match saturated.substitution {
            Substitution::Methyl => 0.5,
            Substitution::Primary => 0.0,
            Substitution::Secondary => -1.3,
            Substitution::Tertiary | Substitution::Quaternary => -2.8,
        })
        .sum::<f64>();
    SENSITIVITY * change
}

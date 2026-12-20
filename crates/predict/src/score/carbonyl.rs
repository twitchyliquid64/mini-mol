//! The terms of the reactions of a nucleophile with a C=O
//! ([`RateModel::Nucleophile`](crate::rule::RateModel::Nucleophile)) and of
//! a hydride reduction of a C=O
//! ([`RateModel::Reduction`](crate::rule::RateModel::Reduction)).

use mm_core::{AtomId, AtomMap, CheckedMolecule, Element};
use mm_react::{Carbon, Substitution};
use mm_rxn::MatchedAtom;

use super::{
    Context, Factor, REFERENCES, SENSITIVITY, Term, electrophile_value, nucleophile_term, term,
};

/// Returns the terms of a reaction in which the atom `nucleophile` forms
/// the new bond: the nucleophile and the steric hindrance at it.
pub(super) fn nucleophile(context: &Context<'_>, nucleophile: MatchedAtom) -> Vec<Term> {
    let facts = context.facts(nucleophile);
    vec![
        term(
            Factor::Nucleophile,
            nucleophile_term(&facts.sites, nucleophile.atom),
        ),
        term(
            Factor::StericHindrance,
            nucleophile_steric_term(
                context.molecule(nucleophile),
                &facts.carbons,
                nucleophile.atom,
            ),
        ),
    ]
}

/// Returns the terms of the reduction of the C=O carbon `carbon`: the
/// electrophile, and the hydride donor if the flask has a strong one.
pub(super) fn reduction(context: &Context<'_>, carbon: MatchedAtom) -> Vec<Term> {
    let refs = &*REFERENCES;
    let electrophile = term(
        Factor::Electrophile,
        electrophile_value(&context.facts(carbon).sites, carbon.atom) - refs.electrophile,
    );
    let hydride = context
        .perceived
        .strong_hydride
        .then(|| term(Factor::HydrideDonor, refs.strong_hydride));
    [Some(electrophile), hydride]
        .into_iter()
        .flatten()
        .collect()
}

/// Returns the steric term of the nucleophile `atom`: the sum, over the
/// saturated carbons bonded to it, of a change of N for the substitution
/// of the carbon, times [`SENSITIVITY`].
///
/// The changes of N come from the measured values for the amines in water
/// (Brotzel, Chu and Mayr, *J. Org. Chem.* 2007, **72**, 3679):
/// methylamine 13.9, propylamine 13.3, isopropylamine 12.0 and
/// tert-butylamine 10.5. Propylamine is the reference. The score of
/// [`mm_react::reactive_sites`] does not include this effect.
fn nucleophile_steric_term(
    molecule: &CheckedMolecule,
    carbons: &AtomMap<Option<Carbon>>,
    atom: AtomId,
) -> f64 {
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

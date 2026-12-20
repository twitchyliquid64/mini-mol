//! The terms of an electrophilic addition to a C=C
//! ([`RateModel::Addition`](crate::rule::RateModel::Addition)).

use mm_core::AtomId;
use mm_react::{ReactiveSites, single_bonded_substituents};
use mm_rxn::MatchedAtom;

use super::{Context, Factor, REFERENCES, Term, nucleophile_value, term};

/// Returns the terms of an addition at the π carbon `carbon`: the π site
/// and the substitution of the carbon.
pub(super) fn addition(context: &Context<'_>, carbon: MatchedAtom) -> Vec<Term> {
    let molecule = context.molecule(carbon);
    vec![
        term(
            Factor::PiSite,
            pi_site_term(&context.facts(carbon).sites, carbon.atom),
        ),
        term(
            Factor::PiSubstitution,
            PI_SUBSTITUENT * f64::from(single_bonded_substituents(molecule.atom(carbon.atom))),
        ),
    ]
}

/// The term of an addition for each substituent of the π carbon that bonds
/// to the electrophile. It orders the two carbons of an alkene that
/// [`mm_react::reactive_sites`] gives the same π-site score.
const PI_SUBSTITUENT: f64 = -1.0;

/// Returns the π-site term of `atom` in an addition: its
/// [`nucleophile_value`] minus that of the CH₂ of propene.
fn pi_site_term(sites: &ReactiveSites, atom: AtomId) -> f64 {
    nucleophile_value(sites, atom) - REFERENCES.pi_site
}

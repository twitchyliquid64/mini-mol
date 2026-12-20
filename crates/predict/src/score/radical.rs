//! The terms of a radical halogenation of a C–H
//! ([`RateModel::RadicalSubstitution`](crate::rule::RateModel::RadicalSubstitution)).

use mm_core::Element;
use mm_react::{Adjacent, Carbon, Saturated, Substitution};
use mm_rxn::MatchedAtom;

use super::{Context, Factor, Term, term};

/// Returns the terms of the substitution of a hydrogen of `carbon` by the
/// halogen `halogen`: the stability of the radical and the number of
/// hydrogens.
pub(super) fn halogenation(
    context: &Context<'_>,
    carbon: MatchedAtom,
    halogen: MatchedAtom,
) -> Vec<Term> {
    let molecule = context.molecule(carbon);
    let saturated = context.facts(carbon).carbons[carbon.atom].and_then(Carbon::saturated);
    let element = context.molecule(halogen).atom(halogen.atom).element();
    vec![
        term(
            Factor::RadicalStability,
            radical_term(saturated, element == Some(Element::Bromine)),
        ),
        term(
            Factor::Hydrogens,
            (f64::from(molecule.hydrogens(carbon.atom)) / 3.0).log10(),
        ),
    ]
}

/// Returns the term of the stability of the radical on the carbon
/// `saturated`: the log₁₀ of the textbook selectivity for one hydrogen,
/// relative to a primary hydrogen. Bromine is selective (1 : 82 : 1600).
/// Chlorine is not (1 : 3.9 : 5.1).
///
/// An allylic or a benzylic carbon has more: +3.7 for bromine and +0.1 for
/// chlorine, and 0.6 times the value of its substitution. A hydrogen of
/// toluene reacts with a bromine atom about 3 times as fast as a tertiary
/// hydrogen, and with a chlorine atom about 1.3 times as fast as a primary
/// hydrogen (Russell, in *Free Radicals*, ed. Kochi, 1973).
fn radical_term(saturated: Option<Saturated>, bromine: bool) -> f64 {
    let (secondary, tertiary) = if bromine { (82.0, 1600.0) } else { (3.9, 5.1) };
    let ratio: f64 = match saturated.map(|saturated| saturated.substitution) {
        Some(Substitution::Secondary) => secondary,
        Some(Substitution::Tertiary | Substitution::Quaternary) => tertiary,
        Some(Substitution::Primary | Substitution::Methyl) | None => 1.0,
    };
    let conjugated = saturated.is_some_and(|saturated| {
        saturated.adjacent.contains(Adjacent::ALLYLIC)
            || saturated.adjacent.contains(Adjacent::BENZYLIC)
    });
    if conjugated {
        0.6 * ratio.log10() + if bromine { 3.7 } else { 0.1 }
    } else {
        ratio.log10()
    }
}

//! The terms of an elimination: E2
//! ([`RateModel::Elimination`](crate::rule::RateModel::Elimination)) and the
//! E1 dehydration of an alcohol
//! ([`RateModel::Dehydration`](crate::rule::RateModel::Dehydration)).

use mm_core::{AtomId, CheckedMolecule, Element};
use mm_react::{AlkeneSubstitution, AntiHydrogen, Carbon, Substitution};
use mm_rxn::MatchedAtom;

use super::substitution::leaving_term;
use super::{Context, Factor, Term, nucleophile_term, term};

/// Returns the terms of an E2 elimination by `base` of a hydrogen of
/// `beta` and the leaving group of `carbon`: the base, the substitution of
/// the alkene, the anti-periplanar hydrogen and the leaving group.
pub(super) fn e2(
    context: &Context<'_>,
    base: MatchedAtom,
    carbon: MatchedAtom,
    beta: MatchedAtom,
) -> Vec<Term> {
    let basic = context.facts(base);
    let substrate = context.facts(carbon);
    let group = substrate
        .leaving
        .iter()
        .find(|group| group.carbon == carbon.atom);
    let found = group.and_then(|group| group.beta.iter().find(|b| b.atom == beta.atom));
    let alkene = found.map(|found| {
        let zaitsev = alkene_term(found.alkene);
        term(
            Factor::AlkeneSubstitution,
            if basic.bulky { -zaitsev } else { zaitsev },
        )
    });
    let anti = found
        .filter(|found| found.anti_hydrogen == AntiHydrogen::Absent)
        .map(|_| term(Factor::AntiPeriplanar, NO_ANTI_HYDROGEN));
    [
        Some(term(
            Factor::Base,
            nucleophile_term(&basic.sites, base.atom) + E2_OFFSET,
        )),
        alkene,
        anti,
        group.map(|group| term(Factor::LeavingGroup, leaving_term(group))),
    ]
    .into_iter()
    .flatten()
    .collect()
}

/// Returns the terms of the dehydration of the alcohol `carbon` with a
/// hydrogen of `beta`: the carbocation and the substitution of the alkene.
pub(super) fn dehydration(
    context: &Context<'_>,
    carbon: MatchedAtom,
    beta: MatchedAtom,
) -> Vec<Term> {
    let substitution = context.facts(carbon).carbons[carbon.atom]
        .and_then(Carbon::saturated)
        .map(|saturated| saturated.substitution);
    vec![
        term(Factor::Carbocation, carbocation_term(substitution)),
        term(
            Factor::AlkeneSubstitution,
            dehydration_alkene_term(context.molecule(carbon), carbon.atom, beta.atom),
        ),
    ]
}

/// The term that sets an E2 elimination against an SN2 substitution with
/// the same base and substrate. With it, ethoxide gives mostly the SN2
/// product of a primary bromide (about 9:1) and mostly the E2 product of a
/// secondary bromide.
const E2_OFFSET: f64 = -1.0;

/// The term of an E2 elimination in which no β hydrogen can be
/// anti-periplanar to the leaving group.
const NO_ANTI_HYDROGEN: f64 = -6.0;

/// Returns the term of the substitution of the alkene that an elimination
/// forms, for a base that is not bulky (Zaitsev's rule). A bulky base gets
/// the negative value (Hofmann's rule).
fn alkene_term(substitution: AlkeneSubstitution) -> f64 {
    match substitution {
        AlkeneSubstitution::Unsubstituted | AlkeneSubstitution::Mono => 0.0,
        AlkeneSubstitution::Geminal
        | AlkeneSubstitution::Cis
        | AlkeneSubstitution::Trans
        | AlkeneSubstitution::Vicinal => 0.5,
        AlkeneSubstitution::Tri => 1.0,
        AlkeneSubstitution::Tetra => 1.5,
    }
}

/// Returns the carbocation term of an alcohol carbon with the substitution
/// `substitution` in an E1 dehydration. The values give the textbook order
/// tertiary > secondary > primary. They are not fitted. The rule needs
/// [`Condition::Heat`](crate::Condition::Heat), so the values do not stand
/// in for the temperature. They are negative because an E1 dehydration is
/// slow even in a heated flask. With them, a Boc deprotection, which is
/// unscored, comes before the dehydration of any alcohol in a heated flask
/// with a strong acid, and a Fischer esterification comes before the
/// dehydration of a primary or a secondary alcohol. A tertiary alcohol
/// dehydrates first.
fn carbocation_term(substitution: Option<Substitution>) -> f64 {
    match substitution {
        Some(Substitution::Tertiary | Substitution::Quaternary) => -2.0,
        Some(Substitution::Secondary) => -6.0,
        Some(Substitution::Primary | Substitution::Methyl) | None => -8.0,
    }
}

/// Returns the term of the substitution of the alkene that the
/// dehydration of the OH on `carbon` with a hydrogen of `beta` forms. It
/// has the values of [`alkene_term`]: 0 for one substituent, then 0.5 for
/// each more substituent.
fn dehydration_alkene_term(molecule: &CheckedMolecule, carbon: AtomId, beta: AtomId) -> f64 {
    let heavy = |atom: AtomId| {
        molecule
            .atom(atom)
            .neighbours()
            .filter(|to| !to.is(Element::Hydrogen))
            .count()
    };
    // The carbon loses the oxygen, and each carbon of the alkene does not
    // count the other as a substituent.
    let substituents = (heavy(carbon) + heavy(beta)).saturating_sub(3);
    0.5 * f64::from(
        u32::try_from(substituents.saturating_sub(1)).expect("an atom has few neighbours"),
    )
}

//! The terms of a substitution at a saturated carbon: SN2
//! ([`RateModel::Substitution`](crate::rule::RateModel::Substitution)) and
//! SN1 ([`RateModel::Ionisation`](crate::rule::RateModel::Ionisation)).

use mm_core::{AtomId, AtomMap};
use mm_react::{Adjacent, Carbon, LeavingGroup, LeavingGroupKind, Saturated, Substitution};
use mm_rxn::MatchedAtom;

use super::{Context, Factor, REFERENCES, Term, nucleophile_term, term};

/// Returns the terms of an SN2 substitution of the leaving group of
/// `carbon` by `nucleophile`: the nucleophile, the steric hindrance, the
/// adjacent π system and the leaving group. Returns `None` if the
/// nucleophile is a halide ion and the leaving group is not better
/// ([`exchanges`]).
pub(super) fn sn2(
    context: &Context<'_>,
    nucleophile: MatchedAtom,
    carbon: MatchedAtom,
) -> Option<Vec<Term>> {
    let attacking = context.facts(nucleophile);
    let substrate = context.facts(carbon);
    let leaving = substrate
        .leaving
        .iter()
        .find(|group| group.carbon == carbon.atom);
    let halide = context
        .molecule(nucleophile)
        .atom(nucleophile.atom)
        .element()
        .and_then(LeavingGroupKind::from_halogen)
        .and_then(LeavingGroupKind::halide_rank);
    // A halide ion substitutes only a better leaving group.
    if let (Some(halide), Some(group)) = (halide, leaving)
        && !exchanges(halide, group.kind)
    {
        return None;
    }
    let bulky = if attacking.bulky {
        BULKY_NUCLEOPHILE
    } else {
        0.0
    };
    let saturated = substrate.carbons[carbon.atom].and_then(Carbon::saturated);
    Some(
        [
            Some(term(
                Factor::Nucleophile,
                nucleophile_term(&attacking.sites, nucleophile.atom),
            )),
            Some(term(
                Factor::StericHindrance,
                substitution_steric_term(&substrate.carbons, carbon.atom)
                    + saturated.map_or(0.0, beta_branching_term)
                    + bulky,
            )),
            saturated
                .map(|saturated| adjacent_pi_term(saturated.adjacent))
                .filter(|&value| value != 0.0)
                .map(|value| term(Factor::AdjacentPi, value)),
            leaving.map(|group| term(Factor::LeavingGroup, leaving_term(group))),
        ]
        .into_iter()
        .flatten()
        .collect(),
    )
}

/// Returns the terms of an SN1 substitution at `carbon`: the carbocation
/// and the leaving group.
pub(super) fn sn1(context: &Context<'_>, carbon: MatchedAtom) -> Vec<Term> {
    let facts = context.facts(carbon);
    let saturated = facts.carbons[carbon.atom].and_then(Carbon::saturated);
    [
        Some(term(Factor::Carbocation, ionisation_term(saturated))),
        facts
            .leaving
            .iter()
            .find(|group| group.carbon == carbon.atom)
            .map(|group| term(Factor::LeavingGroup, leaving_term(group))),
    ]
    .into_iter()
    .flatten()
    .collect()
}

/// The steric term of an SN2 substitution for a bulky nucleophile, such
/// as tert-butoxide. With it, such a base gives mostly the E2 product of a
/// primary bromide.
const BULKY_NUCLEOPHILE: f64 = -2.0;

/// Returns the steric term of an SN2 substitution at the saturated
/// `carbon`. The values are the log₁₀ of the textbook relative rates of
/// the SN2 reactions of the alkyl bromides: methyl 30, ethyl 1, isopropyl
/// 0.025 and tert-butyl about 10⁻⁶.
fn substitution_steric_term(carbons: &AtomMap<Option<Carbon>>, carbon: AtomId) -> f64 {
    carbons[carbon]
        .and_then(Carbon::saturated)
        .map_or(0.0, |saturated| match saturated.substitution {
            Substitution::Methyl => 1.5,
            Substitution::Primary => 0.0,
            Substitution::Secondary => -1.6,
            Substitution::Tertiary | Substitution::Quaternary => -6.0,
        })
}

/// Returns the leaving-group term of `group`, relative to bromide.
///
/// A halide or a sulfonate has the log₁₀ of its textbook relative rate in
/// an SN2 substitution: tosylate 6, iodide 3, bromide 1 and chloride 0.02.
/// A triflate is about 10⁴ times faster than a tosylate. Another group has
/// −0.3 times the pKa of its conjugate acid, relative to bromide
/// ([`pka_leaving_value`]).
pub(super) fn leaving_term(group: &LeavingGroup) -> f64 {
    match group.kind {
        LeavingGroupKind::Triflate => 4.8,
        LeavingGroupKind::Sulfonate | LeavingGroupKind::Sulfate => 0.8,
        LeavingGroupKind::Iodide => 0.5,
        LeavingGroupKind::Bromide => 0.0,
        LeavingGroupKind::Chloride => -1.7,
        _ => pka_leaving_value(group) - REFERENCES.leaving,
    }
}

/// Returns −0.3 times the pKa of the conjugate acid of `group`.
pub(super) fn pka_leaving_value(group: &LeavingGroup) -> f64 {
    -0.3 * group.conjugate_acid.value()
}

/// Returns `true` if the halide ion with the place `halide`
/// ([`LeavingGroupKind::halide_rank`]) substitutes a leaving group of the
/// kind `leaving`: a sulfonate, or a halide with a lower place.
///
/// The exchange of two halides is an equilibrium. It goes to the heavier
/// alkyl halide in acetone, where the sodium salt of the lighter halide is
/// not soluble (the Finkelstein reaction). The model has only this
/// direction, and a halide does not substitute itself.
fn exchanges(halide: u8, leaving: LeavingGroupKind) -> bool {
    match leaving {
        LeavingGroupKind::Triflate | LeavingGroupKind::Sulfonate | LeavingGroupKind::Sulfate => {
            true
        }
        _ => leaving.halide_rank().is_some_and(|rank| halide > rank),
    }
}

/// Returns the term of the branches on the β carbons of the carbon
/// `saturated` of an SN2 substitution ([`Saturated::beta_branches`]): 0
/// for no branch (ethyl), −0.4 for one (propyl), −1.5 for two (isobutyl)
/// and −5 for three (neopentyl).
///
/// The values are the log₁₀ of the textbook relative rates of the SN2
/// reactions of the primary alkyl bromides: ethyl 1, propyl 0.4, isobutyl
/// 0.03 and neopentyl 10⁻⁵.
fn beta_branching_term(saturated: Saturated) -> f64 {
    match saturated.beta_branches {
        0 => 0.0,
        1 => -0.4,
        2 => -1.5,
        _ => -5.0,
    }
}

/// Returns the term of an SN2 substitution at a carbon with the
/// neighbours `adjacent`: +3 if it is α to a C=O, +2.1 if it is benzylic,
/// +1.6 if it is allylic, and 0 otherwise.
///
/// The benzylic and allylic values are the log₁₀ of the textbook relative
/// rates of benzyl bromide (120) and allyl bromide (40) against
/// bromoethane. An α-halo ketone is 10³ to 10⁵ times faster than an alkyl
/// halide. The value 3 is the low end of this range.
fn adjacent_pi_term(adjacent: Adjacent) -> f64 {
    if adjacent.contains(Adjacent::CARBONYL) {
        3.0
    } else if adjacent.contains(Adjacent::BENZYLIC) {
        2.1
    } else if adjacent.contains(Adjacent::ALLYLIC) {
        1.6
    } else {
        0.0
    }
}

/// Returns the carbocation term of an SN1 substitution at the carbon
/// `saturated`, relative to a tertiary alkyl carbon:
///
/// | Carbon | Term |
/// |---|---|
/// | tertiary, and allylic or benzylic | +1.5 |
/// | tertiary | 0 |
/// | secondary, and allylic or benzylic | −1.5 |
/// | secondary | −5 |
/// | primary, and allylic or benzylic | −4 |
/// | primary or methyl | −9 |
///
/// The values follow the relative rates of solvolysis: 2-bromopropane
/// reacts about 10⁵ times more slowly than tert-butyl bromide, and a
/// phenyl group on the carbon is worth about one alkyl group. They are
/// orders of magnitude, and they are not fitted.
fn ionisation_term(saturated: Option<Saturated>) -> f64 {
    let conjugated = saturated.is_some_and(|saturated| {
        saturated.adjacent.contains(Adjacent::ALLYLIC)
            || saturated.adjacent.contains(Adjacent::BENZYLIC)
    });
    match (
        saturated.map(|saturated| saturated.substitution),
        conjugated,
    ) {
        (Some(Substitution::Tertiary | Substitution::Quaternary), true) => 1.5,
        (Some(Substitution::Tertiary | Substitution::Quaternary), false) => 0.0,
        (Some(Substitution::Secondary), true) => -1.5,
        (Some(Substitution::Secondary), false) => -5.0,
        (Some(Substitution::Primary), true) => -4.0,
        (Some(Substitution::Primary | Substitution::Methyl) | None, _) => -9.0,
    }
}

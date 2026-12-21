//! The terms of the reactions at an aromatic carbon: the electrophilic
//! aromatic substitution
//! ([`RateModel::AromaticSubstitution`](crate::rule::RateModel::AromaticSubstitution))
//! and the cross-coupling of an aryl halide
//! ([`RateModel::CrossCoupling`](crate::rule::RateModel::CrossCoupling)).

use mm_core::{Aromaticity, AtomId, AtomRef, BondOrder, CheckedMolecule, Element};
use mm_react::{Directs, RingEffect, RingPosition, Substituent};
use mm_rxn::MatchedAtom;

use super::{Context, Factor, REFERENCES, Term, nucleophile_term, site_score, term};

/// Returns the terms of an electrophilic aromatic substitution at
/// `carbon`: the directing effects, the steric hindrance and the π site.
pub(super) fn substitution(context: &Context<'_>, carbon: MatchedAtom) -> Vec<Term> {
    let facts = context.facts(carbon);
    let molecule = context.molecule(carbon);
    let score = site_score(&facts.sites, carbon.atom) - REFERENCES.aromatic;
    vec![
        term(
            Factor::Directing,
            directing_term(molecule, &facts.substituents, carbon.atom)
                + ring_nitrogen_term(molecule, carbon.atom),
        ),
        term(
            Factor::StericHindrance,
            ortho_term(molecule, &facts.substituents, carbon.atom),
        ),
        // The π-site score orders the positions that the directing effects
        // put in the same class, and the positions of a fused ring system,
        // which has no substituent.
        term(Factor::PiSite, AROMATIC_PI_WEIGHT * score),
    ]
}

/// Returns the terms of a nucleophilic aromatic substitution (SNAr) of the
/// halogen of the aromatic `carbon` by `nucleophile`: the nucleophile and
/// the ring activation.
pub(super) fn nucleophilic_substitution(
    context: &Context<'_>,
    nucleophile: MatchedAtom,
    carbon: MatchedAtom,
) -> Vec<Term> {
    let groups = activating_groups(
        context.molecule(carbon),
        &context.facts(carbon).substituents,
        carbon.atom,
    );
    vec![
        term(
            Factor::Nucleophile,
            nucleophile_term(&context.facts(nucleophile).sites, nucleophile.atom),
        ),
        term(
            Factor::RingActivation,
            SNAR_UNACTIVATED + SNAR_ACTIVATING_GROUP * f64::from(groups),
        ),
    ]
}

/// The ring-activation term of an SNAr carbon with no activating group.
/// An SNAr needs heat for hours, and it is much slower than the acylation
/// or the SN2 alkylation of the same amine. The value puts it after them
/// in a flask that has both. It is an assumption, and it is not fitted.
const SNAR_UNACTIVATED: f64 = -6.0;

/// The ring-activation term of each activating group of an SNAr carbon.
/// A second ring nitrogen or a nitro group makes the substitution much
/// faster: a 2-chloropyrimidine reacts before a 2-chloropyridine. The
/// value gives this order. It is an assumption, and it is not fitted.
const SNAR_ACTIVATING_GROUP: f64 = 2.0;

/// Returns the number of the groups that activate the aromatic `carbon`
/// for an SNAr: each ring nitrogen like that of pyridine
/// ([`is_pyridine_nitrogen`]) that is ortho or para to the carbon in a
/// ring of the carbon, and each substituent that directs meta (a nitro,
/// cyano, carbonyl or sulfonyl group) and is ortho or para to the carbon.
fn activating_groups(
    molecule: &CheckedMolecule,
    substituents: &[Substituent],
    carbon: AtomId,
) -> u32 {
    let activates = |position: Option<RingPosition>| {
        matches!(position, Some(RingPosition::Ortho | RingPosition::Para))
    };
    let nitrogens: usize = molecule
        .atom(carbon)
        .rings()
        .map(|ring| {
            ring.atoms()
                .iter()
                .filter(|&&atom| {
                    is_pyridine_nitrogen(molecule.atom(atom))
                        && activates(RingPosition::in_ring(ring.atoms(), carbon, atom))
                })
                .count()
        })
        .sum();
    let groups = substituents
        .iter()
        .filter(|substituent| {
            substituent.directs == Directs::Meta
                && activates(RingPosition::of(molecule, carbon, substituent.ring_atom))
        })
        .count();
    u32::try_from(nitrogens + groups).expect("a ring has few atoms")
}

/// Returns `true` if `atom` is an aromatic nitrogen with two neighbours,
/// as the nitrogen of pyridine is: its lone pair is in the plane of the
/// ring, and it takes electrons from the ring.
fn is_pyridine_nitrogen(atom: AtomRef<'_>) -> bool {
    atom.is(Element::Nitrogen)
        && atom.in_aromatic_ring(Aromaticity::default())
        && atom.neighbours().count() == 2
}

/// Returns the terms of a cross-coupling at the aromatic `carbon`: the
/// halogen, if the carbon has one.
pub(super) fn cross_coupling(context: &Context<'_>, carbon: MatchedAtom) -> Vec<Term> {
    halogen_term(context.molecule(carbon), carbon.atom)
        .map(|value| term(Factor::Halogen, value))
        .into_iter()
        .collect()
}

/// The weight of the π-site score in the term of an aromatic position. A
/// score from 0 to 1 covers 30 units of Mayr's N. The weight 8 is less than
/// [`SENSITIVITY`](super::SENSITIVITY) × 30, because the electrophiles of
/// an aromatic substitution are reactive, and a reactive electrophile is
/// less selective. With it, the 1 position of naphthalene is about 10 times as
/// reactive as the 2 position.
const AROMATIC_PI_WEIGHT: f64 = 8.0;

/// The steric term of an aromatic position between two substituents, in
/// addition to the term of each. A 1,3-disubstituted benzene reacts at its
/// 2 position only rarely. The value is not fitted.
const FLANKED: f64 = -1.0;

/// The steric term of an aromatic position for an ortho substituent that
/// is a meta director and has three heavy atoms on its first atom, such
/// as CF₃ or a sulfonyl group. The value is not fitted.
const TETRAHEDRAL_META_DIRECTOR: f64 = -0.6;

/// Returns the directing term of the aromatic `carbon`: the sum of the
/// terms of the substituents that are ortho, meta or para to it in a ring
/// that has both ([`RingPosition::of`]). A substituent on another ring of a
/// fused ring system has no term: the π-site term has its effect.
///
/// A substituent with the strength `a` ([`effect_value`]) gives `a` at a
/// position that it directs to. At the other positions it gives:
///
/// - +0.4 for an alkyl group. It is a weak donor at each position.
/// - 0 for another weakly activating group, such as an aryl or an alkenyl
///   group. It gives electrons through the π system to its ortho and para
///   positions only.
/// - −1 for a moderately or strongly activating group, such as OR or NR₂.
///   Its electronegative atom takes electrons from the meta positions.
/// - `a − 2` for a weakly deactivating group (a halogen).
/// - `a − 1.5` for a meta director. It deactivates its ortho and para
///   positions more than its meta positions.
///
/// With the π-site term, the values give the partial rate factors of the
/// nitration of toluene (about 40, 2.5 and 60 for the ortho, meta and para
/// positions) and the textbook isomer ratios of the nitration of
/// chlorobenzene and nitrobenzene (`tests/data/selectivity.tsv`). They are
/// not fitted to other data.
fn directing_term(molecule: &CheckedMolecule, substituents: &[Substituent], carbon: AtomId) -> f64 {
    substituents
        .iter()
        .filter_map(|substituent| {
            let position = RingPosition::of(molecule, carbon, substituent.ring_atom)?;
            let directed = matches!(
                (substituent.directs, position),
                (Directs::OrthoPara, RingPosition::Ortho | RingPosition::Para)
                    | (Directs::Meta, RingPosition::Meta)
            );
            let value = effect_value(substituent.effect);
            Some(match (directed, substituent.effect, substituent.directs) {
                (true, _, _) => value,
                (false, RingEffect::WeaklyActivating, _) => {
                    let alkyl = molecule
                        .atom(substituent.atom)
                        .bonds()
                        .all(|(bond, _)| bond.order() == BondOrder::Single);
                    if alkyl { 0.4 } else { 0.0 }
                }
                (false, RingEffect::ModeratelyActivating | RingEffect::StronglyActivating, _) => {
                    -1.0
                }
                (false, _, Directs::OrthoPara) => value - 2.0,
                (false, _, Directs::Meta) => value - 1.5,
            })
        })
        .sum()
}

/// Returns the strength of a ring effect, in units of log₁₀ of a relative
/// rate. The values give the textbook order. They are not fitted. The
/// π-site term adds to them: about 0.8 for toluene and 1.4 for phenol.
fn effect_value(effect: RingEffect) -> f64 {
    match effect {
        RingEffect::StronglyActivating => 5.0,
        RingEffect::ModeratelyActivating => 3.0,
        RingEffect::WeaklyActivating => 1.0,
        RingEffect::WeaklyDeactivating => -1.0,
        RingEffect::ModeratelyDeactivating => -3.0,
        RingEffect::StronglyDeactivating => -6.0,
    }
}

/// Returns the term of the nitrogens of the six-membered aromatic rings of
/// `carbon` that have their lone pair in the plane of the ring, as the
/// nitrogen of pyridine has: −7 for a nitrogen that is ortho or para to
/// the carbon, and −4 for a nitrogen that is meta to it.
///
/// Such a nitrogen takes electrons from the ring, and in acid it has a
/// hydrogen and a positive charge. Pyridine reacts at its 3 position, and
/// much more slowly than benzene: about 10⁶ times. The values give the
/// order and are smaller than this, because the terms of a donor on the
/// same ring add to them, and a real ring with a donor and a nitrogen is
/// less deactivated than the sum. They are not fitted. A nitrogen of a
/// five-membered ring has no term.
fn ring_nitrogen_term(molecule: &CheckedMolecule, carbon: AtomId) -> f64 {
    molecule
        .atom(carbon)
        .rings()
        .filter(|ring| ring.len() == 6)
        .flat_map(|ring| {
            let atoms = ring.atoms();
            atoms
                .iter()
                .filter(|&&atom| is_pyridine_nitrogen(molecule.atom(atom)))
                .filter_map(move |&nitrogen| {
                    match RingPosition::in_ring(atoms, carbon, nitrogen)? {
                        RingPosition::Ortho | RingPosition::Para => Some(-7.0),
                        RingPosition::Meta => Some(-4.0),
                    }
                })
        })
        .sum()
}

/// Returns the steric term of the aromatic `carbon`: the sum of a term
/// for each substituent that is ortho to it ([`RingPosition::Ortho`]).
///
/// The term of an ortho, para director is −0.2, −0.4 for each heavy atom
/// that is bonded to the first atom of the substituent, and −0.4 if the
/// first atom is not a carbon. A methyl group has −0.2, a methoxy group
/// −1.0 and a tert-butyl group −1.4. The ortho positions of such a
/// substituent are hindered, and an electronegative first atom takes
/// electrons from them. The values follow the ratios of ortho to para
/// product in the nitration of toluene (58 : 38), chlorobenzene (30 : 69)
/// and tert-butylbenzene (16 : 75). They are not fitted.
///
/// A planar meta director, such as a nitro group, has no steric term: the
/// nitration of nitrobenzene gives more ortho than para product. A meta
/// director with three heavy atoms on its first atom, such as CF₃, has
/// [`TETRAHEDRAL_META_DIRECTOR`].
///
/// A position between two substituents has [`FLANKED`] more.
fn ortho_term(molecule: &CheckedMolecule, substituents: &[Substituent], carbon: AtomId) -> f64 {
    let beside = || {
        substituents.iter().filter(|substituent| {
            RingPosition::of(molecule, carbon, substituent.ring_atom) == Some(RingPosition::Ortho)
        })
    };
    let flanked = if beside().count() > 1 { FLANKED } else { 0.0 };
    flanked
        + beside()
            .map(|substituent| {
                let first = molecule.atom(substituent.atom);
                let branches = first
                    .neighbours()
                    .filter(|to| to.id() != substituent.ring_atom && !to.is(Element::Hydrogen))
                    .count();
                match substituent.directs {
                    Directs::Meta if branches > 2 => TETRAHEDRAL_META_DIRECTOR,
                    Directs::Meta => 0.0,
                    Directs::OrthoPara => {
                        let branches =
                            f64::from(u32::try_from(branches).expect("an atom has few neighbours"));
                        let hetero = if first.is(Element::Carbon) { 0.0 } else { -0.4 };
                        -0.2 - 0.4 * branches + hetero
                    }
                }
            })
            .sum::<f64>()
}

/// Returns the halogen term of the aromatic `carbon` of a cross-coupling:
/// 1 for iodine, 0 for bromine and −1 for chlorine, or `None` if the
/// carbon has no such halogen. The values give the order of the rates of
/// the oxidative addition to palladium(0), ArI > ArBr > ArCl. They are
/// not fitted.
fn halogen_term(molecule: &CheckedMolecule, carbon: AtomId) -> Option<f64> {
    molecule
        .atom(carbon)
        .neighbours()
        .find_map(|to| match to.element() {
            Some(Element::Iodine) => Some(1.0),
            Some(Element::Bromine) => Some(0.0),
            Some(Element::Chlorine) => Some(-1.0),
            _ => None,
        })
}

#[cfg(test)]
mod tests {
    use mm_parse::smiles;
    use mm_react::{Reactant, substituents};

    use super::*;

    /// Returns the number of activating groups of the aromatic carbon that
    /// is bonded to the chlorine of `input`.
    fn groups_of(input: &str) -> u32 {
        let molecule = smiles::molecule(input).unwrap();
        let carbon = molecule
            .atoms()
            .find(|atom| {
                atom.is(Element::Carbon)
                    && atom
                        .neighbours()
                        .any(|neighbour| neighbour.is(Element::Chlorine))
            })
            .unwrap()
            .id();
        let found = substituents(&Reactant::new(&molecule));
        activating_groups(&molecule, &found, carbon)
    }

    #[test]
    fn each_ring_nitrogen_ortho_or_para_to_the_carbon_activates_it() {
        assert_eq!(groups_of("Clc1ccccn1"), 1);
        assert_eq!(groups_of("Clc1ccncc1"), 1);
        assert_eq!(groups_of("Clc1ncccn1"), 2);
        // A ring nitrogen meta to the carbon does not activate it.
        assert_eq!(groups_of("Clc1cccnc1"), 0);
    }

    #[test]
    fn a_meta_director_ortho_or_para_to_the_carbon_activates_it() {
        assert_eq!(groups_of("Clc1ccc(cc1)[N+](=O)[O-]"), 1);
        assert_eq!(groups_of("Clc1ccccc1C#N"), 1);
        assert_eq!(groups_of("Clc1ccc(cc1[N+](=O)[O-])[N+](=O)[O-]"), 2);
        assert_eq!(groups_of("Clc1cccc(c1)[N+](=O)[O-]"), 0);
        // An ortho, para director does not activate the carbon.
        assert_eq!(groups_of("Clc1ccc(cc1)OC"), 0);
    }
}

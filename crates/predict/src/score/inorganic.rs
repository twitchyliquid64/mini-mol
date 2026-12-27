//! The terms of the reactions in water and of the acid-base equilibria:
//! the proton transfer
//! ([`RateModel::ProtonTransfer`](crate::rule::RateModel::ProtonTransfer)),
//! the driving force of the generator rules, and the fixed terms of a
//! reaction of ions or at the surface of a solid.

use mm_core::CheckedMolecule;
use mm_react::Potential;
use mm_rxn::MatchedAtom;

use super::{Context, FAST_EQUILIBRIUM, Factor, Term};
use crate::state::State;

/// Returns the log₁₀ of the fraction that reacts at equilibrium, for equal
/// amounts of two reactants, in a reaction with the equilibrium constant
/// K = 10^`log_k`.
///
/// K is x² / (1 − x)², where x is the fraction that reacts. So
/// x = √K / (1 + √K). The value is close to 0 if `log_k` is more than 2.
pub(super) fn equilibrium_fraction(log_k: f64) -> f64 {
    -(1.0 + 10f64.powf(-log_k / 2.0)).log10()
}

/// The weight of the driving force of a reaction in water. The value 0.1
/// is an assumption, and it is not fitted. It is small, because the rate
/// of a very favourable reaction depends little on its driving force.
pub(crate) const DRIVING_FORCE_WEIGHT: f64 = 0.1;

/// Returns the term of the driving force `d` of a reaction in water:
/// [`DRIVING_FORCE_WEIGHT`] times `d`. `d` is a log₁₀ of an equilibrium
/// constant or of a ratio, for example ΔE° / 0.05916 V.
pub(crate) fn driving_force(d: f64) -> f64 {
    DRIVING_FORCE_WEIGHT * d
}

/// Returns the terms of a redox reaction in water of `reactants`, in which
/// the oxidant has the standard potential `oxidant` and the reductant has
/// the standard potential `reductant`.
pub(crate) fn redox_terms(
    oxidant: Potential,
    reductant: Potential,
    reactants: &[&CheckedMolecule],
) -> Vec<Term> {
    vec![
        Term {
            factor: Factor::CellPotential,
            value: driving_force((oxidant.volts() - reductant.volts()) / Potential::NERNST_SLOPE),
        },
        water_term(reactants),
    ]
}

/// Returns the fixed term of a reaction in water of `reactants`:
/// [`SURFACE_REACTION`] if a reactant is a solid ([`State::of`]), and
/// [`IONIC_REACTION`] if not.
pub(crate) fn water_term(reactants: &[&CheckedMolecule]) -> Term {
    if reactants
        .iter()
        .any(|&molecule| State::of(molecule) == Some(State::Solid))
    {
        SURFACE_REACTION
    } else {
        IONIC_REACTION
    }
}

/// The term of a reaction of ions in water with no solid reactant
/// ([`Factor::IonicReaction`]). The value +8 is an assumption, and it is
/// not fitted.
pub(crate) const IONIC_REACTION: Term = Term {
    factor: Factor::IonicReaction,
    value: 8.0,
};

/// The term of a reaction in water with a solid reactant
/// ([`Factor::SurfaceReaction`]). The value +4 is an assumption, and it is
/// not fitted.
pub(crate) const SURFACE_REACTION: Term = Term {
    factor: Factor::SurfaceReaction,
    value: 4.0,
};

// A reaction of ions in water must be faster than a reaction at the
// surface of a solid. The compiler checks this.
const _: () = assert!(IONIC_REACTION.value > SURFACE_REACTION.value);

/// Returns the terms of a proton transfer from the atom `acid` to the atom
/// `base`, or `None` if [`mm_react::acidity`] does not find the acid or
/// the base, or if the pKa of the conjugate acid of the base is not higher
/// than the pKa of the acid.
pub(super) fn proton_transfer(
    context: &Context<'_>,
    acid: MatchedAtom,
    base: MatchedAtom,
) -> Option<Vec<Term>> {
    let pka = context
        .facts(acid)
        .acidity
        .acids()
        .iter()
        .find(|site| site.atom() == acid.atom)?
        .pka();
    let conjugate_acid = context
        .facts(base)
        .acidity
        .bases()
        .iter()
        .find(|site| site.atom() == base.atom)?
        .conjugate_acid();
    let difference = conjugate_acid.value() - pka.value();
    let fraction = equilibrium_fraction(difference);
    (difference > 0.0).then(|| {
        vec![
            Term {
                factor: Factor::PkaDifference,
                value: fraction,
            },
            Term {
                factor: Factor::FastEquilibrium,
                value: FAST_EQUILIBRIUM,
            },
        ]
    })
}

#[cfg(test)]
mod tests {
    use mm_core::Element;
    use mm_parse::smiles;

    use super::*;

    fn read(input: &str) -> CheckedMolecule {
        smiles::molecule(input).unwrap()
    }

    #[test]
    fn a_solid_reactant_gives_the_surface_term() {
        let (zinc, acid) = (read("[Zn]"), read("Cl"));
        assert_eq!(water_term(&[&zinc, &acid]), SURFACE_REACTION);
        let carbonate = read("[Ca+2].[O-]C(=O)[O-]");
        assert_eq!(water_term(&[&acid, &carbonate]), SURFACE_REACTION);
    }

    #[test]
    fn reactants_in_water_give_the_ionic_term() {
        let (silver, chloride) = (read("[Ag+].[O-][N+](=O)[O-]"), read("[Na+].[Cl-]"));
        assert_eq!(water_term(&[&silver, &chloride]), IONIC_REACTION);
        let (chlorine, bromide) = (read("ClCl"), read("[K+].[Br-]"));
        assert_eq!(water_term(&[&chlorine, &bromide]), IONIC_REACTION);
    }

    #[test]
    fn the_driving_force_is_the_weight_times_d() {
        assert_eq!(driving_force(0.0), 0.0);
        assert!((driving_force(10.0) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn the_cell_potential_term_is_the_driving_force_of_one_electron() {
        let (zinc, copper) = (read("[Zn]"), read("[Cu+2]"));
        let potential = |element| {
            mm_react::Metal::of(element)
                .expect("zinc and copper are in the table")
                .potential()
        };
        let (oxidant, reductant) = (potential(Element::Copper), potential(Element::Zinc));
        let terms = redox_terms(oxidant, reductant, &[&zinc, &copper]);
        let expected = 0.1 * (oxidant.volts() - reductant.volts()) / Potential::NERNST_SLOPE;
        assert_eq!(terms[0].factor, Factor::CellPotential);
        assert!((terms[0].value - expected).abs() < 1e-9, "{terms:?}");
        assert_eq!(terms[1], SURFACE_REACTION);
    }
}

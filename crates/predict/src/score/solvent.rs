//! The solvent term ([`Factor::Solvent`]) of an outcome in a flask with a
//! solvent.

use mm_core::{AtomRef, BondOrder, Element};
use mm_react::Solvent;
use mm_rxn::MatchedAtom;

use super::{Context, Factor, SENSITIVITY, Term, term};
use crate::rule::RateModel;

/// Returns the solvent term of an outcome of a rule with the rate model
/// `model` in `solvent`, or `None` if the outcome has no solvent term:
///
/// - The rate model is not a substitution, an elimination or an
///   ionisation.
/// - The nucleophile or the base is not an anion with a value in
///   [`solvation`].
/// - The table of solvents has no measured value of the property of
///   `solvent` that the term uses.
/// - The term is 0.
pub(super) fn term_of(model: RateModel, context: &Context<'_>, solvent: Solvent) -> Option<Term> {
    let value = match model {
        RateModel::Substitution { nucleophile, .. }
        | RateModel::AromaticNucleophile { nucleophile, .. } => {
            anion_term(context, context.at(nucleophile), solvent)
        }
        RateModel::Elimination { base, .. } => anion_term(context, context.at(base), solvent),
        // The Grunwald–Winstein equation: log₁₀(k / k₀) = m Y. The
        // reference rate of the SN1 rule is a rate in 80 % aqueous ethanol,
        // the solvent with Y = 0. The value of m is 1, as for tert-butyl
        // chloride, the substrate that defines Y.
        RateModel::Ionisation { .. } => solvent.ionising_power(),
        _ => None,
    };
    value
        .filter(|&value| value != 0.0)
        .map(|value| term(Factor::Solvent, value))
}

/// How the hydrogen bonds of a solvent change the nucleophilicity of an
/// anion: see [`solvation`].
struct Solvation {
    /// The decrease of Mayr's N of the anion for each unit of the
    /// Kamlet–Taft α of the solvent.
    slope: f64,
    /// The α of the solvent that the nucleophile score of the anion is
    /// for. The term is 0 in a solvent with this α.
    reference: f64,
}

/// The α of water. The values of [`solvation`] are measured between α = 0
/// and this α, so a solvent with a larger α gets the term of this α. The N
/// of the chloride ion in trifluoroethanol (α = 1.51) is 10.30, near its N
/// in water, 10.10.
const ALPHA_OF_WATER: f64 = 1.17;

/// The α of methanol.
const ALPHA_OF_METHANOL: f64 = 0.98;

/// The α of acetonitrile.
const ALPHA_OF_ACETONITRILE: f64 = 0.19;

/// Returns the solvent term of the atom `found` as a nucleophile or a base
/// in `solvent`: the change of Mayr's N of the anion between the solvent
/// of its score and `solvent`, times [`SENSITIVITY`]. Returns `None` if
/// [`solvation`] has no value for the atom, or if `solvent` has no
/// measured α.
///
/// The base of an elimination has the same term as the nucleophile of a
/// substitution. The term therefore does not change the ratio of the
/// substitution to the elimination by one anion. The model has no measured
/// value for that change.
fn anion_term(context: &Context<'_>, found: MatchedAtom, solvent: Solvent) -> Option<f64> {
    let solvation = solvation(context.molecule(found).atom(found.atom))?;
    let alpha = solvent.hydrogen_bond_donor()?.min(ALPHA_OF_WATER);
    Some(-SENSITIVITY * solvation.slope * (alpha - solvation.reference))
}

/// Returns the effect of hydrogen bonds on the anion with its charge on
/// `atom`, or `None` if `atom` has no negative charge or if no measured
/// values give the effect.
///
/// The slope is the difference of Mayr's N of one anion in a protic and in
/// an aprotic solvent, divided by the difference of the α of the two
/// solvents. The values of N are those of Mayr's database of reactivity
/// parameters, <https://www.cup.lmu.de/oc/mayr/reaktionsdatenbank2/>:
///
/// - The chloride ion: 10.10 in water and 17.20 in acetonitrile
///   (J. Am. Chem. Soc. 2005, 127, 2641). The nucleophile score of a
///   chloride ion is its N in water.
/// - The oxygen of a hydroxide, an alkoxide or a phenoxide ion:
///   4-methylphenolate, 14.30 in water and 19.08 in dimethyl sulfoxide
///   (J. Org. Chem. 2019, 84, 8837). The nucleophile score of such an
///   oxygen is near its N in dimethyl sulfoxide. With the term, the scores
///   of the hydroxide and the phenoxide ion in water agree with their
///   Swain–Scott values (`tests/nucleophiles.rs`).
/// - The azide ion: 14.54 in methanol with 9 % acetonitrile, taken as
///   methanol, and 20.50 in dimethyl sulfoxide (J. Phys. Org. Chem. 2006,
///   19, 706). The nucleophile score of the azide ion is near its N in
///   water.
///
/// An oxygen anion on an atom with a double bond to oxygen, nitrogen or
/// sulfur, such as a carboxylate or a sulfonate, has no solvent term. The
/// database has a carboxylate only in acetonitrile and in mixtures with
/// water, and the nucleophile score of the acetate ion already agrees with
/// its Swain–Scott value in water.
///
/// The database has no such pair for the bromide, iodide, fluoride,
/// cyanide and thiocyanate ions, for a sulfur anion or for another
/// nitrogen anion. The carbanions that it has in two solvents do not
/// agree: the N of the diethyl malonate anion changes by 4.1 between water
/// and dimethyl sulfoxide, that of the malononitrile anion by 0.1 and that
/// of the nitromethane anion by 8.7. These anions have no solvent term.
fn solvation(atom: AtomRef<'_>) -> Option<Solvation> {
    if atom.charge >= 0 {
        return None;
    }
    let is_azide = atom
        .heavy_neighbours()
        .any(|to| to.element() == Some(Element::Nitrogen) && to.charge > 0);
    let hetero = |to: AtomRef<'_>| {
        matches!(
            to.element(),
            Some(Element::Oxygen | Element::Nitrogen | Element::Sulfur)
        )
    };
    let beside_oxo = atom.heavy_neighbours().any(|centre| {
        centre
            .bonds()
            .any(|(bond, to)| bond.order() == BondOrder::Double && hetero(to))
    });
    match atom.element()? {
        Element::Chlorine if atom.degree() == 0 => Some(Solvation {
            slope: (17.20 - 10.10) / (ALPHA_OF_WATER - ALPHA_OF_ACETONITRILE),
            reference: ALPHA_OF_WATER,
        }),
        Element::Oxygen if !beside_oxo => Some(Solvation {
            slope: (19.08 - 14.30) / ALPHA_OF_WATER,
            reference: 0.0,
        }),
        Element::Nitrogen if is_azide => Some(Solvation {
            slope: (20.50 - 14.54) / ALPHA_OF_METHANOL,
            reference: ALPHA_OF_WATER,
        }),
        _ => None,
    }
}

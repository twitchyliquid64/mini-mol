//! The score of an outcome: a sum of named terms, each an estimate of a
//! part of the log₁₀ of a relative rate.
//!
//! Each term is 0 at a reference site ([`References`]). The score of an
//! outcome is therefore the log₁₀ of its rate relative to the reaction of
//! the same rule on the reference sites, with the usual reagents of the
//! rule. Each rule on its reference sites has the score 0, so the scores of
//! different rules are on one scale. A rule with no terms has the score 0:
//! it is as fast as the reference reaction of a scored rule.

use std::fmt;
use std::sync::LazyLock;

use mm_core::{Aromaticity, AtomId, AtomMap, BondOrder, CheckedMolecule, Element};
use mm_parse::smiles;
use mm_react::{
    Acidity, Adjacent, AlkeneSubstitution, AntiHydrogen, Carbon, Directs, HydrideStrength,
    LeavingGroup, LeavingGroupKind, Potential, Reactant, ReactiveSites, ReagentRole, RingEffect,
    Saturated, Substituent, Substitution, Temperature, acidity, carbons, leaving_groups,
    reactive_sites, reagent, substituents,
};
use mm_rxn::{MatchedAtom, Outcome};

use crate::rule::RateModel;
use crate::state::State;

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
        // The value is rounded to two decimals first, so that a value such
        // as −0.004 is not written as -0.00. Adding 0.0 then turns −0.0
        // into 0.0.
        let value = (self.value * 100.0).round() / 100.0 + 0.0;
        write!(f, "{} {value:+.2}", self.factor.name())
    }
}

/// What a [`Term`] measures. Each term is 0 at the reference site of its
/// factor. The crate documentation lists the reference sites.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Factor {
    /// The strength of the nucleophile site, from the score of
    /// [`mm_react::reactive_sites`], relative to the nitrogen of
    /// propylamine.
    Nucleophile,
    /// The strength of the carbon of a C=O as an electrophile in a
    /// reduction, from the score of [`mm_react::reactive_sites`], relative
    /// to the carbon of the C=O of acetone.
    Electrophile,
    /// The strength of a basic atom as a base in an elimination: the
    /// nucleophile term of the atom, with an offset that sets the E2
    /// elimination against the SN2 substitution.
    Base,
    /// The steric hindrance at the site.
    StericHindrance,
    /// The strength of a π carbon as a nucleophile, from the score of
    /// [`mm_react::reactive_sites`]. The reference is the CH₂ of propene in
    /// an addition, and a carbon of benzene in an aromatic substitution.
    PiSite,
    /// The effects of the substituents of an aromatic ring on the position
    /// of an electrophilic aromatic substitution.
    Directing,
    /// The leaving group, relative to bromide. A halide or a sulfonate has
    /// the log₁₀ of its textbook relative rate. Another group has a value
    /// from the pKa of its conjugate acid.
    LeavingGroup,
    /// The π system next to the carbon of an SN2 substitution: the carbon
    /// is allylic, benzylic or α to a C=O. The π system lowers the energy
    /// of the transition state. An outcome at another carbon does not have
    /// this term.
    AdjacentPi,
    /// The substitution of the alkene that an elimination forms.
    AlkeneSubstitution,
    /// Whether a β hydrogen can be anti-periplanar to the leaving group.
    AntiPeriplanar,
    /// The number of substituents of the π carbon that bonds to the
    /// electrophile in an addition.
    PiSubstitution,
    /// The halogen of the aryl halide in a cross-coupling.
    Halogen,
    /// The strength of the hydride donor of a reduction, relative to
    /// sodium borohydride. Only a strong hydride donor, such as LiAlH₄,
    /// has this term.
    HydrideDonor,
    /// The difference between the pKa of the conjugate acid of the base and
    /// the pKa of the acid.
    ///
    /// In a proton transfer, the term is the log₁₀ of the fraction of the
    /// acid that gives its hydrogen at equilibrium. The fraction is for
    /// equal amounts of the acid and the base. It is close to 1, and the
    /// term close to 0, when the difference is more than 2.
    ///
    /// In an acid-base generator rule (a neutralisation, an acid with a
    /// carbonate or a sulfite), the term is the driving force: 0.1 times
    /// the difference D. D is the pKa of the acid that the anion of the
    /// salt gives minus the pKa of the acid.
    PkaDifference,
    /// A proton transfer or an imine formation is a fast equilibrium. By the
    /// Curtin–Hammett principle, a slower reaction that does not go back
    /// decides the product. The term has the fixed value −10. It puts the
    /// equilibrium below the outcomes of the other rules, so that it is
    /// first only when no other rule applies.
    FastEquilibrium,
    /// The reaction is slow even in a heated flask ([`RateModel::Slow`]):
    /// it takes hours at reflux. The term has the fixed value −6, an
    /// estimate of the log₁₀ of its rate relative to a reference reaction.
    /// The rule also needs [`Condition::Heat`](crate::Condition::Heat),
    /// so the term is not a stand-in for the temperature. With it, a Boc
    /// deprotection and a Fischer esterification come first in a heated
    /// flask with a strong acid.
    Slow,
    /// The stability of the carbocation that forms when a group leaves.
    /// In the dehydration of an alcohol (E1), a tertiary carbocation has
    /// the term −2. In an SN1 substitution, the term is relative to a
    /// tertiary alkyl carbocation, which has the term 0.
    Carbocation,
    /// The stability of the radical that forms in a radical halogenation,
    /// relative to a primary radical, for the halogen of the reaction. An
    /// allylic or a benzylic radical is more stable.
    RadicalStability,
    /// The number of hydrogens on the carbon of a radical halogenation,
    /// relative to a methyl group: log₁₀(n / 3).
    Hydrogens,
    /// The number of equivalent sites of the reaction: log₁₀(n), where n
    /// is the number of sites of the molecules that give the same
    /// reaction. Toluene has two ortho positions and one para position, so
    /// an ortho substitution has the term +0.30. An outcome with one site
    /// does not have this term. Each reference site is one site.
    EquivalentSites,
    /// The rate of the rule on its reference sites: the log₁₀ of its rate
    /// constant at 25 °C, relative to 10⁻³ L/(mol·s), the rate constant of
    /// a typical SN2 reaction of an amine with a primary alkyl bromide.
    /// [`NamedReaction::reference_rate`](crate::NamedReaction::reference_rate)
    /// has the value of each rule and its source. A rule with the value 0
    /// does not have this term: either its reference reaction has about
    /// this rate, or the model has no value for it.
    ReferenceRate,
    /// The temperature of the flask: E / (R ln 10) × (1/T₀ − 1/T), the
    /// change of the log₁₀ of a rate with the activation energy E
    /// ([`RateModel::activation_energy`]) between T₀ = 25 °C and the
    /// temperature T of the flask. T is 0 °C for a cold flask and 80 °C for
    /// a heated flask. A flask at room temperature does not have this
    /// term. Only a template outcome has it.
    Temperature,
    /// The rule has no model of its rate ([`RateModel::Unscored`]). The term
    /// is always 0, so the outcome counts as fast as the reference
    /// reaction of a scored rule. The term states this assumption in the
    /// reasons of the prediction.
    NoRateModel,
    /// The combustion is incomplete: the carbon of the fuel gives carbon
    /// monoxide. The term has the fixed value −1. It states the assumption
    /// that the flask has enough oxygen, so that about one tenth of the
    /// fuel burns in this way. The flask has no amounts, so the model
    /// cannot calculate the fraction.
    IncompleteCombustion,
    /// The difference between the standard potentials of the oxidant and
    /// the reductant of a redox reaction in water, as a driving force: 0.1
    /// times D, where D = ΔE° / 0.05916 V. D is log₁₀ K for one electron
    /// at 25 °C. The term is positive, because a reaction that is not
    /// favourable has no outcome. Zinc with Ag⁺ (ΔE° 1.56 V) has the term
    /// +2.64, and zinc with Cu²⁺ (1.10 V) has +1.86.
    CellPotential,
    /// The solubility of a precipitate, as a driving force: 0.1 times D,
    /// where D = log₁₀(limit / s). The limit is the limit for an insoluble
    /// salt ([`mm_react::INSOLUBLE_BELOW`]), and s is the molar solubility
    /// from the solubility product. A less soluble salt has a larger term:
    /// AgI has a larger term than AgCl.
    Solubility,
    /// A reaction of ions in water with no solid reactant is fast. The
    /// term has the fixed value +8. Ions in water combine at 10⁹ to 10¹¹
    /// L/(mol·s), and the reference reactions of the templates are about
    /// 10 orders of magnitude slower. The value is an assumption, and it is
    /// not fitted. It is above the score of each template outcome of the
    /// tests, so a neutralisation comes before an SN2 reaction.
    IonicReaction,
    /// A reaction in water with a solid reactant, such as a metal or
    /// calcium carbonate, is fast, but the area of the solid limits its
    /// rate. The term has the fixed value +4: below
    /// [`Factor::IonicReaction`], so an acid neutralises a dissolved base
    /// before it dissolves a metal. The value is an assumption, and it is
    /// not fitted. It does not depend on the form of the solid.
    SurfaceReaction,
}

impl Factor {
    /// Returns the name of the factor, for example `nucleophile`.
    pub const fn name(self) -> &'static str {
        match self {
            Factor::Nucleophile => "nucleophile",
            Factor::Electrophile => "electrophile",
            Factor::Base => "base",
            Factor::StericHindrance => "steric hindrance",
            Factor::PiSite => "π site",
            Factor::Directing => "directing effects",
            Factor::LeavingGroup => "leaving group",
            Factor::AdjacentPi => "adjacent π system",
            Factor::AlkeneSubstitution => "alkene substitution",
            Factor::AntiPeriplanar => "anti-periplanar hydrogen",
            Factor::PiSubstitution => "π-carbon substitution",
            Factor::Halogen => "halogen",
            Factor::HydrideDonor => "hydride donor",
            Factor::PkaDifference => "pKa difference",
            Factor::FastEquilibrium => "fast equilibrium",
            Factor::Slow => "slow reaction",
            Factor::Carbocation => "carbocation",
            Factor::RadicalStability => "radical stability",
            Factor::Hydrogens => "hydrogens",
            Factor::EquivalentSites => "equivalent sites",
            Factor::ReferenceRate => "reference rate",
            Factor::Temperature => "temperature",
            Factor::NoRateModel => "no rate model",
            Factor::IncompleteCombustion => "incomplete combustion",
            Factor::CellPotential => "cell potential",
            Factor::Solubility => "solubility",
            Factor::IonicReaction => "ionic reaction",
            Factor::SurfaceReaction => "surface reaction",
        }
    }
}

/// The lowest value of Mayr's N that a nucleophile score of 0 stands for.
/// [`mm_react::reactive_sites`] uses the same scale.
const N_LEAST: f64 = -8.0;

/// The range of Mayr's N that the nucleophile score from 0 to 1 covers.
const N_SPAN: f64 = 30.0;

/// The lowest value of Mayr's E that an electrophile score of 0 stands
/// for. [`mm_react::reactive_sites`] uses the same scale.
const E_LEAST: f64 = -32.0;

/// The range of Mayr's E that the electrophile score from 0 to 1 covers.
const E_SPAN: f64 = 40.0;

/// The nucleophile-specific sensitivity `s` of Mayr's equation
/// `log k = s (N + E)`. A typical value for an amine is 0.6. It converts a
/// difference of N or of E into a difference of log₁₀ of the rate.
const SENSITIVITY: f64 = 0.6;

/// The term that sets an E2 elimination against an SN2 substitution with
/// the same base and substrate. With it, ethoxide gives mostly the SN2
/// product of a primary bromide (about 9:1) and mostly the E2 product of a
/// secondary bromide.
const E2_OFFSET: f64 = -1.0;

/// The steric term of an SN2 substitution for a bulky nucleophile, such
/// as tert-butoxide. With it, such a base gives mostly the E2 product of a
/// primary bromide.
const BULKY_NUCLEOPHILE: f64 = -2.0;

/// The weight of the π-site score in the term of an aromatic position. A
/// score from 0 to 1 covers 30 units of Mayr's N. The weight 8 is less than
/// [`SENSITIVITY`] × 30, because the electrophiles of an aromatic
/// substitution are reactive, and a reactive electrophile is less
/// selective. With it, the 1 position of naphthalene is about 10 times as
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

/// The term of an addition for each substituent of the π carbon that bonds
/// to the electrophile. It orders the two carbons of an alkene that
/// [`mm_react::reactive_sites`] gives the same π-site score.
const PI_SUBSTITUENT: f64 = -1.0;

/// The term of an E2 elimination in which no β hydrogen can be
/// anti-periplanar to the leaving group.
const NO_ANTI_HYDROGEN: f64 = -6.0;

/// The term of a proton transfer for a fast equilibrium
/// ([`Factor::FastEquilibrium`]). It is lower than the score of almost every
/// outcome of the other rules. It is not a rate.
const FAST_EQUILIBRIUM: f64 = -10.0;

/// The term of a reaction that is slow even in a heated flask
/// ([`Factor::Slow`]).
const SLOW: f64 = -6.0;

/// The values of the terms at their reference sites. A term is its value
/// minus the value at its reference site, so it is 0 at that site.
///
/// - The nucleophile and the base: the nitrogen of propylamine. The steric
///   term of a nucleophile also has propylamine as its reference.
/// - The electrophile of a reduction: the carbon of the C=O of acetone,
///   with sodium borohydride.
/// - The π site of an addition: the CH₂ of propene.
/// - The π site of an aromatic substitution: a carbon of benzene. The
///   directing and the ortho terms are already 0 for benzene.
/// - The leaving group: bromide.
/// - The hydride donor: sodium borohydride. A strong hydride donor gets
///   the value that gives the reduction of ethyl acetate the score 0, so
///   that each reduction rule on its reference group has the score 0.
///
/// The terms of the steric hindrance at a carbon, of the substitution of a
/// π carbon or of an alkene, and of the halogen of a cross-coupling are 0
/// at a primary carbon, at a carbon with no substituent, at a
/// monosubstituted alkene and at bromine.
struct References {
    nucleophile: f64,
    electrophile: f64,
    strong_hydride: f64,
    pi_site: f64,
    aromatic: f64,
    leaving: f64,
}

/// The values of the terms at their reference sites, calculated once.
static REFERENCES: LazyLock<References> = LazyLock::new(|| {
    // Returns the sites and the leaving groups of `input`, and the id of
    // its atom at `index`.
    let perceive = |input: &str, index: usize| {
        let molecule = smiles::molecule(input).expect("each reference SMILES is valid");
        let reactant = Reactant::new(&molecule);
        let atom = molecule
            .atoms()
            .nth(index)
            .expect("each reference atom is in its molecule")
            .id();
        (reactive_sites(&reactant), leaving_groups(&reactant), atom)
    };
    let (propylamine, _, nitrogen) = perceive("NCCC", 0);
    let (acetone, _, ketone) = perceive("CC(C)=O", 1);
    let (ethyl_acetate, _, ester) = perceive("CC(=O)OCC", 1);
    let (propene, _, methylene) = perceive("C=CC", 0);
    let (benzene, _, aromatic) = perceive("c1ccccc1", 0);
    let (_, bromoethane, carbon) = perceive("CCBr", 1);
    let electrophile = electrophile_value(&acetone, ketone);
    References {
        nucleophile: nucleophile_value(&propylamine, nitrogen),
        electrophile,
        strong_hydride: electrophile - electrophile_value(&ethyl_acetate, ester),
        pi_site: nucleophile_value(&propene, methylene),
        aromatic: site_score(&benzene, aromatic),
        leaving: bromoethane
            .iter()
            .find(|group| group.carbon == carbon)
            .map(pka_leaving_value)
            .expect("bromoethane has a leaving group on its carbon"),
    }
});

/// The facts of the molecules of a flask that the scores use. Each is
/// found once for each molecule.
pub(crate) struct Perceived {
    molecules: Vec<Facts>,
    /// Whether a reagent of the flask is a strong hydride donor.
    strong_hydride: bool,
}

struct Facts {
    sites: ReactiveSites,
    carbons: AtomMap<Option<Carbon>>,
    leaving: Vec<LeavingGroup>,
    substituents: Vec<Substituent>,
    acidity: Acidity,
    /// Whether the molecule is a bulky base ([`ReagentRole::Base`]).
    bulky: bool,
}

impl Perceived {
    /// Returns the facts of `molecules`, in a flask with reagents that have
    /// the roles `roles`.
    pub(crate) fn of(molecules: &[&CheckedMolecule], roles: &[ReagentRole]) -> Perceived {
        let molecules = molecules
            .iter()
            .map(|&molecule| {
                let reactant = Reactant::new(molecule);
                let bulky = reagent(molecule)
                    .roles()
                    .iter()
                    .any(|role| matches!(role, ReagentRole::Base { bulky: true, .. }));
                Facts {
                    sites: reactive_sites(&reactant),
                    carbons: carbons(&reactant),
                    leaving: leaving_groups(&reactant),
                    substituents: substituents(&reactant),
                    acidity: acidity(&reactant),
                    bulky,
                }
            })
            .collect();
        let strong_hydride = roles.contains(&ReagentRole::HydrideDonor(HydrideStrength::Strong));
        Perceived {
            molecules,
            strong_hydride,
        }
    }

    fn facts(&self, found: MatchedAtom) -> &Facts {
        &self.molecules[found.molecule]
    }
}

/// Returns the terms of the score of `outcome`, an outcome of a rule with
/// the rate model `model`. `molecules` are the molecules that the rule ran on.
/// `perceived` has the facts of the same molecules, in the same order.
///
/// Returns `None` if the outcome is not possible: a proton transfer to a
/// weaker base ([`RateModel::ProtonTransfer`]), or a substitution by a
/// halide ion of a leaving group that is not better ([`exchanges`]).
pub(crate) fn terms(
    model: RateModel,
    outcome: &Outcome,
    molecules: &[&CheckedMolecule],
    perceived: &Perceived,
) -> Option<Vec<Term>> {
    let at = |class: u32| {
        outcome
            .atom_of(class)
            .expect("Rule::new checks that a template atom has the class")
    };
    let term = |factor, value| Term { factor, value };
    let terms = match model {
        RateModel::ProtonTransfer { acid, base } => {
            return proton_transfer_terms(perceived, at(acid), at(base));
        }
        RateModel::Unscored => vec![term(Factor::NoRateModel, 0.0)],
        RateModel::Equilibrium => vec![term(Factor::FastEquilibrium, FAST_EQUILIBRIUM)],
        RateModel::Slow => vec![term(Factor::Slow, SLOW)],
        RateModel::Dehydration { carbon, beta } => {
            let (carbon, beta) = (at(carbon), at(beta));
            let molecule = molecules[carbon.molecule];
            let substitution = perceived.facts(carbon).carbons[carbon.atom]
                .and_then(Carbon::saturated)
                .map(|saturated| saturated.substitution);
            vec![
                term(Factor::Carbocation, carbocation_term(substitution)),
                term(
                    Factor::AlkeneSubstitution,
                    dehydration_alkene_term(molecule, carbon.atom, beta.atom),
                ),
            ]
        }
        RateModel::Ionisation { carbon } => {
            let found = at(carbon);
            let facts = perceived.facts(found);
            let saturated = facts.carbons[found.atom].and_then(Carbon::saturated);
            [
                Some(term(Factor::Carbocation, ionisation_term(saturated))),
                facts
                    .leaving
                    .iter()
                    .find(|group| group.carbon == found.atom)
                    .map(|group| term(Factor::LeavingGroup, leaving_term(group))),
            ]
            .into_iter()
            .flatten()
            .collect()
        }
        RateModel::RadicalSubstitution { carbon, halogen } => {
            let (carbon, halogen) = (at(carbon), at(halogen));
            let molecule = molecules[carbon.molecule];
            let saturated =
                perceived.facts(carbon).carbons[carbon.atom].and_then(Carbon::saturated);
            let element = molecules[halogen.molecule].atom(halogen.atom).element();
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
        RateModel::Nucleophile { nucleophile } => {
            let found = at(nucleophile);
            let facts = perceived.facts(found);
            let molecule = molecules[found.molecule];
            vec![
                term(
                    Factor::Nucleophile,
                    nucleophile_term(&facts.sites, found.atom),
                ),
                term(
                    Factor::StericHindrance,
                    nucleophile_steric_term(molecule, &facts.carbons, found.atom),
                ),
            ]
        }
        RateModel::Substitution {
            nucleophile,
            carbon,
        } => {
            let (nucleophile, carbon) = (at(nucleophile), at(carbon));
            let attacking = perceived.facts(nucleophile);
            let substrate = perceived.facts(carbon);
            let leaving = substrate
                .leaving
                .iter()
                .find(|group| group.carbon == carbon.atom);
            let halide = molecules[nucleophile.molecule]
                .atom(nucleophile.atom)
                .element()
                .and_then(halide_rank);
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
            [
                Some(term(
                    Factor::Nucleophile,
                    nucleophile_term(&attacking.sites, nucleophile.atom),
                )),
                Some(term(
                    Factor::StericHindrance,
                    substitution_steric_term(&substrate.carbons, carbon.atom)
                        + beta_branching_term(molecules[carbon.molecule], carbon.atom)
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
            .collect()
        }
        RateModel::Elimination { base, carbon, beta } => {
            let (base, carbon, beta) = (at(base), at(carbon), at(beta));
            let basic = perceived.facts(base);
            let substrate = perceived.facts(carbon);
            let found = substrate
                .leaving
                .iter()
                .find(|group| group.carbon == carbon.atom)
                .and_then(|group| group.beta.iter().find(|b| b.atom == beta.atom));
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
                substrate
                    .leaving
                    .iter()
                    .find(|group| group.carbon == carbon.atom)
                    .map(|group| term(Factor::LeavingGroup, leaving_term(group))),
            ]
            .into_iter()
            .flatten()
            .collect()
        }
        RateModel::Addition { carbon } => {
            let found = at(carbon);
            let molecule = molecules[found.molecule];
            vec![
                term(
                    Factor::PiSite,
                    pi_site_term(&perceived.facts(found).sites, found.atom),
                ),
                term(
                    Factor::PiSubstitution,
                    PI_SUBSTITUENT * f64::from(substituents_of_pi_carbon(molecule, found.atom)),
                ),
            ]
        }
        RateModel::CrossCoupling { carbon } => {
            let found = at(carbon);
            halogen_term(molecules[found.molecule], found.atom)
                .map(|value| term(Factor::Halogen, value))
                .into_iter()
                .collect()
        }
        RateModel::AromaticSubstitution { carbon } => {
            let found = at(carbon);
            let facts = perceived.facts(found);
            let molecule = molecules[found.molecule];
            let score = site_score(&facts.sites, found.atom) - REFERENCES.aromatic;
            vec![
                term(
                    Factor::Directing,
                    directing_term(molecule, &facts.substituents, found.atom)
                        + ring_nitrogen_term(molecule, found.atom),
                ),
                term(
                    Factor::StericHindrance,
                    ortho_term(molecule, &facts.substituents, found.atom),
                ),
                // The π-site score orders the positions that the directing
                // effects put in the same class, and the positions of a
                // fused ring system, which has no substituent.
                term(Factor::PiSite, AROMATIC_PI_WEIGHT * score),
            ]
        }
        RateModel::Reduction { carbon } => {
            let found = at(carbon);
            let refs = &*REFERENCES;
            let electrophile = term(
                Factor::Electrophile,
                electrophile_value(&perceived.facts(found).sites, found.atom) - refs.electrophile,
            );
            let hydride = perceived
                .strong_hydride
                .then(|| term(Factor::HydrideDonor, refs.strong_hydride));
            [Some(electrophile), hydride]
                .into_iter()
                .flatten()
                .collect()
        }
    };
    Some(terms)
}

/// Returns the temperature term of a rule with the rate model `model` in
/// a flask at `temperature`, or `None` at room temperature. See
/// [`Factor::Temperature`].
pub(crate) fn temperature_term(model: RateModel, temperature: Temperature) -> Option<Term> {
    /// The gas constant times ln 10, in kJ/(mol·K).
    const R_LN_10: f64 = 8.314_462_618e-3 * std::f64::consts::LN_10;
    /// 25 °C in kelvin.
    const ROOM: f64 = 298.15;
    let kelvin = match temperature {
        Temperature::Cold => 273.15,
        Temperature::Ambient => return None,
        Temperature::Heated => 353.15,
    };
    Some(Term {
        factor: Factor::Temperature,
        value: model.activation_energy() / R_LN_10 * (1.0 / ROOM - 1.0 / kelvin),
    })
}

/// Returns the log₁₀ of the fraction that reacts at equilibrium, for equal
/// amounts of two reactants, in a reaction with the equilibrium constant
/// K = 10^`log_k`.
///
/// K is x² / (1 − x)², where x is the fraction that reacts. So
/// x = √K / (1 + √K). The value is close to 0 if `log_k` is more than 2.
pub(crate) fn equilibrium_fraction(log_k: f64) -> f64 {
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

/// The term of a rule with no model of its rate ([`Factor::NoRateModel`]).
pub(crate) const NO_RATE_MODEL: Term = Term {
    factor: Factor::NoRateModel,
    value: 0.0,
};

/// Returns the terms of a proton transfer from the atom `acid` to the atom
/// `base`, or `None` if [`mm_react::acidity`] does not find the acid or
/// the base, or if the pKa of the conjugate acid of the base is not higher
/// than the pKa of the acid.
fn proton_transfer_terms(
    perceived: &Perceived,
    acid: MatchedAtom,
    base: MatchedAtom,
) -> Option<Vec<Term>> {
    let pka = perceived
        .facts(acid)
        .acidity
        .acids()
        .iter()
        .find(|site| site.atom() == acid.atom)?
        .pka();
    let conjugate_acid = perceived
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

/// Returns the nucleophile term of `atom`: its [`nucleophile_value`] minus
/// that of the nitrogen of propylamine.
fn nucleophile_term(sites: &ReactiveSites, atom: AtomId) -> f64 {
    nucleophile_value(sites, atom) - REFERENCES.nucleophile
}

/// Returns the π-site term of `atom` in an addition: its
/// [`nucleophile_value`] minus that of the CH₂ of propene.
fn pi_site_term(sites: &ReactiveSites, atom: AtomId) -> f64 {
    nucleophile_value(sites, atom) - REFERENCES.pi_site
}

/// Returns the score of `atom` as a nucleophile, or 0 if it is not a
/// listed nucleophile.
fn site_score(sites: &ReactiveSites, atom: AtomId) -> f64 {
    sites
        .nucleophiles
        .iter()
        .find(|site| site.atom == atom)
        .map_or(0.0, |site| site.score)
}

/// Returns the estimate of Mayr's N that the score of `atom` gives, times
/// [`SENSITIVITY`]. An atom that is not a listed nucleophile gets the
/// lowest value of the scale.
fn nucleophile_value(sites: &ReactiveSites, atom: AtomId) -> f64 {
    SENSITIVITY * (N_LEAST + N_SPAN * site_score(sites, atom))
}

/// Returns the estimate of Mayr's E that the score of `atom` gives, times
/// [`SENSITIVITY`]. An atom that is not a listed electrophile gets the
/// lowest value of the scale.
fn electrophile_value(sites: &ReactiveSites, atom: AtomId) -> f64 {
    let score = sites
        .electrophiles
        .iter()
        .find(|site| site.atom == atom)
        .map_or(0.0, |site| site.score);
    SENSITIVITY * (E_LEAST + E_SPAN * score)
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
fn leaving_term(group: &LeavingGroup) -> f64 {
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
fn pka_leaving_value(group: &LeavingGroup) -> f64 {
    -0.3 * group.conjugate_acid.value()
}

/// Returns the place of a halogen in the order of the halide ions as
/// leaving groups: 1 for chlorine, 2 for bromine and 3 for iodine, or
/// `None` for another element. A fluoride ion is a poor nucleophile in the
/// usual solvents and is not in the order.
fn halide_rank(element: Element) -> Option<u8> {
    match element {
        Element::Chlorine => Some(1),
        Element::Bromine => Some(2),
        Element::Iodine => Some(3),
        _ => None,
    }
}

/// Returns `true` if the halide ion with the place `halide`
/// ([`halide_rank`]) substitutes a leaving group of the kind `leaving`: a
/// sulfonate, or a lighter halide.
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
        LeavingGroupKind::Chloride => halide > 1,
        LeavingGroupKind::Bromide => halide > 2,
        _ => false,
    }
}

/// Returns the term of the branches on the carbons next to the carbon
/// `carbon` of an SN2 substitution: for the saturated neighbour carbon
/// with the most heavy atoms, 0 for no other heavy atom (ethyl), −0.4 for
/// one (propyl), −1.5 for two (isobutyl) and −5 for three (neopentyl).
///
/// The values are the log₁₀ of the textbook relative rates of the SN2
/// reactions of the primary alkyl bromides: ethyl 1, propyl 0.4, isobutyl
/// 0.03 and neopentyl 10⁻⁵.
fn beta_branching_term(molecule: &CheckedMolecule, carbon: AtomId) -> f64 {
    let saturated = |atom: mm_core::AtomRef<'_>| {
        atom.bonds()
            .all(|(bond, _)| bond.order() == BondOrder::Single)
    };
    molecule
        .atom(carbon)
        .neighbours()
        .filter(|to| to.is(Element::Carbon) && saturated(*to))
        .map(|to| {
            to.neighbours()
                .filter(|next| next.id() != carbon && !next.is(Element::Hydrogen))
                .count()
        })
        .max()
        .map_or(0.0, |branches| match branches {
            0 => 0.0,
            1 => -0.4,
            2 => -1.5,
            _ => -5.0,
        })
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

/// Returns the number of heavy atoms bonded to the π carbon `carbon` by a
/// single bond. The other carbon of the C=C is not a substituent.
fn substituents_of_pi_carbon(molecule: &CheckedMolecule, carbon: AtomId) -> u32 {
    let count = molecule
        .atom(carbon)
        .bonds()
        .filter(|(bond, to)| bond.order() == BondOrder::Single && !to.is(Element::Hydrogen))
        .count();
    u32::try_from(count).expect("an atom has few neighbours")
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

/// Returns the directing term of the aromatic `carbon`: the sum of the
/// terms of the substituents that are ortho, meta or para to it in a ring
/// that has both ([`ring_distance`]). A substituent on another ring of a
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
            let apart = ring_distance(molecule, carbon, substituent.ring_atom)?;
            let directed = match (substituent.directs, apart) {
                (Directs::OrthoPara, 1 | 3) | (Directs::Meta, 2) => true,
                (Directs::OrthoPara, 2) | (Directs::Meta, 1 | 3) => false,
                _ => return None,
            };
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
            let place = atoms.iter().position(|&atom| atom == carbon);
            atoms
                .iter()
                .enumerate()
                .filter(|&(_, &atom)| {
                    let atom = molecule.atom(atom);
                    atom.is(Element::Nitrogen)
                        && atom.in_aromatic_ring(Aromaticity::default())
                        && atom.neighbours().count() == 2
                })
                .filter_map(move |(index, _)| {
                    let apart = index.abs_diff(place?);
                    match apart.min(6 - apart) {
                        1 | 3 => Some(-7.0),
                        2 => Some(-4.0),
                        _ => None,
                    }
                })
        })
        .sum()
}

/// Returns the steric term of the aromatic `carbon`: the sum of a term
/// for each substituent on a ring atom bonded to it.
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
        molecule.atom(carbon).neighbours().flat_map(|to| {
            substituents
                .iter()
                .filter(move |substituent| substituent.ring_atom == to.id())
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

/// Returns the number of ring bonds between the atoms `a` and `b` in the
/// smallest ring that has both, by the shorter way round the ring, or
/// `None` if no ring has both. In a six-membered ring, 1 is ortho, 2 is
/// meta and 3 is para.
fn ring_distance(molecule: &CheckedMolecule, a: AtomId, b: AtomId) -> Option<usize> {
    molecule
        .atom(a)
        .rings()
        .filter_map(|ring| {
            let place = |atom: AtomId| ring.atoms().iter().position(|&other| other == atom);
            let apart = place(a)?.abs_diff(place(b)?);
            Some(apart.min(ring.len() - apart))
        })
        .next()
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

#[cfg(test)]
mod tests {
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

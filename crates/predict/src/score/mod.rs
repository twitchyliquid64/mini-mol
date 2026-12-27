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

use mm_core::{AtomId, AtomMap, CheckedMolecule};
use mm_parse::smiles;
use mm_react::{
    Acidity, Carbon, HydrideStrength, LeavingGroup, Reactant, ReactiveSites, ReagentRole, Solvent,
    Substituent, Temperature, acidity, carbons, leaving_groups, reactive_sites, reagent,
    substituents,
};
use mm_rxn::{MatchedAtom, Outcome};

use crate::rule::RateModel;

mod addition;
mod aromatic;
mod carbonyl;
mod elimination;
mod inorganic;
mod radical;
mod solvent;
mod substitution;

pub(crate) use inorganic::{driving_force, redox_terms, water_term};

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
    /// The groups that take electrons from the ring of the carbon of a
    /// nucleophilic aromatic substitution (SNAr), ortho or para to the
    /// carbon: a ring nitrogen like that of pyridine, or a meta director
    /// such as a nitro, cyano or carbonyl group. Each group makes the
    /// carbon more reactive.
    RingActivation,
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
    /// The correction to the rate of the rule that a fit to patent
    /// reactions gives, in log₁₀ units.
    /// [`Kinetics::fitted_rate`](crate::Kinetics::fitted_rate) has the
    /// value of each rule. A rule with the value 0 does not have this term.
    FittedRate,
    /// The temperature of the flask: E / (R ln 10) × (1/T₀ − 1/T), the
    /// change of the log₁₀ of a rate with the activation energy E
    /// ([`Kinetics::activation_energy`](crate::Kinetics::activation_energy))
    /// between T₀ = 25 °C and the
    /// temperature T of the flask. T is 0 °C for a cold flask and 80 °C for
    /// a heated flask. A flask at room temperature does not have this
    /// term. Only a template outcome has it.
    Temperature,
    /// The solvent of the flask ([`Flask::solvent`](crate::Flask::solvent)).
    /// A flask with no solvent does not have this term. Only a template
    /// outcome has it.
    ///
    /// - An SN2 substitution, a nucleophilic aromatic substitution or an
    ///   E2 elimination by an anion: the change of Mayr's N of the anion
    ///   between the solvent that its nucleophile score is for and the
    ///   solvent of the flask, times the sensitivity 0.6. The change is
    ///   linear in the Kamlet–Taft α of the solvent
    ///   ([`Solvent::hydrogen_bond_donor`](mm_react::Solvent::hydrogen_bond_donor)):
    ///   a solvent that donates hydrogen bonds holds a small anion and
    ///   makes it a weaker nucleophile. A neutral nucleophile does not
    ///   have this term.
    /// - An SN1 substitution: the Grunwald–Winstein Y of the solvent
    ///   ([`Solvent::ionising_power`](mm_react::Solvent::ionising_power)).
    ///   A solvent with no measured Y gives no term.
    Solvent,
    /// The outcome consumes the solvent of the flask, which is in excess:
    /// the log₁₀ of the amount of the solvent in one litre of the pure
    /// liquid, in mol
    /// ([`Solvent::concentration`](mm_react::Solvent::concentration)).
    /// The reference reactions have each reactant at 1 mol/L. Water has
    /// the term +1.74.
    SolventExcess,
    /// The fraction of a reactant that the strongest base of the reagents
    /// deprotonates, as a log₁₀. A rule that uses the conjugate base of a
    /// reactant ([`Template::conjugate_base`](crate::Template::conjugate_base))
    /// has this term. For equal amounts of the reactant and the base, the
    /// fraction is √K / (1 + √K), where log₁₀ K is the pKa of the conjugate
    /// acid of the base minus the pKa of the reactant. The pKa values are
    /// those in water. Sodium hydride gives all of the alkoxide of an
    /// alcohol, so the term is 0. Potassium carbonate gives little of it,
    /// so the term is about −2.6.
    Deprotonation,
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
            Factor::RingActivation => "ring activation",
            Factor::HydrideDonor => "hydride donor",
            Factor::PkaDifference => "pKa difference",
            Factor::FastEquilibrium => "fast equilibrium",
            Factor::Slow => "slow reaction",
            Factor::Carbocation => "carbocation",
            Factor::RadicalStability => "radical stability",
            Factor::Hydrogens => "hydrogens",
            Factor::EquivalentSites => "equivalent sites",
            Factor::ReferenceRate => "reference rate",
            Factor::FittedRate => "fitted to patent reactions",
            Factor::Temperature => "temperature",
            Factor::Solvent => "solvent",
            Factor::SolventExcess => "solvent in excess",
            Factor::Deprotonation => "deprotonation",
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

/// The term of a fast equilibrium ([`Factor::FastEquilibrium`]): a proton
/// transfer or an imine formation. It is lower than the score of almost every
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
            .map(substitution::pka_leaving_value)
            .expect("bromoethane has a leaving group on its carbon"),
    }
});

/// The facts of the molecules of a flask that the scores use. Each is
/// found once for each molecule.
pub(crate) struct Perceived {
    molecules: Vec<Facts>,
    /// Whether a reagent of the flask is a strong hydride donor.
    strong_hydride: bool,
    /// The pKa of the conjugate acid of the strongest base of the
    /// reagents, or `None` if no reagent is a base.
    base: Option<mm_algo::Pka>,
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
    /// Returns the facts of `molecules`, in a flask with the reagents
    /// `reagents`, which have the roles `roles`.
    pub(crate) fn of(
        molecules: &[&CheckedMolecule],
        reagents: &[&CheckedMolecule],
        roles: &[ReagentRole],
    ) -> Perceived {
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
        // Only a reagent with the role of a base counts. The acidity of
        // another reagent can find a very weak base, such as the oxygen of
        // an ether.
        let base = reagents
            .iter()
            .filter(|&&molecule| {
                reagent(molecule)
                    .roles()
                    .iter()
                    .any(|role| matches!(role, ReagentRole::Base { .. }))
            })
            .filter_map(|&molecule| {
                acidity(&Reactant::new(molecule))
                    .strongest_base()
                    .map(|base| base.conjugate_acid())
            })
            .max_by(|a, b| a.value().total_cmp(&b.value()));
        Perceived {
            molecules,
            strong_hydride,
            base,
        }
    }

    fn facts(&self, found: MatchedAtom) -> &Facts {
        &self.molecules[found.molecule]
    }
}

/// The atoms of one outcome, with the molecules that the rule ran on and
/// their facts. The term functions of each mechanism read it.
struct Context<'a> {
    outcome: &'a Outcome,
    molecules: &'a [&'a CheckedMolecule],
    perceived: &'a Perceived,
}

impl<'a> Context<'a> {
    /// Returns the atom of the outcome with the template class `class`.
    fn at(&self, class: u32) -> MatchedAtom {
        self.outcome
            .atom_of(class)
            .expect("Rule::new checks that a template atom has the class")
    }

    /// Returns the molecule of the atom `found`.
    fn molecule(&self, found: MatchedAtom) -> &'a CheckedMolecule {
        self.molecules[found.molecule]
    }

    /// Returns the facts of the molecule of the atom `found`.
    fn facts(&self, found: MatchedAtom) -> &'a Facts {
        self.perceived.facts(found)
    }
}

/// Returns a term with the factor `factor` and the value `value`.
const fn term(factor: Factor, value: f64) -> Term {
    Term { factor, value }
}

/// Returns the terms of the score of `outcome`, an outcome of a rule with
/// the rate model `model`. `molecules` are the molecules that the rule ran on.
/// `perceived` has the facts of the same molecules, in the same order. Each
/// rate model has one function in the module of its mechanism.
///
/// In a flask with the solvent `solvent`, the terms can have a solvent term
/// ([`Factor::Solvent`]). If a base deprotonates the atom with the class
/// `conjugate_base` before the reaction, the terms have the fraction that
/// is deprotonated ([`Factor::Deprotonation`]). The terms do not have it if
/// the pKa of the atom or of the base is not known.
///
/// Returns `None` if the outcome is not possible: a proton transfer to a
/// weaker base ([`RateModel::ProtonTransfer`]), or a substitution by a
/// halide ion of a leaving group that is not better
/// ([`RateModel::Substitution`]).
pub(crate) fn terms(
    model: RateModel,
    outcome: &Outcome,
    molecules: &[&CheckedMolecule],
    perceived: &Perceived,
    solvent: Option<Solvent>,
    conjugate_base: Option<u32>,
) -> Option<Vec<Term>> {
    let context = Context {
        outcome,
        molecules,
        perceived,
    };
    let at = |class: u32| context.at(class);
    let mut terms = match model {
        RateModel::ProtonTransfer { acid, base } => {
            return inorganic::proton_transfer(&context, at(acid), at(base));
        }
        RateModel::Substitution {
            nucleophile,
            carbon,
        } => substitution::sn2(&context, at(nucleophile), at(carbon))?,
        RateModel::Unscored => vec![NO_RATE_MODEL],
        RateModel::Equilibrium => vec![term(Factor::FastEquilibrium, FAST_EQUILIBRIUM)],
        RateModel::Slow => vec![term(Factor::Slow, SLOW)],
        RateModel::Ionisation { carbon } => substitution::sn1(&context, at(carbon)),
        RateModel::Elimination { base, carbon, beta } => {
            elimination::e2(&context, at(base), at(carbon), at(beta))
        }
        RateModel::Dehydration { carbon, beta } => {
            elimination::dehydration(&context, at(carbon), at(beta))
        }
        RateModel::AromaticSubstitution { carbon } => aromatic::substitution(&context, at(carbon)),
        RateModel::CrossCoupling { carbon } => aromatic::cross_coupling(&context, at(carbon)),
        RateModel::AromaticNucleophile {
            nucleophile,
            carbon,
        } => aromatic::nucleophilic_substitution(&context, at(nucleophile), at(carbon)),
        RateModel::Addition { carbon } => addition::addition(&context, at(carbon)),
        RateModel::Nucleophile { nucleophile } => carbonyl::nucleophile(&context, at(nucleophile)),
        RateModel::Reduction { carbon } => carbonyl::reduction(&context, at(carbon)),
        RateModel::RadicalSubstitution { carbon, halogen } => {
            radical::halogenation(&context, at(carbon), at(halogen))
        }
    };
    terms.extend(solvent.and_then(|solvent| solvent::term_of(model, &context, solvent)));
    terms.extend(conjugate_base.and_then(|class| deprotonation(&context, at(class))));
    Some(terms)
}

/// Returns the term of the fraction of `acid` that the strongest base of
/// the reagents deprotonates ([`Factor::Deprotonation`]), or `None` if the
/// pKa of `acid` is not known or no reagent is a base.
fn deprotonation(context: &Context<'_>, acid: MatchedAtom) -> Option<Term> {
    let pka = context
        .facts(acid)
        .acidity
        .acids()
        .iter()
        .find(|site| site.atom() == acid.atom)?
        .pka();
    let base = context.perceived.base?;
    Some(term(
        Factor::Deprotonation,
        inorganic::equilibrium_fraction(base.value() - pka.value()),
    ))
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
        value: crate::Kinetics::activation_energy(model) / R_LN_10 * (1.0 / ROOM - 1.0 / kelvin),
    })
}

/// The term of a rule with no model of its rate ([`Factor::NoRateModel`]).
pub(crate) const NO_RATE_MODEL: Term = Term {
    factor: Factor::NoRateModel,
    value: 0.0,
};

/// Returns the nucleophile term of `atom`: its [`nucleophile_value`] minus
/// that of the nitrogen of propylamine.
fn nucleophile_term(sites: &ReactiveSites, atom: AtomId) -> f64 {
    nucleophile_value(sites, atom) - REFERENCES.nucleophile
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

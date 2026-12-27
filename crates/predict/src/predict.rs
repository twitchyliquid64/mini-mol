//! The [`predict`] function: the possible products of a flask, in order of
//! likelihood.

use std::collections::{BTreeSet, HashMap, HashSet};

use mm_algo::components;
use mm_core::{AtomId, CheckedMolecule};
use mm_react::{
    Conditions, KnownReagent, ReagentRole, ReductantKind, Solvent, Temperature,
    is_palladium_ligand, reagent,
};
use mm_rxn::{Outcome, Reaction, Species};

use crate::acid_base::{ACID_AND_CARBONATE, ACID_AND_SULFITE, NEUTRALISATION};
use crate::named::IMINE_FORMATION;
use crate::probability::Probability;
use crate::proton::PROTON_TRANSFER;
use crate::rule::{Condition, Generator, Kinetics, Need, RateModel, Rule, Template};
use crate::rules::RuleSet;
use crate::score::{Factor, Perceived, Term, temperature_term, terms};
use crate::share::Share;
use crate::state::State;

/// The contents of a flask: the molecules that can react, the reagents
/// and the conditions.
///
/// A molecule is a reactant: a rule can consume it. A reagent selects the
/// rules that run by its roles ([`mm_react::reagent`]), such as a hydride
/// donor for a reduction, and is not consumed. A reactant that has no
/// role, such as HBr, Br₂ or an alkoxide, is a molecule. [`predict`]
/// reports a reagent with no role and a rule that needs a reagent that
/// the flask does not have, so a molecule in the wrong list is visible in
/// [`Predicted`].
///
/// The [`Conditions`] of the flask are those of [`mm_react`]: the
/// solvent, the temperature, light and ignition. A rule can need a
/// [`Condition`], such as heat or light, and runs only if the conditions
/// meet it. [`Flask::solvent`] gives the solvent: the solvent of the
/// conditions, or a solvent among the reagents.
///
/// The solvent of the conditions is in the flask, and a template rule can
/// consume it as it consumes a molecule: an acyl chloride in water gives
/// the acid, and a Grignard reagent in ethanol gives the alkane. A solvent
/// among the reagents changes the rates, but it is a reagent, and a
/// reagent is not consumed. In the patent reactions, a solvent among the
/// reagents is often the water or the alcohol of the work-up, and rules
/// that consume it make more wrong claims than right claims. Such an outcome competes with
/// the other outcomes of the molecules that it uses, and it has the term
/// [`Factor::SolventExcess`]. The solvent is in excess, so two outcomes
/// that consume it and no common molecule do not compete. An outcome of
/// the solvent alone is not a prediction. A generator rule does not use
/// the solvent of the flask. A rule that uses the conjugate base of a
/// reactant can use that of the solvent: the term [`Factor::Deprotonation`]
/// has the fraction that the base of the flask deprotonates.
#[derive(Debug, Clone, Default)]
pub struct Flask<'a> {
    /// The molecules that can react, in any order. A rule can use any of
    /// them for any of its reactant templates, but each molecule only
    /// once in one outcome.
    pub molecules: Vec<&'a CheckedMolecule>,
    /// The reagents. Their roles select the rules that run.
    pub reagents: Vec<&'a CheckedMolecule>,
    /// The conditions: the solvent, the temperature, light and ignition.
    /// A rule that needs a [`Condition`] runs only if they meet it.
    pub conditions: Conditions,
}

impl<'a> Flask<'a> {
    /// Returns a flask with `molecules` and `reagents`, with the default
    /// conditions: no stated solvent, room temperature, no light and no
    /// ignition.
    pub fn new(
        molecules: impl IntoIterator<Item = &'a CheckedMolecule>,
        reagents: impl IntoIterator<Item = &'a CheckedMolecule>,
    ) -> Flask<'a> {
        Flask {
            molecules: molecules.into_iter().collect(),
            reagents: reagents.into_iter().collect(),
            conditions: Conditions::default(),
        }
    }

    /// Returns the flask with the conditions `conditions`.
    pub fn with_conditions(self, conditions: Conditions) -> Flask<'a> {
        Flask { conditions, ..self }
    }

    /// Returns the solvent of the flask, or `None` if the flask states no
    /// solvent.
    ///
    /// The solvent of the conditions comes first. If the conditions have
    /// no solvent and exactly one reagent is a solvent of the table of
    /// [`Solvent`], that reagent is the solvent. Two or more such reagents
    /// are a mixture or a solvent with the solvent of a later step, and
    /// the properties of the table do not describe them. The flask then
    /// has no solvent.
    ///
    /// ```
    /// use mm_predict::Flask;
    /// use mm_react::Solvent;
    ///
    /// let molecule = |input: &str| mm_parse::smiles::molecule(input).unwrap();
    /// let (bromide, dmso, water) = (molecule("CCBr"), molecule("CS(C)=O"), molecule("O"));
    /// assert_eq!(Flask::new([&bromide], []).solvent(), None);
    /// assert_eq!(Flask::new([&bromide], [&dmso]).solvent(), Solvent::named("DMSO"));
    /// assert_eq!(Flask::new([&bromide], [&dmso, &water]).solvent(), None);
    /// ```
    pub fn solvent(&self) -> Option<Solvent> {
        self.conditions.solvent.or_else(|| {
            let mut solvents = self
                .reagents
                .iter()
                .filter_map(|&reagent| Solvent::of(reagent));
            let first = solvents.next();
            first.filter(|_| solvents.next().is_none())
        })
    }

    /// Returns the flask with its conditions changed so that they meet
    /// each condition of `needed`.
    pub fn meeting(self, needed: impl IntoIterator<Item = Condition>) -> Flask<'a> {
        let conditions = needed
            .into_iter()
            .fold(self.conditions, |conditions, condition| {
                condition.added_to(conditions)
            });
        self.with_conditions(conditions)
    }
}

/// How much of the change in the flask the reaction of a [`Prediction`]
/// states.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Equation {
    /// The reaction has the reactants that a template matched, their
    /// products, and the spectator ions. It can lack a by-product, and its
    /// coefficients are all 1. A template rule gives this.
    Partial,
    /// The reaction is a balanced equation: each reactant and each
    /// product, with its coefficient. A generator rule gives this.
    Balanced,
}

/// One possible outcome of a flask.
#[derive(Debug, Clone, PartialEq)]
pub struct Prediction {
    /// The reaction.
    pub reaction: Reaction,
    /// The name of the rule that gives the reaction.
    pub rule: &'static str,
    /// The sum of the terms: an estimate of the log₁₀ of the rate of the
    /// reaction. All rules have one scale: each term is 0 at the reference
    /// site of its factor, and the model treats the reference reactions of
    /// all rules as equally fast. So the scores of two rules can be
    /// compared. The crate documentation describes the scale.
    pub score: f64,
    /// The fraction of the product that this outcome gives among the
    /// outcomes of its competition: `10^score / Σ 10^score` over the
    /// outcomes of the competition. It is not a yield. A share of 1 means
    /// that no other outcome uses a molecule of this outcome, not that the
    /// reaction is complete.
    pub share: Share,
    /// The index of the competition of the outcome in
    /// [`Predicted::competitions`].
    pub competition: usize,
    /// The terms of the score.
    pub terms: Vec<Term>,
    /// The index in [`Flask::reagents`] of the reagent that the outcome
    /// consumes with the solvent, or `None`. Such an outcome is the loss
    /// of the reagent. It is a competition by itself, and its score is on
    /// the scale of the other outcomes. A reagent has no amount, so the
    /// loss does not lower the share of an outcome that needs the reagent:
    /// compare the two scores.
    pub lost_reagent: Option<usize>,
    /// Whether the reaction is a balanced equation.
    pub equation: Equation,
    /// The reference rate, the fitted rate and the equilibrium constant of
    /// the rule
    /// ([`Template::kinetics`]). A generator rule has [`Kinetics::NONE`].
    pub kinetics: Kinetics,
}

/// The names of the rules whose reactions are equilibria and not products:
/// the proton transfer, the neutralisation, an acid with a carbonate or a
/// sulfite, and the imine formation. The acid-base rules move hydrogen
/// ions, and a work-up reverses them. An imine forms reversibly, and a flask with an aldehyde
/// and an amine is usually the first step of a longer reaction, such as a
/// reductive amination. On the reactions of the patents, fewer than half
/// of the imines that the model claimed were the recorded product.
/// [`Prediction::is_equilibrium`] uses this list.
pub const EQUILIBRIUM_RULES: &[&str] = &[
    PROTON_TRANSFER,
    NEUTRALISATION,
    ACID_AND_CARBONATE,
    ACID_AND_SULFITE,
    IMINE_FORMATION,
];

impl Prediction {
    /// Returns the log₁₀ of the equilibrium constant of the reaction, for
    /// amounts in moles in one litre, or `None` if the rule states none
    /// ([`Kinetics::log_k`]). [`course`](crate::course) stops a reaction
    /// with a constant at its equilibrium. The score and the share do not
    /// use it.
    pub fn log_k(&self) -> Option<f64> {
        self.kinetics.log_k
    }

    /// Returns `true` if the rule of the prediction is in
    /// [`EQUILIBRIUM_RULES`]: the reaction is an equilibrium, and not a
    /// product.
    pub fn is_equilibrium(&self) -> bool {
        EQUILIBRIUM_RULES.contains(&self.rule)
    }

    /// Returns `true` if a product of the reaction is `product`. The
    /// comparison ignores stereo, because most rules do not predict
    /// stereoselectivity.
    ///
    /// ```
    /// use mm_predict::{Flask, PredictOptions, RuleSet, predict};
    ///
    /// let read = |input: &str| mm_parse::smiles::molecule(input).unwrap();
    /// let molecules = [read("C[C@H](Br)CC"), read("[Na+].[SH-]")];
    /// let found = predict(&Flask::new(&molecules, &[]), RuleSet::standard(), PredictOptions::default());
    /// assert!(found.predictions[0].has_product(&read("CC(S)CC")));
    /// ```
    pub fn has_product(&self, product: &CheckedMolecule) -> bool {
        let wanted = flat(product);
        self.reaction
            .products()
            .iter()
            .any(|species| flat(species.molecule()) == wanted)
    }

    /// Returns the state of each reactant of the reaction at 25 °C, in the
    /// order of the reactants, or `None` for a reactant whose state the
    /// model does not know ([`State::of`]).
    pub fn reactant_states(&self) -> Vec<Option<State>> {
        states(self.reaction.reactants())
    }

    /// Returns the state of each product of the reaction at 25 °C, in the
    /// order of the products, or `None` for a product whose state the
    /// model does not know ([`State::of`]).
    pub fn product_states(&self) -> Vec<Option<State>> {
        states(self.reaction.products())
    }

    /// Returns the reaction as the text of an equation. Each species is
    /// its coefficient, if that is not 1, its canonical SMILES and the
    /// symbol of its state, if the model knows the state.
    ///
    /// ```
    /// use mm_predict::{Flask, PredictOptions, RuleSet, predict};
    ///
    /// let molecules = ["[Na]", "O"].map(|input| mm_parse::smiles::molecule(input).unwrap());
    /// let flask = Flask::new(&molecules, &[]);
    /// let found = predict(&flask, RuleSet::standard(), PredictOptions::default()).predictions;
    /// assert_eq!(
    ///     found[0].equation_text(),
    ///     "2 [Na](s) + 2 O(l) -> 2 [Na+](aq) + 2 [OH-](aq) + [H][H](g)"
    /// );
    /// ```
    pub fn equation_text(&self) -> String {
        let side = |species: &[Species], states: &[Option<State>]| {
            species
                .iter()
                .zip(states)
                .map(|(species, state)| {
                    let coefficient = match species.coefficient().get() {
                        1 => String::new(),
                        n => format!("{n} "),
                    };
                    let state = state.map(|state| state.to_string()).unwrap_or_default();
                    format!("{coefficient}{}{state}", species.canonical_smiles())
                })
                .collect::<Vec<_>>()
                .join(" + ")
        };
        format!(
            "{} -> {}",
            side(self.reaction.reactants(), &self.reactant_states()),
            side(self.reaction.products(), &self.product_states())
        )
    }
}

/// The result of [`predict`]: the predictions, and the reasons that other
/// rules did not run.
#[derive(Debug, Clone, PartialEq)]
pub struct Predicted {
    /// The possible outcomes, in order of score, the highest first. Outcomes
    /// with equal scores are in the order of their [`Reaction::key`].
    pub predictions: Vec<Prediction>,
    /// The competitions of the outcomes, in the order of their first
    /// prediction in `predictions`.
    pub competitions: Vec<Competition>,
    /// The rules that give a reaction of the molecules of the flask but
    /// which did not run, because no reagent of the flask meets one of
    /// their needs, or because the flask does not have a condition that
    /// they need. In the order of the rules.
    pub unmet: Vec<UnmetRule>,
    /// The indices in [`Flask::reagents`] of the reagents with no role.
    /// Such a reagent selects no rule and does not react. A reactant that
    /// a reaction consumes, such as HBr or Br₂, belongs in
    /// [`Flask::molecules`]. A solvent of the table of
    /// [`Solvent`] is not listed.
    pub inert_reagents: Vec<usize>,
    /// The reagents that a rule that runs consumes as a reactant if the
    /// reagent is one of the molecules. A reagent does not react, so these
    /// outcomes are not in `predictions`. In the order of the reagents.
    pub reactant_reagents: Vec<ReactantReagent>,
}

/// A set of outcomes of a flask that divide one total of shares.
///
/// Two outcomes compete if they use a common molecule of the flask as a
/// reactant. A competition is a set of outcomes that this relation joins,
/// directly or through other outcomes. Two molecules of the flask are the
/// same molecule if they have the same canonical SMILES. Two outcomes with
/// no common molecule in their competition both happen in full: zinc with
/// hydrochloric acid, and propane with oxygen.
#[derive(Debug, Clone, PartialEq)]
pub struct Competition {
    /// The indices in [`Flask::molecules`] of the molecules that the
    /// outcomes of the competition use, in rising order.
    pub molecules: Vec<usize>,
    /// The probability that the recorded product of a patent reaction is
    /// one of the outcomes of the competition: the value of the rule of its
    /// first product ([`Rule::listed`]). `None` if that rule has no value,
    /// or if each outcome is an equilibrium.
    pub listed: Option<Probability>,
}

impl Competition {
    /// Returns the probability of a product that no rule lists:
    /// 1 − [`Competition::listed`]. Returns `None` if the competition has no
    /// value.
    ///
    /// ```
    /// use mm_predict::{Flask, PredictOptions, RuleSet, predict};
    ///
    /// let read = |input: &str| mm_parse::smiles::molecule(input).unwrap();
    /// let molecules = [read("CC(=O)Cl"), read("NCC")];
    /// let found = predict(&Flask::new(&molecules, &[]), RuleSet::standard(), PredictOptions::default());
    /// let competition = &found.competitions[0];
    /// let sum = competition.listed.unwrap().value() + competition.unlisted().unwrap().value();
    /// assert!((sum - 1.0).abs() < 1e-12);
    /// ```
    pub fn unlisted(&self) -> Option<Probability> {
        self.listed.map(Probability::complement)
    }
}

/// A reagent of a flask that a rule consumes as a reactant if the reagent
/// is one of the molecules of the flask, such as HBr for the addition of
/// HBr.
#[derive(Debug, Clone, PartialEq)]
pub struct ReactantReagent {
    /// The index of the reagent in [`Flask::reagents`].
    pub reagent: usize,
    /// The names of the rules, in the order of the rules.
    pub rules: Vec<&'static str>,
}

impl Predicted {
    /// Returns `true` if there are no predictions.
    pub fn is_empty(&self) -> bool {
        self.predictions.is_empty()
    }

    /// Returns the first prediction that is not an equilibrium
    /// ([`Prediction::is_equilibrium`]), or `None` if each prediction is an
    /// equilibrium. [`Predicted::claim`] also needs a large enough share and probability.
    ///
    /// ```
    /// use mm_predict::{Flask, PredictOptions, RuleSet, predict};
    ///
    /// // Triethylamine takes the hydrogen of acetic acid. No other rule
    /// // applies, so the flask has no product.
    /// let molecules = ["CC(=O)O", "CCN(CC)CC"].map(|input| mm_parse::smiles::molecule(input).unwrap());
    /// let found = predict(&Flask::new(&molecules, &[]), RuleSet::standard(), PredictOptions::default());
    /// assert_eq!(found.predictions[0].rule, "proton transfer");
    /// assert!(found.first_product().is_none());
    /// ```
    pub fn first_product(&self) -> Option<&Prediction> {
        self.products().next()
    }

    /// Returns the predictions that are not equilibria
    /// ([`Prediction::is_equilibrium`]), in their order.
    pub fn products(&self) -> impl Iterator<Item = &Prediction> {
        self.predictions
            .iter()
            .filter(|prediction| !prediction.is_equilibrium())
    }

    /// Returns the probability that `prediction` has the recorded product of
    /// a patent reaction: [`Competition::listed`] times the share. Returns
    /// `None` for an equilibrium, and for a competition with no value.
    /// `prediction` is one of [`Predicted::predictions`].
    ///
    /// The probability is not a yield. On patent reactions that no fit
    /// uses, a value above 0.4 agrees with the fraction of right products to
    /// within 0.1. A value below 0.4 is about 0.1 too high.
    ///
    /// ```
    /// use mm_predict::{Flask, PredictOptions, RuleSet, predict};
    ///
    /// let read = |input: &str| mm_parse::smiles::molecule(input).unwrap();
    /// let molecules = [read("CC(=O)Cl"), read("NCC")];
    /// let found = predict(&Flask::new(&molecules, &[]), RuleSet::standard(), PredictOptions::default());
    /// let first = found.first_product().unwrap();
    /// // The share is about 1, but a patent can record another product.
    /// assert!(first.share.value() > 0.99);
    /// assert!(found.probability(first).unwrap().value() < 0.9);
    /// ```
    pub fn probability(&self, prediction: &Prediction) -> Option<Probability> {
        self.competitions
            .get(prediction.competition)
            .filter(|_| !prediction.is_equilibrium())
            .and_then(|competition| competition.listed)
            .map(|listed| listed.of_share(prediction.share))
    }

    /// Returns `true` if the first product ([`Predicted::first_product`])
    /// has a share below `threshold`: another outcome of its competition
    /// takes a large part of the material. The predictions do not change.
    ///
    /// ```
    /// use mm_predict::{Flask, PredictOptions, RuleSet, Share, predict};
    ///
    /// // 4-Methoxyacetanilide has two positions with nearly equal shares.
    /// let read = |input: &str| mm_parse::smiles::molecule(input).unwrap();
    /// let molecules = [read("COc1ccc(NC(C)=O)cc1"), read("O[N+](=O)[O-]")];
    /// let reagents = [read("OS(=O)(=O)O")];
    /// let found = predict(&Flask::new(&molecules, &reagents), RuleSet::standard(), PredictOptions::default());
    /// assert!(found.is_ambiguous(Share::AMBIGUOUS));
    /// assert!(!found.is_ambiguous(Share::ZERO));
    /// ```
    pub fn is_ambiguous(&self, threshold: Share) -> bool {
        self.first_product()
            .is_some_and(|first| first.share < threshold)
    }

    /// Returns the product that the model claims for the flask: the first
    /// product ([`Predicted::first_product`]) if its share is at least
    /// [`Share::AMBIGUOUS`] and its probability
    /// ([`Predicted::probability`]) is at least
    /// [`Probability::LEAST_CLAIM`], or `None`. An uncertain flask makes no
    /// claim, because a missed reaction is better than a wrong one.
    ///
    /// A product of a template rule with no probability is not claimed. A
    /// product of a generator rule needs only the share: patents seldom
    /// record such a reaction, and its rule uses measured potentials,
    /// solubilities or pKa values.
    ///
    /// ```
    /// use mm_predict::{Flask, PredictOptions, RuleSet, predict};
    ///
    /// let read = |input: &str| mm_parse::smiles::molecule(input).unwrap();
    /// // Two positions of 4-methoxyacetanilide have nearly equal shares.
    /// let molecules = [read("COc1ccc(NC(C)=O)cc1"), read("O[N+](=O)[O-]")];
    /// let reagents = [read("OS(=O)(=O)O")];
    /// let found = predict(&Flask::new(&molecules, &reagents), RuleSet::standard(), PredictOptions::default());
    /// assert!(found.first_product().is_some());
    /// assert!(found.claim().is_none());
    /// ```
    pub fn claim(&self) -> Option<&Prediction> {
        self.first_product()
            .filter(|first| first.share >= Share::AMBIGUOUS)
            .filter(|first| match first.equation {
                Equation::Balanced => true,
                Equation::Partial => self
                    .probability(first)
                    .is_some_and(|probability| probability >= Probability::LEAST_CLAIM),
            })
    }
}

/// A rule that gives a reaction of the molecules of a flask, but which
/// needs a reagent or a condition that the flask does not have. For a
/// template rule, the reactant templates match the molecules.
#[derive(Debug, Clone, PartialEq)]
pub struct UnmetRule {
    /// The name of the rule.
    pub rule: &'static str,
    /// The needs that no reagent of the flask meets.
    pub needs: Vec<Need>,
    /// The conditions that the rule needs and that the conditions of the
    /// flask do not meet.
    pub conditions: Vec<Condition>,
    /// The indices in [`Flask::molecules`] of the molecules that meet one
    /// of `needs` as a reagent. Give such a molecule as a reagent for the
    /// rule to run.
    pub as_reagents: Vec<usize>,
}

/// The options of [`predict`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PredictOptions {
    /// The smallest share of a prediction that [`predict`] returns. The
    /// shares are calculated over all outcomes of each competition first.
    pub min_share: Share,
}

impl Default for PredictOptions {
    /// Returns the options with a smallest share of 0.01.
    fn default() -> PredictOptions {
        PredictOptions {
            min_share: Share::new(0.01).expect("0.01 is from 0 to 1"),
        }
    }
}

/// Returns the possible outcomes of `flask` under the rules of `rules`, in
/// order of score, the highest first.
///
/// A rule runs only if the reagents and the conditions of the flask meet
/// its [`Requirements`](crate::Requirements). Each template rule runs on
/// the molecules in any order ([`mm_rxn::Transform::run_unordered`]). Each
/// generator rule reads the whole flask. If two rules give
/// the same reaction, the outcome with the higher score is kept. Outcomes
/// with equal scores are in the order of their [`Reaction::key`].
///
/// Each outcome is in one [`Competition`]: the outcomes that use a common
/// molecule of the flask, directly or through other outcomes. A share is a
/// fraction inside one competition, so the shares of each competition sum
/// to 1. [`PredictOptions::min_share`] applies inside a competition.
///
/// The result also lists each rule that matches the molecules but needs a
/// reagent or a condition that the flask does not have
/// ([`Predicted::unmet`]), and each
/// reagent with no role ([`Predicted::inert_reagents`]).
///
/// ```
/// use mm_parse::smiles;
/// use mm_predict::{Flask, PredictOptions, RuleSet, predict};
///
/// // 1,2-Diaminopropane and acetic acid, with EDC as the coupling agent.
/// // The NH₂ on the CH₂ is less hindered than the NH₂ on the CH.
/// let diamine = smiles::molecule("NCC(C)N").unwrap();
/// let acid = smiles::molecule("CC(=O)O").unwrap();
/// let edc = smiles::molecule("CCN=C=NCCCN(C)C").unwrap();
/// let flask = Flask::new([&diamine, &acid], [&edc]);
/// let predicted = predict(&flask, RuleSet::standard(), PredictOptions::default());
/// let first = &predicted.predictions[0];
/// assert_eq!(first.rule, "amide coupling");
/// let product = smiles::write_canonical(first.reaction.products()[0].molecule());
/// assert_eq!(product, smiles::write_canonical(&smiles::molecule("CC(=O)NCC(C)N").unwrap()));
/// assert!(first.share.value() > 0.5);
///
/// // Sodium borohydride in the molecules and not in the reagents: the
/// // reduction does not run, and the result says why.
/// let acetone = smiles::molecule("CC(C)=O").unwrap();
/// let borohydride = smiles::molecule("[Na+].[BH4-]").unwrap();
/// let flask = Flask::new([&acetone, &borohydride], []);
/// let predicted = predict(&flask, RuleSet::standard(), PredictOptions::default());
/// let unmet = &predicted.unmet[0];
/// assert_eq!(unmet.rule, "carbonyl reduction");
/// assert_eq!(unmet.as_reagents, [1]);
/// ```
pub fn predict(flask: &Flask<'_>, rules: &RuleSet, options: PredictOptions) -> Predicted {
    // A palladium atom in a flask with a ligand of palladium is a complex
    // for a cross-coupling, and not a hydrogenation catalyst
    // ([`mm_react::is_palladium_ligand`]). Only hydrogen gas then gives a
    // hydrogenation.
    let ligand = flask
        .reagents
        .iter()
        .any(|&molecule| is_palladium_ligand(molecule));
    let hydrogenation = ReagentRole::Reductant(ReductantKind::Hydrogenation);
    let roles_of = |molecule: &CheckedMolecule| {
        let found = reagent(molecule);
        let is_hydrogen = found.known() == Some(KnownReagent::Hydrogen);
        found
            .roles()
            .iter()
            .copied()
            .filter(|&role| role != hydrogenation || is_hydrogen || !ligand)
            .collect::<Vec<_>>()
    };
    let each_reagent: Vec<Vec<ReagentRole>> = flask
        .reagents
        .iter()
        .map(|&molecule| roles_of(molecule))
        .collect();
    let roles: Vec<ReagentRole> = each_reagent.iter().flatten().copied().collect();
    // A solvent has no role, and it is not a mistake of the user.
    let inert_reagents = each_reagent
        .iter()
        .zip(&flask.reagents)
        .enumerate()
        .filter(|(_, (roles, reagent))| roles.is_empty() && Solvent::of(reagent).is_none())
        .map(|(index, _)| index)
        .collect();
    let (runs, unmet): (Vec<&Rule>, Vec<&Rule>) = rules
        .iter()
        .partition(|rule| rule.requires().met_by(&roles, &flask.conditions));
    let unmet = unmet
        .into_iter()
        .filter(|rule| match rule {
            Rule::Template(template) => template
                .forward()
                .run_unordered(&flask.molecules)
                .next()
                .is_some(),
            Rule::Generator(generator) => !generator.run(flask).is_empty(),
        })
        .map(|rule| {
            let needs: Vec<Need> = rule.requires().unmet_needs(&roles).collect();
            let as_reagents = flask
                .molecules
                .iter()
                .enumerate()
                .filter(|(_, molecule)| {
                    roles_of(molecule)
                        .into_iter()
                        .any(|role| needs.iter().any(|need| need.met_by(role)))
                })
                .map(|(index, _)| index)
                .collect();
            UnmetRule {
                rule: rule.name(),
                conditions: rule
                    .requires()
                    .missing_conditions(&flask.conditions)
                    .collect(),
                needs,
                as_reagents,
            }
        })
        .collect();
    let reactant_reagents = reactant_reagents(flask, &runs);
    // The solvent of the conditions is in the flask, so a template rule
    // can consume it. It is not one of `Flask::molecules`: it is in excess,
    // so two outcomes that consume it do not compete for it. A solvent
    // among the reagents is a reagent, and a reagent is not consumed.
    let solvent = flask.solvent();
    let medium = flask.conditions.solvent.map(|solvent| Medium {
        solvent,
        key: mm_parse::smiles::write_canonical(solvent.molecule()),
        added: !flask
            .molecules
            .iter()
            .any(|molecule| solvent.molecule().is_same_molecule(molecule)),
    });
    let molecules: Vec<&CheckedMolecule> = flask
        .molecules
        .iter()
        .copied()
        .chain(
            medium
                .as_ref()
                .filter(|medium| medium.added)
                .map(|medium| medium.solvent.molecule()),
        )
        .collect();
    let perceived = Perceived::of(&molecules, &flask.reagents, &roles);
    // A reagent with a role can react with the solvent of the conditions.
    // The rules run on the reagent and the solvent only: a reaction of a
    // reagent with a molecule of the flask needs the reagent as a molecule
    // (`Predicted::reactant_reagents`). A proton transfer is not a loss:
    // a base or an acid as a reagent gives or takes a hydrogen as its role.
    let losses: Vec<Prediction> = medium
        .as_ref()
        .map(|medium| Medium {
            solvent: medium.solvent,
            key: medium.key.clone(),
            added: true,
        })
        .map_or_else(Vec::new, |medium| {
            flask
                .reagents
                .iter()
                .zip(&each_reagent)
                .enumerate()
                .filter(|(_, (_, roles))| !roles.is_empty())
                .flat_map(|(index, (&reagent, _))| {
                    let pair = [reagent, medium.solvent.molecule()];
                    let perceived = Perceived::of(&pair, &flask.reagents, &roles);
                    let key = mm_parse::smiles::write_canonical(reagent);
                    runs.iter()
                        .filter_map(|rule| rule.as_template())
                        .filter(|rule| {
                            !matches!(rule.rate_model(), RateModel::ProtonTransfer { .. })
                        })
                        .flat_map(|rule| {
                            outcomes(
                                rule,
                                &pair,
                                &perceived,
                                flask.conditions.temperature,
                                solvent,
                                Some(&medium),
                            )
                            .collect::<Vec<_>>()
                        })
                        .filter(|prediction| {
                            let reactants = prediction.reaction.reactants();
                            let has = |wanted: &str| {
                                reactants
                                    .iter()
                                    .any(|reactant| reactant.canonical_smiles() == wanted)
                            };
                            has(&key) && has(&medium.key)
                        })
                        .map(|prediction| Prediction {
                            lost_reagent: Some(index),
                            ..prediction
                        })
                        .collect::<Vec<_>>()
                })
                .collect()
        });
    let found: Vec<Prediction> = runs
        .into_iter()
        .flat_map(|rule| -> Vec<Prediction> {
            match rule {
                Rule::Template(template) => outcomes(
                    template,
                    &molecules,
                    &perceived,
                    flask.conditions.temperature,
                    solvent,
                    medium.as_ref(),
                )
                .collect(),
                Rule::Generator(generator) => generated(generator, flask).collect(),
            }
        })
        .chain(losses)
        .collect();
    // Sort by score, the highest first, so that the first outcome of each
    // reaction has the highest score. Scores that are equal after rounding
    // are in the order of the keys of their reactions. Without the
    // rounding, the order of two outcomes with equal scores depends on the
    // last bits of the scores, and these can differ between platforms.
    let mut keyed: Vec<(String, Prediction)> = found
        .into_iter()
        .map(|prediction| (prediction.reaction.key(), prediction))
        .collect();
    // The loss of a reagent comes after the outcomes of the molecules, so
    // the first outcome is of a molecule of the flask.
    keyed.sort_by(|(a_key, a), (b_key, b)| {
        a.lost_reagent
            .is_some()
            .cmp(&b.lost_reagent.is_some())
            .then_with(|| rounded(b.score).total_cmp(&rounded(a.score)))
            .then_with(|| a_key.cmp(b_key))
    });
    let mut seen = HashSet::new();
    let found: Vec<Prediction> = keyed
        .into_iter()
        .filter_map(|(key, prediction)| seen.insert(key).then_some(prediction))
        .collect();

    let (predictions, competitions) = shared(flask, rules, found, options.min_share);
    Predicted {
        predictions,
        competitions,
        unmet,
        inert_reagents,
        reactant_reagents,
    }
}

/// Returns `found` with the competition and the share of each outcome, and
/// the competitions. `found` is in order of score, the highest first. The
/// share of an outcome is `10^score / Σ 10^score` over the outcomes of its
/// competition. The outcomes with a share below `min_share` are removed
/// after the shares are calculated. A competition with no outcome that
/// remains is removed.
fn shared(
    flask: &Flask<'_>,
    rules: &RuleSet,
    found: Vec<Prediction>,
    min_share: Share,
) -> (Vec<Prediction>, Vec<Competition>) {
    let canonical: Vec<String> = flask
        .molecules
        .iter()
        .map(|&molecule| mm_parse::smiles::write_canonical(molecule))
        .collect();
    let uses: Vec<Vec<usize>> = found
        .iter()
        .map(|prediction| flask_indices(&prediction.reaction, &canonical))
        .collect();
    // The loss of a reagent uses no molecule of the flask, so it is a
    // competition by itself. It does not take a share from an outcome of
    // a rule that needs the reagent: a reagent has no amount, so the model
    // cannot tell whether enough of it remains.
    let groups = competitions_of(flask.molecules.len(), &uses);
    let count = groups.iter().max().map_or(0, |&last| last + 1);
    // The first outcome of each competition has its highest score, because
    // `found` is in order of score.
    let tops: Vec<f64> = (0..count)
        .map(|group| {
            groups
                .iter()
                .zip(&found)
                .find(|&(&of, _)| of == group)
                .map_or(0.0, |(_, prediction)| prediction.score)
        })
        .collect();
    let weights: Vec<f64> = found
        .iter()
        .zip(&groups)
        .map(|(prediction, &group)| 10f64.powf(prediction.score - tops[group]))
        .collect();
    let totals: Vec<f64> = (0..count)
        .map(|group| {
            weights
                .iter()
                .zip(&groups)
                .filter(|&(_, &of)| of == group)
                .map(|(weight, _)| weight)
                .sum()
        })
        .collect();
    let kept: Vec<(Prediction, Vec<usize>)> = found
        .into_iter()
        .zip(weights)
        .zip(groups)
        .zip(uses)
        .map(|(((prediction, weight), group), uses)| {
            let share =
                Share::new(weight / totals[group]).expect("each weight is at most its total");
            (
                Prediction {
                    share,
                    competition: group,
                    ..prediction
                },
                uses,
            )
        })
        .filter(|(prediction, _)| prediction.share >= min_share)
        .collect();
    // Number the competitions that remain in the order of their first
    // prediction.
    let order: Vec<usize> = kept.iter().fold(Vec::new(), |mut order, (prediction, _)| {
        if !order.contains(&prediction.competition) {
            order.push(prediction.competition);
        }
        order
    });
    let competitions = order
        .iter()
        .map(|&group| {
            let molecules: BTreeSet<usize> = kept
                .iter()
                .filter(|(prediction, _)| prediction.competition == group)
                .flat_map(|(_, uses)| uses.iter().copied())
                .collect();
            // The first product decides the value. An equilibrium is not a
            // product.
            let listed = kept
                .iter()
                .map(|(prediction, _)| prediction)
                .find(|prediction| prediction.competition == group && !prediction.is_equilibrium())
                .and_then(|first| rules.by_name(first.rule))
                .and_then(Rule::listed);
            Competition {
                molecules: molecules.into_iter().collect(),
                listed,
            }
        })
        .collect();
    let predictions = kept
        .into_iter()
        .map(|(prediction, _)| Prediction {
            competition: order
                .iter()
                .position(|&group| group == prediction.competition)
                .expect("each competition of a kept prediction is in the order"),
            ..prediction
        })
        .collect();
    (predictions, competitions)
}

/// Returns the indices of the molecules of a flask that `reaction` uses
/// as reactants, in rising order. A reactant uses each molecule with the
/// same canonical SMILES. `canonical` has the canonical SMILES of each
/// molecule of the flask.
fn flask_indices(reaction: &Reaction, canonical: &[String]) -> Vec<usize> {
    let reactants: HashSet<String> = reaction
        .reactants()
        .iter()
        .map(Species::canonical_smiles)
        .collect();
    canonical
        .iter()
        .enumerate()
        .filter(|(_, smiles)| reactants.contains(*smiles))
        .map(|(index, _)| index)
        .collect()
}

/// The key of a set of outcomes that are joined: the root of their
/// molecules, or the outcome itself if it uses no molecule of the flask.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Joined {
    Root(usize),
    Alone(usize),
}

/// Returns the competition of each outcome, numbered from 0 in the order
/// of the first outcome of each. `uses` has the indices of the molecules
/// that each outcome uses, and `count` is the number of molecules.
///
/// Two outcomes with a common molecule are in one competition. An outcome
/// that uses no molecule is a competition by itself.
fn competitions_of(count: usize, uses: &[Vec<usize>]) -> Vec<usize> {
    let mut parent: Vec<usize> = (0..count).collect();
    let root = |parent: &mut Vec<usize>, mut index: usize| {
        while parent[index] != index {
            parent[index] = parent[parent[index]];
            index = parent[index];
        }
        index
    };
    // A loop: each union changes `parent`, so a chain is not clearer.
    for used in uses {
        for pair in used.windows(2) {
            let (a, b) = (root(&mut parent, pair[0]), root(&mut parent, pair[1]));
            parent[a] = b;
        }
    }
    let keys: Vec<Joined> = uses
        .iter()
        .enumerate()
        .map(|(outcome, used)| {
            used.first().map_or(Joined::Alone(outcome), |&index| {
                Joined::Root(root(&mut parent, index))
            })
        })
        .collect();
    let mut seen: Vec<Joined> = Vec::new();
    keys.into_iter()
        .map(|key| {
            seen.iter()
                .position(|&other| other == key)
                .unwrap_or_else(|| {
                    seen.push(key);
                    seen.len() - 1
                })
        })
        .collect()
}

/// Returns each reagent of `flask` that one of `rules` consumes as a
/// reactant if the reagent is one of the molecules. Such a rule gives an
/// outcome with the reagent that it does not give without it.
///
/// A proton transfer is not checked. A base or an acid as a reagent gives
/// or takes a hydrogen as its role, so it is not in the wrong list. A
/// generator is not checked: it reads only the molecules of the flask, and
/// its reactions are of molecules, not of reagents with a role.
fn reactant_reagents(flask: &Flask<'_>, rules: &[&Rule]) -> Vec<ReactantReagent> {
    if flask.reagents.is_empty() {
        return Vec::new();
    }
    let rules: Vec<&Template> = rules
        .iter()
        .filter_map(|rule| rule.as_template())
        .filter(|rule| !matches!(rule.rate_model(), RateModel::ProtonTransfer { .. }))
        .collect();
    let keys = |molecules: &[&CheckedMolecule], rule: &Template| -> HashSet<String> {
        rule.forward()
            .run_unordered(molecules)
            .map(|outcome| outcome.reaction().key())
            .collect()
    };
    let without: Vec<HashSet<String>> = rules
        .iter()
        .map(|rule| keys(&flask.molecules, rule))
        .collect();
    flask
        .reagents
        .iter()
        .enumerate()
        .filter_map(|(index, &reagent)| {
            let with: Vec<&CheckedMolecule> =
                flask.molecules.iter().copied().chain([reagent]).collect();
            let consuming: Vec<&'static str> = rules
                .iter()
                .zip(&without)
                .filter(|(rule, without)| !keys(&with, rule).is_subset(without))
                .map(|(rule, _)| rule.name())
                .collect();
            (!consuming.is_empty()).then_some(ReactantReagent {
                reagent: index,
                rules: consuming,
            })
        })
        .collect()
}

/// Returns `score` in units of 10⁻⁹, rounded to an integer. Two scores
/// that differ only in their last bits give the same value.
fn rounded(score: f64) -> f64 {
    (score * 1e9).round()
}

/// Returns the outcomes of one template rule, each with its score and terms. The
/// share and the competition of each outcome are 0, because they need all
/// the outcomes of the flask. [`predict`] sets them. An outcome that the score rejects is
/// not returned.
///
/// The matches of the rule that give equal reactions are one outcome. If
/// they are at more than one site ([`RateModel::site_classes`]), the
/// outcome has the term [`Factor::EquivalentSites`]. An outcome also has
/// the term [`Factor::ReferenceRate`] if the rule has a reference rate, the
/// term [`Factor::FittedRate`] if the rule has a fitted rate, and
/// the term [`Factor::Temperature`] if `temperature` is not room
/// temperature. In a flask with the solvent `solvent`, an outcome can
/// also have the term [`Factor::Solvent`]. `medium` is the solvent that
/// the conditions state: an outcome that consumes it has the term
/// [`Factor::SolventExcess`]. `molecules` has that solvent if `medium`
/// added it. An outcome whose reactants are all that added solvent is
/// removed.
fn outcomes<'a>(
    rule: &'a Template,
    molecules: &'a [&'a CheckedMolecule],
    perceived: &'a Perceived,
    temperature: Temperature,
    solvent: Option<Solvent>,
    medium: Option<&'a Medium>,
) -> impl Iterator<Item = Prediction> + 'a {
    let classes = rule.rate_model().site_classes();
    // The first outcome of each reaction, in the order of the matches, and
    // the sites of the outcomes with that reaction.
    let (_, distinct) = rule.forward().run_unordered_each_match(molecules).fold(
        (
            HashMap::<String, usize>::new(),
            Vec::<(Outcome, Sites)>::new(),
        ),
        |(mut index, mut distinct), outcome| {
            let site: Vec<(usize, AtomId)> = classes
                .iter()
                .filter_map(|&class| outcome.atom_of(class))
                .map(|found| (found.molecule, found.atom))
                .collect();
            let at = *index
                .entry(outcome.reaction().key())
                .or_insert(distinct.len());
            match distinct.get_mut(at) {
                Some((_, sites)) => {
                    sites.insert(site);
                }
                None => distinct.push((outcome, HashSet::from([site]))),
            }
            (index, distinct)
        },
    );
    distinct.into_iter().filter_map(move |(outcome, sites)| {
        // The number of reactants that are the solvent.
        let reactants = outcome.reaction().reactants();
        let consumed = medium.map_or(0, |medium| {
            reactants
                .iter()
                .filter(|reactant| reactant.canonical_smiles() == medium.key)
                .count()
        });
        // An outcome of the solvent alone is not a reaction of the flask.
        if medium.is_some_and(|medium| medium.added) && consumed == reactants.len() {
            return None;
        }
        let mut terms = terms(
            rule.rate_model(),
            &outcome,
            molecules,
            perceived,
            solvent,
            rule.conjugate_base(),
        )?;
        if let Some(medium) = medium.filter(|_| consumed > 0) {
            terms.push(Term {
                factor: Factor::SolventExcess,
                value: medium.solvent.concentration().log10(),
            });
        }
        if sites.len() > 1 {
            let count = u32::try_from(sites.len()).expect("a flask has few sites");
            terms.push(Term {
                factor: Factor::EquivalentSites,
                value: f64::from(count).log10(),
            });
        }
        let kinetics = rule.kinetics();
        if kinetics.reference_rate != 0.0 {
            terms.push(Term {
                factor: Factor::ReferenceRate,
                value: kinetics.reference_rate,
            });
        }
        if kinetics.fitted_rate != 0.0 {
            terms.push(Term {
                factor: Factor::FittedRate,
                value: kinetics.fitted_rate,
            });
        }
        terms.extend(temperature_term(rule.rate_model(), temperature));
        let reaction = with_spectators(outcome.into_reaction());
        Some(Prediction {
            score: terms.iter().map(|term| term.value).sum(),
            reaction,
            rule: rule.name(),
            share: Share::ZERO,
            competition: 0,
            terms,
            lost_reagent: None,
            equation: Equation::Partial,
            kinetics,
        })
    })
}

/// The solvent that the conditions of a flask state, as the template rules
/// use it.
struct Medium {
    solvent: Solvent,
    /// The canonical SMILES of the solvent.
    key: String,
    /// Whether `predict` added the solvent to the molecules that the
    /// template rules run on. It is `false` if the solvent is already one
    /// of [`Flask::molecules`].
    added: bool,
}

/// The sites of the outcomes with one reaction: for each outcome, the
/// molecule and the atom of each site class.
type Sites = HashSet<Vec<(usize, AtomId)>>;

/// Returns the canonical SMILES of `molecule` with no stereo.
pub(crate) fn flat(molecule: &CheckedMolecule) -> String {
    mm_parse::smiles::write_canonical(&molecule.without_stereo(|_| true, |_| true))
}

/// Returns the state of each of `species`.
fn states(species: &[Species]) -> Vec<Option<State>> {
    species
        .iter()
        .map(|species| State::of(species.molecule()))
        .collect()
}

/// Returns the reactions of one generator rule, each with its score and
/// terms. The share and the competition of each are 0, as for [`outcomes`]. A generator states
/// each product, so its reactions get no spectator ions.
fn generated<'a>(
    generator: &'a Generator,
    flask: &Flask<'_>,
) -> impl Iterator<Item = Prediction> + use<'a> {
    generator.run(flask).into_iter().map(|found| Prediction {
        score: found.terms.iter().map(|term| term.value).sum(),
        reaction: found.reaction,
        rule: generator.name(),
        share: Share::ZERO,
        competition: 0,
        terms: found.terms,
        lost_reagent: None,
        equation: Equation::Balanced,
        kinetics: Kinetics::NONE,
    })
}

/// Returns `reaction` with the spectator ions of its reactants added to its
/// products.
///
/// A transform keeps only the components of the result that have a product
/// template atom. A counterion that the reaction does not change, such as
/// the sodium of sodium hydrogen carbonate, is therefore not a product. A
/// spectator ion is a component of a reactant that has a charge and whose
/// atoms are not in a product. Each one becomes a product with its atom
/// maps, so the products have the charge of the reactants.
fn with_spectators(reaction: Reaction) -> Reaction {
    let in_products: HashSet<_> = reaction
        .products()
        .iter()
        .flat_map(Species::map_numbers)
        .collect();
    let spectators: Vec<Species> = reaction
        .reactants()
        .iter()
        .flat_map(|species| {
            let molecule = species.molecule();
            components(molecule)
                .into_iter()
                .filter(|atoms| {
                    let charge: i32 = atoms
                        .iter()
                        .map(|&atom| i32::from(molecule.atom(atom).charge))
                        .sum();
                    charge != 0
                        && atoms.iter().all(|&atom| {
                            species
                                .map(atom)
                                .is_none_or(|map| !in_products.contains(&map))
                        })
                })
                .map(|atoms| {
                    let maps = atoms.iter().map(|&atom| species.map(atom)).collect();
                    Species::new(molecule.fragment(&atoms), maps)
                        .expect("the atoms of a component have distinct map numbers")
                })
        })
        .collect();
    if spectators.is_empty() {
        return reaction;
    }
    let products = reaction
        .products()
        .iter()
        .cloned()
        .chain(spectators)
        .collect();
    Reaction::new(
        reaction.reactants().to_vec(),
        reaction.agents().to_vec(),
        products,
    )
    .expect("a spectator ion has map numbers that no other product has")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn outcomes_with_a_common_molecule_are_in_one_competition() {
        assert_eq!(competitions_of(3, &[vec![0, 1], vec![1, 2]]), [0, 0]);
    }

    #[test]
    fn outcomes_with_no_common_molecule_are_in_two_competitions() {
        assert_eq!(
            competitions_of(4, &[vec![0, 1], vec![2, 3], vec![1]]),
            [0, 1, 0]
        );
    }

    #[test]
    fn a_third_outcome_joins_two_competitions() {
        let uses = [vec![0, 1], vec![2, 3], vec![1, 2]];
        assert_eq!(competitions_of(4, &uses), [0, 0, 0]);
    }

    #[test]
    fn an_outcome_that_uses_no_molecule_is_a_competition_by_itself() {
        assert_eq!(competitions_of(2, &[vec![0], vec![], vec![]]), [0, 1, 2]);
    }
}

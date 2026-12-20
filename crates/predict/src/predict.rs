//! The [`predict`] function: the possible products of a flask, in order of
//! likelihood.

use std::collections::HashSet;

use mm_algo::components;
use mm_core::CheckedMolecule;
use mm_react::{Conditions, ReagentRole, reagent};
use mm_rxn::{Reaction, Species};

use crate::rule::{Condition, Generator, Need, RateModel, Rule, Template};
use crate::rules::RuleSet;
use crate::score::{Perceived, Term, terms};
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
/// meet it. No rule uses the solvent yet.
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
    /// outcomes that the rules give: `10^score / Σ 10^score` over the
    /// outcomes of the flask. It is not a yield. A share of 1 means that
    /// no other rule applies to the flask, not that the reaction is
    /// complete.
    pub share: Share,
    /// The terms of the score.
    pub terms: Vec<Term>,
    /// The state of each product of the reaction at 25 °C, in the order of
    /// the products, or `None` for a product whose state the model does
    /// not know ([`State::of`]).
    pub states: Vec<Option<State>>,
    /// Whether the reaction is a balanced equation.
    pub equation: Equation,
}

impl Prediction {
    /// Returns the state of each reactant of the reaction, in the order of
    /// the reactants, or `None` for a reactant whose state the model does
    /// not know ([`State::of`]).
    pub fn reactant_states(&self) -> Vec<Option<State>> {
        self.reaction
            .reactants()
            .iter()
            .map(|species| State::of(species.molecule()))
            .collect()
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
            side(self.reaction.products(), &self.states)
        )
    }
}

/// The result of [`predict`]: the predictions, and the reasons that other
/// rules did not run.
#[derive(Debug, Clone, PartialEq)]
pub struct Predicted {
    /// The possible outcomes, in order of share, the largest first.
    pub predictions: Vec<Prediction>,
    /// The rules that give a reaction of the molecules of the flask but
    /// which did not run, because no reagent of the flask meets one of
    /// their needs, or because the flask does not have a condition that
    /// they need. In the order of the rules.
    pub unmet: Vec<UnmetRule>,
    /// The indices in [`Flask::reagents`] of the reagents with no role.
    /// Such a reagent selects no rule and does not react. A reactant that
    /// a reaction consumes, such as HBr or Br₂, belongs in
    /// [`Flask::molecules`].
    pub inert_reagents: Vec<usize>,
    /// The reagents that a rule that runs consumes as a reactant if the
    /// reagent is one of the molecules. A reagent does not react, so these
    /// outcomes are not in `predictions`. In the order of the reagents.
    pub reactant_reagents: Vec<ReactantReagent>,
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
    /// shares are calculated over all outcomes first.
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
/// order of share, the largest first.
///
/// A rule runs only if the reagents and the conditions of the flask meet
/// its [`Requirements`](crate::Requirements). Each template rule runs on
/// the molecules in any order ([`mm_rxn::Transform::run_unordered`]). Each
/// generator rule reads the whole flask. If two rules give
/// the same reaction, the outcome with the higher score is kept. Outcomes
/// with equal scores are in the order of their [`Reaction::key`].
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
    let roles_of = |molecule: &CheckedMolecule| reagent(molecule).roles().to_vec();
    let each_reagent: Vec<Vec<ReagentRole>> = flask
        .reagents
        .iter()
        .map(|&molecule| roles_of(molecule))
        .collect();
    let roles: Vec<ReagentRole> = each_reagent.iter().flatten().copied().collect();
    let inert_reagents = each_reagent
        .iter()
        .enumerate()
        .filter(|(_, roles)| roles.is_empty())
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
    let perceived = Perceived::of(&flask.molecules, &roles);
    let found: Vec<Prediction> = runs
        .into_iter()
        .flat_map(|rule| -> Vec<Prediction> {
            match rule {
                Rule::Template(template) => {
                    outcomes(template, &flask.molecules, &perceived).collect()
                }
                Rule::Generator(generator) => generated(generator, flask).collect(),
            }
        })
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
    keyed.sort_by(|(a_key, a), (b_key, b)| {
        rounded(b.score)
            .total_cmp(&rounded(a.score))
            .then_with(|| a_key.cmp(b_key))
    });
    let mut seen = HashSet::new();
    let found: Vec<Prediction> = keyed
        .into_iter()
        .filter_map(|(key, prediction)| seen.insert(key).then_some(prediction))
        .collect();

    let top = found.first().map_or(0.0, |best| best.score);
    let weights: Vec<f64> = found.iter().map(|p| 10f64.powf(p.score - top)).collect();
    let total: f64 = weights.iter().sum();
    let predictions = found
        .into_iter()
        .zip(weights)
        .map(|(prediction, weight)| Prediction {
            share: Share::new(weight / total).expect("each weight is at most the total"),
            ..prediction
        })
        .filter(|prediction| prediction.share >= options.min_share)
        .collect();
    Predicted {
        predictions,
        unmet,
        inert_reagents,
        reactant_reagents,
    }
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
/// share of each outcome is 0, because the shares need all the outcomes of
/// the flask. [`predict`] sets them. An outcome that the score rejects is
/// not returned.
fn outcomes<'a>(
    rule: &'a Template,
    molecules: &'a [&'a CheckedMolecule],
    perceived: &'a Perceived,
) -> impl Iterator<Item = Prediction> + 'a {
    rule.forward()
        .run_unordered(molecules)
        .filter_map(move |outcome| {
            let terms = terms(rule.rate_model(), &outcome, molecules, perceived)?;
            let reaction = with_spectators(outcome.into_reaction());
            Some(Prediction {
                score: terms.iter().map(|term| term.value).sum(),
                states: states(&reaction),
                reaction,
                rule: rule.name(),
                share: Share::ZERO,
                terms,
                equation: Equation::Partial,
            })
        })
}

/// Returns the state of each product of `reaction`.
fn states(reaction: &Reaction) -> Vec<Option<State>> {
    reaction
        .products()
        .iter()
        .map(|product| State::of(product.molecule()))
        .collect()
}

/// Returns the reactions of one generator rule, each with its score and
/// terms. The share of each is 0, as for [`outcomes`]. A generator states
/// each product, so its reactions get no spectator ions.
fn generated<'a>(
    generator: &'a Generator,
    flask: &Flask<'_>,
) -> impl Iterator<Item = Prediction> + use<'a> {
    generator.run(flask).into_iter().map(|found| Prediction {
        score: found.terms.iter().map(|term| term.value).sum(),
        states: states(&found.reaction),
        reaction: found.reaction,
        rule: generator.name(),
        share: Share::ZERO,
        terms: found.terms,
        equation: Equation::Balanced,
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

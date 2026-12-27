//! The course of a flask: [`course`] follows a [`Mixture`] with amounts
//! through rounds of [`predict`], until nothing more reacts.

use std::fmt;
use std::str::FromStr;

use mm_core::CheckedMolecule;
use mm_parse::smiles;
use mm_react::Conditions;
use thiserror::Error;

use crate::equilibrium;
use crate::predict::{
    Competition, Flask, PredictOptions, Predicted, Prediction, ReactantReagent, UnmetRule, predict,
};
use crate::rules::RuleSet;
use crate::score::Factor;
use crate::share::Share;
use crate::state::State;

/// The smallest amount, in moles, that the course keeps, and the smallest
/// extent of a competition that counts as a reaction.
pub const NEGLIGIBLE: f64 = 1e-9;

/// An amount of a molecule in moles: a finite number that is not negative.
///
/// ```
/// use mm_predict::Amount;
///
/// assert_eq!(Amount::new(2.0).map(Amount::value), Some(2.0));
/// assert_eq!(Amount::new(-1.0), None);
/// assert_eq!("0.5".parse::<Amount>().unwrap().value(), 0.5);
/// assert!("much".parse::<Amount>().is_err());
/// ```
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct Amount(f64);

impl Amount {
    /// One mole: the amount of a molecule if the user gives none.
    pub const ONE: Amount = Amount(1.0);

    /// Returns the amount `value` in moles, or `None` if `value` is not
    /// finite or is negative.
    pub fn new(value: f64) -> Option<Amount> {
        (value.is_finite() && value >= 0.0).then_some(Amount(value))
    }

    /// Returns the amount in moles.
    pub fn value(self) -> f64 {
        self.0
    }
}

impl Default for Amount {
    /// Returns one mole, the amount of a molecule if the user gives none.
    fn default() -> Amount {
        Amount::ONE
    }
}

impl fmt::Display for Amount {
    /// Writes the amount in moles, as a number. The precision of the
    /// formatter applies, as for an `f64`.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Display::fmt(&self.0, f)
    }
}

/// The reason that a text is not an [`Amount`].
#[derive(Debug, Clone, PartialEq, Error)]
pub enum InvalidAmount {
    /// The text is not a number.
    #[error("{text} is not a number: {source}")]
    NotANumber {
        /// The text.
        text: String,
        /// The error of the number parser.
        source: std::num::ParseFloatError,
    },
    /// The number is negative or not finite.
    #[error("an amount must be a finite number that is not negative, and {value} is not")]
    OutOfRange {
        /// The number.
        value: f64,
    },
    /// The text starts with a digit or a point, but has no colon between
    /// the amount and the SMILES.
    #[error("{text} starts with a digit, but has no colon after the amount, as in 2:Cl")]
    NoColon {
        /// The text.
        text: String,
    },
}

impl FromStr for Amount {
    type Err = InvalidAmount;

    fn from_str(text: &str) -> Result<Amount, InvalidAmount> {
        let value: f64 = text.parse().map_err(|source| InvalidAmount::NotANumber {
            text: text.to_owned(),
            source,
        })?;
        Amount::new(value).ok_or(InvalidAmount::OutOfRange { value })
    }
}

/// Returns the amount and the SMILES of the text `text`, which is a SMILES
/// with an optional amount in moles and a colon before it: `2:Cl` is 2 mol
/// of HCl, and `Cl` is 1 mol. A SMILES does not start with a digit or a
/// point, so the form is not ambiguous.
///
/// # Errors
///
/// Returns an error if the text starts with a digit or a point and the
/// part before the first colon is not an [`Amount`], or if there is no
/// colon.
///
/// ```
/// use mm_predict::{Amount, split_amount};
///
/// assert_eq!(split_amount("2:Cl").unwrap(), (Amount::new(2.0).unwrap(), "Cl"));
/// assert_eq!(split_amount("[CH3:1]O").unwrap(), (Amount::ONE, "[CH3:1]O"));
/// assert!(split_amount("-1:Cl").is_ok_and(|(_, smiles)| smiles == "-1:Cl"));
/// assert!(split_amount("2Cl").is_err());
/// ```
pub fn split_amount(text: &str) -> Result<(Amount, &str), InvalidAmount> {
    if !text.starts_with(|c: char| c.is_ascii_digit() || c == '.') {
        return Ok((Amount::ONE, text));
    }
    let (amount, smiles) = text.split_once(':').ok_or_else(|| InvalidAmount::NoColon {
        text: text.to_owned(),
    })?;
    Ok((amount.parse()?, smiles))
}

/// The contents of a flask with amounts: the molecules, each with its
/// amount, the reagents and the conditions.
///
/// A reagent selects rules, as in a [`Flask`], and is not used up.
#[derive(Debug, Clone, Default)]
pub struct Mixture {
    /// The molecules that can react, each with its amount.
    pub contents: Vec<(CheckedMolecule, Amount)>,
    /// The reagents. Their roles select the rules that run.
    pub reagents: Vec<CheckedMolecule>,
    /// The conditions of each round.
    pub conditions: Conditions,
}

/// The options of [`course`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CourseOptions {
    /// The largest number of rounds.
    pub max_rounds: usize,
}

impl Default for CourseOptions {
    /// Returns the options with at most 8 rounds.
    fn default() -> CourseOptions {
        CourseOptions { max_rounds: 8 }
    }
}

/// One round of a course: the result of [`predict`] on the mixture at the
/// start of the round, with no smallest share, and the extent of each
/// prediction.
///
/// The fields are the fields of [`Predicted`], but each prediction has its
/// extent.
#[derive(Debug, Clone, PartialEq)]
pub struct Round {
    /// Each prediction with its extent, in the order of
    /// [`Predicted::predictions`].
    pub predictions: Vec<RoundPrediction>,
    /// The competitions of the predictions
    /// ([`Predicted::competitions`]). The indices of their molecules are
    /// indices in the mixture at the start of the round.
    pub competitions: Vec<Competition>,
    /// The rules that did not run ([`Predicted::unmet`]).
    pub unmet: Vec<UnmetRule>,
    /// The indices in [`Mixture::reagents`] of the reagents with no role
    /// ([`Predicted::inert_reagents`]).
    pub inert_reagents: Vec<usize>,
    /// The reagents that a rule consumes as a reactant
    /// ([`Predicted::reactant_reagents`]).
    pub reactant_reagents: Vec<ReactantReagent>,
}

impl Round {
    /// Returns the predictions that run: the predictions with an extent
    /// above [`NEGLIGIBLE`], in their order.
    pub fn predictions_that_run(&self) -> impl Iterator<Item = &RoundPrediction> {
        self.predictions
            .iter()
            .filter(|prediction| prediction.extent > NEGLIGIBLE)
    }
}

/// A prediction of a [`Round`] with its extent.
#[derive(Debug, Clone, PartialEq)]
pub struct RoundPrediction {
    /// The prediction.
    pub prediction: Prediction,
    /// The number of times that the prediction runs in the round, in
    /// moles: share × ξ, or 0 for a fast equilibrium.
    pub extent: f64,
}

/// A molecule at the end of a course, with its amount.
#[derive(Debug, Clone, PartialEq)]
pub struct Content {
    /// The molecule.
    pub molecule: CheckedMolecule,
    /// The amount in moles.
    pub amount: Amount,
    /// Where the molecule is at the end of the course.
    pub place: Place,
}

/// The place of a molecule at the end of a course.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Place {
    /// The molecule is in the flask. The value is its state
    /// ([`State::of`]), or `None` if the model does not know it.
    InFlask(Option<State>),
    /// The molecule is a gas that formed and left the flask.
    LeftFlask,
}

impl Content {
    /// Returns the state of the molecule, or `None` if the model does not
    /// know it. A molecule that left the flask is a gas.
    pub fn state(&self) -> Option<State> {
        match self.place {
            Place::InFlask(state) => state,
            Place::LeftFlask => Some(State::Gas),
        }
    }

    /// Returns `true` for a gas that formed and left the flask.
    pub fn has_left(&self) -> bool {
        self.place == Place::LeftFlask
    }
}

/// The result of [`course`]: the rounds and the contents at the end.
#[derive(Debug, Clone, PartialEq)]
pub struct Course {
    /// The rounds in which a competition has an extent above
    /// [`NEGLIGIBLE`], in order.
    pub rounds: Vec<Round>,
    /// The contents at the end, the largest amount first, then in order of
    /// canonical SMILES. A gas that left the flask is included, with the
    /// place [`Place::LeftFlask`].
    pub contents: Vec<Content>,
    /// `false` if the course stopped at [`CourseOptions::max_rounds`] and
    /// a further round still has a reaction.
    pub complete: bool,
}

/// A molecule of the course with its amount in moles.
type Portion = (CheckedMolecule, f64);

/// Returns the course of `mixture` under the rules of `rules`: the rounds,
/// and the contents at the end.
///
/// # Rounds
///
/// A round runs [`predict`] on the mixture, with no smallest share. In
/// each [`Competition`](crate::Competition), the outcomes share the
/// material by their shares, and the competition runs until one reactant
/// is used up:
///
/// - the need of molecule i for one unit is nᵢ = Σⱼ shareⱼ × coefficientᵢⱼ;
/// - the extent is ξ = minᵢ (amountᵢ / nᵢ) over the molecules with nᵢ > 0;
/// - outcome j runs shareⱼ × ξ times: each reactant loses, and each product
///   gains, coefficient × shareⱼ × ξ.
///
/// A fast equilibrium, an outcome with the term
/// [`Factor::FastEquilibrium`] such as a proton transfer, does not run: its
/// extent is 0, and the material of its share stays. It is reversible, and
/// a rule that does not go back decides the product. The acid-base
/// generator rules give the reactions of an acid that go to completion.
/// Without this, hydrochloric acid in excess would take a hydrogen ion to
/// the water that a neutralisation makes, one round later.
///
/// The competitions of one round use different molecules, so they do not
/// change each other. A reagent is not a molecule of the flask, so it is
/// not used up. The rounds repeat on the new mixture until no competition
/// has an extent above [`NEGLIGIBLE`], or until
/// [`CourseOptions::max_rounds`].
///
/// A salt in water is in the mixture as its ions: `[Na+].[Cl-]` is the
/// molecules `[Na+]` and `[Cl-]`, each with the amount of the salt. So
/// the ions of a salt that a round uses in part, and the ions that a
/// reaction makes, are the same molecules. A solid salt stays one
/// molecule.
///
/// A product that is a gas ([`State::Gas`]) leaves the flask: it is in the
/// result, but not in the next round. A gas that the user gives stays. A
/// molecule with an amount below [`NEGLIGIBLE`] leaves the mixture. Equal
/// molecules (with the same canonical SMILES) merge into one.
///
/// # Equilibria
///
/// A reaction with an equilibrium constant
/// ([`Prediction::log_k`](crate::Prediction::log_k)), such as a Fischer
/// esterification, runs only to its equilibrium: its extent is at most the
/// extent at which the reaction quotient is K. The amounts count as
/// concentrations, so the volume is one litre. One mole of acetic acid
/// and one mole of ethanol give 2/3 mol of ethyl acetate (K = 4). The
/// reverse reaction, the hydrolysis of the ester, has the constant 1/K, so
/// it does not run in the next round.
///
/// A reaction at its equilibrium stops its competition: each outcome j of
/// the competition runs shareⱼ × ξ times, and ξ is at most the value at
/// which a reaction of the competition reaches its equilibrium. The rounds
/// are not kinetics, so the model cannot say how far a slower side
/// reaction goes after the main reaction stops.
///
/// # Limits
///
/// - The rounds are not kinetics. A slow outcome of a competition gets its
///   full share before the next round starts.
/// - The reaction of a template rule is not balanced
///   ([`Equation::Partial`](crate::Equation::Partial)). Its coefficients
///   are used as they are, so a course with one does not conserve each
///   element.
/// - A fast equilibrium does not run, so an amine and a carboxylic acid
///   give no salt in a course.
/// - There are no concentrations, no volume and no dependence of a rate on
///   the temperature.
///
/// ```
/// use mm_predict::{Amount, CourseOptions, Mixture, RuleSet, course};
///
/// let read = |input: &str| mm_parse::smiles::molecule(input).unwrap();
/// let mixture = Mixture {
///     contents: vec![
///         (read("[Na+].[OH-]"), Amount::ONE),
///         (read("Cl"), Amount::new(2.0).unwrap()),
///     ],
///     ..Mixture::default()
/// };
/// let found = course(&mixture, RuleSet::standard(), CourseOptions::default());
/// assert!(found.complete);
/// // The acid is in excess: 1 mol of it is left.
/// let acid = found
///     .contents
///     .iter()
///     .find(|content| content.molecule.is_same_molecule(&read("Cl")))
///     .unwrap();
/// assert!((acid.amount.value() - 1.0).abs() < 1e-9);
/// ```
pub fn course(mixture: &Mixture, rules: &RuleSet, options: CourseOptions) -> Course {
    let start = merged(
        mixture
            .contents
            .iter()
            .map(|(molecule, amount)| (molecule.clone(), amount.value())),
    );
    let mut present = dissolved(start);
    let mut escaped: Vec<Portion> = Vec::new();
    let mut rounds = Vec::new();
    // A loop: each round changes the mixture that the next round reads.
    let complete = loop {
        let (round, next, gone) = self::round(&present, mixture, rules);
        if round.predictions_that_run().next().is_none() {
            break true;
        }
        if rounds.len() == options.max_rounds {
            break false;
        }
        rounds.push(round);
        present = next;
        escaped = merged(escaped.into_iter().chain(gone));
    };
    let mut contents: Vec<Content> = present
        .into_iter()
        .map(|(molecule, amount)| (Place::InFlask(State::of(&molecule)), molecule, amount))
        .chain(
            escaped
                .into_iter()
                .map(|(molecule, amount)| (Place::LeftFlask, molecule, amount)),
        )
        .filter(|(_, _, amount)| *amount >= NEGLIGIBLE)
        .map(|(place, molecule, amount)| Content {
            amount: Amount::new(amount).expect("an amount of the course is finite and positive"),
            molecule,
            place,
        })
        .collect();
    contents.sort_by_cached_key(|content| smiles::write_canonical(&content.molecule));
    contents.sort_by(|a, b| b.amount.value().total_cmp(&a.amount.value()));
    Course {
        rounds,
        contents,
        complete,
    }
}

/// Returns one round of the course of `present`, with the reagents and the
/// conditions of `mixture`: the round, the mixture after it, and the gases
/// that formed in it and left the flask.
fn round(
    present: &[Portion],
    mixture: &Mixture,
    rules: &RuleSet,
) -> (Round, Vec<Portion>, Vec<Portion>) {
    let flask = Flask {
        molecules: present.iter().map(|(molecule, _)| molecule).collect(),
        reagents: mixture.reagents.iter().collect(),
        conditions: mixture.conditions,
    };
    let predicted = predict(
        &flask,
        rules,
        PredictOptions {
            min_share: Share::ZERO,
        },
    );
    let canonical: Vec<String> = present
        .iter()
        .map(|(molecule, _)| smiles::write_canonical(molecule))
        .collect();
    let index_of = |molecule: &str| canonical.iter().position(|smiles| smiles == molecule);
    // The coefficient of each molecule of the mixture in each prediction,
    // as a reactant.
    let uses: Vec<Vec<f64>> = predicted
        .predictions
        .iter()
        .map(|prediction| {
            prediction.reaction.reactants().iter().fold(
                vec![0.0; present.len()],
                |mut used, reactant| {
                    if let Some(index) = index_of(&reactant.canonical_smiles()) {
                        used[index] += f64::from(reactant.coefficient().get());
                    }
                    used
                },
            )
        })
        .collect();
    let amounts: Vec<f64> = present.iter().map(|&(_, amount)| amount).collect();
    // The share of each prediction that runs. A fast equilibrium does not
    // run: see the module documentation. The loss of a reagent does not
    // run: a reagent has no amount, so the loss has no extent.
    let runs: Vec<f64> = predicted
        .predictions
        .iter()
        .map(|prediction| {
            if is_fast_equilibrium(prediction) || prediction.lost_reagent.is_some() {
                0.0
            } else {
                prediction.share.value()
            }
        })
        .collect();
    let competitions = competition_extents(&predicted, &uses, &runs, &amounts);
    // The amount of a molecule with the canonical SMILES `molecule` in the
    // mixture, or 0 if the mixture does not have it.
    let amount_of = |molecule: &str| index_of(molecule).map_or(0.0, |index| amounts[index]);
    let extents = equilibrium::limited_extents(&predicted, &runs, &competitions, amount_of);
    let after = remaining(amounts, &uses, &extents);
    let made: Vec<Portion> = predicted
        .predictions
        .iter()
        .zip(&extents)
        .flat_map(|(prediction, &extent)| {
            prediction.reaction.products().iter().map(move |product| {
                let amount = f64::from(product.coefficient().get()) * extent;
                (product.molecule().clone(), amount)
            })
        })
        .filter(|&(_, amount)| amount > 0.0)
        .collect();
    let (gases, kept): (Vec<Portion>, Vec<Portion>) = made
        .into_iter()
        .partition(|(molecule, _)| State::of(molecule) == Some(State::Gas));
    let next: Vec<Portion> = dissolved(
        present
            .iter()
            .zip(after)
            .map(|((molecule, _), amount)| (molecule.clone(), amount))
            .chain(kept),
    )
    .into_iter()
    .filter(|&(_, amount)| amount >= NEGLIGIBLE)
    .collect();
    let Predicted {
        predictions,
        competitions,
        unmet,
        inert_reagents,
        reactant_reagents,
    } = predicted;
    let round = Round {
        // `limited_extents` returns one extent for each prediction.
        predictions: predictions
            .into_iter()
            .zip(extents)
            .map(|(prediction, extent)| RoundPrediction { prediction, extent })
            .collect(),
        competitions,
        unmet,
        inert_reagents,
        reactant_reagents,
    };
    (round, next, merged(gases))
}

/// Returns the extent of each competition of `predicted`, with no
/// equilibrium: the extent at which the first molecule is used up
/// ([`extent`]). `uses` has the coefficient of each molecule of the
/// mixture in each prediction, `runs` the share of each prediction that
/// runs, and `amounts` the amount of each molecule.
fn competition_extents(
    predicted: &Predicted,
    uses: &[Vec<f64>],
    runs: &[f64],
    amounts: &[f64],
) -> Vec<f64> {
    (0..predicted.competitions.len())
        .map(|competition| {
            let needs = predicted
                .predictions
                .iter()
                .zip(uses)
                .zip(runs)
                .filter(|((prediction, _), _)| prediction.competition == competition)
                .fold(vec![0.0; amounts.len()], |needs, ((_, used), &share)| {
                    needs
                        .iter()
                        .zip(used)
                        .map(|(need, used)| need + share * used)
                        .collect()
                });
            extent(amounts, &needs)
        })
        .collect()
}

/// Returns `amounts` after each prediction runs to its extent in
/// `extents`. `uses` has the coefficient of each molecule in each
/// prediction. An amount does not go below 0.
fn remaining(amounts: Vec<f64>, uses: &[Vec<f64>], extents: &[f64]) -> Vec<f64> {
    uses.iter()
        .zip(extents)
        .fold(amounts, |amounts, (used, &extent)| {
            amounts
                .iter()
                .zip(used)
                .map(|(amount, used)| (amount - used * extent).max(0.0))
                .collect()
        })
}

/// Returns `true` if `prediction` is a fast equilibrium: it has the term
/// [`Factor::FastEquilibrium`], as a proton transfer or an imine formation
/// has. This is not [`Prediction::is_equilibrium`]: a neutralisation is
/// not a fast equilibrium and runs in a course, and an imine formation is
/// a fast equilibrium but forms a product.
fn is_fast_equilibrium(prediction: &Prediction) -> bool {
    prediction
        .terms
        .iter()
        .any(|term| term.factor == Factor::FastEquilibrium)
}

/// Returns the extent of a competition: the smallest `amounts[i] / needs[i]`
/// over the molecules with a need above 0, or 0 if no molecule has one.
fn extent(amounts: &[f64], needs: &[f64]) -> f64 {
    amounts
        .iter()
        .zip(needs)
        .filter(|&(_, &need)| need > 0.0)
        .map(|(amount, need)| amount / need)
        .reduce(f64::min)
        .unwrap_or(0.0)
}

/// Returns `portions` with each salt in water as its ions, and with the
/// equal molecules merged ([`merged`]). A salt in water is a molecule of
/// more than one component with the state [`State::Aqueous`], such as
/// `[Na+].[Cl-]`. Each of its components gets the amount of the salt for
/// each time that it occurs. A solid salt, such as calcium carbonate, stays
/// one molecule.
fn dissolved(portions: impl IntoIterator<Item = Portion>) -> Vec<Portion> {
    merged(portions.into_iter().flat_map(|(molecule, amount)| {
        let parts = mm_algo::components(&molecule);
        if parts.len() > 1 && State::of(&molecule) == Some(State::Aqueous) {
            parts
                .iter()
                .map(|atoms| (molecule.fragment(atoms), amount))
                .collect()
        } else {
            vec![(molecule, amount)]
        }
    }))
}

/// Returns `portions` with the equal molecules (with the same canonical
/// SMILES) merged into one, with the sum of their amounts, in the order of
/// the first copy of each.
fn merged(portions: impl IntoIterator<Item = Portion>) -> Vec<Portion> {
    portions
        .into_iter()
        .fold(
            Vec::<(String, Portion)>::new(),
            |mut kept, (molecule, amount)| {
                let key = smiles::write_canonical(&molecule);
                match kept.iter_mut().find(|(other, _)| *other == key) {
                    Some((_, (_, total))) => *total += amount,
                    None => kept.push((key, (molecule, amount))),
                }
                kept
            },
        )
        .into_iter()
        .map(|(_, portion)| portion)
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn read(input: &str) -> CheckedMolecule {
        smiles::molecule(input).unwrap()
    }

    #[test]
    fn an_amount_is_finite_and_not_negative() {
        assert_eq!(Amount::new(0.0), Some(Amount(0.0)));
        assert!(Amount::new(-0.1).is_none());
        assert!(Amount::new(f64::NAN).is_none());
        assert!(Amount::new(f64::INFINITY).is_none());
        assert_eq!(Amount::default(), Amount::ONE);
        assert!(matches!(
            "-2".parse::<Amount>(),
            Err(InvalidAmount::OutOfRange { .. })
        ));
        assert!(matches!(
            "two".parse::<Amount>(),
            Err(InvalidAmount::NotANumber { .. })
        ));
    }

    #[test]
    fn the_precision_of_the_formatter_applies_to_an_amount() {
        let amount = Amount::new(0.12345).unwrap();
        assert_eq!(format!("{amount:.2}"), "0.12");
    }

    #[test]
    fn an_amount_comes_before_a_colon_and_a_smiles_with_a_class_has_none() {
        let split = |text| split_amount(text).map(|(amount, smiles)| (amount.value(), smiles));
        assert_eq!(split("0.5:CCO"), Ok((0.5, "CCO")));
        assert_eq!(split(".5:CCO"), Ok((0.5, "CCO")));
        assert_eq!(split("1e-3:Cl"), Ok((0.001, "Cl")));
        assert_eq!(split("CCO"), Ok((1.0, "CCO")));
        assert_eq!(split("[CH3:1][OH:2]"), Ok((1.0, "[CH3:1][OH:2]")));
        assert!(split("2").is_err());
        assert!(split("2x:CCO").is_err());
    }

    #[test]
    fn the_extent_is_set_by_the_reactant_that_is_used_up_first() {
        assert_eq!(extent(&[1.0, 2.0], &[1.0, 1.0]), 1.0);
        assert_eq!(extent(&[2.0, 1.0], &[1.0, 2.0]), 0.5);
    }

    #[test]
    fn a_molecule_with_no_need_does_not_limit_the_extent() {
        assert_eq!(extent(&[0.0, 3.0], &[0.0, 1.5]), 2.0);
        assert_eq!(extent(&[1.0], &[0.0]), 0.0);
    }

    #[test]
    fn equal_molecules_merge_and_keep_the_order_of_the_first() {
        let found = merged([(read("OCC"), 1.0), (read("[Na+]"), 2.0), (read("CCO"), 0.5)]);
        let found: Vec<(String, f64)> = found
            .iter()
            .map(|(molecule, amount)| (smiles::write_canonical(molecule), *amount))
            .collect();
        assert_eq!(
            found,
            [
                (smiles::write_canonical(&read("CCO")), 1.5),
                ("[Na+]".to_owned(), 2.0)
            ]
        );
    }

    #[test]
    fn a_salt_in_water_is_its_ions_and_a_solid_salt_is_one_molecule() {
        let found = dissolved([
            (read("[Na+].[Na+].[O-]S(=O)(=O)[O-]"), 1.0),
            (read("[Na+].[Cl-]"), 0.5),
            (read("[Ca+2].[O-]C(=O)[O-]"), 2.0),
        ]);
        let found: Vec<(String, f64)> = found
            .iter()
            .map(|(molecule, amount)| (smiles::write_canonical(molecule), *amount))
            .collect();
        let canonical = |input: &str| smiles::write_canonical(&read(input));
        assert_eq!(
            found,
            [
                ("[Na+]".to_owned(), 2.5),
                (canonical("[O-]S(=O)(=O)[O-]"), 1.0),
                ("[Cl-]".to_owned(), 0.5),
                (canonical("[Ca+2].[O-]C(=O)[O-]"), 2.0),
            ]
        );
    }

    #[test]
    fn a_round_uses_up_the_limiting_reactant_and_keeps_the_excess() {
        let present = dissolved([(read("[Na+].[OH-]"), 1.0), (read("Cl"), 2.0)]);
        let (round, next, gone) = round(&present, &Mixture::default(), RuleSet::standard());
        assert!(gone.is_empty());
        let extent = round.predictions[0].extent;
        assert!((extent - 1.0).abs() < 1e-9, "{extent}");
        let amount = |input: &str| {
            next.iter()
                .find(|(molecule, _)| molecule.is_same_molecule(&read(input)))
                .map_or(0.0, |&(_, amount)| amount)
        };
        assert_eq!(amount("[OH-]"), 0.0);
        assert!((amount("Cl") - 1.0).abs() < 1e-9);
        assert!((amount("O") - 1.0).abs() < 1e-9);
        assert!((amount("[Na+]") - 1.0).abs() < 1e-9);
    }

    #[test]
    fn a_gas_that_forms_leaves_the_flask() {
        let present = [(read("[Zn]"), 1.0), (read("Cl"), 2.0)];
        let (_, next, gone) = round(&present, &Mixture::default(), RuleSet::standard());
        let [(hydrogen, amount)] = &gone[..] else {
            panic!("not one gas: {gone:?}")
        };
        assert!(hydrogen.is_same_molecule(&read("[H][H]")));
        assert!((amount - 1.0).abs() < 1e-9);
        assert!(
            next.iter()
                .all(|(molecule, _)| !molecule.is_same_molecule(hydrogen))
        );
    }

    #[test]
    fn a_mixture_with_no_reaction_has_one_round_with_no_extent() {
        let present = [(read("CCC"), 1.0)];
        let (round, next, _) = round(&present, &Mixture::default(), RuleSet::standard());
        assert!(round.predictions.is_empty());
        assert_eq!(next.len(), 1);
    }
}

//! The precipitation generator: two soluble salts, or a soluble salt and a
//! strong acid, give an insoluble salt.
//!
//! [`mm_react::solubility`] states whether a salt dissolves. A precipitate
//! is one species with the ions of one formula unit, such as
//! `[Pb+2].[I-].[I-]`. The other ions stay in the water, and each is one
//! species.
//!
//! # Score
//!
//! A precipitation has the term [`Factor::Solubility`] for each solid, and
//! the fixed term [`Factor::IonicReaction`]: the two salts are in water.
//!
//! # Limits
//!
//! - The flask has no amounts. So a hydroxide that dissolves in an excess
//!   of the base, as Al(OH)₃ does, is still the product.
//! - A precipitate needs a solubility product in the table. A salt that
//!   only the solubility guidelines call insoluble gives no prediction,
//!   because the solid can have another formula: silver ions and hydroxide
//!   ions give Ag₂O.
//! - A precipitation needs a flask of salts, strong acids and inert
//!   molecules only: a molecule with no charge that is not an acid below
//!   the acid limit and not a base with a conjugate acid above it, such as
//!   water or ethanol.
//!   A strong acid is in water as hydrogen ions and its anion, so barium
//!   chloride and sulfuric acid give barium sulfate. A weak acid or a
//!   base changes which salts form. If an anion of a salt reacts with the
//!   hydrogen ions of an acid, as a carbonate ion does, there is no
//!   precipitation: the acid-base rules give the reaction.

use mm_core::CheckedMolecule;
use mm_react::{INSOLUBLE_BELOW, Ion, Solubility, SolubilityProduct, solubility};

use crate::acid::{ACID_LIMIT, acid_below, hydrogen_ion, is_inert, is_strong_acid_anion};
use crate::generate::{distinct, generated, salt, salt_ions};
use crate::predict::Flask;
use crate::rule::{Generated, Generator, Requirements, Rule};
use crate::score::{Factor, Term, driving_force, water_term};

/// Returns the precipitation rule.
pub(crate) fn rules() -> impl Iterator<Item = Rule> {
    std::iter::once(Generator::new("precipitation", Requirements::none(), precipitation).into())
}

/// Returns whether `cation` and `anion` stay in the water, as
/// [`mm_react::solubility`] does. A hydrogen ion stays in the water with
/// the anion of a strong acid. With another anion the answer is `None`:
/// the two react, and the product is not a salt.
fn dissolves(cation: Ion, anion: Ion) -> Option<Solubility> {
    if cation == hydrogen_ion() {
        return is_strong_acid_anion(anion).then_some(Solubility::Soluble);
    }
    solubility(cation, anion)
}

/// A salt or a strong acid of the flask: the molecule, its cations and its
/// anions, each ion one time. The cation of an acid is the hydrogen ion.
struct Salt<'a> {
    molecule: &'a CheckedMolecule,
    cations: Vec<Ion>,
    anions: Vec<Ion>,
}

impl<'a> Salt<'a> {
    /// Returns the salt of `molecule`, or `None` if a particle of the
    /// molecule is not an ion. A strong acid that is written as a molecule,
    /// such as `OS(=O)(=O)O`, gives the hydrogen ion and its anion.
    fn of(molecule: &'a CheckedMolecule) -> Option<Salt<'a>> {
        let ions = salt_ions(molecule).map(distinct).or_else(|| {
            let anion = acid_below(molecule, ACID_LIMIT)?
                .anion()
                .filter(|&anion| is_strong_acid_anion(anion))?;
            Some(vec![hydrogen_ion(), anion])
        })?;
        let (cations, anions) = ions.into_iter().partition(|ion| ion.is_cation());
        Some(Salt {
            molecule,
            cations,
            anions,
        })
    }

    /// Returns `true` if each cation and each anion of the salt give a
    /// soluble salt.
    fn is_soluble(&self) -> bool {
        self.pairs()
            .all(|(cation, anion)| dissolves(cation, anion) == Some(Solubility::Soluble))
    }

    /// Returns each pair of a cation and an anion of the salt.
    fn pairs(&self) -> impl Iterator<Item = (Ion, Ion)> + '_ {
        cross(&self.cations, &self.anions)
    }
}

/// Returns each pair of one of `cations` and one of `anions`.
fn cross<'a>(cations: &'a [Ion], anions: &'a [Ion]) -> impl Iterator<Item = (Ion, Ion)> + 'a {
    cations
        .iter()
        .flat_map(move |&cation| anions.iter().map(move |&anion| (cation, anion)))
}

/// Returns the precipitation of two soluble salts or strong acids, or `None` if no pair
/// of a cation of one salt and an anion of the other salt is insoluble, or
/// if the data do not give the solubility of one of the pairs.
fn precipitate(first: &Salt<'_>, second: &Salt<'_>) -> Option<Generated> {
    let found: Vec<((Ion, Ion), Solubility)> = cross(&first.cations, &second.anions)
        .chain(cross(&second.cations, &first.anions))
        .map(|(cation, anion)| Some(((cation, anion), dissolves(cation, anion)?)))
        .collect::<Option<_>>()?;
    let solids: Vec<((Ion, Ion), SolubilityProduct)> = found
        .iter()
        .map(|&(pair, answer)| match answer {
            Solubility::Soluble => Some(None),
            Solubility::Insoluble(Some(product)) => Some(Some((pair, product))),
            // The table has no solubility product, so the formula of the
            // solid is not certain.
            Solubility::Insoluble(None) => None,
        })
        .collect::<Option<Vec<_>>>()?
        .into_iter()
        .flatten()
        .collect();
    if solids.is_empty() {
        return None;
    }
    let in_solid = |ion: &Ion| {
        solids
            .iter()
            .any(|((cation, anion), _)| ion == cation || ion == anion)
    };
    let spectators = distinct(
        first
            .cations
            .iter()
            .chain(&first.anions)
            .chain(&second.cations)
            .chain(&second.anions)
            .copied(),
    )
    .into_iter()
    .filter(|ion| !in_solid(ion))
    .map(Ion::molecule);
    let products: Vec<CheckedMolecule> = solids
        .iter()
        .map(|&((cation, anion), _)| salt(cation, anion))
        .chain(spectators)
        .collect();
    let terms = solids
        .iter()
        .map(|(_, product)| Term {
            factor: Factor::Solubility,
            value: driving_force((INSOLUBLE_BELOW / product.molar_solubility()).log10()),
        })
        .chain([water_term(&[first.molecule, second.molecule])])
        .collect();
    generated(&[first.molecule, second.molecule], products, terms)
}

/// Two soluble salts give an insoluble salt, if a cation of one and an
/// anion of the other form one. One of the two can be a strong acid. A
/// salt can be one ion, such as `[Ag+]`. Each molecule of the flask must
/// be a salt, a strong acid or an inert molecule ([`is_inert`]), such as
/// water or ethanol.
fn precipitation(flask: &Flask<'_>) -> Vec<Generated> {
    let salts: Option<Vec<Salt<'_>>> = flask
        .molecules
        .iter()
        .filter_map(|&molecule| match Salt::of(molecule) {
            Some(salt) => Some(salt.is_soluble().then_some(salt)),
            None => (!is_inert(molecule)).then_some(None),
        })
        .collect();
    let Some(salts) = salts else {
        return Vec::new();
    };
    salts
        .iter()
        .enumerate()
        .flat_map(|(index, first)| {
            salts[index + 1..]
                .iter()
                .filter_map(move |second| precipitate(first, second))
        })
        .collect()
}

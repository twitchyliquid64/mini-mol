//! The generators for the reactions of ions in water that are not redox
//! reactions: the precipitation of an insoluble salt, and sulfur dioxide
//! from a sulfite and an acid.
//!
//! [`mm_react::solubility`] states whether a salt dissolves. A precipitate
//! is one species with the ions of one formula unit, such as
//! `[Pb+2].[I-].[I-]`. The other ions stay in the water, and each is one
//! species.
//!
//! # Limits
//!
//! - The flask has no amounts. So a hydroxide that dissolves in an excess
//!   of the base, as Al(OH)₃ does, is still the product.
//! - A precipitate needs a solubility product in the table. A salt that
//!   only the solubility guidelines call insoluble gives no prediction,
//!   because the solid can have another formula: silver ions and hydroxide
//!   ions give Ag₂O.
//! - A precipitation needs a flask of salts and water only. An acid or a
//!   base changes which salts form.

use std::sync::LazyLock;

use mm_core::CheckedMolecule;
use mm_parse::smiles;
use mm_react::{Ion, PolyatomicIon, Solubility, is_always_soluble, solubility};

use crate::predict::Flask;
use crate::redox::{acid_hydrogens, acid_sites, distinct, generated, pairs, salt, salt_ions};
use crate::rule::{Generated, Generator, Requirements, Rule};

/// The pKa of sulfurous acid, H₂SO₃: −log₁₀ of the first ionization
/// constant 1.6 × 10⁻².
///
/// The source is OpenStax, *Chemistry 2e*, Appendix H, "Ionization
/// Constants of Weak Acids"
/// (<https://openstax.org/books/chemistry-2e/pages/h-ionization-constants-of-weak-acids>,
/// read on 2026-12-19), the row "sulfurous".
const SULFUROUS_ACID_PKA: f64 = 1.80;

/// Returns the rules for precipitation and for sulfur dioxide.
pub(crate) fn rules() -> impl Iterator<Item = Rule> {
    [
        Generator::new("precipitation", Requirements::none(), precipitation),
        Generator::new("acid and sulfite", Requirements::none(), acid_and_sulfite),
    ]
    .into_iter()
    .map(Rule::from)
}

/// The molecules that the generators make or compare with.
struct Known {
    water: CheckedMolecule,
    sulfur_dioxide: CheckedMolecule,
}

static KNOWN: LazyLock<Known> = LazyLock::new(|| {
    let read = |input: &str| smiles::molecule(input).expect("each SMILES of the table is valid");
    Known {
        water: read("O"),
        sulfur_dioxide: read("O=S=O"),
    }
});

/// A salt of the flask: the molecule, its cations and its anions, each
/// ion one time.
struct Salt<'a> {
    molecule: &'a CheckedMolecule,
    cations: Vec<Ion>,
    anions: Vec<Ion>,
}

impl<'a> Salt<'a> {
    /// Returns the salt of `molecule`, or `None` if a particle of the
    /// molecule is not an ion.
    fn of(molecule: &'a CheckedMolecule) -> Option<Salt<'a>> {
        let (cations, anions) = distinct(salt_ions(molecule)?)
            .into_iter()
            .partition(|ion| ion.is_cation());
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
            .all(|(cation, anion)| solubility(cation, anion) == Some(Solubility::Soluble))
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

/// Returns the precipitation of two soluble salts, or `None` if no pair
/// of a cation of one salt and an anion of the other salt is insoluble, or
/// if the data do not give the solubility of one of the pairs.
fn precipitate(first: &Salt<'_>, second: &Salt<'_>) -> Option<Generated> {
    let found: Vec<((Ion, Ion), Solubility)> = cross(&first.cations, &second.anions)
        .chain(cross(&second.cations, &first.anions))
        .map(|(cation, anion)| Some(((cation, anion), solubility(cation, anion)?)))
        .collect::<Option<_>>()?;
    let solids: Vec<(Ion, Ion)> = found
        .iter()
        .map(|&(pair, answer)| match answer {
            Solubility::Soluble => Some(None),
            Solubility::Insoluble(Some(_)) => Some(Some(pair)),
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
            .any(|(cation, anion)| ion == cation || ion == anion)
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
        .map(|&(cation, anion)| salt(cation, anion))
        .chain(spectators)
        .collect();
    generated(&[first.molecule, second.molecule], products)
}

/// Two soluble salts give an insoluble salt, if a cation of one and an
/// anion of the other form one. Each molecule of the flask must be a salt
/// or water.
fn precipitation(flask: &Flask<'_>) -> Vec<Generated> {
    let salts: Option<Vec<Salt<'_>>> = flask
        .molecules
        .iter()
        .filter(|molecule| !KNOWN.water.is_same_molecule(molecule))
        .map(|&molecule| Salt::of(molecule).filter(Salt::is_soluble))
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

/// A sulfite and an acid stronger than sulfurous acid give sulfur dioxide,
/// water and the anion of the acid. Each cation of the sulfite must be an
/// ion with only soluble salts, so that it stays in the water.
fn acid_and_sulfite(flask: &Flask<'_>) -> Vec<Generated> {
    let sulfite = Ion::Polyatomic(PolyatomicIon::Sulfite);
    pairs(flask)
        .filter_map(|(first, acid)| {
            let salt = Salt::of(first)?;
            let fits =
                salt.anions == [sulfite] && salt.cations.iter().all(|&ion| is_always_soluble(ion));
            let sites: Vec<_> = acid_sites(acid)
                .into_iter()
                .filter(|site| site.pka < SULFUROUS_ACID_PKA)
                .collect();
            let conjugate_base = acid_hydrogens(acid, &sites)?.conjugate_base;
            let products = salt.cations.iter().map(|ion| ion.molecule()).chain([
                conjugate_base,
                KNOWN.sulfur_dioxide.clone(),
                KNOWN.water.clone(),
            ]);
            fits.then(|| generated(&[first, acid], products)).flatten()
        })
        .collect()
}

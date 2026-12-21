//! The acid-base generators: an acid with a hydroxide or an oxide, with a
//! carbonate or a hydrogen carbonate, and with a sulfite.
//!
//! Each reaction is a balanced equation. The acid gives its hydrogen ions
//! to the anion of the salt. A hydroxide or an oxide gives water. A
//! carbonate or a hydrogen carbonate gives carbon dioxide and water. A
//! sulfite gives sulfur dioxide and water. The cations of the salt and
//! the anion of the acid stay in the water, or they form a solid if
//! [`mm_react::solubility`] calls their salt insoluble.
//!
//! The proton-transfer rules also give the first step of these reactions,
//! as one hydrogen from the acid to the base. They have the fixed term of
//! a fast equilibrium, so the reaction of a generator here is first.
//!
//! # Score
//!
//! A reaction has the term [`Factor::PkaDifference`], the driving force
//! 0.1 × (the pKa of the acid that the anion gives − the pKa of the acid),
//! and a fixed term:
//! [`Factor::SurfaceReaction`] if the salt is a solid, such as calcium
//! carbonate, and [`Factor::IonicReaction`] if not.
//!
//! # Limits
//!
//! - An acid has a pKa below [`ACID_LIMIT`], as for a metal and an acid.
//!   A phenol and sodium hydroxide therefore give only a proton transfer.
//! - A base is a salt with one kind of anion, or the anion alone, such as
//!   `[OH-]`. Ammonia and the amines are not salts: the proton-transfer
//!   rules give their reactions.
//! - The flask has no amounts. Each acid site below the limit loses its
//!   hydrogen, so sulfuric acid and sodium hydroxide give the sulfate ion
//!   and not the hydrogen sulfate ion.
//! - If the data do not give the solubility of the salt of a cation and
//!   the anion of the acid, there is no prediction.

use mm_core::{CheckedMolecule, Element};
use mm_react::{Ion, PolyatomicIon, Solubility, is_always_soluble, solubility};

use crate::acid::{ACID_LIMIT, AcidHydrogens, acid_below, hydrogen_ion};
use crate::generate::{KNOWN, distinct, generated, pairs, salt, salt_ions};
use crate::predict::Flask;
use crate::rule::{Generated, Generator, Requirements, Rule};
use crate::score::{Factor, Term, driving_force, water_term};

/// The pKa of water. It is the value of [`mm_react::acidity`] for water.
/// An oxide ion in water gives hydroxide ions, so an oxide has this value
/// too.
const WATER_PKA: f64 = 14.0;

/// The pKa of carbonic acid, H₂CO₃. It is the value of
/// [`mm_react::acidity`] for carbonic acid. An acid must be stronger than
/// carbonic acid to give carbon dioxide from a carbonate.
const CARBONIC_ACID_PKA: f64 = 6.35;

/// The pKa of sulfurous acid, H₂SO₃: −log₁₀ of the first ionization
/// constant 1.6 × 10⁻².
///
/// The source is OpenStax, *Chemistry 2e*, Appendix H, "Ionization
/// Constants of Weak Acids"
/// (<https://openstax.org/books/chemistry-2e/pages/h-ionization-constants-of-weak-acids>,
/// read on 2026-12-19), the row "sulfurous".
const SULFUROUS_ACID_PKA: f64 = 1.80;

/// The name of the rule of an acid and a hydroxide or an oxide.
pub(crate) const NEUTRALISATION: &str = "neutralisation";

/// The name of the rule of an acid and a carbonate or a hydrogen carbonate.
pub(crate) const ACID_AND_CARBONATE: &str = "acid and carbonate";

/// The name of the rule of an acid and a sulfite.
pub(crate) const ACID_AND_SULFITE: &str = "acid and sulfite";

/// Returns the acid-base rules.
pub(crate) fn rules() -> impl Iterator<Item = Rule> {
    [
        Generator::new(NEUTRALISATION, Requirements::none(), neutralisation),
        Generator::new(ACID_AND_CARBONATE, Requirements::none(), acid_and_carbonate),
        Generator::new(ACID_AND_SULFITE, Requirements::none(), acid_and_sulfite),
    ]
    .into_iter()
    .map(Rule::from)
}

/// Returns the products that the cations `cations` of a salt and the
/// conjugate base of `acid` give: the ions that stay in the water, or one
/// solid salt. An acid with no conjugate base, a free hydrogen ion, gives
/// the cations only.
///
/// Returns `None` if the data do not give the solubility of a cation with
/// the anion of the acid, if the solid has no solubility product, or if a
/// solid forms and the salt has more than one kind of cation.
fn salt_products(cations: &[Ion], acid: AcidHydrogens) -> Option<Vec<CheckedMolecule>> {
    let ions = |acid: AcidHydrogens| -> Vec<CheckedMolecule> {
        cations
            .iter()
            .map(|cation| cation.molecule())
            .chain(acid.conjugate_base)
            .collect()
    };
    if cations.iter().all(|&cation| is_always_soluble(cation)) {
        return Some(ions(acid));
    }
    let anion = acid.anion()?;
    let answers: Vec<Solubility> = cations
        .iter()
        .map(|&cation| solubility(cation, anion))
        .collect::<Option<_>>()?;
    match (cations, answers.as_slice()) {
        (_, answers) if answers.iter().all(|&answer| answer == Solubility::Soluble) => {
            Some(ions(acid))
        }
        (&[cation], [Solubility::Insoluble(Some(_))]) => Some(vec![salt(cation, anion)]),
        _ => None,
    }
}

/// Returns the reactions of each acid of `flask` with each salt whose one
/// kind of anion is one of `anions`. The acid must be stronger than an
/// acid with the pKa `pka`. Each reaction gives `gives`, and the products
/// of [`salt_products`].
fn acid_and_base(
    flask: &Flask<'_>,
    anions: &[Ion],
    pka: f64,
    gives: &[&CheckedMolecule],
) -> Vec<Generated> {
    pairs(flask)
        .filter_map(|(base, acid_molecule)| {
            let (cations, found): (Vec<Ion>, Vec<Ion>) = distinct(salt_ions(base)?)
                .into_iter()
                .partition(|ion| ion.is_cation());
            // A base can be the anion alone, such as `[OH-]`.
            let fits = matches!(found.as_slice(), [anion] if anions.contains(anion))
                && !cations.contains(&hydrogen_ion());
            let acid = fits
                .then(|| acid_below(acid_molecule, ACID_LIMIT.min(pka)))
                .flatten()?;
            let terms = vec![
                Term {
                    factor: Factor::PkaDifference,
                    value: driving_force(pka - acid.pka),
                },
                water_term(&[base, acid_molecule]),
            ];
            let products = salt_products(&cations, acid)?
                .into_iter()
                .chain(gives.iter().map(|&molecule| molecule.clone()));
            generated(&[base, acid_molecule], products, terms)
        })
        .collect()
}

/// An acid and a hydroxide or an oxide of a metal give a salt and water.
fn neutralisation(flask: &Flask<'_>) -> Vec<Generated> {
    let oxide = Ion::monatomic(Element::Oxygen, -2).expect("the charge is not 0");
    let hydroxide = Ion::Polyatomic(PolyatomicIon::Hydroxide);
    acid_and_base(flask, &[hydroxide, oxide], WATER_PKA, &[&KNOWN.water])
}

/// An acid stronger than carbonic acid and a carbonate or a hydrogen
/// carbonate give a salt, carbon dioxide and water.
fn acid_and_carbonate(flask: &Flask<'_>) -> Vec<Generated> {
    let anions = [
        Ion::Polyatomic(PolyatomicIon::Carbonate),
        Ion::Polyatomic(PolyatomicIon::HydrogenCarbonate),
    ];
    let gives = [&KNOWN.carbon_dioxide, &KNOWN.water];
    acid_and_base(flask, &anions, CARBONIC_ACID_PKA, &gives)
}

/// An acid stronger than sulfurous acid and a sulfite give a salt, sulfur
/// dioxide and water.
fn acid_and_sulfite(flask: &Flask<'_>) -> Vec<Generated> {
    let sulfite = Ion::Polyatomic(PolyatomicIon::Sulfite);
    let gives = [&KNOWN.sulfur_dioxide, &KNOWN.water];
    acid_and_base(flask, &[sulfite], SULFUROUS_ACID_PKA, &gives)
}

#[cfg(test)]
mod tests {
    use super::*;
    use mm_parse::smiles;
    use mm_react::{Reactant, acidity};

    /// Returns the lowest pKa of the acid sites of the molecule `input`.
    fn pka(input: &str) -> f64 {
        let molecule = smiles::molecule(input).unwrap();
        let found = acidity(&Reactant::new(&molecule));
        found.strongest_acid().unwrap().pka().value()
    }

    #[test]
    fn the_limits_are_the_values_of_the_acidity_table() {
        assert_eq!(pka("O"), WATER_PKA);
        assert_eq!(pka("OC(=O)O"), CARBONIC_ACID_PKA);
    }
}

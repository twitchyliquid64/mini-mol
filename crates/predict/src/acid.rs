//! The acids of the generator rules: the acid sites of a molecule, and the
//! conjugate base that the molecule gives without their hydrogens.
//!
//! An acid can be written in two ways. Hydrochloric acid is the molecule
//! `Cl`, or the ions `[H+].[Cl-]`. [`acid_below`] reads both.

use mm_core::{Atom, AtomId, CheckedMolecule, Element};
use mm_react::{Ion, Particle, PolyatomicIon, Potential, Reactant, acidity, particles};

use crate::generate::{KNOWN, distinct, salt_ions};

/// The highest pKa of an acid for the generator rules. The limit includes
/// the carboxylic acids (4.76) and excludes carbonic acid, phenols, water
/// and alcohols. An acid below the limit gives hydrogen with each metal
/// that its potential allows. A weaker acid reacts only with a metal that
/// reacts with cold water.
pub(crate) const ACID_LIMIT: f64 = 5.0;

/// The acidic hydrogens of a molecule that a metal replaces: the conjugate
/// base without them, and the potential of the acid as an oxidant.
pub(crate) struct AcidHydrogens {
    /// The molecule without the acidic hydrogens, or `None` for a free
    /// hydrogen ion, `[H+]`, which has no conjugate base.
    pub(crate) conjugate_base: Option<CheckedMolecule>,
    /// The pKa of the weakest of the sites, or 0 if it is below 0.
    pub(crate) pka: f64,
    pub(crate) potential: Potential,
}

impl AcidHydrogens {
    /// Returns the acid with the conjugate base `conjugate_base` and the
    /// pKa `pka`, or `None` if `pka` is not a finite number. A pKa below 0
    /// counts as 0: water levels a strong acid to the hydronium ion.
    fn new(conjugate_base: Option<CheckedMolecule>, pka: f64) -> Option<AcidHydrogens> {
        let pka = pka.max(0.0);
        Some(AcidHydrogens {
            conjugate_base,
            pka,
            potential: Potential::of_acid(mm_algo::Pka::new(pka)?),
        })
    }

    /// Returns the conjugate base as an ion, or `None` if it is not an ion
    /// that [`mm_react::particles`] recognises or if there is no conjugate
    /// base.
    pub(crate) fn anion(&self) -> Option<Ion> {
        match particles(self.conjugate_base.as_ref()?).as_slice() {
            [Particle::Ion(ion)] => Some(*ion),
            _ => None,
        }
    }
}

/// Returns the hydrogen ion, H⁺.
pub(crate) fn hydrogen_ion() -> Ion {
    Ion::monatomic(Element::Hydrogen, 1).expect("the charge is not 0")
}

/// Returns the pKa of the acid that `anion` gives with a hydrogen ion, or
/// `None` if [`mm_react::acidity`] has no value for it. The value is not
/// limited to 0.
///
/// Nitric acid has the value 0. [`mm_react::acidity`] has no row for it.
/// It is a strong acid (OpenStax, *Chemistry 2e*, section 4.2, Table 4.2,
/// "Common Strong Acids"), and each strong acid counts as 0.
pub(crate) fn conjugate_acid_pka(anion: Ion) -> Option<f64> {
    if anion == Ion::Polyatomic(PolyatomicIon::Nitrate) {
        return Some(0.0);
    }
    let molecule = anion.molecule();
    acidity(&Reactant::new(&molecule))
        .bases()
        .iter()
        .map(|site| site.conjugate_acid().value())
        .reduce(f64::max)
}

/// Returns `true` if `anion` is the anion of a strong acid: the pKa of the
/// acid is not above 0. A strong acid is in water as hydrogen ions and its
/// anion.
pub(crate) fn is_strong_acid_anion(anion: Ion) -> bool {
    conjugate_acid_pka(anion).is_some_and(|pka| pka <= 0.0)
}

/// Returns `true` if `molecule` is nitric acid, as a molecule or as a
/// hydrogen ion and a nitrate ion.
pub(crate) fn is_nitric_acid(molecule: &CheckedMolecule) -> bool {
    let nitrate = Ion::Polyatomic(PolyatomicIon::Nitrate);
    KNOWN
        .nitric_acid
        .iter()
        .any(|form| form.is_same_molecule(molecule))
        || salt_ions(molecule)
            .is_some_and(|ions| distinct(ions).as_slice() == [hydrogen_ion(), nitrate])
}

/// Returns the acid that `molecule` is in water, if its pKa is below
/// `limit`: the conjugate base without the acidic hydrogens.
///
/// - Nitric acid gives the nitrate ion.
/// - A molecule of hydrogen ions and one anion, such as `[H+].[Cl-]`, gives
///   the anion. Its pKa is [`conjugate_acid_pka`] of the anion.
/// - A molecule of hydrogen ions only, such as `[H+]`, has the pKa 0 and no
///   conjugate base.
/// - Each other molecule gives one hydrogen of each acid site with a pKa
///   below `limit` ([`acid_sites`]).
pub(crate) fn acid_below(molecule: &CheckedMolecule, limit: f64) -> Option<AcidHydrogens> {
    if is_nitric_acid(molecule) {
        let nitrate = Ion::Polyatomic(PolyatomicIon::Nitrate);
        return (limit > 0.0)
            .then(|| AcidHydrogens::new(Some(nitrate.molecule()), 0.0))
            .flatten();
    }
    let written_as_ions = salt_ions(molecule)
        .map(distinct)
        .filter(|ions| ions.contains(&hydrogen_ion()));
    if let Some(ions) = written_as_ions {
        let anion = match ions.as_slice() {
            // A free hydrogen ion is the acid of water, H₃O⁺, which water
            // levels to the pKa 0. It has no conjugate base.
            [_] => {
                return (limit > 0.0)
                    .then(|| AcidHydrogens::new(None, 0.0))
                    .flatten();
            }
            [first, second] if *first == hydrogen_ion() => *second,
            [first, second] if *second == hydrogen_ion() => *first,
            _ => return None,
        };
        let pka = conjugate_acid_pka(anion).filter(|&pka| pka < limit)?;
        return AcidHydrogens::new(Some(anion.molecule()), pka);
    }
    let sites: Vec<AcidSite> = acid_sites(molecule)
        .into_iter()
        .filter(|site| site.pka < limit)
        .collect();
    acid_hydrogens(molecule, &sites)
}

/// An acid site of a molecule: the atom, its pKa, and whether the atom is
/// an oxygen.
#[derive(Clone, Copy)]
pub(crate) struct AcidSite {
    atom: AtomId,
    pub(crate) pka: f64,
    pub(crate) oxygen: bool,
}

/// Returns the acid sites of `molecule`, or none if the molecule has more
/// than one component or a charge.
pub(crate) fn acid_sites(molecule: &CheckedMolecule) -> Vec<AcidSite> {
    if mm_algo::components(molecule).len() != 1 || molecule.formula().charge() != 0 {
        return Vec::new();
    }
    acidity(&Reactant::new(molecule))
        .acids()
        .iter()
        .map(|site| AcidSite {
            atom: site.atom(),
            pka: site.pka().value(),
            oxygen: molecule.atom(site.atom()).is(Element::Oxygen),
        })
        .collect()
}

/// Returns the acidic hydrogens of `molecule` at `sites`: one hydrogen of
/// each site. Returns `None` if `sites` is empty.
///
/// The potential is that of the weakest of the sites. A pKa below 0 counts
/// as 0: water levels a strong acid to the hydronium ion.
pub(crate) fn acid_hydrogens(
    molecule: &CheckedMolecule,
    sites: &[AcidSite],
) -> Option<AcidHydrogens> {
    let weakest = sites.iter().map(|site| site.pka).reduce(f64::max)?;
    let conjugate_base = molecule
        .with_atoms(|atom| {
            Some(if sites.iter().any(|site| site.atom == atom.id()) {
                Atom {
                    charge: atom.charge - 1,
                    hydrogens: atom.hydrogens.map(|count| count.saturating_sub(1)),
                    ..*atom
                }
            } else {
                *atom
            })
        })
        .checked()
        .ok()?;
    AcidHydrogens::new(Some(conjugate_base), weakest)
}

/// The highest pKa of the conjugate acid of a base site of a molecule that
/// does not stop the precipitation rule. The value is an assumption: the
/// same limit as [`ACID_LIMIT`] for an acid.
const BASE_LIMIT: f64 = ACID_LIMIT;

/// Returns `true` if `molecule` takes no part in the reactions of ions in
/// water: it has no charge, it is not a metal, it is not an acid with a pKa
/// below [`ACID_LIMIT`], and no base site has a conjugate acid with a pKa
/// above [`BASE_LIMIT`]. Water, ethanol, hydrogen and propane are inert.
/// Ammonia, acetic acid and zinc are not. A metal reduces the ions of a
/// less reactive metal, so it changes which ions stay in the water.
pub(crate) fn is_inert(molecule: &CheckedMolecule) -> bool {
    !particles(molecule)
        .iter()
        .any(|particle| matches!(particle, Particle::Metal(_)))
        && molecule.formula().charge() == 0
        && molecule.atoms().all(|atom| atom.charge == 0)
        && acid_below(molecule, ACID_LIMIT).is_none()
        && acidity(&Reactant::new(molecule))
            .bases()
            .iter()
            .all(|site| site.conjugate_acid().value() <= BASE_LIMIT)
}

#[cfg(test)]
mod tests {
    use super::*;
    use mm_parse::smiles;

    fn inert(input: &str) -> bool {
        is_inert(&smiles::molecule(input).unwrap())
    }

    #[test]
    fn water_ethanol_hydrogen_and_propane_are_inert() {
        for input in ["O", "CCO", "[H][H]", "CCC"] {
            assert!(inert(input), "{input}");
        }
    }

    #[test]
    fn an_acid_a_base_an_ion_and_a_metal_are_not_inert() {
        for input in ["N", "CC(=O)O", "Cl", "[Na+]", "[Zn]"] {
            assert!(!inert(input), "{input}");
        }
    }

    #[test]
    fn a_free_hydrogen_ion_is_an_acid_with_no_conjugate_base() {
        let acid = acid_below(&smiles::molecule("[H+]").unwrap(), ACID_LIMIT).unwrap();
        assert!(acid.conjugate_base.is_none());
        assert_eq!(acid.pka, 0.0);
        assert!(acid.anion().is_none());
    }

    #[test]
    fn hydrochloric_acid_as_ions_has_the_chloride_ion_as_its_base() {
        let acid = acid_below(&smiles::molecule("[H+].[Cl-]").unwrap(), ACID_LIMIT).unwrap();
        assert_eq!(acid.anion(), Ion::monatomic(Element::Chlorine, -1));
    }
}

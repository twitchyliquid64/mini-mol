//! The redox generators: a metal with an acid, with water, with an
//! alcohol, with the salt of another metal and with oxygen, and a halogen
//! with a halide.
//!
//! Each reaction runs only if the standard potential of the oxidant is
//! higher than the standard potential of the reductant
//! ([`mm_react::Potential`]). The facts that a potential does not give come
//! from the table of [`mm_react::Metal`]: which metals react with water,
//! which oxide forms, and the ion of each metal.
//!
//! # Score
//!
//! A reaction in water has two terms. [`Factor::CellPotential`] is the
//! log₁₀ of the fraction that reacts at equilibrium, from
//! log₁₀ K = n ΔE° / 0.05916. The fixed term is
//! [`Factor::SurfaceReaction`] (+4) if a reactant is a solid, such as a
//! metal, and [`Factor::IonicReaction`] (+8) if not. The reaction of a
//! metal with oxygen has only [`Factor::NoRateModel`].
//!
//! [`Factor::CellPotential`]: crate::Factor::CellPotential
//! [`Factor::IonicReaction`]: crate::Factor::IonicReaction
//! [`Factor::SurfaceReaction`]: crate::Factor::SurfaceReaction
//! [`Factor::NoRateModel`]: crate::Factor::NoRateModel
//!
//! # Fixed choices
//!
//! The flask has no amounts and no concentrations. So these choices are
//! fixed. Each is a limit of the model:
//!
//! - An acid is dilute. Sulfuric acid gives hydrogen. Nitric acid gives
//!   nitric oxide, NO, and not hydrogen.
//! - A metal gives one ion, the ion of the table. If the oxidant can
//!   oxidise that ion further, as dilute nitric acid oxidises iron(II) to
//!   iron(III), there is no prediction.
//! - Aluminium reacts as its potential states. Lead does not react.
//! - Sodium and oxygen give Na₂O.
//! - Fluorine is not an oxidant of a halide ion: it reacts with the water.

use mm_core::{Atom, CheckedMolecule, Element, Hydrogens, MoleculeBuilder};
use mm_react::{
    Ion, Metal, Particle, PolyatomicIon, Potential, WaterReaction, halogen_potential, particles,
};

use crate::acid::{
    ACID_LIMIT, AcidHydrogens, acid_below, acid_hydrogens, acid_sites, is_nitric_acid,
};
use crate::generate::{KNOWN, distinct, generated, is_water, pairs, salt, salt_ions};
use crate::predict::Flask;
use crate::rule::{Condition, Generated, Generator, Requirements, Rule};
use crate::score::{NO_RATE_MODEL, redox_terms};

/// Returns the redox rules.
pub(crate) fn rules() -> impl Iterator<Item = Rule> {
    let heat = || Requirements {
        conditions: vec![Condition::Heat],
        ..Requirements::none()
    };
    [
        Generator::new("metal and acid", Requirements::none(), metal_and_acid),
        Generator::new("metal and water", Requirements::none(), metal_and_water),
        Generator::new("metal and hot water", heat(), metal_and_hot_water),
        Generator::new("metal and alcohol", Requirements::none(), metal_and_alcohol),
        Generator::new(
            "metal displacement",
            Requirements::none(),
            metal_displacement,
        ),
        Generator::new(
            "halogen displacement",
            Requirements::none(),
            halogen_displacement,
        ),
        Generator::new("metal and oxygen", heat(), metal_and_oxygen),
    ]
    .into_iter()
    .map(Rule::from)
}

/// Returns the metal of `molecule`, if the molecule is one atom of a metal
/// of the table that reacts in water.
fn metal_of(molecule: &CheckedMolecule) -> Option<Metal> {
    match particles(molecule).as_slice() {
        [Particle::Metal(element)] => Metal::of(*element),
        _ => None,
    }
}

/// Returns the number of electrons that one atom of `metal` gives.
fn electrons(metal: Metal) -> u32 {
    u32::from(metal.ion().charge().unsigned_abs())
}

/// Returns `true` if an oxidant with the potential `oxidant` oxidises
/// `metal` to its ion and not further.
fn oxidises(oxidant: Potential, metal: Metal) -> bool {
    oxidant > metal.potential()
        && metal
            .further_oxidation()
            .is_none_or(|further| oxidant < further)
}

/// Returns the reaction of `metal` with the acidic hydrogens `acid` of the
/// molecule `source`: the ion of the metal, the conjugate base and
/// hydrogen. Returns `None` if the potential of the acid does not oxidise
/// the metal.
fn hydrogen_displacement(
    metal_molecule: &CheckedMolecule,
    metal: Metal,
    source: &CheckedMolecule,
    acid: AcidHydrogens,
) -> Option<Generated> {
    if !oxidises(acid.potential, metal) {
        return None;
    }
    generated(
        &[metal_molecule, source],
        [
            metal.ion().molecule(),
            acid.conjugate_base,
            KNOWN.hydrogen.clone(),
        ],
        redox_terms(
            acid.potential,
            metal.potential(),
            electrons(metal),
            &[metal_molecule, source],
        ),
    )
}

/// Returns each pair of a metal that reacts in water and another molecule
/// of `flask`.
fn metal_pairs<'a>(
    flask: &'a Flask<'_>,
) -> impl Iterator<Item = (&'a CheckedMolecule, Metal, &'a CheckedMolecule)> {
    pairs(flask).filter_map(|(first, second)| {
        let metal = metal_of(first).filter(|metal| metal.reacts_in_water())?;
        Some((first, metal, second))
    })
}

/// A metal and an acid give the ion of the metal, the anion of the acid
/// and hydrogen. With nitric acid, they give the ion of the metal, the
/// nitrate ion, nitric oxide and water.
fn metal_and_acid(flask: &Flask<'_>) -> Vec<Generated> {
    metal_pairs(flask)
        .filter_map(|(metal_molecule, metal, other)| {
            if is_nitric_acid(other) {
                return oxidises(Potential::NITRATE, metal)
                    .then(|| {
                        generated(
                            &[metal_molecule, other],
                            [
                                metal.ion().molecule(),
                                Ion::Polyatomic(PolyatomicIon::Nitrate).molecule(),
                                KNOWN.nitric_oxide.clone(),
                                KNOWN.water.clone(),
                            ],
                            redox_terms(
                                Potential::NITRATE,
                                metal.potential(),
                                electrons(metal),
                                &[metal_molecule, other],
                            ),
                        )
                    })
                    .flatten();
            }
            let acid = acid_below(other, ACID_LIMIT)?;
            hydrogen_displacement(metal_molecule, metal, other, acid)
        })
        .collect()
}

/// Returns the reactions of each metal that reacts with water as `water`
/// states, with each molecule that `accepts` selects: the ion of the
/// metal, the conjugate base of the most acidic O–H group, and hydrogen.
/// A molecule with an acid site below [`ACID_LIMIT`] is an acid, and
/// [`metal_and_acid`] gives its reaction.
fn metal_and_hydroxy(
    flask: &Flask<'_>,
    water: WaterReaction,
    accepts: impl Fn(&CheckedMolecule) -> bool,
) -> Vec<Generated> {
    metal_pairs(flask)
        .filter(|(_, metal, other)| metal.water() == water && accepts(other))
        .filter_map(|(metal_molecule, metal, other)| {
            let sites = acid_sites(other);
            if sites.iter().any(|site| site.pka < ACID_LIMIT) {
                return None;
            }
            let strongest = sites
                .into_iter()
                .filter(|site| site.oxygen)
                .reduce(|best, site| if site.pka < best.pka { site } else { best })?;
            let acid = acid_hydrogens(other, &[strongest])?;
            hydrogen_displacement(metal_molecule, metal, other, acid)
        })
        .collect()
}

/// A metal that reacts with cold water gives its hydroxide and hydrogen.
fn metal_and_water(flask: &Flask<'_>) -> Vec<Generated> {
    metal_and_hydroxy(flask, WaterReaction::Cold, is_water)
}

/// A metal that reacts only with hot water gives its hydroxide and
/// hydrogen.
fn metal_and_hot_water(flask: &Flask<'_>) -> Vec<Generated> {
    metal_and_hydroxy(flask, WaterReaction::Hot, is_water)
}

/// A metal that reacts with cold water also reacts with an alcohol or a
/// phenol, and gives the alkoxide or the phenoxide and hydrogen.
fn metal_and_alcohol(flask: &Flask<'_>) -> Vec<Generated> {
    metal_and_hydroxy(flask, WaterReaction::Cold, |molecule| !is_water(molecule))
}

/// A metal reduces the ion of a metal with a higher potential. The
/// products are the ion of the first metal, the second metal, and the
/// other ions of the salt.
fn metal_displacement(flask: &Flask<'_>) -> Vec<Generated> {
    metal_pairs(flask)
        .filter_map(|(metal_molecule, metal, other)| {
            Some((metal_molecule, metal, other, salt_ions(other)?))
        })
        .flat_map(|(metal_molecule, metal, salt, ions)| {
            let ions = distinct(ions);
            ions.clone().into_iter().filter_map(move |ion| {
                let reduced = Metal::of_ion(ion)
                    .filter(|reduced| reduced.element() != metal.element())
                    .filter(|reduced| oxidises(reduced.potential(), metal))?;
                let spectators = ions
                    .iter()
                    .filter(|&&other| other != ion && other != metal.ion())
                    .map(|other| other.molecule());
                generated(
                    &[metal_molecule, salt],
                    [
                        metal.ion().molecule(),
                        Particle::Metal(reduced.element()).molecule(),
                    ]
                    .into_iter()
                    .chain(spectators),
                    redox_terms(
                        reduced.potential(),
                        metal.potential(),
                        electrons(metal),
                        &[metal_molecule, salt],
                    ),
                )
            })
        })
        .collect()
}

/// Returns the halogen of `molecule`, if the molecule is Cl₂, Br₂ or I₂:
/// two atoms of one halogen with a single bond. Fluorine is not returned,
/// because it reacts with the water.
fn halogen_of(molecule: &CheckedMolecule) -> Option<Element> {
    let mut atoms = molecule.atoms();
    let (Some(a), Some(b), None) = (atoms.next(), atoms.next(), atoms.next()) else {
        return None;
    };
    let element = a.element()?;
    let halogen = matches!(
        element,
        Element::Chlorine | Element::Bromine | Element::Iodine
    );
    let plain = |atom: mm_core::AtomRef<'_>| atom.charge == 0 && atom.hydrogen_count() == 0;
    (halogen
        && b.is(element)
        && plain(a)
        && plain(b)
        && molecule.bond_between(a.id(), b.id()).is_some())
    .then_some(element)
}

/// Returns the molecule X₂ of the halogen `element`.
fn dihalogen(element: Element) -> CheckedMolecule {
    let mut b = MoleculeBuilder::new();
    let atom = || Atom {
        kind: element.into(),
        charge: 0,
        isotope: None,
        hydrogens: Some(0),
    };
    let (first, second) = (b.add_atom(atom()), b.add_atom(atom()));
    b.add_bond(first, second, mm_core::BondOrder::Single)
        .expect("two different atoms of the builder can have a bond");
    b.build_checked(Hydrogens::AsStated)
        .expect("two atoms with a single bond and stated hydrogen counts are a valid molecule")
}

/// A halogen oxidises the halide ion of a halogen with a lower potential.
/// The products are the halide ion of the first halogen, the second
/// halogen, and the other ions of the salt.
fn halogen_displacement(flask: &Flask<'_>) -> Vec<Generated> {
    pairs(flask)
        .filter_map(|(first, second)| {
            let halogen = halogen_of(first)?;
            Some((first, halogen, second, distinct(salt_ions(second)?)))
        })
        .flat_map(|(halogen_molecule, halogen, salt, ions)| {
            ions.clone().into_iter().filter_map(move |ion| {
                let Ion::Monatomic { element, charge } = ion else {
                    return None;
                };
                let oxidised = (charge.get() == -1 && element != halogen)
                    .then(|| halogen_potential(element))
                    .flatten()?;
                let halide = Ion::monatomic(halogen, -1)?;
                let oxidant = halogen_potential(halogen)?;
                (oxidant > oxidised)
                    .then(|| {
                        let spectators = ions
                            .iter()
                            .filter(|&&other| other != ion && other != halide)
                            .map(|other| other.molecule());
                        generated(
                            &[halogen_molecule, salt],
                            [halide.molecule(), dihalogen(element)]
                                .into_iter()
                                .chain(spectators),
                            redox_terms(oxidant, oxidised, 1, &[halogen_molecule, salt]),
                        )
                    })
                    .flatten()
            })
        })
        .collect()
}

/// A metal that is heated in oxygen gives its oxide. The potentials are
/// for reactions in water, so this reaction has no term from them.
fn metal_and_oxygen(flask: &Flask<'_>) -> Vec<Generated> {
    let oxide = Ion::monatomic(Element::Oxygen, -2).expect("the charge is not 0");
    pairs(flask)
        .filter(|(_, other)| KNOWN.oxygen.is_same_molecule(other))
        .filter_map(|(metal_molecule, oxygen)| {
            let metal = metal_of(metal_molecule)?;
            let ion = metal.oxide_ion()?;
            generated(
                &[metal_molecule, oxygen],
                [salt(ion, oxide)],
                vec![NO_RATE_MODEL],
            )
        })
        .collect()
}

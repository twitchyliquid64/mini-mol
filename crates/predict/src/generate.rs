//! The parts that the generator rules share: the molecules that they make
//! or compare with, the ions of a salt, and the balanced reaction of a
//! generator.

use std::sync::LazyLock;

use mm_core::{CheckedMolecule, Hydrogens, MoleculeBuilder};
use mm_parse::smiles;
use mm_react::{FormulaUnit, Ion, Particle, formula_unit, particles};
use mm_rxn::{Reaction, Species};

use crate::predict::Flask;
use crate::rule::Generated;
use crate::score::Term;

/// The molecules that the generators make or compare with.
pub(crate) struct Known {
    pub(crate) hydrogen: CheckedMolecule,
    pub(crate) water: CheckedMolecule,
    pub(crate) oxygen: CheckedMolecule,
    pub(crate) nitrogen: CheckedMolecule,
    pub(crate) nitric_oxide: CheckedMolecule,
    pub(crate) carbon_dioxide: CheckedMolecule,
    pub(crate) carbon_monoxide: CheckedMolecule,
    pub(crate) sulfur_dioxide: CheckedMolecule,
    /// Nitric acid, in the two ways to write it.
    pub(crate) nitric_acid: [CheckedMolecule; 2],
}

pub(crate) static KNOWN: LazyLock<Known> = LazyLock::new(|| {
    let read = |input: &str| smiles::molecule(input).expect("each SMILES of the table is valid");
    Known {
        hydrogen: read("[H][H]"),
        water: read("O"),
        oxygen: read("O=O"),
        nitrogen: read("N#N"),
        nitric_oxide: read("[N]=O"),
        carbon_dioxide: read("O=C=O"),
        carbon_monoxide: read("[C-]#[O+]"),
        sulfur_dioxide: read("O=S=O"),
        nitric_acid: [read("O[N+](=O)[O-]"), read("ON(=O)=O")],
    }
});

/// Returns `true` if `molecule` is water.
pub(crate) fn is_water(molecule: &CheckedMolecule) -> bool {
    KNOWN.water.is_same_molecule(molecule)
}

/// Returns the ions of `molecule`, if each of its particles is an ion: the
/// molecule is a salt.
pub(crate) fn salt_ions(molecule: &CheckedMolecule) -> Option<Vec<Ion>> {
    particles(molecule).iter().map(Particle::ion).collect()
}

/// Returns `ions` with each ion one time, in the order of the first copy
/// of each.
pub(crate) fn distinct(ions: impl IntoIterator<Item = Ion>) -> Vec<Ion> {
    ions.into_iter().fold(Vec::new(), |mut kept, ion| {
        if !kept.contains(&ion) {
            kept.push(ion);
        }
        kept
    })
}

/// Returns the balanced reaction of `reactants` to `products`, with the
/// terms `terms`, or `None` if the balancer finds no coefficients
/// ([`mm_rxn::BalanceError`]).
pub(crate) fn generated(
    reactants: &[&CheckedMolecule],
    products: impl IntoIterator<Item = CheckedMolecule>,
    terms: Vec<Term>,
) -> Option<Generated> {
    let species = |molecule: CheckedMolecule| Species::unmapped(molecule);
    let reaction = Reaction::new(
        reactants
            .iter()
            .map(|&molecule| species(molecule.clone()))
            .collect(),
        Vec::new(),
        products.into_iter().map(species).collect(),
    )
    .expect("a species with no atom maps has no duplicate map")
    .balanced()
    // A generator rule gives no prediction for species with no balance.
    // The reason does not change the result.
    .ok()?;
    Some(Generated { reaction, terms })
}

/// Returns each pair of two different molecules of `flask`, in both
/// orders.
pub(crate) fn pairs<'a>(
    flask: &'a Flask<'_>,
) -> impl Iterator<Item = (&'a CheckedMolecule, &'a CheckedMolecule)> {
    flask
        .molecules
        .iter()
        .enumerate()
        .flat_map(move |(first, &a)| {
            flask
                .molecules
                .iter()
                .enumerate()
                .filter(move |(second, _)| *second != first)
                .map(move |(_, &b)| (a, b))
        })
}

/// Returns one molecule with the atoms of each of `parts`, as separate
/// components.
pub(crate) fn combined(parts: impl IntoIterator<Item = CheckedMolecule>) -> CheckedMolecule {
    let mut b = MoleculeBuilder::new();
    parts.into_iter().for_each(|part| {
        b.append(&part, |atom| Some(*atom));
    });
    b.build_checked(Hydrogens::AsStated)
        .expect("a copy of valid molecules with stated hydrogen counts is valid")
}

/// Returns one formula unit of the salt of `cation` and `anion` as one
/// molecule: the smallest numbers of the two ions that have no net charge.
pub(crate) fn salt(cation: Ion, anion: Ion) -> CheckedMolecule {
    let FormulaUnit { cations, anions } = formula_unit(cation, anion);
    combined(
        std::iter::repeat_n(cation.molecule(), usize::from(cations))
            .chain(std::iter::repeat_n(anion.molecule(), usize::from(anions))),
    )
}

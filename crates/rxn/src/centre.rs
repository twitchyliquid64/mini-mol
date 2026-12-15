//! The reaction centre: what a reaction changes. See [`ReactionCentre`].

use std::collections::BTreeMap;

use mm_core::{Aromaticity, AtomId, BondOrder, BondRef};

use crate::{MapNumber, Reaction, Species};

/// The type of a bond for the comparison of the two sides of a reaction.
///
/// A bond in an aromatic ring is [`BondType::Aromatic`] and not single or
/// double, because the two sides of a reaction can store different Kekulé
/// forms of one ring.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum BondType {
    Single,
    Double,
    Triple,
    /// A bond in a ring that is aromatic by [`Aromaticity::default`].
    Aromatic,
}

impl BondType {
    fn of(bond: BondRef<'_>) -> BondType {
        if bond.in_aromatic_ring(Aromaticity::default()) {
            return BondType::Aromatic;
        }
        match bond.order() {
            BondOrder::Single => BondType::Single,
            BondOrder::Double => BondType::Double,
            BondOrder::Triple => BondType::Triple,
        }
    }
}

/// A change to the bond between two mapped atoms.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum BondChange {
    /// The products have a bond that the reactants do not have.
    Made(BondType),
    /// The reactants have a bond that the products do not have.
    Broken(BondType),
    /// The bond has a different type in the products.
    Changed { from: BondType, to: BondType },
}

/// What a reaction changes, in terms of its atom maps.
///
/// Only an atom with the same atom map on a reactant and on a product can
/// be in the centre. A reaction with no atom maps has an empty centre.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct ReactionCentre {
    atoms: Vec<MapNumber>,
    bonds: Vec<((MapNumber, MapNumber), BondChange)>,
}

impl ReactionCentre {
    /// Returns the atom maps of the atoms that the reaction changes, in
    /// ascending order.
    ///
    /// An atom is changed if its charge, its hydrogen count or its bonds
    /// differ between the reactant and the product. Its bonds differ if a
    /// bond to a mapped atom is made, broken or changed, or if its bonds
    /// to the other atoms do not have the same elements, charges and
    /// types on the two sides.
    pub fn atoms(&self) -> &[MapNumber] {
        &self.atoms
    }

    /// Returns each changed bond between two mapped atoms: the atom maps
    /// of its two atoms, smaller first, and the change. The bonds are in
    /// ascending order of their atom maps.
    pub fn bonds(&self) -> &[((MapNumber, MapNumber), BondChange)] {
        &self.bonds
    }

    /// Returns `true` if the reaction changes no mapped atom.
    pub fn is_empty(&self) -> bool {
        self.atoms.is_empty()
    }
}

/// A neighbour of a mapped atom, for the comparison of the two sides: an
/// atom that is mapped on both sides, or the atomic number and charge of
/// any other atom.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Neighbour {
    Mapped(MapNumber),
    Other(u8, i8),
}

/// The charge, the hydrogen count and the sorted bonds of an atom.
type Environment = (i8, Option<u8>, Vec<(Neighbour, BondType)>);

/// Returns the reaction centre of `reaction`.
pub(crate) fn of(reaction: &Reaction) -> ReactionCentre {
    let pairs = reaction.correspondence();
    let on_both_sides = |map: MapNumber| pairs.binary_search_by_key(&map, |pair| pair.map).is_ok();
    let environment = |species: &Species, atom: AtomId| -> Environment {
        let atom = species.molecule().atom(atom);
        let mut bonds: Vec<(Neighbour, BondType)> = atom
            .bonds()
            .map(|(bond, other)| {
                let neighbour = match species.map(other.id()) {
                    Some(map) if on_both_sides(map) => Neighbour::Mapped(map),
                    _ => Neighbour::Other(other.element.atomic_number(), other.charge),
                };
                (neighbour, BondType::of(bond))
            })
            .collect();
        bonds.sort_unstable();
        (atom.charge, atom.hydrogens, bonds)
    };

    // The type of each bond between two atoms that are mapped on both
    // sides: in the reactants and in the products.
    let mut bonds: BTreeMap<(MapNumber, MapNumber), (Option<BondType>, Option<BondType>)> =
        BTreeMap::new();
    let mut atoms = Vec::new();
    for pair in &pairs {
        let reactant = &reaction.reactants()[pair.reactant.species];
        let product = &reaction.products()[pair.product.species];
        let before = environment(reactant, pair.reactant.atom);
        let after = environment(product, pair.product.atom);
        for (side, environment) in [(0, &before), (1, &after)] {
            for &(neighbour, bond) in &environment.2 {
                if let Neighbour::Mapped(other) = neighbour
                    && pair.map < other
                {
                    let entry = bonds.entry((pair.map, other)).or_default();
                    match side {
                        0 => entry.0 = Some(bond),
                        _ => entry.1 = Some(bond),
                    }
                }
            }
        }
        if before != after {
            atoms.push(pair.map);
        }
    }
    let bonds = bonds
        .into_iter()
        .filter_map(|(ends, types)| {
            let change = match types {
                (None, Some(made)) => BondChange::Made(made),
                (Some(broken), None) => BondChange::Broken(broken),
                (Some(from), Some(to)) if from != to => BondChange::Changed { from, to },
                _ => return None,
            };
            Some((ends, change))
        })
        .collect();
    ReactionCentre { atoms, bonds }
}

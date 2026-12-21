//! A reaction: [`Reaction`].

use mm_algo::components;
use mm_core::{AtomId, AtomMap};
use mm_parse::smiles::{self, ReactionSmiles, Smiles};
use thiserror::Error;

use crate::balance::{self, BalanceError};
use crate::centre::{self, ReactionCentre};
use crate::{Coefficient, MapNumber, Species, SpeciesError};

/// The role of a species in a reaction.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Role {
    /// A molecule that the reaction uses. Its atoms can be in the products.
    Reactant,
    /// A molecule that is present and does not give atoms to the products,
    /// such as a solvent or a catalyst.
    Agent,
    /// A molecule that the reaction makes.
    Product,
}

impl std::fmt::Display for Role {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Role::Reactant => "reactant",
            Role::Agent => "agent",
            Role::Product => "product",
        })
    }
}

/// An atom of a reaction: a role, the position of a species in that role,
/// and an atom of that species.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct ReactionAtom {
    pub role: Role,
    /// The position of the species in the list of its role.
    pub species: usize,
    pub atom: AtomId,
}

/// A reactant atom and a product atom with the same atom map.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct MappedPair {
    pub map: MapNumber,
    pub reactant: ReactionAtom,
    pub product: ReactionAtom,
}

/// The reason that a [`Reaction`] could not be made.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum ReactionError {
    #[error("two {0} atoms have the atom map {1}")]
    DuplicateMap(Role, MapNumber),
    #[error("an agent atom has the atom map {0}")]
    MappedAgent(MapNumber),
}

/// The reason that a reaction SMILES did not give a [`Reaction`].
#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum ParseError {
    #[error(transparent)]
    Smiles(#[from] smiles::Error),
    #[error(transparent)]
    Reaction(#[from] ReactionError),
}

/// A record of one reaction: the reactants, the agents and the products,
/// each a list of [`Species`].
///
/// A map number occurs at most one time in the reactants and at most one
/// time in the products. An agent atom has no atom map. The reaction does
/// not have to be balanced: an atom can have no atom map, and a map number
/// of a reactant can be absent from the products.
///
/// Each species has a stoichiometric [`Coefficient`](crate::Coefficient).
/// A reaction SMILES has no coefficients, so [`Reaction::parse`] gives each
/// species the coefficient 1, and the writers repeat a species: a species
/// with the coefficient 2 is written two times. Two equal species in one
/// role therefore state the same stoichiometry as one species with the
/// coefficient 2, and the two reactions have the same [`key`](Self::key).
/// [`Reaction::balanced`] finds the coefficients that conserve each element
/// and the charge.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Reaction {
    reactants: Vec<Species>,
    agents: Vec<Species>,
    products: Vec<Species>,
}

impl Reaction {
    /// Makes a reaction from the species of each role.
    ///
    /// # Errors
    ///
    /// Returns a [`ReactionError`] if two reactant atoms or two product
    /// atoms have the same map number, or if an agent atom has an atom map.
    pub fn new(
        reactants: Vec<Species>,
        agents: Vec<Species>,
        products: Vec<Species>,
    ) -> Result<Reaction, ReactionError> {
        let duplicate = |species: &[Species]| {
            let mut numbers: Vec<MapNumber> =
                species.iter().flat_map(Species::map_numbers).collect();
            numbers.sort_unstable();
            numbers
                .windows(2)
                .find(|pair| pair[0] == pair[1])
                .map(|pair| pair[0])
        };
        if let Some(map) = duplicate(&reactants) {
            return Err(ReactionError::DuplicateMap(Role::Reactant, map));
        }
        if let Some(map) = duplicate(&products) {
            return Err(ReactionError::DuplicateMap(Role::Product, map));
        }
        if let Some(map) = agents.iter().flat_map(Species::map_numbers).next() {
            return Err(ReactionError::MappedAgent(map));
        }
        Ok(Reaction {
            reactants,
            agents,
            products,
        })
    }

    /// Parses a reaction SMILES and makes a reaction from it.
    ///
    /// Each connected component of a part is one species. The class `:0`
    /// is not an atom map.
    ///
    /// # Errors
    ///
    /// Returns a [`ParseError`] if the input is not a valid reaction SMILES
    /// or if its atom maps are not valid for a reaction.
    pub fn parse(input: &str) -> Result<Reaction, ParseError> {
        Ok(Reaction::try_from(&smiles::parse_reaction(input)?)?)
    }

    /// Returns the reactants.
    pub fn reactants(&self) -> &[Species] {
        &self.reactants
    }

    /// Returns the agents.
    pub fn agents(&self) -> &[Species] {
        &self.agents
    }

    /// Returns the products.
    pub fn products(&self) -> &[Species] {
        &self.products
    }

    /// Returns the products, and drops the reactants and the agents.
    pub fn into_products(self) -> Vec<Species> {
        self.products
    }

    /// Returns the species that have the role `role`.
    pub fn species(&self, role: Role) -> &[Species] {
        match role {
            Role::Reactant => &self.reactants,
            Role::Agent => &self.agents,
            Role::Product => &self.products,
        }
    }

    /// Returns the reactant atom with the atom map `map`.
    pub fn reactant_atom(&self, map: MapNumber) -> Option<ReactionAtom> {
        self.atom_with(Role::Reactant, map)
    }

    /// Returns the product atom with the atom map `map`.
    pub fn product_atom(&self, map: MapNumber) -> Option<ReactionAtom> {
        self.atom_with(Role::Product, map)
    }

    fn atom_with(&self, role: Role, map: MapNumber) -> Option<ReactionAtom> {
        self.species(role)
            .iter()
            .enumerate()
            .find_map(|(species, found)| {
                found.atom_with(map).map(|atom| ReactionAtom {
                    role,
                    species,
                    atom,
                })
            })
    }

    /// Returns each pair of a reactant atom and a product atom with the
    /// same atom map, in ascending order of map number.
    pub fn correspondence(&self) -> Vec<MappedPair> {
        let mut pairs: Vec<MappedPair> = self
            .reactants
            .iter()
            .enumerate()
            .flat_map(|(species, reactant)| {
                reactant.maps().iter().filter_map(move |(atom, &map)| {
                    let map = map?;
                    Some(MappedPair {
                        map,
                        reactant: ReactionAtom {
                            role: Role::Reactant,
                            species,
                            atom,
                        },
                        product: self.product_atom(map)?,
                    })
                })
            })
            .collect();
        pairs.sort_unstable_by_key(|pair| pair.map);
        pairs
    }

    /// Returns the reaction centre: the mapped atoms that the reaction
    /// changes, and the bonds between mapped atoms that it makes, breaks or
    /// changes in order.
    pub fn centre(&self) -> ReactionCentre {
        centre::of(self)
    }

    /// Returns the reaction with its reactants and products exchanged.
    pub fn reversed(self) -> Reaction {
        Reaction {
            reactants: self.products,
            agents: self.agents,
            products: self.reactants,
        }
    }

    /// Returns `true` if the reactants and the products have the same
    /// number of atoms of each element and the same charge, with the
    /// coefficients of the species. The agents do not count.
    ///
    /// ```
    /// use mm_rxn::Reaction;
    ///
    /// assert!(Reaction::parse("C.O=O.O=O>>O=C=O.O.O")?.is_balanced());
    /// assert!(!Reaction::parse("C.O=O>>O=C=O.O")?.is_balanced());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn is_balanced(&self) -> bool {
        balance::is_balanced(&self.reactants, &self.products)
    }

    /// Returns the reaction with the smallest positive integer coefficients
    /// that conserve each element and the charge. The present coefficients
    /// are not used. The agents do not change.
    ///
    /// ```
    /// use mm_rxn::{BalanceError, Reaction};
    ///
    /// let propane = Reaction::parse("CCC.O=O>>O=C=O.O")?.balanced().unwrap();
    /// let coefficients = |species: &[mm_rxn::Species]| -> Vec<u32> {
    ///     species.iter().map(|s| s.coefficient().get()).collect()
    /// };
    /// assert_eq!(coefficients(propane.reactants()), [1, 5]);
    /// assert_eq!(coefficients(propane.products()), [3, 4]);
    /// // Carbon and oxygen do not give water.
    /// assert_eq!(
    ///     Reaction::parse("C.O=O>>O")?.balanced(),
    ///     Err(BalanceError::NoBalance)
    /// );
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// - [`BalanceError::Wildcard`] if a reactant or a product has a
    ///   wildcard atom.
    /// - [`BalanceError::NoBalance`] if no positive coefficients conserve
    ///   each element and the charge.
    /// - [`BalanceError::NotUnique`] if the conservation of each element
    ///   and of the charge does not fix the ratios of the coefficients.
    ///   Two equal species in one role have this result.
    /// - [`BalanceError::Overflow`] if a coefficient is too large.
    pub fn balanced(&self) -> Result<Reaction, BalanceError> {
        let (reactants, products) = balance::coefficients(&self.reactants, &self.products)?;
        let with = |species: &[Species], coefficients: Vec<Coefficient>| -> Vec<Species> {
            species
                .iter()
                .zip(coefficients)
                .map(|(species, coefficient)| species.clone().with_coefficient(coefficient))
                .collect()
        };
        Ok(Reaction {
            reactants: with(&self.reactants, reactants),
            agents: self.agents.clone(),
            products: with(&self.products, products),
        })
    }

    /// Returns the reaction SMILES, with the species and their atoms in
    /// their stored order.
    ///
    /// A species with a coefficient of more than 1 is written that number
    /// of times. Only the first copy has the atom maps, so that the result
    /// is a valid reaction SMILES.
    pub fn to_smiles(&self) -> String {
        self.written(|species| {
            species
                .iter()
                .flat_map(|s| repeated(s, s.to_smiles(), smiles::write(s.molecule())))
                .collect()
        })
    }

    /// Returns the canonical reaction SMILES, with atom maps.
    ///
    /// Each species is written in its canonical form. The species of each
    /// role are in the order of their canonical SMILES without atom maps.
    /// The map numbers are written as stored. Two reactions that differ
    /// only in the map numbers therefore get different strings. Use
    /// [`key`](Self::key) to compare reactions without their atom maps.
    ///
    /// A species with a coefficient of more than 1 is written that number
    /// of times. Only the first copy has the atom maps.
    pub fn to_canonical_smiles(&self) -> String {
        self.written(|species| {
            let mut written: Vec<(String, String)> = species
                .iter()
                .flat_map(|s| {
                    let plain = s.canonical_smiles();
                    repeated(s, s.to_canonical_smiles(), plain.clone())
                        .map(move |mapped| (plain.clone(), mapped))
                })
                .collect();
            // The sort is stable, so the copy with the atom maps stays
            // before the copies without them.
            written.sort_by(|a, b| a.0.cmp(&b.0));
            written.into_iter().map(|(_, mapped)| mapped).collect()
        })
    }

    /// Returns the canonical reaction SMILES without atom maps.
    ///
    /// Two reactions have the same key if and only if they have the same
    /// molecules in each role, with the same stoichiometry. A species with
    /// a coefficient of more than 1 is written that number of times. The
    /// key does not depend on the order of the species or of their atoms.
    pub fn key(&self) -> String {
        self.written(|species| {
            let mut written: Vec<String> = species
                .iter()
                .flat_map(|s| {
                    let plain = s.canonical_smiles();
                    repeated(s, plain.clone(), plain)
                })
                .collect();
            written.sort_unstable();
            written
        })
    }

    /// Joins the SMILES that `write` gives for the species of each role.
    fn written(&self, write: impl Fn(&[Species]) -> Vec<String>) -> String {
        [&self.reactants, &self.agents, &self.products]
            .map(|species| write(species).join("."))
            .join(">")
    }
}

/// Returns `first`, then `other` for each further molecule that the
/// coefficient of `species` states.
fn repeated(species: &Species, first: String, other: String) -> impl Iterator<Item = String> {
    let further = usize::try_from(species.coefficient().get() - 1)
        .expect("a coefficient fits in the address space");
    std::iter::once(first).chain(std::iter::repeat_n(other, further))
}

/// Writes the reaction SMILES of [`Reaction::to_smiles`].
impl std::fmt::Display for Reaction {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.to_smiles())
    }
}

impl TryFrom<&ReactionSmiles> for Reaction {
    type Error = ReactionError;

    fn try_from(parsed: &ReactionSmiles) -> Result<Reaction, ReactionError> {
        Reaction::new(
            species_of(parsed.reactants(), Role::Reactant)?,
            species_of(parsed.agents(), Role::Agent)?,
            species_of(parsed.products(), Role::Product)?,
        )
    }
}

/// Returns one species for each connected component of `part`.
fn species_of(part: &Smiles, role: Role) -> Result<Vec<Species>, ReactionError> {
    let molecule = part.molecule();
    components(molecule)
        .iter()
        .map(|atoms| {
            // `fragment` keeps the order of the atoms, and `atoms` is in
            // ascending order.
            let maps: AtomMap<Option<MapNumber>> = atoms
                .iter()
                .map(|&atom| part.atom_class(atom).and_then(MapNumber::new))
                .collect();
            let part = molecule.fragment(atoms);
            Species::new(part, maps).map_err(|error| match error {
                SpeciesError::DuplicateMap(map) => ReactionError::DuplicateMap(role, map),
                SpeciesError::WrongAtomCount { .. } => {
                    unreachable!("the maps are made from the atoms of the fragment")
                }
            })
        })
        .collect()
}

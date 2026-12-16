//! A reaction: [`Reaction`].

use mm_algo::{components, fragment};
use mm_core::{AtomId, AtomMap};
use mm_parse::smiles::{self, ReactionSmiles, Smiles};
use thiserror::Error;

use crate::centre::{self, ReactionCentre};
use crate::{MapNumber, Species, SpeciesError};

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
/// Two equal species in one role state a stoichiometry of two.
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

    /// Returns the reaction SMILES, with the species and their atoms in
    /// their stored order.
    pub fn to_smiles(&self) -> String {
        self.written(|species| species.iter().map(Species::to_smiles).collect())
    }

    /// Returns the canonical reaction SMILES, with atom maps.
    ///
    /// Each species is written in its canonical form. The species of each
    /// role are in the order of their canonical SMILES without atom maps.
    /// The map numbers are written as stored. Two reactions that differ
    /// only in the map numbers therefore get different strings. Use
    /// [`key`](Self::key) to compare reactions without their atom maps.
    pub fn to_canonical_smiles(&self) -> String {
        self.written(|species| {
            let mut written: Vec<(String, String)> = species
                .iter()
                .map(|s| (s.canonical_smiles(), s.to_canonical_smiles()))
                .collect();
            written.sort_unstable();
            written.into_iter().map(|(_, mapped)| mapped).collect()
        })
    }

    /// Returns the canonical reaction SMILES without atom maps.
    ///
    /// Two reactions have the same key if and only if they have the same
    /// molecules in each role. The key does not depend on the order of the
    /// species or of their atoms.
    pub fn key(&self) -> String {
        self.written(|species| {
            let mut written: Vec<String> = species.iter().map(Species::canonical_smiles).collect();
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
            let part = fragment(molecule, atoms)
                .checked()
                .expect("a fragment keeps the hydrogen counts of the SMILES");
            Species::new(part, maps).map_err(|error| match error {
                SpeciesError::DuplicateMap(map) => ReactionError::DuplicateMap(role, map),
                SpeciesError::WrongAtomCount { .. } => {
                    unreachable!("the maps are made from the atoms of the fragment")
                }
            })
        })
        .collect()
}

//! Reactions: molecules in the roles of reactant, agent and product, with
//! atom maps between the reactants and the products.
//!
//! - A [`Reaction`] is a record of one reaction. Each of its molecules is
//!   a [`Species`]: a molecule and the atom map ([`MapNumber`]) of each
//!   atom. `mm_parse::smiles::parse_reaction` reads a reaction SMILES, and
//!   [`Reaction::parse`] makes a reaction from one.
//!
//! ```
//! use mm_rxn::Reaction;
//!
//! let reaction = Reaction::parse("[CH3:1][OH:2].Br>>[CH3:1]Br.[OH2:2]")?;
//! assert_eq!(reaction.reactants().len(), 2);
//! assert_eq!(reaction.key(), "Br.CO>>CBr.O");
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! `docs/reactions.md` in the repository has the design and its decisions.

mod centre;
mod map;
mod reaction;
mod species;

pub use centre::{BondChange, BondType, ReactionCentre};
pub use map::MapNumber;
pub use reaction::{MappedPair, ParseError, Reaction, ReactionAtom, ReactionError, Role};
pub use species::{Species, SpeciesError};

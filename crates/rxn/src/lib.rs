//! Reactions: molecules in the roles of reactant, agent and product, with
//! atom maps between the reactants and the products.
//!
//! - A [`Reaction`] is a record of one reaction. Each of its molecules is
//!   a [`Species`]: a molecule, the atom map ([`MapNumber`]) of each
//!   atom and a stoichiometric [`Coefficient`].
//!   `mm_parse::smiles::parse_reaction` reads a reaction SMILES, and
//!   [`Reaction::parse`] makes a reaction from one.
//!   [`Reaction::balanced`] finds the coefficients that conserve each
//!   element and the charge.
//! - A [`ReactionQuery`] is a pattern to find in reactions.
//!   `mm_parse::smarts::parse_reaction` reads a reaction SMARTS, and
//!   [`ReactionQuery::parse`] makes a query from one. A
//!   [`ReactionTarget`] is a reaction prepared for search, and
//!   [`ReactionQuery::matches`] returns each [`ReactionMatch`]. The
//!   [`search`] module has the rules of a match.
//! - A [`Transform`] is a rule that makes products from reactant
//!   molecules. It is also written as a reaction SMARTS.
//!   [`Transform::run`] returns each [`Outcome`]: a [`Reaction`] and the
//!   atoms that the templates matched. [`Transform::run_unordered`] runs a
//!   transform on the molecules of a flask in any order. The
//!   [`transform`] module has the rules.
//! - [`delete_substructure`] and [`replace_substructure`] edit a molecule
//!   at the matches of a pattern.
//! - A [`ReactionLibrary`] is a collection of reactions with an index
//!   from each product to the reactions that make it.
//! - [`routes`] finds the ways to make a molecule from the molecules of a
//!   [`Stock`]. Each [`Route`] is a tree of reactions. The steps come from
//!   a [`StepSource`]: a [`ReactionLibrary`] or a [`TransformSet`]. Each
//!   step is a [`RouteStep`], with the label that its source gives it.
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

mod balance;
mod centre;
mod edit;
mod library;
mod map;
mod reaction;
pub mod route;
pub mod search;
mod species;
pub mod transform;

pub use balance::BalanceError;
pub use centre::{BondChange, BondType, ReactionCentre};
pub use edit::{EditError, delete_substructure, replace_substructure};
pub use library::ReactionLibrary;
pub use map::MapNumber;
pub use reaction::{MappedPair, ParseError, Reaction, ReactionAtom, ReactionError, Role};
pub use route::{
    Cost, Route, RouteOptions, RouteStep, StepCost, StepSource, Stock, TransformSet,
    TransformSetError, UnitCost, routes, routes_with_cost,
};
pub use search::{
    QueryParseError, ReactionMatch, ReactionMatches, ReactionQuery, ReactionQueryError,
    ReactionTarget, TemplateMatch,
};
pub use species::{Coefficient, Species, SpeciesError};
pub use transform::{
    CentreChange, MatchedAtom, Outcome, Outcomes, RunError, Transform, TransformError,
    TransformParseError,
};

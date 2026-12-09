//! Substructure search: finds a pattern in a molecule, as RDKit's
//! `HasSubstructMatch`, `GetSubstructMatch` and `GetSubstructMatches` do.
//!
//! - A [`Query`] is the pattern: a graph of atoms and bonds, each with an
//!   expression ([`Expr`]) over primitive tests ([`AtomPrimitive`],
//!   [`BondPrimitive`]). [`QueryBuilder`] makes one in code,
//!   `mm_parse::smarts` reads one from SMARTS, and
//!   [`Query::from_molecule`] makes one from a molecule.
//! - A [`Target`] is the molecule to search, with the properties that the
//!   primitives test. By default, the aromaticity of its atoms and bonds
//!   comes from Hückel's rule. [`Target::with_aromaticity`] sets a
//!   different rule.
//! - [`Query::matches`] returns each [`Match`]: the target atom for each
//!   query atom. [`MatchOptions`] selects whether two matches on the same
//!   atoms are both returned, and whether stereo is tested.
//!
//! ```
//! use mm_core::Element;
//! use mm_query::{AtomPrimitive, BondPrimitive, Expr, MatchOptions, QueryBuilder, Target};
//!
//! // A hydroxyl group on a carbon: [CX4][OH1].
//! let mut b = QueryBuilder::new();
//! let c = b.add_atom(Expr::And(vec![
//!     AtomPrimitive::Element(Element::Carbon).into(),
//!     AtomPrimitive::Connectivity(4).into(),
//! ]));
//! let o = b.add_atom(Expr::And(vec![
//!     AtomPrimitive::Element(Element::Oxygen).into(),
//!     AtomPrimitive::TotalHydrogens(1).into(),
//! ]));
//! b.add_bond(c, o, BondPrimitive::Single)?;
//! let alcohol = b.build();
//!
//! let glycerol = mm_parse::smiles::parse("OCC(O)CO")?.into_molecule();
//! let target = Target::new(&glycerol)?;
//! assert!(alcohol.has_match(&target));
//! assert_eq!(alcohol.matches(&target, MatchOptions::default()).count(), 3);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

mod from_molecule;
mod query;
mod search;
mod target;

pub use query::{
    AtomPrimitive, BondPrimitive, Expr, Query, QueryAtomId, QueryBondId, QueryBuilder, QueryCentre,
    QueryDoubleBond, QueryError, QueryNeighbour,
};
pub use search::{Match, MatchOptions, Matches, Stereo, Uniqueness};
pub use target::Target;

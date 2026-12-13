//! Standardisation of molecules: operations that convert the different
//! ways in which sources write one compound to one form.
//!
//! The reference for the rules and for the results is the
//! `rdMolStandardize` module of RDKit. Each operation names the RDKit
//! class that it follows.
//!
//! Every operation takes a [`Molecule`](mm_core::Molecule) and returns a
//! new one. Every operation first converts plain hydrogen atoms to
//! hydrogen counts, so the result has no plain hydrogen atoms.
//!
//! - [`disconnect_metals`], [`normalise`] and [`reionise`] are the steps
//!   of [`cleanup`], which gives the standard form.
//! - [`remove_fragments`] removes salts and solvents.
//!   [`largest_fragment`] keeps the largest fragment.
//! - [`uncharge`] neutralises the molecule where it can.
//! - [`tautomers`] lists the tautomers with their scores.
//!   [`canonical_tautomer`] selects the tautomer with the highest score.
//! - [`fragment_parent`], [`charge_parent`], [`tautomer_parent`] and
//!   [`super_parent`] combine the steps above.
//! - [`protonate`] gives the main protonation state of the molecule in
//!   water at a given pH. [`ionisable_sites`] lists the acid and base
//!   sites with their pKa values. RDKit has no such operation. The pKa
//!   values come from standard tables.
//!
//! The test `tests/rdkit.rs` compares the results with RDKit for several
//! hundred molecules.

mod charges;
mod data;
mod fragments;
mod metals;
mod normalise;
mod pipeline;
mod protonation;
mod rules;
mod score;
mod tautomers;

pub use charges::{reionise, uncharge};
pub use fragments::{FragmentChoice, FragmentSize, largest_fragment, remove_fragments};
pub use metals::disconnect_metals;
/// The pKa type is defined in `mm-algo`. It is exported here again, so
/// that the API of this crate does not change.
pub use mm_algo::Pka;
pub use normalise::normalise;
pub use pipeline::{charge_parent, cleanup, fragment_parent, super_parent, tautomer_parent};
pub use protonation::{
    IonisableKind, IonisableSite, Ph, PhOutOfRange, Protonation, SiteState, ionisable_sites,
    protonate,
};
pub use score::tautomer_score;
pub use tautomers::{TautomerSearch, Tautomers, canonical_tautomer, tautomers};

/// The options of the operations. The default of each option is the
/// default of RDKit.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct StandardiseOptions {
    /// The atoms that [`largest_fragment`] counts.
    pub fragment_size: FragmentSize,
    /// The components that [`largest_fragment`] selects from.
    pub fragment_choice: FragmentChoice,
    /// The maximum number of times that [`normalise`] starts again from
    /// its first rule. The default is 200.
    pub max_restarts: usize,
    /// The maximum number of tautomers that [`tautomers`] finds. The
    /// default is 1,000.
    pub max_tautomers: usize,
    /// The maximum number of transforms that [`tautomers`] applies. One
    /// transform that matches one tautomer counts once. The default is
    /// 1,000.
    pub max_transforms: usize,
}

impl Default for StandardiseOptions {
    fn default() -> StandardiseOptions {
        StandardiseOptions {
            fragment_size: FragmentSize::default(),
            fragment_choice: FragmentChoice::default(),
            max_restarts: 200,
            max_tautomers: 1000,
            max_transforms: 1000,
        }
    }
}

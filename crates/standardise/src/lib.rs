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

mod charges;
mod data;
mod fold;
mod fragments;
mod metals;
mod normalise;
mod pipeline;
mod rules;

pub use charges::{reionise, uncharge};
pub use fragments::{FragmentChoice, FragmentSize, largest_fragment, remove_fragments};
pub use metals::disconnect_metals;
pub use normalise::normalise;
pub use pipeline::{charge_parent, cleanup, fragment_parent};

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
}

impl Default for StandardiseOptions {
    fn default() -> StandardiseOptions {
        StandardiseOptions {
            fragment_size: FragmentSize::default(),
            fragment_choice: FragmentChoice::default(),
            max_restarts: 200,
        }
    }
}

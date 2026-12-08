//! Algorithms on [`mm_core`] molecules that are not part of the molecule
//! representation. They are in a separate crate to keep `mm-core` small.
//!
//! A [`Molecule`](mm_core::Molecule) is immutable, so an algorithm that
//! changes a molecule returns a new one.

mod charges;
mod class;
mod components;
mod fragment;
mod groups;
mod huckel;
mod neutral;
mod numbering;
mod reactivity;
mod rebuild;

pub use charges::partial_charges;
pub use class::compound_class;
pub use components::components;
pub use fragment::fragment;
pub use groups::{Degree, FunctionalGroup, GroupKind, functional_groups};
pub use huckel::{Cost, Gives, PiAtom, PiSystem, PiSystems, pi_systems};
pub use neutral::neutralise;
pub use numbering::{RingNumbering, ring_numberings};
pub use reactivity::{ReactiveSite, ReactiveSites, Role, SiteKind, reactive_sites};

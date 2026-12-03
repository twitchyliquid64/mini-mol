//! Algorithms over [`mm_core`] molecules that are not part of representing
//! one: kept out of `mm-core` so that it stays small.
//!
//! A [`Molecule`](mm_core::Molecule) never changes, so those that alter one
//! make a new one.

mod charges;
mod class;
mod fragment;
mod groups;
mod huckel;
mod neutral;
mod numbering;
mod reactivity;
mod rebuild;

pub use charges::partial_charges;
pub use class::compound_class;
pub use fragment::fragment;
pub use groups::{Degree, FunctionalGroup, GroupKind, functional_groups};
pub use huckel::{Cost, Gives, PiAtom, PiSystem, PiSystems, pi_systems};
pub use neutral::neutralise;
pub use numbering::{RingNumbering, ring_numberings};
pub use reactivity::{ReactiveSite, ReactiveSites, Role, SiteKind, reactive_sites};

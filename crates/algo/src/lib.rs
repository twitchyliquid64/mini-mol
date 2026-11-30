//! Algorithms over [`mm_core`] molecules that are not part of representing
//! one: kept out of `mm-core` so that it stays small.
//!
//! A [`Molecule`](mm_core::Molecule) never changes, so those that alter one
//! make a new one.

mod class;
mod fragment;
mod groups;
mod neutral;
mod numbering;
mod rebuild;

pub use class::compound_class;
pub use fragment::fragment;
pub use groups::{Degree, FunctionalGroup, GroupKind, functional_groups};
pub use neutral::neutralise;
pub use numbering::{RingNumbering, ring_numberings};

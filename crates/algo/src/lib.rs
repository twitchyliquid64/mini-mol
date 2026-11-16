//! Algorithms over [`mm_core`] molecules that are not part of representing
//! one: kept out of `mm-core` so that it stays small.
//!
//! A [`Molecule`](mm_core::Molecule) never changes, so each of these makes a
//! new one.

mod fragment;
mod neutral;
mod rebuild;

pub use fragment::fragment;
pub use neutral::neutralise;

//! Algorithms on [`mm_core`] molecules that are not part of the molecule
//! representation. They are in a separate crate to keep `mm-core` small.
//!
//! A [`Molecule`](mm_core::Molecule) is immutable, so an algorithm that
//! changes a molecule returns a new one.
//!
//! - [`neutralise`] removes the charges that a hydrogen accounts for.
//! - [`components`] returns the connected components. To cut a set of
//!   atoms out of a molecule, use [`Molecule::fragment`](mm_core::Molecule::fragment).
//! - [`functional_groups`] finds the functional groups of a molecule, and
//!   [`compound_class`] names the molecule by them.
//! - [`oxidation_states`] gives the formal oxidation state of each atom.
//! - [`ring_numberings`] numbers the ring systems that have a standard
//!   numbering, such as purine and indole.
//! - [`partial_charges`] calculates Gasteiger–Marsili partial charges.
//! - [`pi_systems`] calculates the π electrons of each conjugated system
//!   by Hückel's method. The crate `mm-react` uses these π systems to find
//!   the atoms that are likely nucleophiles and electrophiles.
//! - [`Pka`] is the pKa of an acid, for the crates that estimate one.
//! - [`relation`] tells whether two molecules are identical, enantiomers,
//!   diastereomers, constitutional isomers or unrelated. [`is_meso`] finds
//!   a meso compound.
//! - [`cip_labels`] gives the CIP labels (R/S, E/Z) of the stated
//!   stereocentres and double bonds.
//!
//! # Functional groups
//!
//! [`functional_groups`] finds alcohols (primary, secondary, tertiary),
//! phenols, enols, ethers, epoxides, hemiacetals and acetals, peroxides,
//! aldehydes, ketones, carboxylic acids, esters, anhydrides, acyl halides,
//! thioesters, amides, carbamates, ureas, amines, enamines, imines, oximes,
//! hydrazones, nitriles, isocyanates, azides, nitro groups, thiols,
//! sulfides, disulfides, sulfoxides, sulfones, sulfonate esters,
//! sulfonamides, halides, phosphates, boronic acids, carbon–metal bonds,
//! alkenes, alkynes and aromatic rings. If all the groups of a molecule are
//! of one kind, [`compound_class`] names the molecule by them: an alcohol,
//! a diol, a ketone, an alkane.
//!
//! The crate does not find other groups, for example carbonates, sulfonic
//! acids, sulfonyl halides, boronic esters and nitrogens in aromatic rings.
//!
//! # Tests against external values
//!
//! - [`partial_charges`] uses the method of Gasteiger and Marsili with the
//!   parameters of RDKit. It agrees with RDKit's
//!   `ComputeGasteigerCharges` to four decimal places on the test
//!   molecules.
//! - [`pi_systems`] gives the published orbital energies and Wheland
//!   localisation energies for benzene, naphthalene, anthracene,
//!   phenanthrene, biphenyl, pyrene and azulene. For molecules other than
//!   hydrocarbons, the parameters are fitted to the known order of
//!   reactivity. They do not come from a publication.
//! - [`pi_systems`] cannot calculate a π system with more than 256
//!   orbitals. The cost of such a system is [`Cost::TooLarge`]. This is
//!   different from [`Cost::NotPossible`], which is the cost of a bond that
//!   cannot form.

mod charges;
mod cip;
mod class;
mod components;
mod groups;
mod huckel;
mod isomers;
mod neutral;
mod numbering;
mod oxidation;
mod pka;

pub use charges::partial_charges;
pub use cip::{CentreLabel, CipLabels, DoubleBondLabel, cip_labels};
pub use class::compound_class;
pub use components::components;
pub use groups::{Degree, FunctionalGroup, GroupKind, functional_groups};
pub use huckel::{Cost, Gives, PiAtom, PiSystem, PiSystems, pi_systems};
pub use isomers::{Relation, is_meso, relation};
pub use neutral::neutralise;
pub use numbering::{RingNumbering, ring_numberings};
pub use oxidation::oxidation_states;
pub use pka::Pka;

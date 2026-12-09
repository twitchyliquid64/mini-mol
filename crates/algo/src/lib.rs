//! Algorithms on [`mm_core`] molecules that are not part of the molecule
//! representation. They are in a separate crate to keep `mm-core` small.
//!
//! A [`Molecule`](mm_core::Molecule) is immutable, so an algorithm that
//! changes a molecule returns a new one.
//!
//! - [`neutralise`] removes the charges that a hydrogen accounts for.
//! - [`fragment`] cuts a set of atoms out of a molecule. [`components`]
//!   returns the connected components.
//! - [`functional_groups`] finds the functional groups of a molecule, and
//!   [`compound_class`] names the molecule by them.
//! - [`ring_numberings`] numbers the ring systems that have a standard
//!   numbering, such as purine and indole.
//! - [`partial_charges`] calculates Gasteiger–Marsili partial charges.
//! - [`pi_systems`] calculates the π electrons of each conjugated system
//!   by Hückel's method.
//! - [`reactive_sites`] finds the atoms that are likely nucleophiles and
//!   electrophiles.
//! - [`cip_labels`] gives the CIP labels (R/S, E/Z) of the stated
//!   stereocentres and double bonds.
//!
//! # Functional groups
//!
//! [`functional_groups`] finds alcohols (primary, secondary, tertiary),
//! phenols, enols, ethers, hemiacetals and acetals, aldehydes, ketones,
//! carboxylic acids, esters, amides, amines, nitriles, nitro groups,
//! thiols, sulfides, disulfides, halides, phosphates, alkenes, alkynes and
//! aromatic rings. If all the groups of a molecule are of one kind,
//! [`compound_class`] names the molecule by them: an alcohol, a diol, a
//! ketone, an alkane.
//!
//! The crate does not find other groups, for example ureas, carbamates,
//! anhydrides, acyl halides, sulfonates and nitrogens in aromatic rings.
//!
//! # Nucleophiles and electrophiles
//!
//! [`reactive_sites`] lists the atoms that are likely to donate an
//! electron pair to a new bond (nucleophiles) and the atoms that are
//! likely to accept one (electrophiles). Each site has a kind and a score
//! from 0 to 1. Nucleophiles and electrophiles are in two separate lists,
//! because their scores use different scales.
//!
//! Rules find the sites. Three methods give the scores:
//!
//! - **A lone pair.** The score depends on the element and the charge. A
//!   π system next to the atom lowers the score. The order is: amine,
//!   then aniline, then the oxygen of an amide, then the nitrogen of an
//!   amide.
//! - **A carbon in a π system.** The score comes from the localisation
//!   energy that [`pi_systems`] calculates. This is the energy that the
//!   system loses when the carbon leaves it to form the new bond. It
//!   measures the stability of the intermediate. The method puts an
//!   electrophile on the less substituted carbon of propene, on positions
//!   2 and 4 of anisole and on position 3 of indole. It puts a nucleophile
//!   on the carbon of a C=O (acyl chloride, then aldehyde, ketone, ester
//!   and amide), on the far carbon of an enone or an acrylamide, and on
//!   the carbon that carries the halogen in 4-fluoronitrobenzene.
//! - **A carbon with a leaving group.** The score depends on the leaving
//!   group and on the steric hindrance at the carbon. The same method
//!   scores the carbons of an epoxide and the sulfur of a sulfonyl halide
//!   or a disulfide.
//!
//! Two parts are tested against external values:
//!
//! - [`partial_charges`] uses the method of Gasteiger and Marsili with the
//!   parameters of RDKit. It agrees with RDKit's
//!   `ComputeGasteigerCharges` to four decimal places on the test
//!   molecules.
//! - [`pi_systems`] gives the published orbital energies and Wheland
//!   localisation energies for benzene, naphthalene, anthracene,
//!   phenanthrene, biphenyl, pyrene and azulene. For molecules other than
//!   hydrocarbons, the parameters are fitted to the known order of
//!   reactivity. They do not come from a publication. The same applies to
//!   the scores.
//!
//! The score is not a reaction rate. The method does not include the
//! solvent, the other reactant or its size, or hard and soft acid–base
//! effects. Known errors and gaps:
//!
//! - Benzofuran and benzothiophene get an electrophile at position 3. The
//!   real site is position 2.
//! - Halogens on a benzene ring are weakly activating in the model,
//!   because the model does not include their σ-inductive effect on the
//!   ring.
//! - The method does not handle acidic hydrogens, metals and the atoms
//!   bonded to them, radicals, or pericyclic reactions.
//! - The method cannot score the carbons of a π system with more than 256
//!   orbitals. Their atoms are in
//!   [`ReactiveSites::unscored`], and their cost is
//!   [`Cost::TooLarge`]. This is different from [`Cost::NotPossible`],
//!   which is the cost of a bond that cannot form.

mod charges;
mod cip;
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
pub use cip::{CentreLabel, CipLabels, DoubleBondLabel, cip_labels};
pub use class::compound_class;
pub use components::components;
pub use fragment::fragment;
pub use groups::{Degree, FunctionalGroup, GroupKind, functional_groups};
pub use huckel::{Cost, Gives, PiAtom, PiSystem, PiSystems, pi_systems};
pub use neutral::neutralise;
pub use numbering::{RingNumbering, ring_numberings};
pub use reactivity::{ReactiveSite, ReactiveSites, Role, SiteKind, reactive_sites};

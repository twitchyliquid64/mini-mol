//! Molecular simulation: the potential energy of a conformation, energy
//! minimisation and molecular dynamics.
//!
//! - A [`Potential`] calculates an energy from the positions of the
//!   atoms, and the force on each atom.
//! - [`Uff`] is a potential: the Universal Force Field, which has
//!   parameters for every element. [`Uff::assign`] calculates the
//!   parameters for a molecule, or returns the atoms that have none.
//! - [`PointCharges`] holds a partial charge on each atom and calculates
//!   the electric field of the charges around the molecule.
//! - A [`PairTerm`] is an energy between two atoms that depends on their
//!   distance: [`LennardJones`], or [`Coulomb`] for the electrostatic
//!   energy between point charges. A [`Neighbours`] selects the pairs:
//!   [`FixedPairs`], or a [`VerletList`] that has the pairs within a
//!   [`Cutoff`] and updates as the atoms move. A [`NonBonded`] is the
//!   potential that sums a pair term over a neighbour list.
//! - A tuple of two potentials is a potential: their sum.
//! - A [`System`] holds the positions of the atoms, and the energy and
//!   the forces at those positions.
//! - [`minimise`] moves the atoms to the nearest local energy minimum.
//!   A [`Minimisation`] does the same one step at a time. A
//!   [`Minimiser`] is the method: [`Fire`] or [`SteepestDescent`].
//! - A [`Simulation`] runs molecular dynamics. An [`Integrator`] is the
//!   method: [`VelocityVerlet`], which conserves the energy, or
//!   [`Langevin`], which keeps the temperature.
//!
//! Energies are in kcal/mol, distances in ångströms, times in
//! femtoseconds and temperatures in kelvin.
//!
//! # Which molecules can be simulated
//!
//! A force field needs a position for every hydrogen, so [`Uff::assign`]
//! takes an [`AllAtom`](mm_space::AllAtom): a conformer in which every
//! hydrogen is guaranteed to be explicit. A conformer made from SMILES
//! or read from a crystal structure usually has implicit hydrogens.
//! [`add_hydrogens`](mm_space::add_hydrogens) converts it.
//!
//! ```
//! use mm_sim::{Limits, Potential, Simulation, Uff, minimise};
//! use mm_space::{Conformer, Point3, Positions, add_hydrogens};
//!
//! // Ethanol, with positions for its three heavy atoms.
//! let ethanol = mm_parse::smiles::molecule("CCO").unwrap();
//! let points = [[-1.27, 0.25, 0.0], [0.0, -0.57, 0.0], [1.14, 0.29, 0.0]];
//! let positions = Positions::from_points(points.map(Point3::from)).unwrap();
//! let conformer = Conformer::new(&ethanol, &positions).unwrap();
//!
//! // Add the six hydrogens as atoms and assign parameters to all nine.
//! let ethanol = add_hydrogens(conformer).unwrap();
//! let mut uff = Uff::assign(ethanol.all_atom()).unwrap();
//! assert_eq!(uff.types().values()[..3], ["C_3", "C_3", "O_3"]);
//!
//! // Minimise until the force on every atom is below the limit.
//! // UFF cannot fail: its error type is `Infallible`.
//! let Ok(rough) = uff.energy(ethanol.positions().as_slice());
//! let settled = minimise(&mut uff, ethanol.positions(), Limits::default()).unwrap();
//! assert!(settled.converged && settled.energy < rough);
//!
//! // Run dynamics from 300 K for 100 fs.
//! let start = ethanol.all_atom().with_positions(&settled.positions).unwrap();
//! let mut simulation = Simulation::new(&mut uff, start).unwrap();
//! simulation.heat(300.0, 42);
//! let energy = simulation.total_energy();
//! simulation.run(200, 0.5).unwrap();
//! assert!((simulation.total_energy() - energy).abs() < 0.1);
//!
//! // The positions are finite and still make a conformer of ethanol.
//! let now = simulation.positions().unwrap();
//! assert!(Conformer::new(ethanol.molecule(), &now).is_ok());
//! ```
//!
//! # How results are validated
//!
//! A [`Conformer`](mm_space::Conformer) is immutable, and a simulation
//! does not modify one. A simulation operates on plain slices of points
//! and returns [`Positions`](mm_space::Positions). The constructor of
//! `Positions` returns an error if a coordinate is not finite.
//! [`Conformer::new`](mm_space::Conformer::new) returns an error if the
//! positions no longer agree with the stereochemistry of the molecule.
//! An integration step that diverges, or a stereocentre that inverts,
//! therefore causes an error at one of these conversions. It cannot
//! produce an incorrect molecule that later code uses.
//!
//! # Limitations
//!
//! The crate does not have:
//!
//! - Polarisable charges, or charges that the force field was fitted
//!   with. [`Uff`] has no electrostatic term, and [`Coulomb`] adds fixed
//!   charges to it.
//! - Periodic boundary conditions, bond constraints, or solvent.

mod charges;
mod dynamics;
mod minimise;
mod neighbours;
mod nonbonded;
mod potential;
mod system;
pub mod uff;

pub use charges::{COULOMB, Coulomb, PointCharges};
pub use dynamics::{Dynamics, Integrator, Langevin, Simulation, VelocityVerlet};
pub use minimise::{
    Fire, Limits, Minimisation, MinimiseError, Minimised, Minimiser, SteepestDescent, minimise,
    minimise_with,
};
pub use neighbours::{
    Contacts, Cutoff, Exclusions, FixedPairs, InvalidCutoff, Neighbours, VerletList,
};
pub use nonbonded::{LennardJones, NonBonded, PairTerm};
pub use potential::Potential;
pub use system::System;
pub use uff::{Bonded, Energy, Uff, Unparameterised};

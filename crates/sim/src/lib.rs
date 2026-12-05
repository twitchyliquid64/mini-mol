//! Simulation: the energy of a molecule's shape, and what follows from
//! it.
//!
//! - A [`Potential`] is an energy that depends on where atoms are, and
//!   the forces it puts on them.
//! - [`Uff`] is one: the Universal Force Field, which has parameters for
//!   every element. [`Uff::assign`] works them out for a molecule, or
//!   says which atoms it has none for.
//! - [`PointCharges`] is a charge on each atom and the electric field
//!   they make around the molecule, and [`Coulomb`] the energy they
//!   have from each other: a potential to add to [`Uff`]'s.
//! - [`minimise`] moves atoms downhill to the nearest shape of lowest
//!   energy.
//! - A [`Simulation`] sets them moving, by velocity Verlet.
//!
//! Energies are in kcal/mol, distances in ångströms, times in
//! femtoseconds and temperatures in kelvin.
//!
//! # Which molecules can be simulated
//!
//! A force field needs a place for every hydrogen, so [`Uff::assign`]
//! takes an [`AllAtom`](mm_space::AllAtom): a conformer known to have
//! each hydrogen as an atom. One made from SMILES or read from a crystal
//! structure does not, and [`add_hydrogens`](mm_space::add_hydrogens)
//! makes one that does.
//!
//! ```
//! use mm_sim::{Limits, Potential, Simulation, Uff, minimise};
//! use mm_space::{Conformer, Point3, Positions, add_hydrogens};
//!
//! // Ethanol, its three heavy atoms placed by hand.
//! let ethanol = mm_parse::smiles::parse("CCO").unwrap().into_molecule();
//! let points = [[-1.27, 0.25, 0.0], [0.0, -0.57, 0.0], [1.14, 0.29, 0.0]];
//! let positions = Positions::from_points(points.map(Point3::from)).unwrap();
//! let conformer = Conformer::new(&ethanol, &positions).unwrap();
//!
//! // Its six hydrogens made atoms, and parameters for all nine.
//! let ethanol = add_hydrogens(conformer).unwrap();
//! let uff = Uff::assign(ethanol.all_atom()).unwrap();
//! assert_eq!(uff.types().values()[..3], ["C_3", "C_3", "O_3"]);
//!
//! // Downhill to a shape with no force left on any atom.
//! let rough = uff.energy(ethanol.positions.as_slice());
//! let settled = minimise(&uff, &ethanol.positions, Limits::default()).unwrap();
//! assert!(settled.converged && settled.energy < rough);
//!
//! // Set moving at room temperature for a tenth of a picosecond.
//! let start = Conformer::new(&ethanol.molecule, &settled.positions).unwrap();
//! let mut simulation = Simulation::new(&uff, mm_space::AllAtom::new(start).unwrap());
//! simulation.heat(300.0, 42);
//! let energy = simulation.total_energy();
//! simulation.run(200, 0.5);
//! assert!((simulation.total_energy() - energy).abs() < 0.1);
//!
//! // The atoms are checked as they come back: still ethanol.
//! let now = simulation.positions().unwrap();
//! assert!(Conformer::new(&ethanol.molecule, &now).is_ok());
//! ```
//!
//! # Where the promises are kept
//!
//! A [`Conformer`](mm_space::Conformer) cannot be changed, and a
//! simulation does not try to. It works on plain arrays of points, and
//! hands back [`Positions`](mm_space::Positions), which are finite or
//! are not made, and which make a conformer only if they still show the
//! stereo the molecule states. A step that blows up, or a centre knocked
//! into its other hand, is an error at that point and not a wrong
//! molecule carried on with.
//!
//! # What is not here
//!
//! Charges that change as the atoms move, or that the force field was
//! fitted with: [`Uff`] has no electrostatic term of its own, and
//! [`Coulomb`] is fixed charges beside it. A thermostat: a
//! [`Simulation`] keeps its energy, not its temperature. Periodic
//! boundaries, constraints on bonds, and solvent. A neighbour list that
//! keeps up with the atoms: see [`Contacts`].

mod charges;
mod contacts;
mod dynamics;
mod minimise;
mod potential;
pub mod uff;

pub use charges::{COULOMB, Coulomb, PointCharges};
pub use dynamics::Simulation;
pub use minimise::{Limits, Minimised, minimise};
pub use potential::Potential;
pub use uff::{Contacts, Energy, Uff, Unparameterised};

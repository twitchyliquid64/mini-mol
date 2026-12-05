//! Quantum mechanics, as a demonstration: the energy of a molecule's
//! electrons worked out from where its nuclei are and how many electrons
//! it has, and from nothing fitted to molecules.
//!
//! [`hartree_fock`] is all there is: the restricted Hartree–Fock method
//! in the smallest basis in common use, STO-3G. It gives a
//! [`HartreeFock`]: the energy, the orbitals' energies, and the charge,
//! dipole and electrostatic potential the electrons make.
//!
//! Like a force field it needs every hydrogen as an atom with a place,
//! so it takes an [`AllAtom`](mm_space::AllAtom). Unlike one it does not
//! look at the bonds.
//!
//! ```
//! use mm_qm::{DEBYE, Limits, hartree_fock};
//! use mm_space::{Conformer, Point3, Positions, add_hydrogens};
//!
//! // Water: an oxygen, and its two hydrogens placed for it.
//! let water = mm_parse::smiles::parse("O").unwrap().into_molecule();
//! let positions = Positions::new(&water, |_| Point3::ORIGIN).unwrap();
//! let water = add_hydrogens(Conformer::new(&water, &positions).unwrap()).unwrap();
//!
//! let found = hartree_fock(water.all_atom(), Limits::default()).unwrap();
//! assert!(found.converged);
//! assert!((found.energy - -74.96).abs() < 0.01);
//! // Ten electrons in five orbitals, and two orbitals left empty.
//! assert_eq!((found.occupied, found.orbital_energies.len()), (5, 7));
//!
//! // The oxygen has drawn electrons from the hydrogens.
//! let charges = found.mulliken_charges();
//! let [oxygen, hydrogen, _] = charges.values() else { panic!() };
//! assert!(*oxygen < -0.3 && *hydrogen > 0.15);
//! let dipole = found.dipole().length() * DEBYE;
//! assert!((dipole - 1.7).abs() < 0.1);
//! ```
//!
//! # Units
//!
//! Places are in ångströms, as everywhere in these crates. Energies are
//! in hartree, the unit the method is written in: [`HARTREE`] is one in
//! kcal/mol, the unit `mm-sim` uses. Inside, lengths are in bohr, and
//! [`BOHR`] is one in ångströms.
//!
//! # What to expect of the numbers
//!
//! The energy is the Hartree–Fock energy in this basis to nine places
//! or so, the same as any other program's. It is not the molecule's
//! energy: the basis is small, and Hartree–Fock leaves out how electrons
//! keep out of each other's way. Differences in energy between shapes
//! of one molecule are rough, and charges and dipoles are fair.
//!
//! # What is not here
//!
//! Molecules with unpaired electrons. Elements after argon. Larger
//! basis sets, and anything beyond Hartree–Fock. Forces on the nuclei,
//! so nothing here can be handed to `mm-sim` to minimise.

mod basis;
mod integrals;
mod matrix;
mod scf;

pub use scf::{HartreeFock, Limits, NotComputed, hartree_fock};

/// One bohr, the atomic unit of length, in ångströms.
pub const BOHR: f64 = 0.529_177_210_544;

/// One hartree, the atomic unit of energy, in kcal/mol.
pub const HARTREE: f64 = 627.509_474_063;

/// A dipole of one elementary charge times one ångström, in debye.
pub const DEBYE: f64 = 4.803_204_27;

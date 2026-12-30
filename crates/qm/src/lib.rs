//! A demonstration implementation of ab initio quantum chemistry.
//!
//! [`calculate`] runs a Hartree–Fock calculation. The input is a
//! [`System`]: the positions of the nuclei, the number of electrons and the
//! spin multiplicity. The method uses no parameters fitted to molecules.
//! [`HfOptions`] selects how to calculate: the basis set, the method, the
//! correlation method and the convergence limits. The default is the
//! STO-3G minimal basis set.
//!
//! The result is a [`Calculated`]. [`Calculated::energy`] is the total
//! energy, with the correlation energy if the options ask for a
//! correlation method. Its
//! [`HartreeFock`] has the orbitals. Their methods return Mulliken charges,
//! the dipole moment and the electrostatic potential. A calculation that
//! does not converge returns [`CalculationError::NotConverged`], so each
//! result that a calculation returns is converged.
//!
//! # Spin
//!
//! A [`System`] has a spin [`Multiplicity`]. A singlet uses restricted
//! Hartree–Fock by default: two electrons in each orbital. Every other
//! multiplicity uses unrestricted Hartree–Fock: the alpha and beta
//! electrons have separate [`Orbitals`]. [`System::with_multiplicity`]
//! selects the multiplicity. The default multiplicity is the lowest: a
//! singlet for an even number of electrons and a doublet for an odd number,
//! such as a radical. For an unrestricted result,
//! [`HartreeFock::spin_density_at`] shows where the unpaired electrons are,
//! and [`HartreeFock::spin_squared`] shows how much the result mixes in
//! states of higher spin.
//!
//! [`MethodChoice::Unrestricted`] in [`HfOptions::method`] selects the
//! unrestricted method for a singlet. Use it when a bond breaks into two radicals, such as H₂ into two
//! hydrogen atoms. The restricted method keeps the two electrons of the
//! bond in one orbital, so its energy for a stretched bond is much too
//! high. The unrestricted method lets the two electrons separate onto the
//! two atoms (a broken-symmetry solution). Near the equilibrium bond
//! length, its result is the same as the restricted result. For a
//! stretched bond, its ⟨S²⟩ is near 1, because the result mixes the
//! singlet and the triplet. One start of the iteration mixes the highest
//! occupied orbital (HOMO) and the lowest unoccupied orbital (LUMO). If the
//! orbitals of the bond are not the HOMO and the LUMO, as for HF stretched
//! to 2.5 Å, the stability analysis of the result finds the rotation of
//! the orbitals that separates the electrons.
//!
//! The calculation needs a position for every hydrogen, so [`System::new`]
//! takes an [`AllAtom`](mm_space::AllAtom). It does not use the bonds of
//! the molecule.
//!
//! ```
//! use mm_qm::{E_ANGSTROM_IN_DEBYE, HfOptions, Spin, System, calculate};
//! use mm_space::{Conformer, Point3, Positions, add_hydrogens};
//!
//! // Water: one oxygen atom. `add_hydrogens` adds the two hydrogens.
//! let water = mm_parse::smiles::molecule("O").unwrap();
//! let positions = Positions::new(&water, |_| Point3::ORIGIN).unwrap();
//! let water = add_hydrogens(Conformer::new(&water, &positions).unwrap()).unwrap();
//!
//! let system = System::new(water.all_atom()).unwrap();
//! let calculated = calculate(system, &HfOptions::default()).unwrap();
//! assert!((calculated.energy() - -74.96).abs() < 0.01);
//! let found = calculated.hartree_fock;
//! // Ten electrons occupy five of the seven orbitals.
//! let orbitals = found.orbitals(Spin::Alpha);
//! assert_eq!((orbitals.occupied, orbitals.energies.len()), (5, 7));
//!
//! // The oxygen is negative and the hydrogens are positive.
//! let charges = found.mulliken_charges();
//! let [oxygen, hydrogen, _] = charges.values() else { panic!() };
//! assert!(*oxygen < -0.3 && *hydrogen > 0.15);
//! let dipole = found.dipole().length() * E_ANGSTROM_IN_DEBYE;
//! assert!((dipole - 1.7).abs() < 0.1);
//! ```
//!
//! # Units
//!
//! Positions are in ångströms, as in the other crates. Energies are in
//! hartree. Multiply by [`HARTREE_IN_KCAL_PER_MOL`] to convert to kcal/mol,
//! the unit that `mm-sim` uses. Internally, lengths are in bohr.
//! [`BOHR_IN_ANGSTROM`] is one bohr in ångströms. The positions of
//! [`Nucleus::at_bohr`] and of the [`Integrals`] are in bohr.
//! [`System::positions`] returns the positions in ångströms.
//!
//! # Basis sets
//!
//! A [`BasisSet`] gives the [shells](Shell) of each element. The crate
//! includes these basis sets, in ascending order of size:
//!
//! - [`Sto3g`]: STO-3G, the smallest and fastest.
//! - [`BasisTable::pople_6_31g`]: 6-31G, with two functions for each
//!   valence orbital.
//! - [`BasisTable::pople_6_31g_star`]: 6-31G*, which adds d functions.
//! - [`BasisTable::cc_pvdz`]: cc-pVDZ, which also adds p functions to
//!   hydrogen.
//! - [`BasisTable::def2_tzvp`]: def2-TZVP, with three functions for each
//!   valence orbital, and d and f functions.
//! - [`BasisTable::cc_pvtz`]: cc-pVTZ, with three functions for each
//!   valence orbital, and d and f functions. Hydrogen has d functions.
//!
//! [`IncludedBasis`] names each of these basis sets, to select one by
//! name. [`HfOptions::basis`] is a [`Basis`]: an [`IncludedBasis`] or any
//! other basis set.
//!
//! [`BasisTable::parse`] reads any other basis set from text in the NWChem
//! format. To define a basis set in code, implement [`BasisSet`]. Give
//! such a basis set to [`HfOptions::basis`] with [`Basis::custom`].
//!
//! The [`Form`] of a basis set is Cartesian or spherical. A Cartesian d
//! shell has six functions, and a spherical d shell has five. Each basis
//! set is defined with one form, and the crate uses that form. 6-31G* is
//! Cartesian. cc-pVDZ, cc-pVTZ and def2-TZVP are spherical.
//!
//! # A series of calculations
//!
//! [`Calculation::run_from`] starts the iteration from the density of an
//! earlier result. Use it when the nuclei move by small amounts between
//! calculations, as in a scan along a bond. [`System::with_positions`]
//! moves the nuclei. The iteration takes fewer rounds, and the result
//! stays on the same solution as the earlier result.
//!
//! # Forces, minimisation and dynamics
//!
//! [`HartreeFock::gradient`] returns the analytic gradient of the energy:
//! its derivative with respect to the position of each nucleus, in hartree
//! for each bohr. It exists for integrals that implement
//! [`GradientIntegrals`], as [`GaussianIntegrals`] does. On one processor
//! the gradient takes about three times as long as the calculation of the
//! energy. The gradient and the two-electron integrals of the energy use
//! all available processors.
//!
//! With the `sim` feature, `HartreeFockPotential` is a `Potential` of
//! `mm-sim`: the Hartree–Fock energy in kcal/mol and the forces in
//! kcal/mol/Å. `mm-sim` can then minimise the energy or run molecular
//! dynamics with it. The forces are the analytic gradient. If the options
//! ask for a correlation method, the forces are finite differences of the
//! energy, which take 6N + 1 calculations of the energy for N atoms. That
//! is practical only for molecules of a few atoms, in a small basis set.
//!
//! # Density and orbitals
//!
//! [`HartreeFock::density_at`] returns the electron density at a point and
//! [`HartreeFock::orbital_at`] returns the value of one orbital. To
//! calculate them on a [`Lattice`](mm_space::Lattice) of points, use
//! [`sample`](mm_space::sample) or [`Volume::of`](mm_space::Volume::of).
//! [`write_cube`] writes the values to a cube file, which molecule viewers
//! display as a surface. [`isosurface`](mm_space::isosurface) makes a
//! triangle mesh of that surface.
//!
//! # Correlation
//!
//! [`Correlation::Mp2`] in [`HfOptions::correlation`] adds the correlation energy of second-order
//! Møller–Plesset perturbation theory (MP2), for the restricted and the
//! unrestricted method. [`HartreeFock::mp2`] calculates it for an existing
//! result. [`Core::Frozen`] leaves the core electrons out.
//! [`Mp2`] also gives the parts of the energy from electrons of the same
//! spin and of opposite spins, and the energy of SCS-MP2.
//!
//! [`Correlation::CoupledCluster`] selects the coupled-cluster method with
//! single and double excitations (CCSD). With [`Triples::Perturbative`] it
//! adds the perturbative triples correction, which gives CCSD(T).
//! [`HartreeFock::coupled_cluster`] calculates it for an existing result.
//! CCSD(T) is the usual reference method for the energy of a molecule that
//! one Hartree–Fock wave function describes well. [`CoupledCluster`] has
//! the energies and the T1 diagnostic, which shows if this condition
//! holds. An iteration solves the CCSD equations. If it does not converge,
//! the calculation returns [`CalculationError::ClusterNotConverged`].
//!
//! A restricted result uses the closed-shell form of the equations. With
//! the frozen core, CCSD(T) of benzene in cc-pVDZ (114 basis functions)
//! takes about 8 seconds on 18 processors. An unrestricted result uses the
//! spin-orbital form, which takes much more time and 16 times the memory.
//! It is practical for about 50 basis functions.
//!
//! # Parts that you can replace
//!
//! Each of these parts is a trait:
//!
//! - [`BasisSet`]: the shells of each element.
//! - [`Integrals`] and [`Repulsion`]: the integrals over the basis
//!   functions. [`GaussianIntegrals`] is the implementation for Gaussian
//!   functions. [`Calculation::with`] takes any implementation.
//!   [`GradientIntegrals`] adds the derivatives of the integrals. An
//!   implementation without it has no [`HartreeFock::gradient`].
//! - [`Samples`](mm_space::Samples): the destination of the values of a
//!   field on a lattice. [`Volume`](mm_space::Volume) keeps the values in
//!   memory and [`CubeFile`] writes them to a file.
//!
//! # Accuracy
//!
//! The energy agrees with other programs to about nine decimal places for
//! the same method and basis set. It is not an accurate energy of the
//! molecule: the basis sets are small, and Hartree–Fock does not include
//! electron correlation. MP2 adds an approximate correlation energy, and
//! CCSD(T) adds a more accurate one. The energies of MP2, CCSD and the
//! triples correction agree with PySCF within 10⁻⁷ hartree.
//! Energy differences between conformations of one molecule are
//! approximate. Charges and dipole moments are moderately accurate.
//!
//! # Limitations
//!
//! - The crate has no restricted open-shell method (ROHF). The
//!   unrestricted method for a singlet with a stretched bond mixes in the
//!   triplet, and Hartree–Fock does not include electron correlation.
//!   Bond energies are therefore too small.
//! - The included basis sets cover hydrogen to argon only.
//! - Basis functions are Gaussians with an angular momentum of at most
//!   [`HIGHEST_ANGULAR_MOMENTUM`].
//! - The integrals over spherical functions are calculated over the
//!   Cartesian functions and then transformed. A spherical basis set
//!   therefore takes the time and memory of its Cartesian form.
//! - The time of MP2 increases as the fifth power of the size of the
//!   molecule, that of CCSD as the sixth power and that of the triples
//!   correction as the seventh power.
//! - The coupled-cluster method keeps the integrals over four empty
//!   orbitals in memory: V⁴ numbers for V empty orbitals. This is 600 MB
//!   for benzene in cc-pVDZ.
//! - The coupled-cluster method for an unrestricted result does not use
//!   the zeros of the spin-orbital tensors.
//! - The crate has no analytic gradient of a correlation energy, and no
//!   second derivatives of any energy. The forces of
//!   `HartreeFockPotential` with a correlation method are finite
//!   differences.

mod basis;
mod calculation;
mod cc;
mod correlation;
mod cube;
mod diis;
mod gaussian;
mod integrals;
mod matrix;
mod mcmurchie_davidson;
mod mp2;
#[cfg(feature = "sim")]
mod potential;
mod quartets;
mod scf;
mod spherical;
mod stability;
mod system;
mod tensor;

pub use basis::{
    BasisSet, BasisTable, Form, HIGHEST_ANGULAR_MOMENTUM, IncludedBasis, InvalidShell,
    InvalidTable, Primitive, Shell, Sto3g,
};
pub use calculation::{Basis, Calculated, Calculation, CalculationError, HfOptions, calculate};
pub use cc::{CcLimits, CcNotConverged, CcOptions, CoupledCluster, Triples};
pub use correlation::{Core, Correlation, CorrelationEnergy};
pub use cube::{CubeFile, write_cube};
pub use gaussian::{GaussianIntegrals, StoredRepulsion};
pub use integrals::{GradientIntegrals, Integrals, OrbitalIntegrals, Repulsion};
pub use matrix::Matrix;
pub use mp2::Mp2;
#[cfg(feature = "sim")]
pub use potential::{FailureReason, Forces, HartreeFockPotential, PotentialFailure};
pub use scf::{
    HartreeFock, MIN_OVERLAP_EIGENVALUE, Method, MethodChoice, NotComputed, Orbitals, ScfLimits,
    Spin,
};
pub use system::{Multiplicity, Nucleus, System};

/// One bohr, the atomic unit of length, in ångströms.
pub const BOHR_IN_ANGSTROM: f64 = 0.529_177_210_544;

/// One hartree, the atomic unit of energy, in kcal/mol.
pub const HARTREE_IN_KCAL_PER_MOL: f64 = 627.509_474_063;

/// The dipole moment of one elementary charge times one ångström, in debye.
pub const E_ANGSTROM_IN_DEBYE: f64 = 4.803_204_27;

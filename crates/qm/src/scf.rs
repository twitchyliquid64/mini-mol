//! The self-consistent field (SCF) procedure of restricted Hartree–Fock.
//!
//! Each orbital is the lowest-energy state of one electron in the field of
//! the nuclei and of the electrons in the occupied orbitals. The procedure
//! iterates until the orbitals and the field agree.

use mm_core::{AtomId, AtomMap};
use mm_space::{AllAtom, Point3, Vec3};
use thiserror::Error;

use crate::BOHR;
use crate::basis::{BasisSet, Sto3g};
use crate::gaussian::GaussianIntegrals;
use crate::integrals::{Integrals, Repulsion};
use crate::matrix::{Matrix, solve};
use crate::system::{System, distance};

/// Convergence limits for the SCF iteration.
///
/// The iteration stops when both [`energy`](Self::energy) and
/// [`residual`](Self::residual) are satisfied, or after
/// [`rounds`](Self::rounds) iterations.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Limits {
    /// The largest energy change between two iterations, in hartree.
    pub energy: f64,
    /// The largest element of the commutator of the Fock and density
    /// matrices. The commutator is zero when the orbitals are
    /// self-consistent.
    pub residual: f64,
    /// The maximum number of iterations.
    pub rounds: usize,
}

impl Default for Limits {
    /// Returns an energy change below 10⁻⁹ hartree, a residual below 10⁻⁶, and at
    /// most 100 iterations.
    fn default() -> Limits {
        Limits {
            energy: 1e-9,
            residual: 1e-6,
            rounds: 100,
        }
    }
}

/// The reason that [`hartree_fock`] cannot run for a molecule.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum NotComputed {
    /// The molecule has atoms of elements that the basis set does not
    /// cover. STO-3G covers hydrogen to argon.
    #[error("there are no basis functions for {} of the atoms", atoms.len())]
    NoBasis {
        /// The atoms, in atom order.
        atoms: Vec<AtomId>,
    },
    /// The number of electrons is odd. Restricted Hartree–Fock needs every
    /// electron to be paired.
    #[error("{electrons} electrons cannot all be paired")]
    OpenShell { electrons: u32 },
    /// The charge of the molecule gives a negative number of electrons, or
    /// more electrons than the orbitals can hold.
    #[error("{electrons} electrons do not go into {orbitals} orbitals")]
    Electrons { electrons: i64, orbitals: usize },
    /// Two nuclei are at the same position, so their repulsion energy is
    /// infinite.
    #[error("atoms {a} and {b} are in the same place")]
    Coincident { a: AtomId, b: AtomId },
}

/// The result of [`hartree_fock`]: the energy and orbitals of a molecule
/// with its nuclei at fixed positions.
///
/// `I` is the type of the integrals over the basis functions. It is
/// [`GaussianIntegrals`] unless the result is from [`hartree_fock_with`]
/// and other integrals.
#[derive(Debug, Clone, PartialEq)]
pub struct HartreeFock<I = GaussianIntegrals> {
    /// The total energy, in hartree: the electronic energy plus the nuclear
    /// repulsion energy. The zero of energy is all nuclei and electrons at
    /// rest and infinitely far apart.
    pub energy: f64,
    /// The nuclear repulsion energy, in hartree. It is included in
    /// [`energy`](Self::energy).
    pub nuclear_repulsion: f64,
    /// The orbital energies in ascending order, in hartree. There is one
    /// orbital for each basis function.
    pub orbital_energies: Vec<f64>,
    /// The number of occupied orbitals. These are the lowest orbitals, and
    /// each holds two electrons.
    pub occupied: usize,
    /// The number of iterations that ran.
    pub rounds: usize,
    /// `true` if the iteration reached the [`Limits`]. `false` if it
    /// stopped at the maximum number of iterations.
    pub converged: bool,
    system: System,
    integrals: I,
    overlap: Matrix,
    /// The density matrix: the number of electrons in each product of two
    /// basis functions.
    density: Matrix,
    /// The orbital coefficients. Column `k` is orbital `k`, as the
    /// coefficient of each basis function.
    coefficients: Matrix,
}

/// Calculates the energy and orbitals of a molecule with the restricted
/// Hartree–Fock method in the STO-3G basis set.
///
/// In this method each electron moves in the field of the nuclei and the
/// average field of the other electrons. Two electrons occupy each orbital.
/// Each orbital is a linear combination of fixed basis functions centred on
/// the atoms.
///
/// The calculation uses the positions of the nuclei and the number of
/// electrons. It does not use the bonds. Every hydrogen must be explicit
/// and have a position, which [`AllAtom`] guarantees. The number of
/// electrons is the sum of the atomic numbers minus the sum of the formal
/// charges.
///
/// All electrons are paired. For a molecule whose ground state is not a
/// singlet, such as O₂, the result is the energy of a singlet state.
///
/// # Cost
///
/// The time increases as the fourth power of the number of basis functions.
/// The only reduction is that pairs of functions too far apart to overlap
/// are skipped. In a release build, water takes a negligible time, benzene
/// or an amino acid takes about one second, and a nucleotide takes one to
/// two minutes. Larger molecules are not practical.
///
/// # Convergence
///
/// The iteration starts from the field of the nuclei alone and uses Pulay's
/// DIIS to accelerate convergence. If the iteration reaches `limits.rounds`
/// before it converges, the function returns the current result with
/// [`converged`](HartreeFock::converged) set to `false`.
///
/// # Errors
///
/// Returns [`NotComputed`] if:
///
/// - an atom is of an element after argon;
/// - the number of electrons is odd;
/// - the number of electrons is negative, or more than the orbitals can
///   hold;
/// - two nuclei are at the same position.
pub fn hartree_fock(all_atom: AllAtom<'_>, limits: Limits) -> Result<HartreeFock, NotComputed> {
    hartree_fock_in(all_atom, &Sto3g, limits)
}

/// Calculates the energy and orbitals of a molecule with the restricted
/// Hartree–Fock method in `basis`.
///
/// This function is [`hartree_fock`] with a basis set other than STO-3G.
/// A larger basis set gives a lower and more accurate energy, and takes
/// more time: the time increases as the fourth power of the number of
/// basis functions.
///
/// ```
/// use mm_qm::{BasisTable, Limits, hartree_fock, hartree_fock_in};
/// use mm_space::{Conformer, Point3, Positions, add_hydrogens};
///
/// let water = mm_parse::smiles::parse("O").unwrap().into_molecule();
/// let positions = Positions::new(&water, |_| Point3::ORIGIN).unwrap();
/// let water = add_hydrogens(Conformer::new(&water, &positions).unwrap()).unwrap();
///
/// let basis = BasisTable::pople_6_31g_star();
/// let found = hartree_fock_in(water.all_atom(), &basis, Limits::default()).unwrap();
/// // The oxygen has fifteen basis functions and each hydrogen has two.
/// assert_eq!(found.orbital_energies.len(), 19);
/// let minimal = hartree_fock(water.all_atom(), Limits::default()).unwrap();
/// assert!(found.energy < minimal.energy - 1.0);
/// ```
///
/// # Errors
///
/// Returns [`NotComputed`] in the same cases as [`hartree_fock`]. The
/// elements without basis functions are the elements that `basis` does not
/// cover.
pub fn hartree_fock_in(
    all_atom: AllAtom<'_>,
    basis: &(impl BasisSet + ?Sized),
    limits: Limits,
) -> Result<HartreeFock, NotComputed> {
    let system = System::new(all_atom)?;
    let integrals = GaussianIntegrals::new(&system, basis)?;
    hartree_fock_with(system, integrals, limits)
}

/// Calculates the energy and orbitals of `system` with the restricted
/// Hartree–Fock method and the basis functions of `integrals`.
///
/// [`hartree_fock`] and [`hartree_fock_in`] call this function with
/// [`GaussianIntegrals`]. Call it directly to use another implementation of
/// [`Integrals`], for example other basis functions or another method to
/// calculate the integrals.
///
/// # Errors
///
/// Returns [`NotComputed`] if the number of electrons is odd, negative, or
/// more than the orbitals can hold.
pub fn hartree_fock_with<I: Integrals>(
    system: System,
    integrals: I,
    limits: Limits,
) -> Result<HartreeFock<I>, NotComputed> {
    let electrons = system.electrons();
    let orbitals = integrals.size();
    let fits = u32::try_from(electrons)
        .ok()
        .filter(|&electrons| electrons as usize <= 2 * orbitals);
    let Some(electrons) = fits else {
        return Err(NotComputed::Electrons {
            electrons,
            orbitals,
        });
    };
    if electrons % 2 == 1 {
        return Err(NotComputed::OpenShell { electrons });
    }
    Ok(solve_field(
        system,
        integrals,
        electrons as usize / 2,
        limits,
    ))
}

/// Diagonalises `fock` and returns the orbital energies in ascending order
/// and the orbital coefficients. Each column of the coefficient matrix is
/// one orbital, as the coefficient of each basis function. `to_orthogonal`
/// transforms the basis to an orthogonal one.
fn orbitals(fock: &Matrix, to_orthogonal: &Matrix) -> (Vec<f64>, Matrix) {
    let (energies, vectors) = to_orthogonal
        .transposed()
        .times(fock)
        .times(to_orthogonal)
        .eigen();
    (energies, to_orthogonal.times(&vectors))
}

/// Returns the density matrix for two electrons in each of the first
/// `occupied` orbitals.
fn density(orbitals: &Matrix, occupied: usize) -> Matrix {
    Matrix::from_fn(orbitals.side(), |i, j| {
        2.0 * (0..occupied)
            .map(|k| orbitals[(i, k)] * orbitals[(j, k)])
            .sum::<f64>()
    })
}

fn solve_field<I: Integrals>(
    system: System,
    integrals: I,
    occupied: usize,
    limits: Limits,
) -> HartreeFock<I> {
    let side = integrals.size();
    let overlap = integrals.overlap();
    // The core Hamiltonian: the kinetic energy of one electron and its
    // attraction to the nuclei.
    let core = system
        .nuclei()
        .iter()
        .fold(integrals.kinetic(), |core, nucleus| {
            let pull = integrals.potential_at(nucleus.at);
            Matrix::from_fn(side, |i, j| core[(i, j)] - nucleus.charge * pull[(i, j)])
        });
    let repulsion = integrals.repulsion();
    let nuclear_repulsion = system.nuclear_repulsion();

    // The overlap matrix to the power of minus a half.
    let (values, vectors) = overlap.eigen();
    let to_orthogonal = Matrix::from_fn(side, |i, j| {
        (0..side)
            .map(|k| vectors[(i, k)] * vectors[(j, k)] / values[k].sqrt())
            .sum()
    });

    // The Fock matrix: the core Hamiltonian, the Coulomb repulsion of the
    // electron density, and the exchange between electrons of the same
    // spin, which are half of the electrons.
    let fock_of = |density: &Matrix| {
        let (coulomb, exchange) = repulsion.coulomb_exchange(density);
        Matrix::from_fn(side, |i, j| {
            core[(i, j)] + coulomb[(i, j)] - 0.5 * exchange[(i, j)]
        })
    };

    let mut density_now = density(&orbitals(&core, &to_orthogonal).1, occupied);
    // The last few Fock matrices and their error vectors. DIIS mixes them
    // to make the next Fock matrix.
    let mut history: Vec<(Matrix, Matrix)> = Vec::new();
    let mut last_energy = f64::INFINITY;
    let mut rounds = 0;
    let (fock, energy, converged) = loop {
        let fock = fock_of(&density_now);
        let energy = 0.5 * (density_now.dot(&core) + density_now.dot(&fock));
        let fds = fock.times(&density_now).times(&overlap);
        let error = to_orthogonal
            .transposed()
            .times(&Matrix::from_fn(side, |i, j| fds[(i, j)] - fds[(j, i)]))
            .times(&to_orthogonal);
        let residual = error.values().iter().fold(0.0_f64, |m, e| m.max(e.abs()));
        let settled = (energy - last_energy).abs() < limits.energy && residual < limits.residual;
        if settled || rounds >= limits.rounds || !energy.is_finite() {
            break (fock, energy, settled);
        }
        rounds += 1;
        last_energy = energy;

        history.push((fock.clone(), error));
        if history.len() > 8 {
            history.remove(0);
        }
        let mixed = mix(&history).unwrap_or(fock);
        density_now = density(&orbitals(&mixed, &to_orthogonal).1, occupied);
    };
    let (orbital_energies, coefficients) = orbitals(&fock, &to_orthogonal);

    HartreeFock {
        energy: energy + nuclear_repulsion,
        nuclear_repulsion,
        orbital_energies,
        occupied,
        rounds,
        converged,
        system,
        integrals,
        overlap,
        density: density_now,
        coefficients,
    }
}

/// Returns the linear combination of the Fock matrices in `history` that
/// minimises the combined error (Pulay's direct inversion in the iterative
/// subspace, DIIS).
///
/// Returns `None` if the errors are too nearly linearly dependent to solve
/// for the combination.
fn mix(history: &[(Matrix, Matrix)]) -> Option<Matrix> {
    let n = history.len();
    let mut a = vec![vec![0.0; n + 1]; n + 1];
    let mut b = vec![0.0; n + 1];
    for i in 0..n {
        for j in 0..n {
            a[i][j] = history[i].1.dot(&history[j].1);
        }
        a[i][n] = -1.0;
        a[n][i] = -1.0;
    }
    b[n] = -1.0;
    let weights = solve(a, b)?;
    let side = history[0].0.side();
    Some(Matrix::from_fn(side, |i, j| {
        history
            .iter()
            .zip(&weights)
            .map(|((fock, _), weight)| weight * fock[(i, j)])
            .sum()
    }))
}

impl<I: Integrals> HartreeFock<I> {
    /// Returns the energy of the highest occupied orbital (HOMO), in
    /// hartree, or `None` if there are no electrons. The negative of this
    /// energy approximates the ionisation energy.
    pub fn homo(&self) -> Option<f64> {
        let highest = self.occupied.checked_sub(1)?;
        self.orbital_energies.get(highest).copied()
    }

    /// Returns the energy of the lowest unoccupied orbital (LUMO), in
    /// hartree, or `None` if every orbital is occupied.
    pub fn lumo(&self) -> Option<f64> {
        self.orbital_energies.get(self.occupied).copied()
    }

    /// Returns the nuclei and the number of electrons of the calculation.
    pub fn system(&self) -> &System {
        &self.system
    }

    /// Returns the integrals over the basis functions of the calculation.
    pub fn integrals(&self) -> &I {
        &self.integrals
    }

    /// Returns the value of each basis function at `point`, a point in
    /// ångströms.
    fn functions_at(&self, point: Point3) -> Vec<f64> {
        let point: [f64; 3] = point.into();
        let mut values = vec![0.0; self.integrals.size()];
        self.integrals
            .values_at(point.map(|x| x / BOHR), &mut values);
        values
    }

    /// Returns the electron density at `point`, in electrons per cubic
    /// bohr. `point` is in ångströms.
    ///
    /// The density is the number of electrons in a small volume at the
    /// point, divided by that volume. Its integral over all space is the
    /// number of electrons. A surface of constant density shows the size
    /// and shape of the molecule: a density of 0.002 is approximately the
    /// van der Waals surface.
    pub fn density_at(&self, point: Point3) -> f64 {
        let values = self.functions_at(point);
        values
            .iter()
            .enumerate()
            .map(|(i, a)| {
                let row: f64 = values
                    .iter()
                    .enumerate()
                    .map(|(j, b)| self.density[(i, j)] * b)
                    .sum();
                a * row
            })
            .sum()
    }

    /// Returns the value of orbital `orbital` at `point`, in bohr to the
    /// power −3/2, or `None` if there is no such orbital. `point` is in
    /// ångströms.
    ///
    /// The orbitals are in ascending order of energy, as in
    /// [`orbital_energies`](Self::orbital_energies). Orbital
    /// `occupied - 1` is the highest occupied orbital. The square of the
    /// value is the density of one electron in the orbital. The sign of an
    /// orbital is arbitrary: the calculation can return the orbital or its
    /// negative. The relative signs of the regions of one orbital are not
    /// arbitrary.
    ///
    /// If two or more orbitals have the same energy, each of them is an
    /// arbitrary combination of the orbitals of that energy.
    pub fn orbital_at(&self, orbital: usize, point: Point3) -> Option<f64> {
        (orbital < self.coefficients.side()).then(|| {
            self.functions_at(point)
                .iter()
                .enumerate()
                .map(|(i, value)| self.coefficients[(i, orbital)] * value)
                .sum()
        })
    }

    /// Returns the Mulliken charge of each atom, in units of the elementary
    /// charge.
    ///
    /// Mulliken population analysis assigns the electrons in a product of
    /// two functions on one atom to that atom. It divides the electrons in
    /// a product of functions on two atoms equally between the two atoms.
    ///
    /// The charges sum to the charge of the molecule. They depend on the
    /// basis set: a different basis set gives different charges for the
    /// same molecule.
    pub fn mulliken_charges(&self) -> AtomMap<f64> {
        let held = self.density.times(&self.overlap);
        let nuclei = self.system.nuclei();
        let mut charges: Vec<f64> = nuclei.iter().map(|nucleus| nucleus.charge).collect();
        for i in 0..self.integrals.size() {
            charges[self.integrals.atom_of(i)] -= held[(i, i)];
        }
        charges.into_iter().collect()
    }

    /// Returns the dipole moment, in elementary charges times ångströms.
    /// The vector points from negative charge to positive charge. Multiply
    /// by [`DEBYE`](crate::DEBYE) to convert to debye.
    ///
    /// For a neutral molecule, the dipole moment does not depend on the
    /// reference point. For an ion it does. This method uses the unweighted
    /// centroid of the nuclei, so the result moves and rotates with the
    /// ion. To use a different reference point, call
    /// [`dipole_about`](Self::dipole_about).
    pub fn dipole(&self) -> Vec3 {
        let nuclei = self.system.nuclei();
        let mut middle = [0.0; 3];
        for nucleus in nuclei {
            for (middle, at) in middle.iter_mut().zip(nucleus.at) {
                *middle += at * BOHR / nuclei.len() as f64;
            }
        }
        self.dipole_about(Point3::from(middle))
    }

    /// Returns the [dipole moment](Self::dipole) relative to `centre`, a
    /// point in ångströms.
    pub fn dipole_about(&self, centre: Point3) -> Vec3 {
        let from_origin = self.dipole_about_origin();
        // A change of origin changes the dipole by the total charge times
        // the displacement.
        let electrons: f64 = 2.0 * self.occupied as f64;
        let protons: f64 = self.system.nuclei().iter().map(|n| n.charge).sum();
        let charge = protons - electrons;
        from_origin - (centre - Point3::ORIGIN) * charge
    }

    fn dipole_about_origin(&self) -> Vec3 {
        let mut dipole = [0.0; 3];
        for nucleus in self.system.nuclei() {
            for (dipole, at) in dipole.iter_mut().zip(nucleus.at) {
                *dipole += nucleus.charge * at;
            }
        }
        for (dipole, moment) in dipole.iter_mut().zip(self.integrals.moments()) {
            *dipole -= self.density.dot(&moment);
        }
        Vec3::from(dipole.map(|x| x * BOHR))
    }

    /// Returns the electrostatic potential at `point`: the energy, in
    /// hartree, of a unit positive test charge at that point. The potential
    /// includes the nuclei and the electron density. It is positive where a
    /// proton is repelled.
    ///
    /// The potential is not finite at the position of a nucleus.
    pub fn potential_at(&self, point: Point3) -> f64 {
        let point: [f64; 3] = point.into();
        let point = point.map(|x| x / BOHR);
        let nuclei: f64 = self
            .system
            .nuclei()
            .iter()
            .map(|nucleus| nucleus.charge / distance(nucleus.at, point))
            .sum();
        let electrons = self.density.dot(&self.integrals.potential_at(point));
        nuclei - electrons
    }
}

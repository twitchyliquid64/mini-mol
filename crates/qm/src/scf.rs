//! The self-consistent field (SCF) procedure of restricted Hartree–Fock.
//!
//! Each orbital is the lowest-energy state of one electron in the field of
//! the nuclei and of the electrons in the occupied orbitals. The procedure
//! iterates until the orbitals and the field agree.

use mm_core::{AtomId, AtomMap, Element};
use mm_space::{AllAtom, Point3, Vec3};
use thiserror::Error;

use crate::BOHR;
use crate::basis::{BasisSet, Shell, Sto3g};
use crate::gaussian::{self, Function};
use crate::matrix::{Matrix, solve};
use crate::mcmurchie_davidson::{Coulomb, Pair, kinetic};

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

/// A nucleus: its charge and its position in bohr.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Nucleus {
    charge: f64,
    at: [f64; 3],
}

/// The result of [`hartree_fock`]: the energy and orbitals of a molecule
/// with its nuclei at fixed positions.
#[derive(Debug, Clone, PartialEq)]
pub struct HartreeFock {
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
    nuclei: Vec<Nucleus>,
    functions: Vec<Function>,
    /// The product of each pair of basis functions `(i, j)` with `j <= i`,
    /// indexed by [`triangle`].
    pairs: Vec<Pair>,
    overlap: Matrix,
    /// The density matrix: the number of electrons in each product of two
    /// basis functions.
    density: Matrix,
}

/// Returns the index of the pair `(i, j)`, with `j <= i`, in a list of all
/// such pairs.
fn triangle(i: usize, j: usize) -> usize {
    let (i, j) = if i >= j { (i, j) } else { (j, i) };
    i * (i + 1) / 2 + j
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
    basis: &impl BasisSet,
    limits: Limits,
) -> Result<HartreeFock, NotComputed> {
    let molecule = all_atom.molecule();
    // The shells of each atom, or the identifier of an atom without shells.
    let shells: Vec<Result<Vec<Shell>, AtomId>> = molecule
        .atoms()
        .map(|atom| basis.shells(atom.element).ok_or(atom.id()))
        .collect();
    let no_basis: Vec<AtomId> = shells
        .iter()
        .filter_map(|shells| shells.as_ref().err().copied())
        .collect();
    if !no_basis.is_empty() {
        return Err(NotComputed::NoBasis { atoms: no_basis });
    }
    let shells: Vec<Vec<Shell>> = shells.into_iter().flatten().collect();
    let ids: Vec<AtomId> = molecule.atoms().map(|atom| atom.id()).collect();
    let elements: Vec<Element> = molecule.atoms().map(|atom| atom.element).collect();
    let nuclei: Vec<Nucleus> = molecule
        .atoms()
        .map(|atom| {
            let at: [f64; 3] = all_atom.position(atom.id()).into();
            Nucleus {
                charge: f64::from(atom.element.atomic_number()),
                at: at.map(|x| x / BOHR),
            }
        })
        .collect();
    for (i, a) in nuclei.iter().enumerate() {
        for (j, b) in nuclei.iter().enumerate().skip(i + 1) {
            if distance(a.at, b.at) < 1e-3 {
                return Err(NotComputed::Coincident {
                    a: ids[i],
                    b: ids[j],
                });
            }
        }
    }

    let functions: Vec<Function> = shells
        .iter()
        .zip(&nuclei)
        .enumerate()
        .flat_map(|(index, (shells, nucleus))| {
            shells
                .iter()
                .flat_map(move |shell| gaussian::functions(shell, index, nucleus.at))
        })
        .collect();
    let protons: i64 = elements
        .iter()
        .map(|element| i64::from(element.atomic_number()))
        .sum();
    let charge: i64 = molecule.atoms().map(|atom| i64::from(atom.charge)).sum();
    let electrons = protons - charge;
    let orbitals = functions.len();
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
        nuclei,
        functions,
        electrons as usize / 2,
        limits,
    ))
}

fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|k| (a[k] - b[k]).powi(2)).sum::<f64>().sqrt()
}

/// Calculates the two-electron repulsion integrals `(ij|kl)` for every two
/// pairs of functions, where pair `kl` is not after pair `ij`. Each
/// integral is stored at [`triangle`] of the indices of the two pairs.
fn repulsions(pairs: &[Pair]) -> Vec<f64> {
    let mut coulomb = Coulomb::new();
    // The Schwarz inequality: |(ij|kl)| is at most the square root of
    // (ij|ij)(kl|kl). Most integrals between distant pairs can be skipped.
    let bound: Vec<f64> = pairs
        .iter()
        .map(|pair| pair.repulsion(pair, &mut coulomb).abs().sqrt())
        .collect();
    let mut all = vec![0.0; triangle(pairs.len(), 0)];
    for (p, first) in pairs.iter().enumerate() {
        for (q, second) in pairs.iter().enumerate().take(p + 1) {
            if bound[p] * bound[q] > 1e-12 {
                all[triangle(p, q)] = first.repulsion(second, &mut coulomb);
            }
        }
    }
    all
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

fn solve_field(
    nuclei: Vec<Nucleus>,
    functions: Vec<Function>,
    occupied: usize,
    limits: Limits,
) -> HartreeFock {
    let side = functions.len();
    let mut pairs = Vec::with_capacity(triangle(side, 0));
    for i in 0..side {
        for j in 0..=i {
            pairs.push(Pair::new(&functions[i], &functions[j]));
        }
    }
    let mut coulomb = Coulomb::new();
    let overlap = Matrix::from_fn(side, |i, j| pairs[triangle(i, j)].overlap());
    // The core Hamiltonian: the kinetic energy of one electron and its
    // attraction to the nuclei.
    let core = Matrix::from_fn(side, |i, j| {
        let (i, j) = (i.max(j), i.min(j));
        let pull: f64 = nuclei
            .iter()
            .map(|nucleus| {
                nucleus.charge * pairs[triangle(i, j)].potential_at(nucleus.at, &mut coulomb)
            })
            .sum();
        kinetic(&functions[i], &functions[j]) - pull
    });
    let repulsions = repulsions(&pairs);
    let repulsion = |i, j, k, l| repulsions[triangle(triangle(i, j), triangle(k, l))];

    let mut nuclear_repulsion = 0.0;
    for (i, a) in nuclei.iter().enumerate() {
        for b in &nuclei[i + 1..] {
            nuclear_repulsion += a.charge * b.charge / distance(a.at, b.at);
        }
    }

    // The overlap matrix to the power of minus a half.
    let (values, vectors) = overlap.eigen();
    let to_orthogonal = Matrix::from_fn(side, |i, j| {
        (0..side)
            .map(|k| vectors[(i, k)] * vectors[(j, k)] / values[k].sqrt())
            .sum()
    });

    let fock_of = |density: &Matrix| {
        Matrix::from_fn(side, |i, j| {
            let mut sum = core[(i, j)];
            for k in 0..side {
                for l in 0..side {
                    sum += density[(k, l)] * (repulsion(i, j, k, l) - 0.5 * repulsion(i, k, j, l));
                }
            }
            sum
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
    let (orbital_energies, _) = orbitals(&fock, &to_orthogonal);

    HartreeFock {
        energy: energy + nuclear_repulsion,
        nuclear_repulsion,
        orbital_energies,
        occupied,
        rounds,
        converged,
        nuclei,
        functions,
        pairs,
        overlap,
        density: density_now,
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

impl HartreeFock {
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
        let mut charges: Vec<f64> = self.nuclei.iter().map(|nucleus| nucleus.charge).collect();
        for (i, function) in self.functions.iter().enumerate() {
            charges[function.atom] -= held[(i, i)];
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
        let mut middle = [0.0; 3];
        for nucleus in &self.nuclei {
            for (middle, at) in middle.iter_mut().zip(nucleus.at) {
                *middle += at * BOHR / self.nuclei.len() as f64;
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
        let charge = self.nuclei.iter().map(|n| n.charge).sum::<f64>() - electrons;
        from_origin - (centre - Point3::ORIGIN) * charge
    }

    fn dipole_about_origin(&self) -> Vec3 {
        let mut dipole = [0.0; 3];
        for nucleus in &self.nuclei {
            for (dipole, at) in dipole.iter_mut().zip(nucleus.at) {
                *dipole += nucleus.charge * at;
            }
        }
        for i in 0..self.functions.len() {
            for j in 0..self.functions.len() {
                let moment = self.pairs[triangle(i, j)].moment();
                for (dipole, moment) in dipole.iter_mut().zip(moment) {
                    *dipole -= self.density[(i, j)] * moment;
                }
            }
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
            .nuclei
            .iter()
            .map(|nucleus| nucleus.charge / distance(nucleus.at, point))
            .sum();
        let mut coulomb = Coulomb::new();
        let mut electrons = 0.0;
        for i in 0..self.functions.len() {
            for j in 0..=i {
                // A pair of two different functions counts twice, for (i, j)
                // and (j, i).
                let twice = if i == j { 1.0 } else { 2.0 };
                electrons += twice
                    * self.density[(i, j)]
                    * self.pairs[triangle(i, j)].potential_at(point, &mut coulomb);
            }
        }
        nuclei - electrons
    }
}

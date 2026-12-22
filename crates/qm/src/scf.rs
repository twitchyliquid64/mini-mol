//! The self-consistent field (SCF) procedure of restricted and
//! unrestricted Hartree–Fock.
//!
//! Each orbital is the lowest-energy state of one electron in the field of
//! the nuclei and of the electrons in the occupied orbitals. The procedure
//! iterates until the orbitals and the field agree.

use mm_core::{AtomId, AtomMap};
use mm_space::{Point3, Vec3};
use thiserror::Error;

use crate::BOHR_IN_ANGSTROM;
use crate::gaussian::GaussianIntegrals;
use crate::integrals::{GradientIntegrals, Integrals, Repulsion};
use crate::matrix::{Matrix, solve};
use crate::stability::{SpinOrbitals, unstable_densities};
use crate::system::{Multiplicity, System, distance};

/// Convergence limits for the SCF iteration.
///
/// The iteration stops when both [`energy`](Self::energy) and
/// [`residual`](Self::residual) are satisfied, or after
/// [`rounds`](Self::rounds) iterations. In the second case the calculation
/// returns [`CalculationError::NotConverged`](crate::CalculationError::NotConverged).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ScfLimits {
    /// The largest energy change between two iterations, in hartree.
    pub energy: f64,
    /// The largest element of the commutator of the Fock and density
    /// matrices. The commutator is zero when the orbitals are
    /// self-consistent.
    pub residual: f64,
    /// The maximum number of iterations.
    pub rounds: usize,
}

impl Default for ScfLimits {
    /// Returns an energy change below 10⁻⁹ hartree, a residual below 10⁻⁶,
    /// and at most 100 iterations.
    fn default() -> ScfLimits {
        ScfLimits {
            energy: 1e-9,
            residual: 1e-6,
            rounds: 100,
        }
    }
}

/// The reason that a Hartree–Fock calculation cannot run for a molecule.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum NotComputed {
    /// The molecule has atoms of elements that the basis set does not
    /// cover. STO-3G covers hydrogen to argon.
    #[error("there are no basis functions for {} of the atoms", atoms.len())]
    NoBasis {
        /// The atoms, in atom order.
        atoms: Vec<AtomId>,
    },
    /// The number of electrons cannot have the spin multiplicity of the
    /// system. The number of unpaired electrons must be at most the number
    /// of electrons, and the other electrons must make pairs.
    #[error("{electrons} electrons cannot make a {multiplicity}")]
    Multiplicity {
        electrons: u32,
        multiplicity: Multiplicity,
    },
    /// The sum of the formal charges is larger than the sum of the atomic
    /// numbers, so the number of electrons is negative.
    #[error("the charge {charge:+} is larger than the sum of the atomic numbers")]
    Charge { charge: i32 },
    /// There are more electrons of one spin than there are orbitals.
    #[error(
        "the number of electrons ({electrons}) does not fit the number of orbitals ({orbitals})"
    )]
    Electrons { electrons: u32, orbitals: usize },
    /// Two nuclei are at the same position, so their repulsion energy is
    /// infinite.
    #[error("atoms {a} and {b} are in the same place")]
    Coincident { a: AtomId, b: AtomId },
    /// The basis functions are almost linearly dependent: the smallest
    /// eigenvalue of the overlap matrix is below [`MIN_OVERLAP_EIGENVALUE`].
    /// This occurs when two nuclei are very close together. The
    /// transformation to an orthogonal basis is then not accurate, and the
    /// energy is wrong or not finite.
    #[error("the basis functions are almost linearly dependent")]
    DependentBasis,
    /// The start of [`Calculation::run_from`](crate::Calculation::run_from)
    /// does not fit the system: it has
    /// a different number of basis functions, or a different number of
    /// electrons of one spin.
    #[error(
        "the start has {start_functions} functions and {start_spins:?} electrons of each spin, \
         and not {functions} and {spins:?}"
    )]
    Start {
        /// The number of basis functions of the start.
        start_functions: usize,
        /// The number of alpha and beta electrons of the start.
        start_spins: (usize, usize),
        /// The number of basis functions of the system.
        functions: usize,
        /// The number of alpha and beta electrons of the system.
        spins: (usize, usize),
    },
}

/// The smallest eigenvalue of the overlap matrix that the calculation
/// accepts. A smaller eigenvalue gives [`NotComputed::DependentBasis`].
pub const MIN_OVERLAP_EIGENVALUE: f64 = 1e-8;

/// One of the two spin states of an electron.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Spin {
    /// Spin up. An unpaired electron has this spin.
    Alpha,
    /// Spin down.
    Beta,
}

/// The Hartree–Fock method of a calculation. [`MethodChoice::method`]
/// selects it from the spin multiplicity.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Method {
    /// Restricted Hartree–Fock (RHF), only for a singlet. The electrons of
    /// the two spins occupy the same orbitals, two electrons in each
    /// orbital.
    Restricted,
    /// Unrestricted Hartree–Fock (UHF). The electrons of each spin have
    /// their own orbitals, one electron in each orbital. Every multiplicity
    /// other than a singlet uses this method. A singlet uses it if the
    /// [`MethodChoice`] is [`MethodChoice::Unrestricted`].
    Unrestricted,
}

/// How a calculation selects its [`Method`] from the spin multiplicity of
/// the [`System`].
///
/// The default is [`Automatic`](Self::Automatic).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum MethodChoice {
    /// The restricted method for a singlet, and the unrestricted method
    /// for every other multiplicity.
    #[default]
    Automatic,
    /// The unrestricted method for every multiplicity.
    ///
    /// Use it for a singlet in which a bond breaks into two radicals, such
    /// as H₂ stretched into two hydrogen atoms. The restricted method keeps
    /// the two electrons of the bond in one orbital, so its energy for a
    /// stretched bond is too high.
    Unrestricted,
}

impl MethodChoice {
    /// Returns the method for a system with the spin multiplicity
    /// `multiplicity`.
    pub fn method(self, multiplicity: Multiplicity) -> Method {
        match (self, multiplicity) {
            (MethodChoice::Automatic, Multiplicity::SINGLET) => Method::Restricted,
            _ => Method::Unrestricted,
        }
    }
}

/// The orbitals of the electrons of one spin.
#[derive(Debug, Clone, PartialEq)]
pub struct Orbitals {
    /// The orbital energies in ascending order, in hartree. There is one
    /// orbital for each basis function.
    pub energies: Vec<f64>,
    /// The number of occupied orbitals. These are the lowest orbitals, and
    /// each holds one electron of this spin.
    pub occupied: usize,
    /// The orbital coefficients. Column `k` is orbital `k`, as the
    /// coefficient of each basis function.
    coefficients: Matrix,
    /// The density matrix of the electrons of this spin.
    density: Matrix,
}

impl Orbitals {
    /// Returns the coefficients of the orbitals of `range`, one vector for
    /// each orbital.
    pub(crate) fn columns(&self, range: std::ops::Range<usize>) -> Vec<Vec<f64>> {
        range
            .map(|k| {
                (0..self.coefficients.side())
                    .map(|function| self.coefficients[(function, k)])
                    .collect()
            })
            .collect()
    }

    /// Returns the energy-weighted density matrix of one electron in each
    /// occupied orbital: the density matrix with each orbital multiplied
    /// by its energy.
    fn energy_weighted_density(&self) -> Matrix {
        let coefficients = &self.coefficients;
        Matrix::from_fn(coefficients.side(), |i, j| {
            self.energies[..self.occupied]
                .iter()
                .enumerate()
                .map(|(k, energy)| energy * coefficients[(i, k)] * coefficients[(j, k)])
                .sum()
        })
    }
}

/// The orbitals of the two spins.
#[derive(Debug, Clone, PartialEq)]
enum Occupation {
    /// The two spins have the same orbitals.
    Restricted(Orbitals),
    /// Each spin has its own orbitals.
    Unrestricted { alpha: Orbitals, beta: Orbitals },
}

/// The result of a Hartree–Fock calculation ([`calculate`](crate::calculate)):
/// the energy and orbitals of a molecule with its nuclei at fixed positions.
///
/// `I` is the type of the integrals over the basis functions. It is
/// [`GaussianIntegrals`] unless the result is from
/// [`Calculation::with`](crate::Calculation::with) and other integrals.
///
/// A `HartreeFock` that a calculation returns is converged. The only
/// result that is not converged is the one in
/// [`CalculationError::NotConverged`](crate::CalculationError::NotConverged).
#[derive(Debug, Clone, PartialEq)]
pub struct HartreeFock<I = GaussianIntegrals> {
    /// The total energy, in hartree: the electronic energy plus the nuclear
    /// repulsion energy. The zero of energy is all nuclei and electrons at
    /// rest and infinitely far apart.
    pub energy: f64,
    /// The nuclear repulsion energy, in hartree. It is included in
    /// [`energy`](Self::energy).
    pub nuclear_repulsion: f64,
    /// The number of iterations that ran.
    pub rounds: usize,
    system: System,
    integrals: I,
    overlap: Matrix,
    /// The density matrix of all electrons: the number of electrons in
    /// each product of two basis functions.
    density: Matrix,
    occupation: Occupation,
}

/// The density matrices of the alpha and the beta electrons of an earlier
/// result, and the number of electrons of each spin of that result.
pub(crate) struct SpinDensities<'a> {
    pub(crate) alpha: &'a Matrix,
    pub(crate) beta: &'a Matrix,
    pub(crate) spins: (usize, usize),
}

/// How the SCF iteration of a calculation runs.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Settings {
    pub(crate) method: Method,
    pub(crate) limits: ScfLimits,
    /// The maximum number of times that the unrestricted method follows an
    /// instability of its result to a new result.
    pub(crate) instabilities: usize,
}

/// A result of the SCF iteration, and whether the iteration converged.
pub(crate) struct Solved<I> {
    pub(crate) found: HartreeFock<I>,
    pub(crate) converged: bool,
}

/// Calculates the energy and orbitals of `system` with the two-electron
/// integrals `repulsion` of `integrals`. The iteration starts from `start`,
/// or from the guess of the method if `start` is `None`.
pub(crate) fn run<I: Integrals>(
    system: System,
    integrals: I,
    repulsion: &I::Repulsion,
    settings: Settings,
    start: Option<SpinDensities<'_>>,
) -> Result<Solved<I>, NotComputed> {
    let (alpha, beta) = system.spins();
    let orbitals = integrals.size();
    if alpha > orbitals {
        return Err(NotComputed::Electrons {
            electrons: system.electrons(),
            orbitals,
        });
    }
    if let Some(start) = &start
        && (start.alpha.side() != orbitals || start.spins != (alpha, beta))
    {
        return Err(NotComputed::Start {
            start_functions: start.alpha.side(),
            start_spins: start.spins,
            functions: orbitals,
            spins: (alpha, beta),
        });
    }
    let channels = match settings.method {
        Method::Restricted => Channels::Restricted([Channel::paired(alpha)]),
        Method::Unrestricted => Channels::Unrestricted([Channel::spin(alpha), Channel::spin(beta)]),
    };
    let start = start.map(|start| match channels {
        Channels::Restricted(_) => vec![sum([start.alpha, start.beta], orbitals)],
        Channels::Unrestricted(_) => vec![start.alpha.clone(), start.beta.clone()],
    });
    solve_field(system, integrals, repulsion, &channels, settings, start)
}

/// The limits of the iterations that make the start of the unrestricted
/// method. The start needs only approximate orbitals. These iterations do
/// not use the stability analysis.
const START: ScfLimits = ScfLimits {
    energy: 1e-6,
    residual: 1e-4,
    rounds: 30,
};

/// The electrons of one set of orbitals: the electrons of one spin, or the
/// electrons of both spins when they share their orbitals.
#[derive(Debug, Clone, PartialEq)]
struct Channel {
    /// The number of electrons in each orbital, from the lowest orbital.
    /// The orbitals after the last entry are empty.
    occupations: Vec<f64>,
    /// The factor of the exchange matrix in the Fock matrix. Exchange acts
    /// only between electrons of the same spin. The factor is 1 for the
    /// electrons of one spin, and ½ for orbitals that the two spins share
    /// equally. It is also the fraction of the electrons of the channel
    /// that have one spin.
    exchange: f64,
}

/// The channels of a calculation. The restricted method has one channel
/// and the unrestricted method has two.
enum Channels {
    /// The channel of the electrons of both spins.
    Restricted([Channel; 1]),
    /// The channels of the alpha and the beta electrons, in this order.
    Unrestricted([Channel; 2]),
}

impl Channels {
    /// Returns all channels, in order.
    fn all(&self) -> &[Channel] {
        match self {
            Channels::Restricted(channels) => channels,
            Channels::Unrestricted(channels) => channels,
        }
    }
}

impl Channel {
    /// Returns the channel of the restricted method: two electrons in each
    /// of the lowest `occupied` orbitals.
    fn paired(occupied: usize) -> Channel {
        Channel {
            occupations: vec![2.0; occupied],
            exchange: 0.5,
        }
    }

    /// Returns the channel of one spin of the unrestricted method: one
    /// electron in each of the lowest `occupied` orbitals.
    fn spin(occupied: usize) -> Channel {
        Channel {
            occupations: vec![1.0; occupied],
            exchange: 1.0,
        }
    }

    /// Returns a channel in which the two spins share the orbitals: two
    /// electrons in each of the lowest `paired` orbitals and one electron,
    /// half alpha and half beta, in each of the next `unpaired` orbitals.
    fn averaged(paired: usize, unpaired: usize) -> Channel {
        Channel {
            occupations: [vec![2.0; paired], vec![1.0; unpaired]].concat(),
            exchange: 0.5,
        }
    }

    /// Returns the number of occupied orbitals.
    fn occupied(&self) -> usize {
        self.occupations.len()
    }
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

/// Returns the density matrix of `channel`, with `orbitals` as its
/// coefficients.
fn density(orbitals: &Matrix, channel: &Channel) -> Matrix {
    Matrix::from_fn(orbitals.side(), |i, j| {
        channel
            .occupations
            .iter()
            .enumerate()
            .map(|(k, electrons)| electrons * orbitals[(i, k)] * orbitals[(j, k)])
            .sum()
    })
}

/// Returns the density matrix of one electron in each orbital of `chosen`.
fn density_of(orbitals: &Matrix, chosen: &[usize]) -> Matrix {
    Matrix::from_fn(orbitals.side(), |i, j| {
        chosen
            .iter()
            .map(|&k| orbitals[(i, k)] * orbitals[(j, k)])
            .sum()
    })
}

/// Returns the alpha and beta density matrices of `occupied` electrons of
/// each spin in the orbitals `orbitals`, with the highest occupied orbital
/// (HOMO) and the lowest unoccupied orbital (LUMO) mixed. The alpha HOMO is
/// (HOMO + LUMO)/√2 and the beta HOMO is (HOMO − LUMO)/√2. The other
/// occupied orbitals do not change.
///
/// Returns `None` if there is no occupied orbital or no unoccupied orbital.
fn broken_symmetry(orbitals: &Matrix, occupied: usize) -> Option<Vec<Matrix>> {
    let side = orbitals.side();
    let homo = occupied.checked_sub(1)?;
    let lumo = (occupied < side).then_some(occupied)?;
    let mixed = |sign: f64| {
        let rotated = Matrix::from_fn(side, |i, k| {
            if k == homo {
                (orbitals[(i, homo)] + sign * orbitals[(i, lumo)]) * std::f64::consts::FRAC_1_SQRT_2
            } else {
                orbitals[(i, k)]
            }
        });
        density_of(&rotated, &(0..occupied).collect::<Vec<_>>())
    };
    Some(vec![mixed(1.0), mixed(-1.0)])
}

/// Returns the sum of the matrices.
fn sum<'a>(matrices: impl IntoIterator<Item = &'a Matrix>, side: usize) -> Matrix {
    matrices
        .into_iter()
        .fold(Matrix::zeros(side), |sum, matrix| {
            Matrix::from_fn(side, |i, j| sum[(i, j)] + matrix[(i, j)])
        })
}

/// The parts of the Fock matrix that do not change during the iteration.
struct Field<'a, R> {
    side: usize,
    overlap: Matrix,
    /// The core Hamiltonian: the kinetic energy of one electron and its
    /// attraction to the nuclei.
    core: Matrix,
    /// The overlap matrix to the power of minus a half.
    to_orthogonal: Matrix,
    repulsion: &'a R,
}

/// The state at the end of an iteration.
struct Iteration {
    /// The Fock matrix of each channel.
    focks: Vec<Matrix>,
    /// The density matrix of each channel, from which the Fock matrices
    /// were made.
    densities: Vec<Matrix>,
    /// The electronic energy, in hartree.
    energy: f64,
    rounds: usize,
    converged: bool,
}

impl<R: Repulsion> Field<'_, R> {
    /// Returns the Fock matrix of each channel: the core Hamiltonian, the
    /// Coulomb repulsion of the density of all electrons, and the exchange
    /// between electrons of the same spin.
    fn focks(&self, channels: &[Channel], densities: &[Matrix]) -> Vec<Matrix> {
        let parts: Vec<(Matrix, Matrix)> = densities
            .iter()
            .map(|density| self.repulsion.coulomb_exchange(density))
            .collect();
        let coulomb = sum(parts.iter().map(|(coulomb, _)| coulomb), self.side);
        parts
            .iter()
            .zip(channels)
            .map(|((_, exchange), channel)| {
                Matrix::from_fn(self.side, |i, j| {
                    self.core[(i, j)] + coulomb[(i, j)] - channel.exchange * exchange[(i, j)]
                })
            })
            .collect()
    }

    /// Returns the density matrix of each channel when its electrons
    /// occupy the lowest orbitals of its Fock matrix.
    fn densities(&self, channels: &[Channel], focks: &[Matrix]) -> Vec<Matrix> {
        focks
            .iter()
            .zip(channels)
            .map(|(fock, channel)| density(&orbitals(fock, &self.to_orthogonal).1, channel))
            .collect()
    }

    /// Returns the electronic energy of the density matrices `densities`
    /// and their Fock matrices `focks`, in hartree.
    fn energy(&self, densities: &[Matrix], focks: &[Matrix]) -> f64 {
        0.5 * densities
            .iter()
            .zip(focks)
            .map(|(density, fock)| density.dot(&self.core) + density.dot(fock))
            .sum::<f64>()
    }

    /// Returns the start of the unrestricted method, with `channels` as the
    /// electrons of the alpha and the beta spin, and the number of
    /// iterations that the start used.
    ///
    /// From the field of the nuclei alone, the unrestricted method often
    /// converges to a state above the lowest state. Therefore the start
    /// comes from an averaged field, in which the two spins share the
    /// singly occupied orbitals. The orbitals of that field give the
    /// candidate starts:
    ///
    /// - the lowest orbitals of each spin;
    /// - for each singly occupied orbital, the same with the beta electron
    ///   of the highest doubly occupied orbital in that orbital;
    /// - if there are no singly occupied orbitals, the same with the
    ///   highest occupied orbital (HOMO) and the lowest unoccupied orbital
    ///   (LUMO) mixed in equal parts, with opposite signs for the two
    ///   spins ([`broken_symmetry`]). The other candidates have the same
    ///   orbitals for the two spins, and the iteration keeps that symmetry.
    ///   This candidate lets the two spins separate, for example onto the
    ///   two atoms of a stretched bond.
    ///
    /// Each candidate converges to the limits of [`START`], and the
    /// candidate with the lowest energy is the start. The energy of a
    /// candidate before the iteration does not select the right one: for
    /// HO₂ in STO-3G, the candidate with the higher energy at the start
    /// converges to the lower state.
    fn unrestricted_start(&self, channels: &[Channel; 2]) -> (Vec<Matrix>, usize) {
        let [alpha, beta] = channels;
        let (paired, singly) = (beta.occupied(), alpha.occupied());
        let averaged = [Channel::averaged(paired, singly - paired)];
        let first = self.iterate(
            &averaged,
            self.densities(&averaged, std::slice::from_ref(&self.core)),
            START,
        );
        let coefficients = orbitals(&first.focks[0], &self.to_orthogonal).1;
        let alpha: Vec<usize> = (0..singly).collect();
        let lowest: Vec<usize> = (0..paired).collect();
        let swapped = paired.checked_sub(1).into_iter().flat_map(|highest| {
            (paired..singly).map(move |unpaired| (0..highest).chain([unpaired]).collect())
        });
        let starts = std::iter::once(lowest)
            .chain(swapped)
            .map(|beta: Vec<usize>| {
                vec![
                    density_of(&coefficients, &alpha),
                    density_of(&coefficients, &beta),
                ]
            })
            .chain(
                (paired == singly)
                    .then(|| broken_symmetry(&coefficients, paired))
                    .flatten(),
            );
        let candidates: Vec<Iteration> = starts
            .map(|densities| self.iterate(channels, densities, START))
            .collect();
        let rounds = first.rounds + candidates.iter().map(|c| c.rounds).sum::<usize>();
        let best = candidates
            .into_iter()
            .min_by(|a, b| a.energy.total_cmp(&b.energy))
            .expect("there is at least one candidate");
        (best.densities, rounds)
    }

    /// Returns the result of the unrestricted method with `channels` that
    /// starts from `found` and has no instability, and the number of
    /// iterations before the iteration of that result.
    ///
    /// If the stability analysis ([`unstable_densities`]) finds a rotation
    /// of the orbitals of `found` that lowers the energy, the iteration
    /// starts again from the rotated orbitals. The new result replaces
    /// `found` if its energy is lower, and if it converged or `found` did
    /// not converge. This repeats at most `instabilities` times.
    fn stabilise(
        &self,
        channels: &[Channel],
        found: Iteration,
        limits: ScfLimits,
        instabilities: usize,
    ) -> (Iteration, usize) {
        let mut found = found;
        let mut earlier = 0;
        for _ in 0..instabilities {
            let orbitals: Vec<(Vec<f64>, Matrix)> = found
                .focks
                .iter()
                .map(|fock| orbitals(fock, &self.to_orthogonal))
                .collect();
            let spins = [0, 1].map(|k| SpinOrbitals {
                energies: &orbitals[k].0,
                coefficients: &orbitals[k].1,
                occupied: channels[k].occupied(),
            });
            let Some(rotated) = unstable_densities(spins, self.repulsion) else {
                break;
            };
            let next = self.iterate(channels, rotated.into(), limits);
            if next.energy >= found.energy || (found.converged && !next.converged) {
                break;
            }
            earlier += found.rounds;
            found = next;
        }
        (found, earlier)
    }

    /// Iterates from the density matrices `densities` until the Fock and
    /// density matrices of `channels` agree, or until the number of
    /// iterations is `limits.rounds`. Stops early if the energy is not
    /// finite.
    fn iterate(
        &self,
        channels: &[Channel],
        densities: Vec<Matrix>,
        limits: ScfLimits,
    ) -> Iteration {
        let side = self.side;
        let mut densities_now = densities;
        // The last few sets of Fock matrices and their error vectors. DIIS
        // mixes them to make the next Fock matrices.
        let mut history: Vec<(Vec<Matrix>, Vec<Matrix>)> = Vec::new();
        let mut last_energy = f64::INFINITY;
        let mut rounds = 0;
        loop {
            let focks = self.focks(channels, &densities_now);
            let energy = self.energy(&densities_now, &focks);
            let errors: Vec<Matrix> = densities_now
                .iter()
                .zip(&focks)
                .map(|(density, fock)| {
                    let fds = fock.times(density).times(&self.overlap);
                    self.to_orthogonal
                        .transposed()
                        .times(&Matrix::from_fn(side, |i, j| fds[(i, j)] - fds[(j, i)]))
                        .times(&self.to_orthogonal)
                })
                .collect();
            let residual = errors
                .iter()
                .flat_map(|error| error.values())
                .fold(0.0_f64, |m, e| m.max(e.abs()));
            let settled =
                (energy - last_energy).abs() < limits.energy && residual < limits.residual;
            if settled || rounds >= limits.rounds || !energy.is_finite() {
                return Iteration {
                    focks,
                    densities: densities_now,
                    energy,
                    rounds,
                    converged: settled,
                };
            }
            rounds += 1;
            last_energy = energy;

            history.push((focks.clone(), errors));
            if history.len() > 8 {
                history.remove(0);
            }
            // The oldest entries are the first to make the errors linearly
            // dependent, so drop them until DIIS can solve for the mixture.
            let mixed = (0..history.len())
                .find_map(|oldest| mix(&history[oldest..]))
                .unwrap_or(focks);
            densities_now = self.densities(channels, &mixed);
        }
    }
}

/// Runs the SCF iteration for `channels` and returns the result.
///
/// # Errors
///
/// The iteration starts from the density matrix of each channel in
/// `start`, or from the guess of the method if `start` is `None`.
///
/// # Errors
///
/// Returns [`NotComputed::DependentBasis`] if the smallest eigenvalue of the
/// overlap matrix is below [`MIN_OVERLAP_EIGENVALUE`] or is NaN.
fn solve_field<I: Integrals>(
    system: System,
    integrals: I,
    repulsion: &I::Repulsion,
    channels: &Channels,
    settings: Settings,
    start: Option<Vec<Matrix>>,
) -> Result<Solved<I>, NotComputed> {
    let side = integrals.size();
    let overlap = integrals.overlap();
    let core = system
        .nuclei()
        .iter()
        .fold(integrals.kinetic(), |core, nucleus| {
            let pull = integrals.potential_at(nucleus.at_bohr);
            Matrix::from_fn(side, |i, j| core[(i, j)] - nucleus.charge * pull[(i, j)])
        });
    let (values, vectors) = overlap.eigen();
    // The eigenvalues are in ascending order, so the first is the smallest.
    if values
        .first()
        .is_some_and(|&smallest| smallest.is_nan() || smallest < MIN_OVERLAP_EIGENVALUE)
    {
        return Err(NotComputed::DependentBasis);
    }
    let to_orthogonal = Matrix::from_fn(side, |i, j| {
        (0..side)
            .map(|k| vectors[(i, k)] * vectors[(j, k)] / values[k].sqrt())
            .sum()
    });
    let field = Field {
        side,
        overlap,
        core,
        to_orthogonal,
        repulsion,
    };
    let nuclear_repulsion = system.nuclear_repulsion();

    let (start, earlier) = match (start, channels) {
        (Some(densities), _) => (densities, 0),
        // The restricted method starts from the field of the nuclei alone.
        (None, Channels::Restricted(both)) => {
            (field.densities(both, std::slice::from_ref(&field.core)), 0)
        }
        (None, Channels::Unrestricted(both)) => field.unrestricted_start(both),
    };
    let first = field.iterate(channels.all(), start, settings.limits);
    let (last, later) = match channels {
        Channels::Restricted(_) => (first, 0),
        Channels::Unrestricted(_) => field.stabilise(
            channels.all(),
            first,
            settings.limits,
            settings.instabilities,
        ),
    };

    // Returns the orbitals of the channel with index `k`.
    let orbitals_of = |k: usize, channel: &Channel| {
        let (energies, coefficients) = orbitals(&last.focks[k], &field.to_orthogonal);
        let density = &last.densities[k];
        Orbitals {
            energies,
            occupied: channel.occupied(),
            coefficients,
            density: Matrix::from_fn(side, |i, j| channel.exchange * density[(i, j)]),
        }
    };
    let occupation = match channels {
        Channels::Restricted([both]) => Occupation::Restricted(orbitals_of(0, both)),
        Channels::Unrestricted([alpha, beta]) => Occupation::Unrestricted {
            alpha: orbitals_of(0, alpha),
            beta: orbitals_of(1, beta),
        },
    };
    let density = match &occupation {
        Occupation::Restricted(both) => Matrix::from_fn(side, |i, j| 2.0 * both.density[(i, j)]),
        Occupation::Unrestricted { alpha, beta } => sum([&alpha.density, &beta.density], side),
    };

    let found = HartreeFock {
        energy: last.energy + nuclear_repulsion,
        nuclear_repulsion,
        rounds: earlier + later + last.rounds,
        system,
        integrals,
        overlap: field.overlap,
        density,
        occupation,
    };
    Ok(Solved {
        found,
        converged: last.converged,
    })
}

/// Returns the linear combination of the sets of Fock matrices in
/// `history` that minimises the combined error (Pulay's direct inversion
/// in the iterative subspace, DIIS). Each entry of `history` is the Fock
/// matrix and the error of each channel. One weight applies to all
/// channels of an entry.
///
/// Returns `None` if the errors are too nearly linearly dependent to solve
/// for the combination.
fn mix(history: &[(Vec<Matrix>, Vec<Matrix>)]) -> Option<Vec<Matrix>> {
    let n = history.len();
    let mut a = vec![vec![0.0; n + 1]; n + 1];
    let mut b = vec![0.0; n + 1];
    for (i, (_, first)) in history.iter().enumerate() {
        for (j, (_, second)) in history.iter().enumerate() {
            a[i][j] = first.iter().zip(second).map(|(e, f)| e.dot(f)).sum();
        }
        a[i][n] = -1.0;
        a[n][i] = -1.0;
    }
    b[n] = -1.0;
    let weights = solve(a, b)?;
    let (focks, _) = &history[0];
    let side = focks[0].side();
    Some(
        (0..focks.len())
            .map(|channel| {
                Matrix::from_fn(side, |i, j| {
                    history
                        .iter()
                        .zip(&weights)
                        .map(|((focks, _), weight)| weight * focks[channel][(i, j)])
                        .sum()
                })
            })
            .collect(),
    )
}

impl<I: Integrals> HartreeFock<I> {
    /// Returns the method of the calculation.
    pub fn method(&self) -> Method {
        match self.occupation {
            Occupation::Restricted(_) => Method::Restricted,
            Occupation::Unrestricted { .. } => Method::Unrestricted,
        }
    }

    /// Returns the orbitals of the electrons of `spin`. In the restricted
    /// method, the two spins have the same orbitals.
    pub fn orbitals(&self, spin: Spin) -> &Orbitals {
        match (&self.occupation, spin) {
            (Occupation::Restricted(both), _) => both,
            (Occupation::Unrestricted { alpha, .. }, Spin::Alpha) => alpha,
            (Occupation::Unrestricted { beta, .. }, Spin::Beta) => beta,
        }
    }

    /// Returns the energy of the highest occupied orbital (HOMO) of either
    /// spin, in hartree, or `None` if there are no electrons. The negative
    /// of this energy approximates the ionisation energy. In a radical, it
    /// is the singly occupied orbital (SOMO).
    pub fn homo(&self) -> Option<f64> {
        self.spins()
            .filter_map(|orbitals| {
                let highest = orbitals.occupied.checked_sub(1)?;
                orbitals.energies.get(highest).copied()
            })
            .reduce(f64::max)
    }

    /// Returns the energy of the lowest unoccupied orbital (LUMO) of either
    /// spin, in hartree, or `None` if every orbital is occupied.
    pub fn lumo(&self) -> Option<f64> {
        self.spins()
            .filter_map(|orbitals| orbitals.energies.get(orbitals.occupied).copied())
            .reduce(f64::min)
    }

    /// Returns the orbitals of each spin: one set for the restricted
    /// method, and the alpha and beta sets for the unrestricted method.
    fn spins(&self) -> impl Iterator<Item = &Orbitals> {
        let (first, second) = match &self.occupation {
            Occupation::Restricted(both) => (both, None),
            Occupation::Unrestricted { alpha, beta } => (alpha, Some(beta)),
        };
        std::iter::once(first).chain(second)
    }

    /// Returns the density matrices of the alpha and the beta electrons,
    /// and the number of electrons of each spin.
    pub(crate) fn spin_densities(&self) -> SpinDensities<'_> {
        let (alpha, beta) = match &self.occupation {
            Occupation::Restricted(both) => (both, both),
            Occupation::Unrestricted { alpha, beta } => (alpha, beta),
        };
        SpinDensities {
            alpha: &alpha.density,
            beta: &beta.density,
            spins: (alpha.occupied, beta.occupied),
        }
    }

    /// Returns the nuclei, the number of electrons and the multiplicity of
    /// the calculation.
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
            .values_at(point.map(|x| x / BOHR_IN_ANGSTROM), &mut values);
        values
    }

    /// Returns `values` times `density` times `values`.
    fn quadratic(values: &[f64], density: &Matrix) -> f64 {
        values
            .iter()
            .enumerate()
            .map(|(i, a)| {
                let row: f64 = values
                    .iter()
                    .enumerate()
                    .map(|(j, b)| density[(i, j)] * b)
                    .sum();
                a * row
            })
            .sum()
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
        Self::quadratic(&self.functions_at(point), &self.density)
    }

    /// Returns the spin density at `point`: the density of the alpha
    /// electrons minus the density of the beta electrons, in electrons per
    /// cubic bohr. `point` is in ångströms.
    ///
    /// Its integral over all space is the number of unpaired electrons. It
    /// shows where the unpaired electrons of a radical are. It is zero
    /// everywhere in the restricted method. In the unrestricted method it
    /// can be negative at some points.
    pub fn spin_density_at(&self, point: Point3) -> f64 {
        match &self.occupation {
            Occupation::Restricted(_) => 0.0,
            Occupation::Unrestricted { alpha, beta } => {
                let values = self.functions_at(point);
                Self::quadratic(&values, &alpha.density) - Self::quadratic(&values, &beta.density)
            }
        }
    }

    /// Returns the value of orbital `orbital` of `spin` at `point`, in bohr
    /// to the power −3/2, or `None` if there is no such orbital. `point`
    /// is in ångströms.
    ///
    /// The orbitals are in ascending order of energy, as in
    /// [`Orbitals::energies`]. Orbital `occupied - 1` is the highest
    /// occupied orbital of the spin. The square of the value is the
    /// density of one electron in the orbital. The sign of an orbital is
    /// arbitrary: the calculation can return the orbital or its negative.
    /// The relative signs of the regions of one orbital are not arbitrary.
    ///
    /// If two or more orbitals have the same energy, each of them is an
    /// arbitrary combination of the orbitals of that energy.
    pub fn orbital_at(&self, spin: Spin, orbital: usize, point: Point3) -> Option<f64> {
        let coefficients = &self.orbitals(spin).coefficients;
        (orbital < coefficients.side()).then(|| {
            self.functions_at(point)
                .iter()
                .enumerate()
                .map(|(i, value)| coefficients[(i, orbital)] * value)
                .sum()
        })
    }

    /// Returns the number of electrons of `density` on each atom, as
    /// Mulliken population analysis shares them.
    fn populations(&self, density: &Matrix) -> Vec<f64> {
        let held = density.times(&self.overlap);
        let mut populations = vec![0.0; self.system.nuclei().len()];
        for i in 0..self.integrals.size() {
            populations[self.integrals.atom_of(i)] += held[(i, i)];
        }
        populations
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
        self.system
            .nuclei()
            .iter()
            .zip(self.populations(&self.density))
            .map(|(nucleus, electrons)| nucleus.charge - electrons)
            .collect()
    }

    /// Returns the Mulliken spin population of each atom: the number of
    /// alpha electrons minus the number of beta electrons on the atom, as
    /// [`mulliken_charges`](Self::mulliken_charges) shares the electrons.
    ///
    /// The populations sum to the number of unpaired electrons. In the
    /// restricted method, each population is zero.
    pub fn mulliken_spins(&self) -> AtomMap<f64> {
        match &self.occupation {
            Occupation::Restricted(_) => self.system.nuclei().iter().map(|_| 0.0).collect(),
            Occupation::Unrestricted { alpha, beta } => self
                .populations(&alpha.density)
                .into_iter()
                .zip(self.populations(&beta.density))
                .map(|(alpha, beta)| alpha - beta)
                .collect(),
        }
    }

    /// Returns the expectation value of the square of the total spin,
    /// ⟨S²⟩, in units of ħ².
    ///
    /// The exact value for a multiplicity of `2S + 1` is `S(S + 1)`: 0 for
    /// a singlet, 0.75 for a doublet and 2 for a triplet. The restricted
    /// method gives exactly 0. The unrestricted method gives a larger value,
    /// because its wavefunction contains some states of higher spin. A
    /// value more than about 10% above `S(S + 1)` shows that the result is
    /// not reliable.
    pub fn spin_squared(&self) -> f64 {
        match &self.occupation {
            Occupation::Restricted(_) => 0.0,
            Occupation::Unrestricted { alpha, beta } => {
                let spin = 0.5 * (alpha.occupied as f64 - beta.occupied as f64);
                // The overlap of each occupied alpha orbital with each
                // occupied beta orbital.
                let between = alpha
                    .coefficients
                    .transposed()
                    .times(&self.overlap)
                    .times(&beta.coefficients);
                let overlaps: f64 = (0..alpha.occupied)
                    .flat_map(|i| (0..beta.occupied).map(move |j| (i, j)))
                    .map(|(i, j)| between[(i, j)].powi(2))
                    .sum();
                spin * (spin + 1.0) + beta.occupied as f64 - overlaps
            }
        }
    }

    /// Returns the dipole moment, in elementary charges times ångströms.
    /// The vector points from negative charge to positive charge. Multiply
    /// by [`E_ANGSTROM_IN_DEBYE`](crate::E_ANGSTROM_IN_DEBYE) to convert to debye.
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
            for (middle, at) in middle.iter_mut().zip(nucleus.at_bohr) {
                *middle += at * BOHR_IN_ANGSTROM / nuclei.len() as f64;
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
        let charge = f64::from(self.system.charge());
        from_origin - (centre - Point3::ORIGIN) * charge
    }

    fn dipole_about_origin(&self) -> Vec3 {
        let mut dipole = [0.0; 3];
        for nucleus in self.system.nuclei() {
            for (dipole, at) in dipole.iter_mut().zip(nucleus.at_bohr) {
                *dipole += nucleus.charge * at;
            }
        }
        for (dipole, moment) in dipole.iter_mut().zip(self.integrals.moments()) {
            *dipole -= self.density.dot(&moment);
        }
        Vec3::from(dipole.map(|x| x * BOHR_IN_ANGSTROM))
    }

    /// Returns the electrostatic potential at `point`: the energy, in
    /// hartree, of a unit positive test charge at that point. The potential
    /// includes the nuclei and the electron density. It is positive where a
    /// proton is repelled.
    ///
    /// The potential is not finite at the position of a nucleus.
    pub fn potential_at(&self, point: Point3) -> f64 {
        let point: [f64; 3] = point.into();
        let point = point.map(|x| x / BOHR_IN_ANGSTROM);
        let nuclei: f64 = self
            .system
            .nuclei()
            .iter()
            .map(|nucleus| nucleus.charge / distance(nucleus.at_bohr, point))
            .sum();
        let electrons = self.density.dot(&self.integrals.potential_at(point));
        nuclei - electrons
    }
}

impl<I: GradientIntegrals> HartreeFock<I> {
    /// Returns the gradient of the [energy](Self::energy): its derivative
    /// with respect to the position of each nucleus, in hartree for each
    /// bohr. The vectors are in the order of [`System::nuclei`]. The force
    /// on a nucleus is the negative of its vector.
    ///
    /// The method is analytic: it uses the derivatives of the integrals
    /// ([`GradientIntegrals`]) and no other calculation of the energy. The
    /// gradient has four parts:
    ///
    /// - the derivative of the core Hamiltonian, times the density matrix;
    /// - the derivative of the two-electron integrals, times the products
    ///   of the density matrices that give the Coulomb and the exchange
    ///   energy;
    /// - the derivative of the overlap, times the negative of the
    ///   energy-weighted density matrix. The orbitals stay orthonormal when
    ///   the basis functions move, and this part is the effect on the
    ///   energy;
    /// - the derivative of the nuclear repulsion energy.
    ///
    /// The orbitals do not need a derivative, because the energy of a
    /// converged result does not change in the first order when the
    /// orbitals change. The error of the gradient is therefore
    /// proportional to the [residual](ScfLimits::residual) of the result.
    /// With the default limits the error is about 10⁻⁶ hartree for each
    /// bohr.
    ///
    /// The translation of all nuclei together does not change the energy,
    /// so the vectors sum to zero.
    ///
    /// ```
    /// use mm_qm::{HfOptions, System, calculate};
    /// use mm_space::{Conformer, Point3, Positions, add_hydrogens};
    ///
    /// let water = mm_parse::smiles::molecule("O").unwrap();
    /// let positions = Positions::new(&water, |_| Point3::ORIGIN).unwrap();
    /// let water = add_hydrogens(Conformer::new(&water, &positions).unwrap()).unwrap();
    ///
    /// let system = System::new(water.all_atom()).unwrap();
    /// let found = calculate(system, &HfOptions::default()).unwrap().hartree_fock;
    /// let gradient = found.gradient();
    /// assert_eq!(gradient.len(), 3);
    /// let total = gradient[0] + gradient[1] + gradient[2];
    /// assert!(total.length() < 1e-9);
    /// ```
    ///
    /// # Cost
    ///
    /// The derivatives of the two-electron integrals take most of the
    /// time. On one processor, the gradient takes about three times as
    /// long as the calculation of the energy. The derivatives are
    /// calculated on all available processors, as the two-electron
    /// integrals of the energy are, and they are not stored.
    pub fn gradient(&self) -> Vec<Vec3> {
        let side = self.integrals.size();
        let densities = self.spin_densities();
        // In the restricted method the two spins have the same orbitals,
        // and the sum counts them twice.
        let [alpha, beta] =
            [Spin::Alpha, Spin::Beta].map(|spin| self.orbitals(spin).energy_weighted_density());
        let weighted = sum([&alpha, &beta], side);
        let core = self.integrals.core_gradient(&self.density);
        let repulsion = self
            .integrals
            .repulsion_gradient(densities.alpha, densities.beta);
        let overlap = self.integrals.overlap_gradient(&weighted);
        let nuclei = self.system.nuclear_repulsion_gradient();
        core.into_iter()
            .zip(repulsion)
            .zip(overlap)
            .zip(nuclei)
            .map(|(((core, repulsion), overlap), nuclei)| core + repulsion - overlap + nuclei)
            .collect()
    }
}

//! The coupled-cluster method with single and double excitations (CCSD)
//! and the perturbative triples correction, CCSD(T).
//!
//! The coupled-cluster wave function is the exponential of a cluster
//! operator applied to the Hartree–Fock wave function. The cluster
//! operator of CCSD excites one electron or two electrons from occupied
//! orbitals to empty orbitals. The weight of each excitation is an
//! amplitude. The amplitudes are the solution of nonlinear equations,
//! which an iteration solves.

mod closed_shell;
mod closed_shell_triples;
mod spin_orbital;
mod spin_orbital_triples;

use thiserror::Error;

use crate::correlation::Core;
use crate::diis::Diis;
use crate::integrals::Integrals;
use crate::mp2::Correlated;
use crate::scf::{HartreeFock, Method, Spin};
use crate::tensor::Tensor;
use closed_shell::ClosedShellEquations;
use spin_orbital::{SpinOrbitalEquations, SpinOrbitals};

/// The number of sets of amplitudes that the iteration keeps for DIIS.
const DIIS_VECTORS: usize = 8;

/// The convergence limits of the iteration of the CCSD amplitudes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CcLimits {
    /// The maximum number of iterations.
    pub rounds: usize,
    /// The largest change of the correlation energy between two iterations
    /// of a converged result, in hartree.
    pub energy: f64,
    /// The largest length of the change of the amplitudes between two
    /// iterations of a converged result.
    pub residual: f64,
}

impl Default for CcLimits {
    /// Returns the limits of 100 rounds, an energy change of 10⁻⁸ hartree
    /// and an amplitude change of 10⁻⁶.
    fn default() -> CcLimits {
        CcLimits {
            rounds: 100,
            energy: 1e-8,
            residual: 1e-6,
        }
    }
}

/// The treatment of the excitations of three electrons.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Triples {
    /// No triples: the method is CCSD.
    None,
    /// The perturbative triples correction: the method is CCSD(T). Its
    /// time increases as the seventh power of the size of the molecule.
    Perturbative,
}

/// The options of a coupled-cluster calculation.
///
/// The default is CCSD(T) with the frozen core and the default
/// [`CcLimits`]. This is the usual form of the method.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CcOptions {
    /// The occupied orbitals that the method correlates.
    pub core: Core,
    /// The treatment of the excitations of three electrons.
    pub triples: Triples,
    /// The convergence limits of the iteration.
    pub limits: CcLimits,
}

impl Default for CcOptions {
    fn default() -> CcOptions {
        CcOptions {
            core: Core::Frozen,
            triples: Triples::Perturbative,
            limits: CcLimits::default(),
        }
    }
}

/// The result of [`HartreeFock::coupled_cluster`].
///
/// The coupled-cluster energy of the molecule is [`HartreeFock::energy`]
/// plus [`correlation`](Self::correlation).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CoupledCluster {
    /// The MP2 correlation energy, in hartree. The first iteration of the
    /// amplitudes gives it.
    pub mp2: f64,
    /// The CCSD correlation energy, in hartree.
    pub ccsd: f64,
    /// The energy of the perturbative triples correction, in hartree, or
    /// `None` if the options did not ask for it.
    pub triples: Option<f64>,
    /// The T1 diagnostic: the length of the singles amplitudes divided by
    /// the square root of the number of correlated electrons. A value
    /// above about 0.02 for a closed-shell molecule shows that one
    /// Hartree–Fock wave function is a poor start, so the result is less
    /// reliable.
    pub t1_diagnostic: f64,
    /// The number of iterations of the amplitudes that ran.
    pub rounds: usize,
    /// The number of frozen orbitals of each spin.
    pub frozen: usize,
}

impl CoupledCluster {
    /// Returns the correlation energy in hartree: the CCSD correlation
    /// energy, plus the triples correction if the result has it.
    pub fn correlation(&self) -> f64 {
        self.ccsd + self.triples.unwrap_or(0.0)
    }
}

/// The error of a coupled-cluster calculation: the iteration of the
/// amplitudes did not converge within the [`rounds`](CcLimits::rounds) of
/// the limits.
#[derive(Debug, Clone, Copy, PartialEq, Error)]
#[error("the coupled-cluster amplitudes did not converge in {} rounds", .last.rounds)]
pub struct CcNotConverged {
    /// The result of the last iteration, without the triples correction.
    /// Its energies are not converged.
    pub last: CoupledCluster,
}

/// The cluster amplitudes over one set of occupied orbitals and one set of
/// empty orbitals.
#[derive(Debug, Clone)]
pub(crate) struct Amplitudes {
    /// The singles amplitudes, with the indices `ia`: the weight of the
    /// excitation of an electron from `i` to `a`.
    pub(crate) singles: Tensor,
    /// The doubles amplitudes, with the indices `ijab`: the weight of the
    /// excitation of two electrons from `i` and `j` to `a` and `b`.
    pub(crate) doubles: Tensor,
}

/// The energy denominators of the amplitudes.
pub(crate) struct Denominators {
    /// `εi − εa`.
    pub(crate) singles: Tensor,
    /// `εi + εj − εa − εb`.
    pub(crate) doubles: Tensor,
}

impl Denominators {
    /// Returns the denominators for the energies of the occupied and of
    /// the empty orbitals.
    pub(crate) fn new(occupied: &[f64], empty: &[f64]) -> Denominators {
        let singles: Vec<f64> = occupied
            .iter()
            .flat_map(|i| empty.iter().map(move |a| i - a))
            .collect();
        let doubles = occupied
            .iter()
            .flat_map(|i| occupied.iter().map(move |j| i + j))
            .flat_map(|ij| {
                empty
                    .iter()
                    .flat_map(move |a| empty.iter().map(move |b| ij - a - b))
            })
            .collect();
        let (o, v) = (occupied.len(), empty.len());
        Denominators {
            singles: Tensor::new(&[o, v], singles),
            doubles: Tensor::new(&[o, o, v, v], doubles),
        }
    }
}

/// One form of the CCSD equations, with the integrals of one result.
///
/// The crate has two forms. The closed-shell form is over the orbitals of
/// a restricted result. The spin-orbital form is over each orbital with
/// each spin, for an unrestricted result.
pub(crate) trait Equations {
    /// Returns the energy denominators of the amplitudes.
    fn denominators(&self) -> &Denominators;

    /// Returns the amplitudes of first-order perturbation theory: no
    /// singles, and the doubles of MP2. Their [`energy`](Self::energy) is
    /// the MP2 correlation energy.
    fn first_order(&self) -> Amplitudes;

    /// Returns the correlation energy of `amplitudes`, in hartree.
    fn energy(&self, amplitudes: &Amplitudes) -> f64;

    /// Returns the amplitudes of the next iteration: the right-hand sides
    /// of the CCSD equations for `amplitudes`, divided by the energy
    /// denominators.
    fn next(&self, amplitudes: &Amplitudes) -> Amplitudes;

    /// Returns the energy of the perturbative triples correction for the
    /// converged `amplitudes`, in hartree.
    fn triples(&self, amplitudes: &Amplitudes) -> f64;
}

/// Returns the values of the singles and then of the doubles amplitudes.
fn flat(amplitudes: Amplitudes) -> Vec<f64> {
    let mut values = amplitudes.singles.into_values();
    values.extend(amplitudes.doubles.into_values());
    values
}

impl<I: Integrals> HartreeFock<I> {
    /// Returns the coupled-cluster correlation energy: that of CCSD, and
    /// the perturbative triples correction if `options` ask for it.
    ///
    /// This calculates the two-electron integrals again, because the
    /// result of the SCF does not keep them. To calculate them once, set
    /// [`HfOptions::correlation`](crate::HfOptions::correlation).
    ///
    /// The orbitals must be converged.
    ///
    /// # Cost
    ///
    /// With O correlated occupied orbitals and V empty orbitals, each
    /// iteration takes a time proportional to O²V⁴, and the triples
    /// correction a time proportional to O³V⁴. The calculation keeps the
    /// integrals over four empty orbitals: V⁴ numbers.
    ///
    /// A restricted result uses the closed-shell form of the equations,
    /// over orbitals. An unrestricted result uses the spin-orbital form,
    /// over each orbital with each spin. O and V are then twice as large,
    /// and the calculation keeps several tensors of V⁴ numbers. This form
    /// is practical for about 50 basis functions.
    ///
    /// ```
    /// use mm_qm::{CcOptions, HfOptions, System, calculate};
    /// use mm_space::{Conformer, Point3, Positions, add_hydrogens};
    ///
    /// let water = mm_parse::smiles::molecule("O").unwrap();
    /// let positions = Positions::new(&water, |_| Point3::ORIGIN).unwrap();
    /// let water = add_hydrogens(Conformer::new(&water, &positions).unwrap()).unwrap();
    /// let system = System::new(water.all_atom()).unwrap();
    ///
    /// let found = calculate(system, &HfOptions::default()).unwrap().hartree_fock;
    /// let cluster = found.coupled_cluster(&CcOptions::default()).unwrap();
    /// // CCSD finds more correlation energy than MP2 for water in STO-3G,
    /// // and the triples correction is small.
    /// assert!(cluster.ccsd < cluster.mp2 && cluster.mp2 < 0.0);
    /// let triples = cluster.triples.unwrap();
    /// assert!(triples < 0.0 && triples > 0.01 * cluster.ccsd);
    /// assert_eq!(cluster.frozen, 1);
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`CcNotConverged`] if the iteration of the amplitudes does
    /// not converge.
    pub fn coupled_cluster(&self, options: &CcOptions) -> Result<CoupledCluster, CcNotConverged> {
        self.coupled_cluster_with(&self.integrals().repulsion(), options)
    }

    /// Returns the coupled-cluster correlation energy, as
    /// [`coupled_cluster`](Self::coupled_cluster) does, with the
    /// two-electron integrals `repulsion`. The caller must calculate
    /// `repulsion` from [`integrals`](HartreeFock::integrals).
    pub(crate) fn coupled_cluster_with(
        &self,
        repulsion: &I::Repulsion,
        options: &CcOptions,
    ) -> Result<CoupledCluster, CcNotConverged> {
        let frozen = options.core.frozen(self);
        let alpha = Correlated::new(self.orbitals(Spin::Alpha), frozen);
        let beta = Correlated::new(self.orbitals(Spin::Beta), frozen);
        let none = CoupledCluster {
            mp2: 0.0,
            ccsd: 0.0,
            triples: (options.triples == Triples::Perturbative).then_some(0.0),
            t1_diagnostic: 0.0,
            rounds: 0,
            frozen,
        };
        let occupied = alpha.occupied.len() + beta.occupied.len();
        let empty = alpha.empty.len() + beta.empty.len();
        if occupied == 0 || empty == 0 {
            // No excitation exists, so the correlation energy is zero.
            return Ok(none);
        }
        match self.method() {
            Method::Restricted => {
                solve(&ClosedShellEquations::new(&alpha, repulsion), options, none)
            }
            Method::Unrestricted => solve(
                &SpinOrbitalEquations::new(&SpinOrbitals { alpha, beta }, repulsion),
                options,
                none,
            ),
        }
    }
}

/// Solves the CCSD `equations` and returns the energies. `none` is the
/// result with no correlation energy.
fn solve(
    equations: &impl Equations,
    options: &CcOptions,
    none: CoupledCluster,
) -> Result<CoupledCluster, CcNotConverged> {
    let limits = options.limits;
    let denominators = equations.denominators();
    let shapes = (
        denominators.singles.shape().to_vec(),
        denominators.doubles.shape().to_vec(),
    );
    let singles_length = denominators.singles.values().len();

    let start = equations.first_order();
    let mp2 = equations.energy(&start);
    let mut diis = Diis::new(DIIS_VECTORS);
    let mut amplitudes = start;
    let mut energy = mp2;
    let mut converged = false;
    let mut rounds = 0;
    while !converged && rounds < limits.rounds {
        rounds += 1;
        let next = equations.next(&amplitudes);
        let (old, new) = (flat(amplitudes), flat(next));
        let change: Vec<f64> = new.iter().zip(&old).map(|(new, old)| new - old).collect();
        let length = change.iter().map(|x| x * x).sum::<f64>().sqrt();
        let mut mixed = diis.extrapolate(new, change);
        let doubles = mixed.split_off(singles_length);
        amplitudes = Amplitudes {
            singles: Tensor::new(&shapes.0, mixed),
            doubles: Tensor::new(&shapes.1, doubles),
        };
        let last = energy;
        energy = equations.energy(&amplitudes);
        converged = (energy - last).abs() < limits.energy && length < limits.residual;
    }

    // The number of occupied orbitals of the equations. The singles of the
    // closed-shell form are those of one spin, and its orbitals hold two
    // electrons each, so the ratio is the same in the two forms.
    let occupied = shapes.0[0] as f64;
    let singles = &amplitudes.singles;
    let found = CoupledCluster {
        mp2,
        ccsd: energy,
        triples: None,
        t1_diagnostic: (singles.dot(singles) / occupied).sqrt(),
        rounds,
        ..none
    };
    if !converged {
        return Err(CcNotConverged { last: found });
    }
    let triples = match options.triples {
        Triples::None => None,
        Triples::Perturbative => Some(equations.triples(&amplitudes)),
    };
    Ok(CoupledCluster { triples, ..found })
}

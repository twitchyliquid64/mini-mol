//! The coupled-cluster method with single and double excitations (CCSD)
//! and the perturbative triples correction, CCSD(T).
//!
//! The coupled-cluster wave function is the exponential of a cluster
//! operator applied to the Hartree–Fock wave function. The cluster
//! operator of CCSD excites one electron or two electrons from occupied
//! orbitals to empty orbitals. The weight of each excitation is an
//! amplitude. The amplitudes are the solution of nonlinear equations,
//! which an iteration solves.

mod spin_orbital;
mod triples;

use thiserror::Error;

use crate::correlation::Core;
use crate::diis::Diis;
use crate::integrals::{Integrals, Repulsion};
use crate::mp2::Correlated;
use crate::scf::{HartreeFock, Method, Spin};
use crate::tensor::Tensor;
use spin_orbital::{Amplitudes, Antisymmetrised, Denominators, SpinOrbitals};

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
    /// The method is for the restricted and for the unrestricted result.
    /// This calculates the two-electron integrals again, because the
    /// result of the SCF does not keep them. To calculate them once, set
    /// [`HfOptions::correlation`](crate::HfOptions::correlation).
    ///
    /// The orbitals must be converged.
    ///
    /// # Cost
    ///
    /// The calculation uses spin orbitals: each orbital with each spin.
    /// With O occupied and V empty spin orbitals, it keeps several tensors
    /// of V⁴ numbers. Each iteration takes a time proportional to O²V⁴,
    /// and the triples correction a time proportional to O³V⁴. The method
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
        let orbitals = SpinOrbitals {
            alpha: Correlated::new(self.orbitals(Spin::Alpha), frozen),
            beta: Correlated::new(self.orbitals(Spin::Beta), frozen),
            restricted: self.method() == Method::Restricted,
        };
        let none = CoupledCluster {
            mp2: 0.0,
            ccsd: 0.0,
            triples: (options.triples == Triples::Perturbative).then_some(0.0),
            t1_diagnostic: 0.0,
            rounds: 0,
            frozen,
        };
        if orbitals.occupied() == 0 || orbitals.empty() == 0 {
            // No excitation exists, so the correlation energy is zero.
            return Ok(none);
        }
        solve(&orbitals, repulsion, options, none)
    }
}

/// Solves the CCSD equations over `orbitals` and returns the energies.
/// `none` is the result with no correlation energy.
fn solve(
    orbitals: &SpinOrbitals,
    repulsion: &impl Repulsion,
    options: &CcOptions,
    none: CoupledCluster,
) -> Result<CoupledCluster, CcNotConverged> {
    let limits = options.limits;
    let integrals = Antisymmetrised::new(orbitals, repulsion);
    let (occupied, empty) = (orbitals.occupied_energies(), orbitals.empty_energies());
    let denominators = Denominators::new(&occupied, &empty);
    let shapes = (
        denominators.singles.shape().to_vec(),
        denominators.doubles.shape().to_vec(),
    );
    let singles_length = denominators.singles.values().len();

    let start = Amplitudes::first_order(&integrals, &denominators);
    let mp2 = start.energy(&integrals);
    let mut diis = Diis::new(DIIS_VECTORS);
    let mut amplitudes = start;
    let mut energy = mp2;
    let mut converged = false;
    let mut rounds = 0;
    while !converged && rounds < limits.rounds {
        rounds += 1;
        let next = amplitudes.next(&integrals, &denominators);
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
        energy = amplitudes.energy(&integrals);
        converged = (energy - last).abs() < limits.energy && length < limits.residual;
    }

    let electrons = occupied.len() as f64;
    let singles = &amplitudes.singles;
    let found = CoupledCluster {
        mp2,
        ccsd: energy,
        triples: None,
        t1_diagnostic: (singles.dot(singles) / electrons).sqrt(),
        rounds,
        ..none
    };
    if !converged {
        return Err(CcNotConverged { last: found });
    }
    let triples = match options.triples {
        Triples::None => None,
        Triples::Perturbative => Some(triples::correction(
            &amplitudes,
            &integrals,
            &occupied,
            &empty,
        )),
    };
    Ok(CoupledCluster { triples, ..found })
}

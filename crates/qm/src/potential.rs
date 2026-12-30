//! A potential of `mm-sim` with the Hartree–Fock energy, and the forces
//! from the analytic gradient or by finite differences.

use std::num::NonZeroUsize;
use std::thread;

use mm_core::AtomId;
use mm_sim::Potential;
use mm_space::{Point3, Vec3};
use thiserror::Error;

use crate::calculation::{Calculation, CalculationError, HfOptions};
use crate::correlation::Correlation;
use crate::scf::{HartreeFock, NotComputed};
use crate::system::System;
use crate::{BOHR_IN_ANGSTROM, HARTREE_IN_KCAL_PER_MOL};

/// The reason that one calculation of a [`HartreeFockPotential`] failed.
#[derive(Debug, Clone, PartialEq, Error)]
pub enum FailureReason {
    /// The calculation cannot run at the positions, for example because
    /// two nuclei are at the same position.
    #[error("the calculation cannot run")]
    NotComputed(#[from] NotComputed),
    /// The iteration did not converge within the
    /// [`rounds`](crate::ScfLimits::rounds) of the limits.
    #[error("the iteration did not converge in {rounds} rounds")]
    NotConverged {
        /// The number of iterations that ran.
        rounds: usize,
    },
    /// The iteration of the coupled-cluster amplitudes did not converge
    /// within the [`rounds`](crate::CcLimits::rounds) of its limits.
    #[error("the coupled-cluster amplitudes did not converge in {rounds} rounds")]
    ClusterNotConverged {
        /// The number of iterations that ran.
        rounds: usize,
    },
}

impl From<CalculationError> for FailureReason {
    fn from(error: CalculationError) -> FailureReason {
        match error {
            CalculationError::NotComputed(reason) => FailureReason::NotComputed(reason),
            CalculationError::NotConverged(last) => FailureReason::NotConverged {
                rounds: last.hartree_fock.rounds,
            },
            CalculationError::ClusterNotConverged { source, .. } => {
                FailureReason::ClusterNotConverged {
                    rounds: source.last.rounds,
                }
            }
        }
    }
}

/// The error of a call of a [`HartreeFockPotential`]: the first
/// calculation of the call that failed, and the reason.
#[derive(Debug, Clone, PartialEq, Error)]
pub enum PotentialFailure {
    /// The calculation at the positions of the call failed.
    #[error("the calculation at the positions failed")]
    Positions(#[source] FailureReason),
    /// A calculation with `atom` moved for the finite differences failed.
    /// This occurs only with [`Forces::FiniteDifference`].
    #[error("the calculation with atom {atom} moved failed")]
    Moved {
        /// The atom that moved.
        atom: AtomId,
        /// The reason.
        #[source]
        reason: FailureReason,
    },
}

/// How a [`HartreeFockPotential`] calculates the forces.
/// [`HartreeFockPotential::forces`] returns it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Forces {
    /// The analytic gradient of the Hartree–Fock energy
    /// ([`HartreeFock::gradient`]). One calculation of the forces is one
    /// calculation of the energy and one calculation of the gradient.
    Analytic,
    /// Central finite differences of the energy. The force on each nucleus
    /// along each axis is the energy difference between the nucleus moved
    /// by [`STEP`](HartreeFockPotential::STEP) in the positive and the
    /// negative direction, divided by the distance between the two
    /// positions. One calculation of the forces is therefore 6N + 1
    /// calculations of the energy for N atoms. The calculations of the
    /// moved nuclei run in parallel on the available processors.
    FiniteDifference,
}

/// How a potential calculates the forces, with the energy that each method
/// can differentiate. The analytic gradient is that of the Hartree–Fock
/// energy only, so only the finite differences have a correlation method.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Mode {
    Analytic,
    FiniteDifference {
        /// The correlation method of the energy.
        correlation: Correlation,
    },
}

/// A [`Potential`] with the Hartree–Fock energy of a molecule and the
/// forces on its nuclei.
///
/// The energy is the total energy of [`calculate`](crate::calculate), with
/// the correlation energy if the options ask for a correlation method
/// ([`Correlation`]), in kcal/mol. The
/// zero of energy is all nuclei and electrons at rest and infinitely far
/// apart, so the energy is a large negative number. Only differences of
/// energy have a meaning for a simulation.
///
/// # Forces
///
/// [`new`](Self::new) selects how the potential calculates the forces
/// ([`Forces`]):
///
/// - Without a correlation method, the forces are the analytic gradient of
///   the energy
///   ([`Forces::Analytic`]). One call costs one calculation of the energy
///   and one gradient. The error of the forces is proportional to the
///   [residual](crate::ScfLimits::residual) of the limits. With the default
///   limits it is about 10⁻³ kcal/mol/Å.
/// - With MP2 or the coupled-cluster method, the forces are central finite
///   differences of the energy
///   ([`Forces::FiniteDifference`]), because the crate has no analytic
///   gradient of the MP2 energy. One call costs 6N + 1 calculations of the
///   energy for N atoms.
///
/// [`with_finite_differences`](Self::with_finite_differences) makes a
/// potential with finite differences for any options. Use it to check the
/// analytic forces.
///
/// # The start of each calculation
///
/// [`new`](Self::new) calculates the result at the positions of the
/// [`System`]. Each later calculation starts from the density of an
/// earlier result ([`Calculation::run_from`]). The calculation at the
/// positions of a call starts from the result of the previous call, or
/// from the result of `new` for the first call. The calculations of the
/// moved nuclei of the finite differences start from the result at the
/// positions of the call. The iteration then takes few rounds, and all
/// calculations stay on the same solution. Only the calculation at the
/// positions of a call uses the stability analysis of the unrestricted
/// method. It finds, for example, the point where a stretched bond
/// separates into two radicals.
///
/// # Errors
///
/// If any calculation of a call fails or does not converge, the call
/// returns a [`PotentialFailure`] with the first calculation that failed
/// and the reason. [`minimise`](mm_sim::minimise) then stops and returns
/// the error.
///
/// ```
/// use mm_qm::{Forces, HartreeFockPotential, HfOptions, System};
/// use mm_sim::{Limits, minimise};
/// use mm_space::{Conformer, Point3, Positions, add_hydrogens};
///
/// let water = mm_parse::smiles::molecule("O").unwrap();
/// let positions = Positions::new(&water, |_| Point3::ORIGIN).unwrap();
/// let water = add_hydrogens(Conformer::new(&water, &positions).unwrap()).unwrap();
///
/// let system = System::new(water.all_atom()).unwrap();
/// let mut potential = HartreeFockPotential::new(system, &HfOptions::default()).unwrap();
/// assert_eq!(potential.forces(), Forces::Analytic);
/// let limits = Limits { force: 0.1, ..Limits::default() };
/// let minimised = minimise(&mut potential, water.positions(), limits).unwrap();
/// assert!(minimised.converged);
/// // The O–H bond of water in STO-3G is 0.989 Å long.
/// let [oxygen, hydrogen, _] = minimised.positions.as_slice() else { panic!() };
/// assert!(((*hydrogen - *oxygen).length() - 0.989).abs() < 0.002);
/// ```
#[derive(Debug, Clone)]
pub struct HartreeFockPotential {
    system: System,
    /// The options of each calculation, without the correlation method. `mode`
    /// has it.
    options: HfOptions,
    mode: Mode,
    /// The result at the positions of the last call, or of `new` before
    /// the first call. It is the start of the next call.
    last: Option<HartreeFock>,
}

impl HartreeFockPotential {
    /// The distance that each nucleus moves in each direction for the
    /// finite differences, in ångströms: 10⁻³ bohr.
    ///
    /// The error of the central difference increases as the square of the
    /// step. The error from the convergence of the energy increases as the
    /// inverse of the step. With the default
    /// [`ScfLimits`](crate::ScfLimits), this step makes both errors less
    /// than about 10⁻³ kcal/mol/Å.
    pub const STEP: f64 = 1e-3 * BOHR_IN_ANGSTROM;

    /// Makes the potential of `system` with `options`, and calculates the
    /// result at the positions of `system`. That result is the start of
    /// the first call, and [`last`](Self::last) returns it until the first
    /// call.
    ///
    /// The forces are analytic if the options do not ask for a correlation
    /// method, and finite differences if they do
    /// ([`forces`](Self::forces)).
    ///
    /// # Errors
    ///
    /// Returns a [`CalculationError`] if the calculation at the positions
    /// of `system` fails, for example with [`NotComputed::NoBasis`] if the
    /// basis set does not cover an element.
    pub fn new(system: System, options: &HfOptions) -> Result<Self, CalculationError> {
        let mode = match options.correlation {
            Correlation::None => Mode::Analytic,
            correlation => Mode::FiniteDifference { correlation },
        };
        Self::with_mode(system, options, mode)
    }

    /// Makes the potential of `system` with `options` and the forces by
    /// finite differences ([`Forces::FiniteDifference`]), with or without
    /// a correlation method. It is the same as [`new`](Self::new) in all
    /// other respects.
    ///
    /// # Errors
    ///
    /// Returns a [`CalculationError`] in the same cases as
    /// [`new`](Self::new).
    pub fn with_finite_differences(
        system: System,
        options: &HfOptions,
    ) -> Result<Self, CalculationError> {
        let correlation = options.correlation;
        Self::with_mode(system, options, Mode::FiniteDifference { correlation })
    }

    /// Makes the potential of `system` with the settings of `options`
    /// other than the correlation method, and with `mode`.
    fn with_mode(
        system: System,
        options: &HfOptions,
        mode: Mode,
    ) -> Result<Self, CalculationError> {
        let mut potential = HartreeFockPotential {
            system,
            options: HfOptions {
                correlation: Correlation::None,
                ..options.clone()
            },
            mode,
            last: None,
        };
        let last = potential
            .calculation(potential.system.clone())?
            .run()?
            .hartree_fock;
        potential.last = Some(last);
        Ok(potential)
    }

    /// Returns how the potential calculates the forces.
    pub fn forces(&self) -> Forces {
        match self.mode {
            Mode::Analytic => Forces::Analytic,
            Mode::FiniteDifference { .. } => Forces::FiniteDifference,
        }
    }

    /// Returns the calculation of `system` with the options and the
    /// correlation method of the potential.
    ///
    /// # Errors
    ///
    /// Returns [`NotComputed::NoBasis`] if the basis set does not cover an
    /// element.
    fn calculation(&self, system: System) -> Result<Calculation, NotComputed> {
        let calculation = Calculation::new(system, &self.options)?;
        Ok(match self.mode {
            Mode::FiniteDifference { correlation } => calculation.with_correlation(correlation),
            Mode::Analytic => calculation,
        })
    }

    /// Returns the result at the positions of the last call, or `None` if
    /// the calculation at the positions of the last call failed. Before the
    /// first call, it is the result at the positions of the system of
    /// [`new`](Self::new). Use it to see the orbitals or ⟨S²⟩ along a
    /// simulation.
    pub fn last(&self) -> Option<&HartreeFock> {
        self.last.as_ref()
    }

    /// Returns the result and the total energy in hartree of the system
    /// with the nuclei at `positions`. The iteration starts from `start`,
    /// or from the guess of the method if `start` is `None`. The
    /// unrestricted method follows at most `instabilities` instabilities.
    ///
    /// # Errors
    ///
    /// Returns the [`FailureReason`] if the calculation cannot run or does
    /// not converge.
    fn calculate(
        &self,
        positions: &[Point3],
        start: Option<&HartreeFock>,
        instabilities: usize,
    ) -> Result<(HartreeFock, f64), FailureReason> {
        let system = self.system.with_positions(positions)?;
        let calculation = self.calculation(system)?.with_instabilities(instabilities);
        let found = match start {
            Some(start) => calculation.run_from(start),
            None => calculation.run(),
        }?;
        let energy = found.energy();
        Ok((found.hartree_fock, energy))
    }

    /// Returns the energy in hartree with the nuclei at `positions`, from
    /// the start `centre` and without the stability analysis.
    ///
    /// # Errors
    ///
    /// Returns the [`FailureReason`] if the calculation cannot run or does
    /// not converge.
    fn moved_energy(
        &self,
        positions: &[Point3],
        centre: &HartreeFock,
    ) -> Result<f64, FailureReason> {
        self.calculate(positions, Some(centre), 0)
            .map(|(_, energy)| energy)
    }
}

/// One calculation of the finite differences: the atom, the axis (0 for x)
/// and the direction (+1 or −1) of the movement.
#[derive(Debug, Clone, Copy)]
struct Displacement {
    atom: usize,
    axis: usize,
    sign: f64,
}

impl Displacement {
    /// Returns `positions` with the atom of this displacement moved.
    fn apply(self, positions: &[Point3]) -> Vec<Point3> {
        let along = |axis: usize| {
            if axis == self.axis {
                self.sign * HartreeFockPotential::STEP
            } else {
                0.0
            }
        };
        let shift = Vec3::new(along(0), along(1), along(2));
        positions
            .iter()
            .enumerate()
            .map(|(k, &point)| if k == self.atom { point + shift } else { point })
            .collect()
    }
}

impl HartreeFockPotential {
    /// Returns the derivative of the energy with respect to the position
    /// of each nucleus by central finite differences, in hartree for each
    /// ångström. `centre` is the result at `positions`.
    ///
    /// # Errors
    ///
    /// Returns [`PotentialFailure::Moved`] for the first calculation with a
    /// moved nucleus that failed.
    fn gradient_by_differences(
        &self,
        positions: &[Point3],
        centre: &HartreeFock,
    ) -> Result<Vec<Vec3>, PotentialFailure> {
        // The energies with each atom moved in the positive and the
        // negative direction along each axis, in the order of
        // `displacements`.
        let displacements: Vec<Displacement> = (0..positions.len())
            .flat_map(|atom| {
                (0..3)
                    .flat_map(move |axis| [1.0, -1.0].map(|sign| Displacement { atom, axis, sign }))
            })
            .collect();
        let threads = thread::available_parallelism().map_or(1, NonZeroUsize::get);
        let chunk = displacements.len().div_ceil(threads).max(1);
        let energies: Vec<Result<f64, FailureReason>> = thread::scope(|scope| {
            let handles: Vec<_> = displacements
                .chunks(chunk)
                .map(|part| {
                    scope.spawn(move || {
                        part.iter()
                            .map(|d| self.moved_energy(&d.apply(positions), centre))
                            .collect::<Vec<_>>()
                    })
                })
                .collect();
            handles
                .into_iter()
                .flat_map(|handle| handle.join().expect("a calculation does not panic"))
                .collect()
        });

        // The energies in the order of `displacements`, or the first failed
        // calculation with the atom that moved.
        let atom_ids = self.system.atom_ids();
        let values: Vec<f64> = displacements
            .iter()
            .zip(energies)
            .map(|(d, energy)| {
                energy.map_err(|reason| PotentialFailure::Moved {
                    atom: atom_ids[d.atom],
                    reason,
                })
            })
            .collect::<Result<_, _>>()?;
        // Each atom has six energies: +x, −x, +y, −y, +z, −z. Each pair is
        // the energy with the atom moved in the positive and the negative
        // direction along one axis.
        let slope = |plus: f64, minus: f64| (plus - minus) / (2.0 * HartreeFockPotential::STEP);
        let (sixes, _) = values.as_chunks::<6>();
        Ok(sixes
            .iter()
            .map(|&[xp, xm, yp, ym, zp, zm]| Vec3::new(slope(xp, xm), slope(yp, ym), slope(zp, zm)))
            .collect())
    }
}

impl Potential for HartreeFockPotential {
    type Error = PotentialFailure;

    fn atoms(&self) -> usize {
        self.system.nuclei().len()
    }

    fn add_forces(
        &mut self,
        positions: &[Point3],
        forces: &mut [Vec3],
    ) -> Result<f64, PotentialFailure> {
        assert_eq!(positions.len(), self.atoms(), "one position for each atom");
        assert_eq!(forces.len(), self.atoms(), "one force for each atom");
        let instabilities = self.options.instabilities;
        let (centre, energy) = self
            .calculate(positions, self.last.as_ref(), instabilities)
            .inspect_err(|_| self.last = None)
            .map_err(PotentialFailure::Positions)?;
        // The derivative of the energy with respect to the position of
        // each nucleus, in hartree for each ångström.
        let gradient = match self.mode {
            Mode::Analytic => Ok(centre
                .gradient()
                .into_iter()
                .map(|slope| slope * (1.0 / BOHR_IN_ANGSTROM))
                .collect()),
            Mode::FiniteDifference { .. } => self.gradient_by_differences(positions, &centre),
        };
        self.last = Some(centre);
        // The force is the negative of the gradient.
        for (force, slope) in forces.iter_mut().zip(gradient?) {
            *force -= slope * HARTREE_IN_KCAL_PER_MOL;
        }
        Ok(energy * HARTREE_IN_KCAL_PER_MOL)
    }
}

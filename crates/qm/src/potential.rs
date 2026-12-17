//! A potential of `mm-sim` with the Hartree–Fock energy, and the forces
//! by finite differences.

use std::num::NonZeroUsize;
use std::thread;

use mm_core::AtomId;
use mm_sim::Potential;
use mm_space::{Point3, Vec3};
use thiserror::Error;

use crate::calculation::{Calculation, CalculationError, HfOptions};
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
}

impl From<CalculationError> for FailureReason {
    fn from(error: CalculationError) -> FailureReason {
        match error {
            CalculationError::NotComputed(reason) => FailureReason::NotComputed(reason),
            CalculationError::NotConverged(last) => FailureReason::NotConverged {
                rounds: last.hartree_fock.rounds,
            },
        }
    }
}

/// The calculation of the last call of a [`HartreeFockPotential`] that
/// failed, and the reason.
#[derive(Debug, Clone, PartialEq, Error)]
pub enum PotentialFailure {
    /// The calculation at the positions of the call failed.
    #[error("the calculation at the positions failed")]
    Positions(#[source] FailureReason),
    /// A calculation with `atom` moved for the finite differences failed.
    #[error("the calculation with atom {atom} moved failed")]
    Moved {
        /// The atom that moved.
        atom: AtomId,
        /// The reason.
        #[source]
        reason: FailureReason,
    },
}

/// A [`Potential`] with the Hartree–Fock energy of a molecule, and the
/// forces by central finite differences.
///
/// The energy is the total energy of [`calculate`](crate::calculate), with
/// the MP2 correlation energy if the options ask for it, in kcal/mol. The
/// zero of energy is all nuclei and electrons at rest and infinitely far
/// apart, so the energy is a large negative number. Only differences of
/// energy have a meaning for a simulation.
///
/// The force on each nucleus along each axis is the energy difference
/// between the nucleus moved by [`STEP`](Self::STEP) in the positive and the
/// negative
/// direction, divided by the distance between the two positions. One
/// calculation of the forces is therefore 6N + 1 calculations of the
/// energy for N atoms. The calculations of the moved nuclei run in
/// parallel on the available processors.
///
/// [`new`](Self::new) calculates the result at the positions of the
/// [`System`]. Each later calculation starts from the density of an
/// earlier result ([`Calculation::run_from`]): the calculation at the
/// positions of a call starts from the result of the previous call, or
/// from the result of `new` for the first call, and the calculations of
/// the moved nuclei start from the result at the positions of the call. The iteration then takes few rounds, and all
/// calculations stay on the same solution. Only the calculation at the
/// positions of a call uses the stability analysis of the unrestricted
/// method. It finds, for example, the point where a stretched bond
/// separates into two radicals.
///
/// If any calculation of a call fails or does not converge, the energy and
/// all forces of the call are NaN. [`minimise`](mm_sim::minimise) then
/// stops. [`failure`](Self::failure) returns the first calculation that
/// failed and the reason. To read it after a minimisation, give the
/// minimisation `&mut potential` and not the potential itself.
///
/// ```
/// use mm_qm::{HartreeFockPotential, HfOptions, System};
/// use mm_sim::{Limits, minimise};
/// use mm_space::{Conformer, Point3, Positions, add_hydrogens};
///
/// let water = mm_parse::smiles::molecule("O").unwrap();
/// let positions = Positions::new(&water, |_| Point3::ORIGIN).unwrap();
/// let water = add_hydrogens(Conformer::new(&water, &positions).unwrap()).unwrap();
///
/// let system = System::new(water.all_atom()).unwrap();
/// let mut potential = HartreeFockPotential::new(system, &HfOptions::default()).unwrap();
/// let limits = Limits { force: 0.1, ..Limits::default() };
/// let minimised = minimise(&mut potential, water.positions(), limits).unwrap();
/// assert!(minimised.converged);
/// assert_eq!(potential.failure(), None);
/// // The O–H bond of water in STO-3G is 0.989 Å long.
/// let [oxygen, hydrogen, _] = minimised.positions.as_slice() else { panic!() };
/// assert!(((*hydrogen - *oxygen).length() - 0.989).abs() < 0.002);
/// ```
#[derive(Debug, Clone)]
pub struct HartreeFockPotential {
    system: System,
    options: HfOptions,
    /// The result at the positions of the last call, or of `new` before
    /// the first call. It is the start of the next call.
    last: Option<HartreeFock>,
    /// The first calculation of the last call that failed.
    failure: Option<PotentialFailure>,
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
    /// # Errors
    ///
    /// Returns a [`CalculationError`] if the calculation at the positions
    /// of `system` fails, for example with [`NotComputed::NoBasis`] if the
    /// basis set does not cover an element.
    pub fn new(system: System, options: &HfOptions) -> Result<Self, CalculationError> {
        let last = Calculation::new(system.clone(), options)?
            .run()?
            .hartree_fock;
        Ok(HartreeFockPotential {
            system,
            options: options.clone(),
            last: Some(last),
            failure: None,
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

    /// Returns the first calculation of the last call that failed, or
    /// `None` if every calculation of the last call converged.
    pub fn failure(&self) -> Option<&PotentialFailure> {
        self.failure.as_ref()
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
        let calculation =
            Calculation::new(system, &self.options)?.with_instabilities(instabilities);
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

    /// Records `failure`, sets each force to NaN and returns NaN as the
    /// energy.
    fn fail(&mut self, failure: PotentialFailure, forces: &mut [Vec3]) -> f64 {
        self.failure = Some(failure);
        forces.fill(Vec3::new(f64::NAN, f64::NAN, f64::NAN));
        f64::NAN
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

impl Potential for HartreeFockPotential {
    fn atoms(&self) -> usize {
        self.system.nuclei().len()
    }

    fn add_forces(&mut self, positions: &[Point3], forces: &mut [Vec3]) -> f64 {
        assert_eq!(positions.len(), self.atoms(), "one position for each atom");
        assert_eq!(forces.len(), self.atoms(), "one force for each atom");
        let instabilities = self.options.instabilities;
        let (centre, energy) = match self.calculate(positions, self.last.as_ref(), instabilities) {
            Ok(found) => found,
            Err(reason) => {
                self.last = None;
                return self.fail(PotentialFailure::Positions(reason), forces);
            }
        };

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
        let this = &*self;
        let centre_ref = &centre;
        let energies: Vec<Result<f64, FailureReason>> = thread::scope(|scope| {
            let handles: Vec<_> = displacements
                .chunks(chunk)
                .map(|part| {
                    scope.spawn(move || {
                        part.iter()
                            .map(|d| this.moved_energy(&d.apply(positions), centre_ref))
                            .collect::<Vec<_>>()
                    })
                })
                .collect();
            handles
                .into_iter()
                .flat_map(|handle| handle.join().expect("a calculation does not panic"))
                .collect()
        });

        self.last = Some(centre);
        // The first failed calculation, with the atom that moved.
        let failed = displacements.iter().zip(&energies).find_map(|(d, energy)| {
            energy.as_ref().err().map(|reason| PotentialFailure::Moved {
                atom: self.system.atom_ids()[d.atom],
                reason: reason.clone(),
            })
        });
        if let Some(failure) = failed {
            return self.fail(failure, forces);
        }
        self.failure = None;
        // Each atom has six energies: +x, −x, +y, −y, +z, −z.
        let values: Vec<f64> = energies
            .into_iter()
            .map(|energy| energy.expect("no calculation failed"))
            .collect();
        for (force, six) in forces.iter_mut().zip(values.chunks(6)) {
            let component = |axis: usize| {
                -(six[2 * axis] - six[2 * axis + 1]) / (2.0 * HartreeFockPotential::STEP)
            };
            *force += Vec3::new(component(0), component(1), component(2)) * HARTREE_IN_KCAL_PER_MOL;
        }
        energy * HARTREE_IN_KCAL_PER_MOL
    }
}

//! A potential of `mm-sim` with the Hartree–Fock energy, and the forces
//! by finite differences.

use std::num::NonZeroUsize;
use std::thread;

use mm_sim::Potential;
use mm_space::{AllAtom, Point3, Vec3};

use crate::basis::IncludedBasis;
use crate::calculation::{Calculation, HfOptions};
use crate::gaussian::GaussianIntegrals;
use crate::integrals::Integrals;
use crate::mp2::Core;
use crate::scf::{HartreeFock, Limits, NotComputed, run};
use crate::system::System;
use crate::{BOHR, HARTREE};

/// The distance that each nucleus moves in each direction for the finite
/// differences, in ångströms: 10⁻³ bohr.
///
/// The error of the central difference increases as the square of the
/// step. The error from the convergence of the energy increases as the
/// inverse of the step. With the default [`Limits`], this step makes both
/// errors less than about 10⁻³ kcal/mol/Å.
pub const STEP: f64 = 1e-3 * BOHR;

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
/// between the nucleus moved by [`STEP`] in the positive and the negative
/// direction, divided by the distance between the two positions. One
/// calculation of the forces is therefore 6N + 1 calculations of the
/// energy for N atoms. The calculations of the moved nuclei run in
/// parallel on the available processors.
///
/// Each calculation starts from the density of an earlier result
/// ([`hartree_fock_from`](crate::hartree_fock_from)): the calculation at
/// the positions of a call starts from the result of the previous call,
/// and the calculations of the moved nuclei start from the result at the
/// positions of the call. The iteration then takes few rounds, and all
/// calculations stay on the same solution. Only the calculation at the
/// positions of a call uses the stability analysis of the unrestricted
/// method. It finds, for example, the point where a stretched bond
/// separates into two radicals.
///
/// Near the distance where a stretched bond starts to separate into two
/// radicals, the unrestricted iteration converges slowly: it can take
/// several hundred rounds. With fewer [`rounds`](Limits::rounds), the
/// iteration to the separated result does not converge, and the result
/// stays on the solution of the earlier call for a few more calls. The
/// energy then changes by a step of about 1 kcal/mol when it moves to the
/// lower solution. For dynamics in which a bond breaks, set the rounds in
/// the options to about 1000.
///
/// If a calculation fails or does not converge, the energy or the force
/// that depends on it is NaN. [`minimise`](mm_sim::minimise) then stops.
///
/// ```
/// use mm_qm::{HfOptions, HartreeFockPotential};
/// use mm_sim::{Limits, minimise};
/// use mm_space::{Conformer, Point3, Positions, add_hydrogens};
///
/// let water = mm_parse::smiles::molecule("O").unwrap();
/// let positions = Positions::new(&water, |_| Point3::ORIGIN).unwrap();
/// let water = add_hydrogens(Conformer::new(&water, &positions).unwrap()).unwrap();
///
/// let potential = HartreeFockPotential::new(water.all_atom(), &HfOptions::default()).unwrap();
/// let limits = Limits { force: 0.1, ..Limits::default() };
/// let minimised = minimise(potential, water.positions(), limits).unwrap();
/// assert!(minimised.converged);
/// // The O–H bond of water in STO-3G is 0.989 Å long.
/// let [oxygen, hydrogen, _] = minimised.positions.as_slice() else { panic!() };
/// assert!(((*hydrogen - *oxygen).length() - 0.989).abs() < 0.002);
/// ```
#[derive(Debug, Clone)]
pub struct HartreeFockPotential {
    system: System,
    basis: IncludedBasis,
    mp2: Option<Core>,
    limits: Limits,
    /// The result at the positions of the last call, which is the start of
    /// the next call.
    last: Option<HartreeFock>,
}

impl HartreeFockPotential {
    /// Makes the potential of the molecule of `all_atom` with `options`.
    ///
    /// # Errors
    ///
    /// Returns [`NotComputed`] in the same cases as
    /// [`Calculation::new`].
    pub fn new(all_atom: AllAtom<'_>, options: &HfOptions) -> Result<Self, NotComputed> {
        let calculation = Calculation::new(all_atom, options)?;
        Ok(HartreeFockPotential {
            system: calculation.system().clone(),
            basis: options.basis,
            mp2: options.mp2,
            limits: options.limits,
            last: None,
        })
    }

    /// Returns the result at the positions of the last call, or `None` if
    /// there was no call or the last calculation failed. Use it to see the
    /// orbitals or ⟨S²⟩ along a simulation.
    pub fn last(&self) -> Option<&HartreeFock> {
        self.last.as_ref()
    }

    /// Returns the result and the total energy in hartree of the system
    /// with the nuclei at `positions`. The iteration starts from `start`,
    /// or from the guess of the method if `start` is `None`.
    fn calculate(
        &self,
        positions: &[Point3],
        start: Option<&HartreeFock>,
        limits: Limits,
    ) -> Result<(HartreeFock, f64), NotComputed> {
        let system = self.system.with_positions(positions)?;
        let integrals = GaussianIntegrals::new(&system, self.basis.basis_set())?;
        let repulsion = integrals.repulsion();
        let start = start.map(HartreeFock::spin_densities);
        let found = run(system, integrals, &repulsion, limits, start)?;
        let correlation = self
            .mp2
            .map_or(0.0, |core| found.mp2_with(&repulsion, core).correlation);
        let energy = found.energy + correlation;
        Ok((found, energy))
    }

    /// Returns the energy in hartree with the nuclei at `positions`, from
    /// the start `centre` and without the stability analysis, or NaN if the
    /// calculation fails or does not converge.
    fn moved_energy(&self, positions: &[Point3], centre: &HartreeFock) -> f64 {
        let limits = Limits {
            instabilities: 0,
            ..self.limits
        };
        // A potential reports a failed calculation as NaN, so the reason
        // is not kept.
        self.calculate(positions, Some(centre), limits)
            .ok()
            .filter(|(found, _)| found.converged)
            .map_or(f64::NAN, |(_, energy)| energy)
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
                self.sign * STEP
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
        // A potential reports a failed calculation as NaN, so the reason
        // is not kept.
        let centre = self
            .calculate(positions, self.last.as_ref(), self.limits)
            .ok()
            .filter(|(found, _)| found.converged);
        let Some((centre, energy)) = centre else {
            self.last = None;
            forces.fill(Vec3::new(f64::NAN, f64::NAN, f64::NAN));
            return f64::NAN;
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
        let energies: Vec<f64> = thread::scope(|scope| {
            let handles: Vec<_> = displacements
                .chunks(chunk)
                .map(|part| {
                    scope.spawn(move || {
                        part.iter()
                            .map(|d| this.moved_energy(&d.apply(positions), centre_ref))
                            .collect::<Vec<f64>>()
                    })
                })
                .collect();
            handles
                .into_iter()
                .flat_map(|handle| handle.join().expect("a calculation does not panic"))
                .collect()
        });

        // Each atom has six energies: +x, −x, +y, −y, +z, −z.
        for (force, six) in forces.iter_mut().zip(energies.chunks(6)) {
            let component = |axis: usize| -(six[2 * axis] - six[2 * axis + 1]) / (2.0 * STEP);
            *force += Vec3::new(component(0), component(1), component(2)) * HARTREE;
        }
        self.last = Some(centre);
        energy * HARTREE
    }
}

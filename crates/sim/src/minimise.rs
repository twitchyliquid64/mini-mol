//! Energy minimisation.

use mm_space::{NotFinite, Point3, Positions, Vec3};

use crate::{Potential, System};

/// The stop conditions for [`minimise`] and [`minimise_with`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Limits {
    /// The force tolerance, in kcal/mol/Å. Minimisation stops when the
    /// force on every atom is at or below this value.
    pub force: f64,
    /// The largest number of steps. Minimisation stops after this many
    /// steps even if it has not converged.
    pub steps: usize,
}

impl Default for Limits {
    /// Returns a force tolerance of 0.01 kcal/mol/Å and a limit of
    /// 10,000 steps.
    fn default() -> Limits {
        Limits {
            force: 0.01,
            steps: 10_000,
        }
    }
}

/// The result of [`minimise`] or [`minimise_with`].
#[derive(Debug, Clone, PartialEq)]
pub struct Minimised {
    pub positions: Positions,
    /// The energy at the final positions, in kcal/mol.
    pub energy: f64,
    /// The largest force on any atom at the final positions, in
    /// kcal/mol/Å. The value is NaN if a force is undefined.
    pub force: f64,
    /// The number of steps taken.
    pub steps: usize,
    /// `true` if the energy is finite and the largest force is at or
    /// below the force tolerance. `false` if minimisation stopped for
    /// another reason, such as the step limit, an energy that is not
    /// finite, or a force that is undefined.
    pub converged: bool,
}

/// A minimisation method: a rule that moves the atoms of a [`System`]
/// towards a local energy minimum, one step at a time.
///
/// A minimiser holds only the state of its method, for example a step
/// length. The [`System`] holds the positions, the energy and the forces.
/// [`Fire`] and [`SteepestDescent`] are minimisers. To add a method,
/// implement this trait. [`minimise_with`] and [`Minimisation`] then run
/// it.
///
/// ```
/// use mm_sim::{Limits, Minimiser, Potential, System, Uff, minimise_with};
/// use mm_space::{Conformer, Point3, Positions, add_hydrogens};
///
/// /// Moves each atom along the force on it, by a fixed factor.
/// struct Downhill;
///
/// impl Minimiser for Downhill {
///     fn step<P: Potential>(&mut self, system: &mut System<P>) {
///         system.move_atoms(|points, forces| {
///             for (point, force) in points.iter_mut().zip(forces) {
///                 *point += *force * 1e-4;
///             }
///         });
///     }
/// }
///
/// let water = mm_parse::smiles::parse("O").unwrap().into_molecule();
/// let positions = Positions::new(&water, |_| Point3::ORIGIN).unwrap();
/// let water = add_hydrogens(Conformer::new(&water, &positions).unwrap()).unwrap();
/// let uff = Uff::assign(water.all_atom()).unwrap();
///
/// let found = minimise_with(Downhill, uff, water.positions(), Limits::default()).unwrap();
/// assert!(found.converged);
/// ```
pub trait Minimiser {
    /// Moves the atoms of `system` one step.
    ///
    /// A step does not check the result. If the energy of the system is
    /// not finite, a further step does not make it finite.
    fn step<P: Potential>(&mut self, system: &mut System<P>);
}

/// Minimises the energy of `potential` from the positions `start` with
/// the FIRE method. [`Fire`] describes it. [`minimise_with`] does the
/// same with another method, and has the full description.
///
/// # Errors
///
/// Returns [`NotFinite`] if a final coordinate is infinite or NaN.
///
/// # Panics
///
/// Panics if `start` is not for the same number of atoms as
/// `potential`.
pub fn minimise<P: Potential>(
    potential: P,
    start: &Positions,
    limits: Limits,
) -> Result<Minimised, NotFinite> {
    minimise_with(Fire::new(), potential, start, limits)
}

/// Minimises the energy of `potential` from the positions `start` with
/// the method `minimiser`. Stops when the force on every atom is at or
/// below `limits.force`, or after `limits.steps` steps. Also stops if
/// the energy is not finite or a force is NaN. The result then has
/// `converged` set to `false`.
///
/// A force is NaN where the potential does not define it, for example
/// for two bonded atoms at the same position. Such a start does not give
/// a minimum.
///
/// The result is the nearest local minimum, which is not necessarily
/// the global minimum.
///
/// The result holds positions, not a conformer. Pass them to
/// [`Conformer::new`](mm_space::Conformer::new) to check that the
/// stereochemistry is unchanged. A start with large forces can invert a
/// stereocentre, and `Conformer::new` then returns an error.
///
/// To see the positions between steps, or to stop on another condition,
/// use a [`Minimisation`].
///
/// # Errors
///
/// Returns [`NotFinite`] if a final coordinate is infinite or NaN.
///
/// # Panics
///
/// Panics if `start` is not for the same number of atoms as
/// `potential`.
pub fn minimise_with<M: Minimiser, P: Potential>(
    minimiser: M,
    potential: P,
    start: &Positions,
    limits: Limits,
) -> Result<Minimised, NotFinite> {
    let mut run = Minimisation::with(minimiser, potential, start);
    while run.energy().is_finite() && run.force() > limits.force && run.steps() < limits.steps {
        run.step();
    }
    Ok(Minimised {
        positions: run.positions()?,
        energy: run.energy(),
        force: run.force(),
        steps: run.steps(),
        converged: run.energy().is_finite() && run.force() <= limits.force,
    })
}

/// An energy minimisation that advances one step at a time: a
/// [`System`], the [`Minimiser`] that moves its atoms, and the number of
/// steps taken.
///
/// [`minimise_with`] runs a `Minimisation` to a stop condition. Use a
/// `Minimisation` directly to read the positions between steps, for
/// example to show the minimisation as it runs, or to stop on a
/// condition of your own.
///
/// The default method is [`Fire`].
///
/// A `Minimisation` owns its potential. To minimise with a potential that
/// you keep, pass a mutable reference: `&mut P` is also a [`Potential`].
///
/// ```
/// use mm_sim::{Minimisation, SteepestDescent, Uff};
/// use mm_space::{Conformer, Point3, Positions, add_hydrogens};
///
/// let ethanol = mm_parse::smiles::parse("CCO").unwrap().into_molecule();
/// let points = [[-1.27, 0.25, 0.0], [0.0, -0.57, 0.0], [1.14, 0.29, 0.0]];
/// let positions = Positions::from_points(points.map(Point3::from)).unwrap();
/// let ethanol = add_hydrogens(Conformer::new(&ethanol, &positions).unwrap()).unwrap();
/// let mut uff = Uff::assign(ethanol.all_atom()).unwrap();
///
/// let mut fire = Minimisation::new(&mut uff, ethanol.positions());
/// let start = fire.energy();
/// while fire.force() > 0.1 {
///     fire.step();
/// }
/// assert!(fire.energy() < start);
///
/// // The same with another method.
/// let method = SteepestDescent::new();
/// let mut descent = Minimisation::with(method, &mut uff, ethanol.positions());
/// while descent.force() > 0.1 {
///     descent.step();
/// }
/// assert!(descent.energy() < start);
/// ```
#[derive(Debug, Clone)]
pub struct Minimisation<P: Potential, M: Minimiser = Fire> {
    system: System<P>,
    minimiser: M,
    steps: usize,
}

impl<P: Potential> Minimisation<P> {
    /// Starts a minimisation of `potential` from the positions `start`
    /// with the FIRE method. Calculates the energy and the forces at
    /// `start`.
    ///
    /// # Panics
    ///
    /// Panics if `start` is not for the same number of atoms as
    /// `potential`.
    pub fn new(potential: P, start: &Positions) -> Minimisation<P> {
        Minimisation::with(Fire::new(), potential, start)
    }
}

impl<P: Potential, M: Minimiser> Minimisation<P, M> {
    /// Starts a minimisation of `potential` from the positions `start`
    /// with the method `minimiser`. Calculates the energy and the forces
    /// at `start`.
    ///
    /// # Panics
    ///
    /// Panics if `start` is not for the same number of atoms as
    /// `potential`.
    pub fn with(minimiser: M, potential: P, start: &Positions) -> Minimisation<P, M> {
        Minimisation {
            system: System::new(potential, start),
            minimiser,
            steps: 0,
        }
    }

    /// Moves the atoms one step, and calculates the energy and the forces
    /// at the new positions.
    ///
    /// A step does not check the result. If the energy is not finite, a
    /// further step does not make it finite.
    pub fn step(&mut self) {
        self.steps += 1;
        self.minimiser.step(&mut self.system);
    }

    /// Returns the system: the positions, the energy and the forces.
    pub fn system(&self) -> &System<P> {
        &self.system
    }

    /// Returns the minimiser.
    pub fn minimiser(&self) -> &M {
        &self.minimiser
    }

    /// Returns the potential.
    pub fn potential(&self) -> &P {
        self.system.potential()
    }

    /// Returns the energy at the current positions, in kcal/mol.
    pub fn energy(&self) -> f64 {
        self.system.energy()
    }

    /// Returns the largest force on any atom at the current positions, in
    /// kcal/mol/Å. Returns NaN if a force is NaN.
    pub fn force(&self) -> f64 {
        self.system.largest_force()
    }

    /// Returns the number of steps taken.
    pub fn steps(&self) -> usize {
        self.steps
    }

    /// Returns the current positions. The method does not check that
    /// they are finite.
    pub fn points(&self) -> &[Point3] {
        self.system.points()
    }

    /// Returns the current positions.
    ///
    /// # Errors
    ///
    /// Returns [`NotFinite`] if a coordinate is infinite or NaN.
    pub fn positions(&self) -> Result<Positions, NotFinite> {
        self.system.positions()
    }
}

/// The FIRE minimisation method (Bitzek et al., Phys. Rev. Lett. 97,
/// 170201, 2006).
///
/// FIRE gives the atoms velocities and mixes each velocity with the
/// direction of the force. It increases the time step while the motion
/// decreases the energy, and sets the velocities to zero when the motion
/// increases the energy.
///
/// A `Fire` holds the velocities and the time step. Use one `Fire` for
/// one [`System`]. If the number of atoms changes, the method starts
/// again with the atoms at rest.
#[derive(Debug, Clone, PartialEq)]
pub struct Fire {
    velocity: Vec<Vec3>,
    /// The time step.
    time_step: f64,
    /// The fraction of the velocity that the method replaces with a
    /// velocity of the same magnitude along the force.
    mix: f64,
    /// The number of consecutive steps in which the motion decreased the
    /// energy.
    downhill: usize,
}

impl Fire {
    const FIRST_STEP: f64 = 0.005;
    const LONGEST_STEP: f64 = 0.04;
    const MIX: f64 = 0.1;
    /// The largest displacement of an atom in one step, in Å.
    const REACH: f64 = 0.1;

    /// Returns the method at its start: the atoms at rest and the first
    /// time step.
    pub fn new() -> Fire {
        Fire {
            velocity: Vec::new(),
            time_step: Self::FIRST_STEP,
            mix: Self::MIX,
            downhill: 0,
        }
    }
}

impl Default for Fire {
    /// Returns the method at its start, as [`Fire::new`] does.
    fn default() -> Fire {
        Fire::new()
    }
}

impl Minimiser for Fire {
    fn step<P: Potential>(&mut self, system: &mut System<P>) {
        if self.velocity.len() != system.len() {
            *self = Fire::new();
            self.velocity.resize(system.len(), Vec3::ZERO);
        }
        let forces = system.forces();
        let power: f64 = forces
            .iter()
            .zip(&self.velocity)
            .map(|(f, v)| f.dot(*v))
            .sum();
        if power > 0.0 {
            // Mix the velocity with the direction of the force.
            let speed = norm(&self.velocity);
            let pull = norm(forces);
            let mix = self.mix;
            for (v, f) in self.velocity.iter_mut().zip(forces) {
                *v = *v * (1.0 - mix) + *f * (mix * speed / pull);
            }
            self.downhill += 1;
            if self.downhill > 5 {
                self.time_step = (self.time_step * 1.1).min(Self::LONGEST_STEP);
                self.mix *= 0.99;
            }
        } else {
            self.velocity.fill(Vec3::ZERO);
            self.time_step *= 0.5;
            self.mix = Self::MIX;
            self.downhill = 0;
        }
        let time_step = self.time_step;
        let velocity = &mut self.velocity;
        system.move_atoms(|points, forces| {
            for ((point, v), f) in points.iter_mut().zip(velocity).zip(forces) {
                *v += *f * time_step;
                let mut moved = *v * time_step;
                if moved.length() > Self::REACH {
                    moved = moved * (Self::REACH / moved.length());
                }
                *point += moved;
            }
        });
    }
}

/// The steepest descent minimisation method with an adaptive step.
///
/// Each step moves every atom along the force on it. The atom with the
/// largest force moves by the step length. If the step decreases the
/// energy, the method keeps it and increases the step length. If not,
/// the method restores the positions and halves the step length.
///
/// Steepest descent is reliable far from a minimum, where the forces are
/// large. Near a minimum it needs many more steps than [`Fire`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SteepestDescent {
    /// The displacement of the atom with the largest force, in Å.
    reach: f64,
}

impl SteepestDescent {
    const FIRST_REACH: f64 = 0.01;
    const LONGEST_REACH: f64 = 0.1;

    /// Returns the method at its start, with a step length of 0.01 Å.
    pub fn new() -> SteepestDescent {
        SteepestDescent {
            reach: Self::FIRST_REACH,
        }
    }
}

impl Default for SteepestDescent {
    /// Returns the method at its start, as [`SteepestDescent::new`] does.
    fn default() -> SteepestDescent {
        SteepestDescent::new()
    }
}

impl Minimiser for SteepestDescent {
    fn step<P: Potential>(&mut self, system: &mut System<P>) {
        let (energy, largest) = (system.energy(), system.largest_force());
        if largest.is_nan() || largest <= 0.0 {
            // Every force is zero or a force is NaN, so there is no
            // direction in which to move the atoms.
            return;
        }
        let scale = self.reach / largest;
        system.move_atoms(|points, forces| {
            for (point, force) in points.iter_mut().zip(forces) {
                *point += *force * scale;
            }
        });
        if system.energy() < energy {
            self.reach = (self.reach * 1.2).min(Self::LONGEST_REACH);
        } else {
            // The energy did not decrease, or it is NaN.
            system.revert();
            self.reach *= 0.5;
        }
    }
}

/// Returns the square root of the sum of the squared lengths of
/// `vectors`.
fn norm(vectors: &[Vec3]) -> f64 {
    vectors
        .iter()
        .map(|v| v.length_squared())
        .sum::<f64>()
        .sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A potential for one atom with an energy of NaN and a force of
    /// `force` on the atom.
    struct Broken {
        force: Vec3,
    }

    impl Potential for Broken {
        fn atoms(&self) -> usize {
            1
        }

        fn add_forces(&mut self, _: &[Point3], forces: &mut [Vec3]) -> f64 {
            forces[0] += self.force;
            f64::NAN
        }
    }

    fn one_atom() -> Positions {
        Positions::from_points([Point3::ORIGIN]).unwrap()
    }

    #[test]
    fn an_energy_that_is_not_a_number_does_not_converge() {
        let found = minimise(Broken { force: Vec3::ZERO }, &one_atom(), Limits::default()).unwrap();
        assert!(!found.converged);
        assert_eq!(found.steps, 0);
    }

    #[test]
    fn a_force_that_is_not_a_number_does_not_converge() {
        let nan = Vec3::new(f64::NAN, 0.0, 0.0);
        let found = minimise(Broken { force: nan }, &one_atom(), Limits::default()).unwrap();
        assert!(!found.converged);
        assert!(found.force.is_nan());
    }
}

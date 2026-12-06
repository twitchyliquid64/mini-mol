//! Energy minimisation.

use mm_space::{NotFinite, Point3, Positions, Vec3};

use crate::Potential;

/// The stop conditions for [`minimise`].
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

/// The result of [`minimise`].
#[derive(Debug, Clone, PartialEq)]
pub struct Minimised {
    pub positions: Positions,
    /// The energy at the final positions, in kcal/mol.
    pub energy: f64,
    /// The largest force on any atom at the final positions, in
    /// kcal/mol/Å.
    pub force: f64,
    /// The number of steps taken.
    pub steps: usize,
    /// `true` if the largest force is at or below the force tolerance.
    /// `false` if minimisation stopped for another reason, such as the
    /// step limit.
    pub converged: bool,
}

/// Minimises the energy of `potential` from the positions `start`. Stops
/// when the force on every atom is at or below `limits.force`, or after
/// `limits.steps` steps.
///
/// The result is the nearest local minimum, which is not necessarily
/// the global minimum.
///
/// The result holds positions, not a conformer. Pass them to
/// [`Conformer::new`](mm_space::Conformer::new) to check that the
/// stereochemistry is unchanged. A start with large forces can invert a
/// stereocentre, and `Conformer::new` then returns an error.
///
/// The method is FIRE. [`Fire`] describes it. To see the positions
/// between steps, or to stop on another condition, use a [`Fire`]
/// directly.
///
/// # Errors
///
/// Returns [`NotFinite`] if a final coordinate is infinite or NaN.
///
/// # Panics
///
/// Panics if `start` is not for the same number of atoms as
/// `potential`.
pub fn minimise<P: Potential + ?Sized>(
    potential: &P,
    start: &Positions,
    limits: Limits,
) -> Result<Minimised, NotFinite> {
    let mut fire = Fire::new(potential, start);
    while fire.energy().is_finite() && fire.force() > limits.force && fire.steps() < limits.steps {
        fire.step();
    }
    Ok(Minimised {
        positions: fire.positions()?,
        energy: fire.energy(),
        force: fire.force(),
        steps: fire.steps(),
        converged: fire.force() <= limits.force,
    })
}

/// An energy minimisation that advances one step at a time: the
/// positions of the atoms, their velocities, and the state of the method.
///
/// [`minimise`] runs a `Fire` to a stop condition. Use a `Fire` directly
/// to read the positions between steps, for example to show the
/// minimisation as it runs, or to stop on a condition of your own.
///
/// The method is FIRE (Bitzek et al., Phys. Rev. Lett. 97, 170201,
/// 2006). It gives the atoms velocities and mixes each velocity with
/// the direction of the force. It increases the time step while the
/// motion decreases the energy, and sets the velocities to zero when
/// the motion increases the energy.
///
/// A `Fire` owns its potential. To minimise with a potential that you
/// keep, pass a reference: `&P` is also a [`Potential`].
///
/// ```
/// use mm_sim::{Fire, Uff};
/// use mm_space::{Conformer, Point3, Positions, add_hydrogens};
///
/// let ethanol = mm_parse::smiles::parse("CCO").unwrap().into_molecule();
/// let points = [[-1.27, 0.25, 0.0], [0.0, -0.57, 0.0], [1.14, 0.29, 0.0]];
/// let positions = Positions::from_points(points.map(Point3::from)).unwrap();
/// let ethanol = add_hydrogens(Conformer::new(&ethanol, &positions).unwrap()).unwrap();
/// let uff = Uff::assign(ethanol.all_atom()).unwrap();
///
/// let mut fire = Fire::new(uff, &ethanol.positions);
/// let start = fire.energy();
/// while fire.force() > 0.1 {
///     fire.step();
/// }
/// assert!(fire.energy() < start);
/// ```
#[derive(Debug, Clone)]
pub struct Fire<P: Potential> {
    potential: P,
    at: Vec<Point3>,
    velocity: Vec<Vec3>,
    /// The force on each atom at `at`.
    forces: Vec<Vec3>,
    /// The energy at `at`.
    energy: f64,
    /// The largest force in `forces`.
    force: f64,
    /// The time step.
    time_step: f64,
    /// The fraction of the velocity that turns towards the force.
    mix: f64,
    /// The number of consecutive steps in which the motion decreased the
    /// energy.
    downhill: usize,
    steps: usize,
}

impl<P: Potential> Fire<P> {
    const FIRST_STEP: f64 = 0.005;
    const LONGEST_STEP: f64 = 0.04;
    const MIX: f64 = 0.1;
    /// The largest displacement of an atom in one step, in Å.
    const REACH: f64 = 0.1;

    /// Starts a minimisation of `potential` from the positions `start`,
    /// with the atoms at rest. Calculates the energy and the forces at
    /// `start`.
    ///
    /// # Panics
    ///
    /// Panics if `start` is not for the same number of atoms as
    /// `potential`.
    pub fn new(potential: P, start: &Positions) -> Fire<P> {
        assert_eq!(
            start.len(),
            potential.atoms(),
            "the positions and the potential are for the same atoms"
        );
        let at = start.as_slice().to_vec();
        let count = at.len();
        let mut fire = Fire {
            potential,
            at,
            velocity: vec![Vec3::ZERO; count],
            forces: vec![Vec3::ZERO; count],
            energy: 0.0,
            force: 0.0,
            time_step: Self::FIRST_STEP,
            mix: Self::MIX,
            downhill: 0,
            steps: 0,
        };
        fire.evaluate();
        fire
    }

    /// Moves the atoms one step, and calculates the energy and the forces
    /// at the new positions.
    ///
    /// A step does not check the result. If the energy is not finite, a
    /// further step does not make it finite.
    pub fn step(&mut self) {
        self.steps += 1;
        let power: f64 = self
            .forces
            .iter()
            .zip(&self.velocity)
            .map(|(f, v)| f.dot(*v))
            .sum();
        if power > 0.0 {
            // Turn the velocity towards the force.
            let speed = norm(&self.velocity);
            let pull = norm(&self.forces);
            let mix = self.mix;
            for (v, f) in self.velocity.iter_mut().zip(&self.forces) {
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
        for ((point, v), f) in self.at.iter_mut().zip(&mut self.velocity).zip(&self.forces) {
            *v += *f * time_step;
            let mut moved = *v * time_step;
            if moved.length() > Self::REACH {
                moved = moved * (Self::REACH / moved.length());
            }
            *point += moved;
        }
        self.evaluate();
    }

    /// Calculates the energy, the forces and the largest force at the
    /// current positions.
    fn evaluate(&mut self) {
        self.forces.fill(Vec3::ZERO);
        self.energy = self.potential.add_forces(&self.at, &mut self.forces);
        self.force = self.forces.iter().map(|f| f.length()).fold(0.0, f64::max);
    }

    /// Returns the potential.
    pub fn potential(&self) -> &P {
        &self.potential
    }

    /// Returns the energy at the current positions, in kcal/mol.
    pub fn energy(&self) -> f64 {
        self.energy
    }

    /// Returns the largest force on any atom at the current positions, in
    /// kcal/mol/Å.
    pub fn force(&self) -> f64 {
        self.force
    }

    /// Returns the number of steps taken.
    pub fn steps(&self) -> usize {
        self.steps
    }

    /// Returns the current positions, without a check.
    pub fn points(&self) -> &[Point3] {
        &self.at
    }

    /// Returns the current positions.
    ///
    /// # Errors
    ///
    /// Returns [`NotFinite`] if a coordinate is infinite or NaN.
    pub fn positions(&self) -> Result<Positions, NotFinite> {
        Positions::from_points(self.at.iter().copied())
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

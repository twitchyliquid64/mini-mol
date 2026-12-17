//! Molecular dynamics: the motion of atoms under a potential.

use mm_space::{AllAtom, NotFinite, Point3, Positions, Vec3};

use crate::{Potential, System};

/// The factor that converts an acceleration from kcal/mol/Å per atomic
/// mass unit to Å/fs².
const ACCELERATION: f64 = 4.184e-4;
/// Boltzmann's constant, in kcal/mol/K.
const BOLTZMANN: f64 = 0.001_987_204_1;

/// The moving atoms of a molecular dynamics simulation: a [`System`],
/// and the mass and the velocity of each atom.
///
/// An [`Integrator`] advances a `Dynamics` with [`kick`](Self::kick),
/// [`drift`](Self::drift) and [`move_atoms`](Self::move_atoms). The
/// energy and the forces always agree with the positions.
///
/// Time is in femtoseconds, energy in kcal/mol, temperature in kelvin,
/// mass in atomic mass units and velocity in Å/fs.
#[derive(Debug, Clone)]
pub struct Dynamics<P: Potential> {
    system: System<P>,
    masses: Vec<f64>,
    velocities: Vec<Vec3>,
}

impl<P: Potential> Dynamics<P> {
    /// Makes the dynamics of the molecule of `start` under `potential`.
    /// The atoms start at the positions of `start` with zero velocity.
    ///
    /// The mass of an atom is its isotope mass number if it has one, and
    /// otherwise the atomic weight of its element.
    ///
    /// # Errors
    ///
    /// Returns the error of `potential` if the calculation at the
    /// positions of `start` fails.
    ///
    /// # Panics
    ///
    /// Panics if `potential` is not for the same number of atoms as
    /// `start`.
    pub fn new(potential: P, start: AllAtom<'_>) -> Result<Dynamics<P>, P::Error> {
        let masses = start
            .molecule()
            .atoms()
            .map(|atom| match atom.isotope {
                Some(mass_number) => f64::from(mass_number),
                None => start.element(atom.id()).atomic_weight(),
            })
            .collect();
        Ok(Dynamics {
            system: System::new(potential, start.positions())?,
            masses,
            velocities: vec![Vec3::ZERO; start.len()],
        })
    }

    /// Sets the velocity of every atom to a random value from the
    /// Maxwell–Boltzmann distribution at temperature `kelvin`.
    ///
    /// The method then removes the velocity of the centre of mass and
    /// scales the velocities so that the
    /// [`temperature`](Self::temperature) is `kelvin`. The same `seed`
    /// gives the same velocities.
    pub fn heat(&mut self, kelvin: f64, seed: u64) {
        let mut random = Random(seed);
        for (velocity, &mass) in self.velocities.iter_mut().zip(&self.masses) {
            *velocity = random.thermal(kelvin, mass);
        }
        let total: f64 = self.masses.iter().sum();
        let drift = self
            .velocities
            .iter()
            .zip(&self.masses)
            .fold(Vec3::ZERO, |sum, (v, &mass)| sum + *v * mass)
            / total;
        for velocity in &mut self.velocities {
            *velocity -= drift;
        }
        // The removal of the centre-of-mass velocity lowers the
        // temperature. Scale the velocities to restore it.
        let now = self.temperature();
        if now > 0.0 {
            let scale = (kelvin / now).sqrt();
            for velocity in &mut self.velocities {
                *velocity = *velocity * scale;
            }
        }
    }

    /// Changes the velocity of each atom by its acceleration multiplied
    /// by `femtoseconds`. The acceleration is the force on the atom at
    /// the current positions, divided by its mass. The positions do not
    /// change.
    pub fn kick(&mut self, femtoseconds: f64) {
        let moving = self.velocities.iter_mut().zip(&self.masses);
        for ((velocity, &mass), force) in moving.zip(self.system.forces()) {
            *velocity += *force * (ACCELERATION / mass) * femtoseconds;
        }
    }

    /// Moves each atom by its velocity multiplied by `femtoseconds`, then
    /// calculates the energy and the forces at the new positions.
    ///
    /// # Errors
    ///
    /// Returns the error of the potential if the calculation at the new
    /// positions fails. The atoms then stay at the positions from before
    /// the move.
    pub fn drift(&mut self, femtoseconds: f64) -> Result<(), P::Error> {
        self.move_atoms(|points, velocities, _| {
            for (point, velocity) in points.iter_mut().zip(velocities) {
                *point += *velocity * femtoseconds;
            }
        })
    }

    /// Moves the atoms, then calculates the energy and the forces at the
    /// new positions.
    ///
    /// `change` receives the positions and the velocities, which it can
    /// modify, and the masses. Use this method for an integrator that
    /// changes the velocities between two partial moves, such as
    /// [`Langevin`]. The potential is then evaluated once for the step.
    ///
    /// # Errors
    ///
    /// Returns the error of the potential if the calculation at the new
    /// positions fails. The atoms then stay at the positions from before
    /// the move, and the velocities keep the change.
    pub fn move_atoms(
        &mut self,
        change: impl FnOnce(&mut [Point3], &mut [Vec3], &[f64]),
    ) -> Result<(), P::Error> {
        let (velocities, masses) = (&mut self.velocities, &self.masses);
        self.system
            .move_atoms(|points, _| change(points, velocities, masses))
    }

    /// Returns the system: the positions, the energy and the forces.
    pub fn system(&self) -> &System<P> {
        &self.system
    }

    /// Returns the mass of each atom, in atomic mass units.
    pub fn masses(&self) -> &[f64] {
        &self.masses
    }

    /// Returns the velocity of each atom, in Å/fs.
    pub fn velocities(&self) -> &[Vec3] {
        &self.velocities
    }

    /// Returns the potential energy at the current positions, in
    /// kcal/mol.
    pub fn potential_energy(&self) -> f64 {
        self.system.energy()
    }

    /// Returns the kinetic energy of the atoms, in kcal/mol.
    pub fn kinetic_energy(&self) -> f64 {
        let twice: f64 = self
            .velocities
            .iter()
            .zip(&self.masses)
            .map(|(v, &mass)| mass * v.length_squared())
            .sum();
        0.5 * twice / ACCELERATION
    }

    /// Returns the sum of the potential and kinetic energy, in kcal/mol.
    pub fn total_energy(&self) -> f64 {
        self.potential_energy() + self.kinetic_energy()
    }

    /// Returns the temperature that corresponds to the kinetic energy,
    /// in kelvin, with three degrees of freedom for each atom. Returns
    /// zero if there are no atoms.
    pub fn temperature(&self) -> f64 {
        let freedoms = 3 * self.system.len();
        match freedoms {
            0 => 0.0,
            _ => 2.0 * self.kinetic_energy() / (freedoms as f64 * BOLTZMANN),
        }
    }

    /// Returns the current positions of the atoms.
    ///
    /// # Errors
    ///
    /// Returns [`NotFinite`] if a coordinate of an atom is infinite or
    /// NaN.
    pub fn positions(&self) -> Result<Positions, NotFinite> {
        self.system.positions()
    }
}

/// An integration method: a rule that advances the positions and the
/// velocities of a [`Dynamics`] by one time step.
///
/// [`VelocityVerlet`] and [`Langevin`] are integrators. To add a method,
/// implement this trait. A [`Simulation`] then runs it.
pub trait Integrator {
    /// Advances `dynamics` by one time step of `femtoseconds`.
    ///
    /// # Errors
    ///
    /// Returns the error of the potential if a calculation fails. The
    /// step then stops, and the velocities can be from a part of the step.
    fn step<P: Potential>(
        &mut self,
        dynamics: &mut Dynamics<P>,
        femtoseconds: f64,
    ) -> Result<(), P::Error>;
}

/// The velocity Verlet integrator.
///
/// It conserves the total energy over a long run if the time step is
/// short compared with the fastest motion in the system. With hydrogens,
/// the fastest motion is a bond stretch with a period of about 10 fs,
/// and the usual time step is 0.5 to 1 fs.
///
/// There is no thermostat. The integrator conserves the total energy,
/// not the temperature. If the initial conformation is strained, the
/// energy that it releases stays in the molecule as heat.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct VelocityVerlet;

impl Integrator for VelocityVerlet {
    fn step<P: Potential>(
        &mut self,
        dynamics: &mut Dynamics<P>,
        femtoseconds: f64,
    ) -> Result<(), P::Error> {
        dynamics.kick(0.5 * femtoseconds);
        dynamics.drift(femtoseconds)?;
        dynamics.kick(0.5 * femtoseconds);
        Ok(())
    }
}

/// The Langevin integrator: velocity Verlet with a thermostat.
///
/// Each step applies friction to the velocity of each atom and adds a
/// random velocity. The two together keep the average temperature at the
/// target, as collisions with a solvent do. The total energy is not
/// conserved.
///
/// The splitting is BAOAB (Leimkuhler and Matthews, Appl. Math. Res.
/// Express 2013, 34): half a velocity change from the forces, half a
/// move, the friction and the random velocity, half a move, and half a
/// velocity change from the new forces.
///
/// The random velocities come from a generator that the integrator
/// holds. The same seed gives the same run.
#[derive(Debug, Clone, PartialEq)]
pub struct Langevin {
    kelvin: f64,
    /// The friction coefficient, in 1/fs.
    friction: f64,
    random: Random,
}

impl Langevin {
    /// Returns an integrator with a target temperature of `kelvin` and a
    /// friction coefficient of `friction`, in 1/fs. `seed` selects the
    /// sequence of random velocities.
    ///
    /// The friction sets how fast the temperature approaches the target:
    /// in a time of about `1 / friction`. A common value is 0.001 to
    /// 0.01 per femtosecond. With a friction of zero, the integrator is
    /// velocity Verlet.
    pub fn new(kelvin: f64, friction: f64, seed: u64) -> Langevin {
        Langevin {
            kelvin,
            friction,
            random: Random(seed),
        }
    }

    /// Returns the target temperature, in kelvin.
    pub fn kelvin(&self) -> f64 {
        self.kelvin
    }

    /// Returns the friction coefficient, in 1/fs.
    pub fn friction(&self) -> f64 {
        self.friction
    }
}

impl Integrator for Langevin {
    fn step<P: Potential>(
        &mut self,
        dynamics: &mut Dynamics<P>,
        femtoseconds: f64,
    ) -> Result<(), P::Error> {
        let half = 0.5 * femtoseconds;
        // The fraction of each velocity that remains after the friction.
        let kept = (-self.friction * femtoseconds).exp();
        let added = (1.0 - kept * kept).sqrt();
        let (kelvin, random) = (self.kelvin, &mut self.random);
        dynamics.kick(half);
        dynamics.move_atoms(|points, velocities, masses| {
            for ((point, velocity), &mass) in points.iter_mut().zip(velocities).zip(masses) {
                *point += *velocity * half;
                *velocity = *velocity * kept + random.thermal(kelvin, mass) * added;
                *point += *velocity * half;
            }
        })?;
        dynamics.kick(half);
        Ok(())
    }
}

/// A molecular dynamics simulation: a [`Dynamics`], the [`Integrator`]
/// that advances it, and the simulated time.
///
/// Time is in femtoseconds, energy in kcal/mol, temperature in kelvin.
///
/// The default integrator is [`VelocityVerlet`], which conserves the
/// total energy and has no thermostat. [`Simulation::with`] takes another
/// integrator, for example [`Langevin`], which keeps the temperature.
///
/// During a run the simulation does not validate the coordinates, and a
/// time step that is too long can make them diverge.
/// [`positions`](Self::positions) returns an error if a coordinate is
/// not finite. [`Conformer::new`](mm_space::Conformer::new) on the
/// result returns an error if a stereocentre has inverted.
///
/// A `Simulation` owns its potential. To simulate with a potential that
/// you keep, pass a mutable reference: `&mut P` is also a [`Potential`].
#[derive(Debug, Clone)]
pub struct Simulation<P: Potential, I: Integrator = VelocityVerlet> {
    dynamics: Dynamics<P>,
    integrator: I,
    time: f64,
}

impl<P: Potential> Simulation<P> {
    /// Makes a simulation of the molecule of `start` under `potential`
    /// with the velocity Verlet integrator. The atoms start at the
    /// positions of `start` with zero velocity.
    ///
    /// The mass of an atom is its isotope mass number if it has one, and
    /// otherwise the atomic weight of its element.
    ///
    /// # Errors
    ///
    /// Returns the error of `potential` if the calculation at the
    /// positions of `start` fails.
    ///
    /// # Panics
    ///
    /// Panics if `potential` is not for the same number of atoms as
    /// `start`.
    pub fn new(potential: P, start: AllAtom<'_>) -> Result<Simulation<P>, P::Error> {
        Simulation::with(VelocityVerlet, potential, start)
    }
}

impl<P: Potential, I: Integrator> Simulation<P, I> {
    /// Makes a simulation of the molecule of `start` under `potential`
    /// with the integrator `integrator`. The atoms start at the positions
    /// of `start` with zero velocity.
    ///
    /// # Errors
    ///
    /// Returns the error of `potential` if the calculation at the
    /// positions of `start` fails.
    ///
    /// # Panics
    ///
    /// Panics if `potential` is not for the same number of atoms as
    /// `start`.
    pub fn with(
        integrator: I,
        potential: P,
        start: AllAtom<'_>,
    ) -> Result<Simulation<P, I>, P::Error> {
        Ok(Simulation {
            dynamics: Dynamics::new(potential, start)?,
            integrator,
            time: 0.0,
        })
    }

    /// Sets the velocity of every atom to a random value from the
    /// Maxwell–Boltzmann distribution at temperature `kelvin`, as
    /// [`Dynamics::heat`] describes. The same `seed` gives the same
    /// velocities.
    pub fn heat(&mut self, kelvin: f64, seed: u64) {
        self.dynamics.heat(kelvin, seed);
    }

    /// Advances the simulation by one time step of `femtoseconds`.
    ///
    /// # Errors
    ///
    /// Returns the error of the potential if a calculation fails. The
    /// time then does not advance. Do not continue the simulation: the
    /// velocities can be from a part of the step.
    pub fn step(&mut self, femtoseconds: f64) -> Result<(), P::Error> {
        self.integrator.step(&mut self.dynamics, femtoseconds)?;
        self.time += femtoseconds;
        Ok(())
    }

    /// Advances the simulation by `steps` time steps of `femtoseconds`
    /// each.
    ///
    /// # Errors
    ///
    /// Returns the error of the potential if a calculation fails, as
    /// [`step`](Self::step) describes. The steps after it do not run.
    pub fn run(&mut self, steps: usize, femtoseconds: f64) -> Result<(), P::Error> {
        (0..steps).try_for_each(|_| self.step(femtoseconds))
    }

    /// Returns the positions, the velocities and the masses of the atoms.
    pub fn dynamics(&self) -> &Dynamics<P> {
        &self.dynamics
    }

    /// Returns the integrator.
    pub fn integrator(&self) -> &I {
        &self.integrator
    }

    /// Returns the simulated time, in femtoseconds.
    pub fn time(&self) -> f64 {
        self.time
    }

    /// Returns the potential energy at the current positions, in
    /// kcal/mol.
    pub fn potential_energy(&self) -> f64 {
        self.dynamics.potential_energy()
    }

    /// Returns the kinetic energy of the atoms, in kcal/mol.
    pub fn kinetic_energy(&self) -> f64 {
        self.dynamics.kinetic_energy()
    }

    /// Returns the sum of the potential and kinetic energy, in kcal/mol.
    /// A stable run with [`VelocityVerlet`] keeps this value almost
    /// constant.
    pub fn total_energy(&self) -> f64 {
        self.dynamics.total_energy()
    }

    /// Returns the temperature that corresponds to the kinetic energy,
    /// in kelvin, with three degrees of freedom for each atom. Returns
    /// zero if there are no atoms.
    pub fn temperature(&self) -> f64 {
        self.dynamics.temperature()
    }

    /// Returns the current positions of the atoms.
    ///
    /// # Errors
    ///
    /// Returns [`NotFinite`] if a coordinate of an atom is infinite or
    /// NaN.
    pub fn positions(&self) -> Result<Positions, NotFinite> {
        self.dynamics.positions()
    }
}

/// A pseudo-random number generator (SplitMix64). The same seed gives
/// the same sequence.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Random(u64);

impl Random {
    /// Returns a uniform value in the range [0, 1).
    fn uniform(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
    }

    /// Returns a value from the normal distribution with mean 0 and
    /// standard deviation 1 (Box–Muller transform).
    fn normal(&mut self) -> f64 {
        let (a, b) = (1.0 - self.uniform(), self.uniform());
        (-2.0 * a.ln()).sqrt() * (std::f64::consts::TAU * b).cos()
    }

    /// Returns a velocity from the Maxwell–Boltzmann distribution at
    /// temperature `kelvin` for an atom of mass `mass`, in Å/fs.
    fn thermal(&mut self, kelvin: f64, mass: f64) -> Vec3 {
        let spread = (BOLTZMANN * kelvin * ACCELERATION / mass).sqrt();
        Vec3::new(self.normal(), self.normal(), self.normal()) * spread
    }
}

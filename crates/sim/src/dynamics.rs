//! Molecular dynamics: the motion of atoms under a potential.

use mm_space::{AllAtom, NotFinite, Point3, Positions, Vec3};

use crate::Potential;

/// The factor that converts an acceleration from kcal/mol/Å per atomic
/// mass unit to Å/fs².
const ACCELERATION: f64 = 4.184e-4;
/// Boltzmann's constant, in kcal/mol/K.
const BOLTZMANN: f64 = 0.001_987_204_1;

/// A molecular dynamics simulation: the position and velocity of each
/// atom of a molecule, which move under a [`Potential`].
///
/// Time is in femtoseconds, energy in kcal/mol, temperature in kelvin.
///
/// The integrator is velocity Verlet. It conserves the total energy
/// over a long run if the time step is short compared with the fastest
/// motion in the system. With hydrogens, the fastest motion is a bond
/// stretch with a period of about 10 fs, and the usual time step is 0.5
/// to 1 fs.
///
/// There is no thermostat. The simulation conserves the total energy,
/// not the temperature. If the initial conformation is strained, the
/// energy that it releases stays in the molecule as heat.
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
pub struct Simulation<P: Potential> {
    potential: P,
    masses: Vec<f64>,
    at: Vec<Point3>,
    velocities: Vec<Vec3>,
    forces: Vec<Vec3>,
    potential_energy: f64,
    time: f64,
}

impl<P: Potential> Simulation<P> {
    /// Makes a simulation of the molecule of `start` under `potential`.
    /// The atoms start at the positions of `start` with zero velocity.
    ///
    /// The mass of an atom is its isotope mass number if it has one, and
    /// otherwise the atomic weight of its element.
    ///
    /// # Panics
    ///
    /// Panics if `potential` is not for the same number of atoms as
    /// `start`.
    pub fn new(mut potential: P, start: AllAtom<'_>) -> Simulation<P> {
        let at = start.as_slice().to_vec();
        let masses = start
            .molecule()
            .atoms()
            .map(|atom| match atom.isotope {
                Some(mass_number) => f64::from(mass_number),
                None => atom.element.atomic_weight(),
            })
            .collect();
        let mut forces = vec![Vec3::ZERO; at.len()];
        let potential_energy = potential.add_forces(&at, &mut forces);
        Simulation {
            potential,
            masses,
            velocities: vec![Vec3::ZERO; at.len()],
            at,
            forces,
            potential_energy,
            time: 0.0,
        }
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
            let spread = (BOLTZMANN * kelvin * ACCELERATION / mass).sqrt();
            *velocity = Vec3::new(random.normal(), random.normal(), random.normal()) * spread;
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

    /// Advances the simulation by one time step of `femtoseconds`.
    pub fn step(&mut self, femtoseconds: f64) {
        let dt = femtoseconds;
        for i in 0..self.at.len() {
            let acceleration = self.forces[i] * (ACCELERATION / self.masses[i]);
            self.velocities[i] += acceleration * (0.5 * dt);
            self.at[i] += self.velocities[i] * dt;
        }
        self.forces.fill(Vec3::ZERO);
        self.potential_energy = self.potential.add_forces(&self.at, &mut self.forces);
        for i in 0..self.at.len() {
            let acceleration = self.forces[i] * (ACCELERATION / self.masses[i]);
            self.velocities[i] += acceleration * (0.5 * dt);
        }
        self.time += dt;
    }

    /// Advances the simulation by `steps` time steps of `femtoseconds`
    /// each.
    pub fn run(&mut self, steps: usize, femtoseconds: f64) {
        for _ in 0..steps {
            self.step(femtoseconds);
        }
    }

    /// Returns the simulated time, in femtoseconds.
    pub fn time(&self) -> f64 {
        self.time
    }

    /// Returns the potential energy at the current positions, in
    /// kcal/mol.
    pub fn potential_energy(&self) -> f64 {
        self.potential_energy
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
    /// A stable run keeps this value almost constant.
    pub fn total_energy(&self) -> f64 {
        self.potential_energy + self.kinetic_energy()
    }

    /// Returns the temperature that corresponds to the kinetic energy,
    /// in kelvin, with three degrees of freedom for each atom. Returns
    /// zero if there are no atoms.
    pub fn temperature(&self) -> f64 {
        let freedoms = 3 * self.at.len();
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
        Positions::from_points(self.at.iter().copied())
    }
}

/// A pseudo-random number generator (SplitMix64). The same seed gives
/// the same sequence.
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
}

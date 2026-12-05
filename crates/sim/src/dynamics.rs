//! Atoms moving under a potential.

use mm_space::{AllAtom, NotFinite, Point3, Positions, Vec3};

use crate::Potential;

/// What an acceleration in kcal/mol/Å per atomic mass unit is in Å/fs².
const ACCELERATION: f64 = 4.184e-4;
/// Boltzmann's constant, in kcal/mol/K.
const BOLTZMANN: f64 = 0.001_987_204_1;

/// A molecule in motion: where each atom is and how fast it is going,
/// under a [`Potential`].
///
/// Time is in femtoseconds, energy in kcal/mol, temperature in kelvin.
///
/// The atoms move by the velocity Verlet scheme, which loses and gains
/// no energy over a long run so long as the step is short beside the
/// fastest motion there is. With hydrogens that is a bond stretching
/// every 10 fs or so, and 0.5 to 1 fs is the usual step.
///
/// Nothing holds the temperature: the total energy is what stays the
/// same, and the heat a strained start lets go of stays in the molecule.
///
/// While it runs the atoms are bare numbers, which a step too long can
/// send anywhere. [`positions`](Self::positions) is where they are
/// checked: it fails if any has gone off to infinity, and making a
/// [`Conformer`](mm_space::Conformer) of what it gives fails if a centre
/// has been knocked into its other hand.
#[derive(Debug, Clone)]
pub struct Simulation<'p, P: Potential + ?Sized> {
    potential: &'p P,
    masses: Vec<f64>,
    at: Vec<Point3>,
    velocities: Vec<Vec3>,
    forces: Vec<Vec3>,
    potential_energy: f64,
    time: f64,
}

impl<'p, P: Potential + ?Sized> Simulation<'p, P> {
    /// The molecule of `start`, at rest in that shape, under `potential`.
    ///
    /// # Panics
    ///
    /// If `potential` is not for as many atoms as `start` has.
    pub fn new(potential: &'p P, start: AllAtom<'_>) -> Simulation<'p, P> {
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

    /// Gives every atom a velocity at random, as a gas at `kelvin` has
    /// them, with no drift of the whole. The same `seed` gives the same
    /// velocities.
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
        // Taking the drift out took some heat with it.
        let now = self.temperature();
        if now > 0.0 {
            let scale = (kelvin / now).sqrt();
            for velocity in &mut self.velocities {
                *velocity = *velocity * scale;
            }
        }
    }

    /// Moves the atoms on by `femtoseconds`.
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

    /// Takes `steps` steps of `femtoseconds` each.
    pub fn run(&mut self, steps: usize, femtoseconds: f64) {
        for _ in 0..steps {
            self.step(femtoseconds);
        }
    }

    /// How long it has run, in femtoseconds.
    pub fn time(&self) -> f64 {
        self.time
    }

    /// The energy of the atoms' places, in kcal/mol.
    pub fn potential_energy(&self) -> f64 {
        self.potential_energy
    }

    /// The energy of the atoms' motion, in kcal/mol.
    pub fn kinetic_energy(&self) -> f64 {
        let twice: f64 = self
            .velocities
            .iter()
            .zip(&self.masses)
            .map(|(v, &mass)| mass * v.length_squared())
            .sum();
        0.5 * twice / ACCELERATION
    }

    /// Potential and kinetic energy together, which a good run keeps
    /// the same.
    pub fn total_energy(&self) -> f64 {
        self.potential_energy + self.kinetic_energy()
    }

    /// The temperature the atoms' motion amounts to, in kelvin.
    pub fn temperature(&self) -> f64 {
        let freedoms = 3 * self.at.len();
        match freedoms {
            0 => 0.0,
            _ => 2.0 * self.kinetic_energy() / (freedoms as f64 * BOLTZMANN),
        }
    }

    /// Where the atoms are now, if every one is still somewhere.
    pub fn positions(&self) -> Result<Positions, NotFinite> {
        Positions::from_points(self.at.iter().copied())
    }
}

/// Numbers at random, the same for the same seed (SplitMix64).
struct Random(u64);

impl Random {
    /// From 0 up to but not 1.
    fn uniform(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
    }

    /// From the normal distribution of mean 0 and spread 1 (Box-Muller).
    fn normal(&mut self) -> f64 {
        let (a, b) = (1.0 - self.uniform(), self.uniform());
        (-2.0 * a.ln()).sqrt() * (std::f64::consts::TAU * b).cos()
    }
}

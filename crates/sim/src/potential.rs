//! The interface between a simulation and a force field.

use mm_space::{Point3, Vec3};

/// The force that a term adds to an atom where the force is undefined.
pub(crate) const UNDEFINED: Vec3 = Vec3::new(f64::NAN, f64::NAN, f64::NAN);

/// A potential energy function: an energy that depends on the positions
/// of the atoms, and the force on each atom.
///
/// Energies are in kcal/mol and distances in ångströms, so a force is in
/// kcal/mol/Å.
///
/// A potential is for a fixed number of atoms, which
/// [`atoms`](Self::atoms) returns. Its methods take plain slices of that
/// length, not a [`Positions`](mm_space::Positions), because a
/// simulation moves the atoms many times between the points where it
/// validates them.
///
/// The methods that calculate an energy take `&mut self`. A potential can
/// hold state that depends on the positions, for example a neighbour list
/// that it updates when the atoms move. To use a potential that you keep,
/// pass a mutable reference: `&mut P` is also a `Potential`. A
/// `Box<dyn Potential>` is a potential whose type is selected at run
/// time.
///
/// A force can be undefined, for example on two bonded atoms at the same
/// position. An undefined force is NaN. [`minimise`](crate::minimise)
/// then stops and does not report convergence.
pub trait Potential {
    /// Returns the number of atoms that this potential is for.
    fn atoms(&self) -> usize;

    /// Returns the energy with the atoms at `positions`, and adds the
    /// force on each atom to the matching element of `forces`.
    ///
    /// # Panics
    ///
    /// Panics if the length of `positions` or `forces` is not equal to
    /// [`atoms`](Self::atoms).
    fn add_forces(&mut self, positions: &[Point3], forces: &mut [Vec3]) -> f64;

    /// Returns the energy with the atoms at `positions`.
    ///
    /// # Panics
    ///
    /// Panics if the length of `positions` is not equal to
    /// [`atoms`](Self::atoms).
    fn energy(&mut self, positions: &[Point3]) -> f64 {
        let mut forces = vec![Vec3::ZERO; positions.len()];
        self.add_forces(positions, &mut forces)
    }
}

impl<P: Potential + ?Sized> Potential for &mut P {
    fn atoms(&self) -> usize {
        (**self).atoms()
    }

    fn add_forces(&mut self, positions: &[Point3], forces: &mut [Vec3]) -> f64 {
        (**self).add_forces(positions, forces)
    }

    fn energy(&mut self, positions: &[Point3]) -> f64 {
        (**self).energy(positions)
    }
}

impl<P: Potential + ?Sized> Potential for Box<P> {
    fn atoms(&self) -> usize {
        (**self).atoms()
    }

    fn add_forces(&mut self, positions: &[Point3], forces: &mut [Vec3]) -> f64 {
        (**self).add_forces(positions, forces)
    }

    fn energy(&mut self, positions: &[Point3]) -> f64 {
        (**self).energy(positions)
    }
}

/// The sum of two potentials for the same atoms. The energy is the sum
/// of the two energies, and the force on each atom is the sum of the
/// two forces.
///
/// # Panics
///
/// Every method panics if the two potentials are for different numbers
/// of atoms.
impl<A: Potential, B: Potential> Potential for (A, B) {
    fn atoms(&self) -> usize {
        assert_eq!(self.0.atoms(), self.1.atoms(), "potentials for other atoms");
        self.0.atoms()
    }

    fn add_forces(&mut self, positions: &[Point3], forces: &mut [Vec3]) -> f64 {
        assert_eq!(self.0.atoms(), self.1.atoms(), "potentials for other atoms");
        self.0.add_forces(positions, forces) + self.1.add_forces(positions, forces)
    }

    fn energy(&mut self, positions: &[Point3]) -> f64 {
        assert_eq!(self.0.atoms(), self.1.atoms(), "potentials for other atoms");
        self.0.energy(positions) + self.1.energy(positions)
    }
}

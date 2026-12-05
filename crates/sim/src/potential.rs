//! What a simulation asks of a force field.

use mm_space::{Point3, Vec3};

/// An energy that depends on where atoms are, and the forces it puts on
/// them.
///
/// Energies are in kcal/mol and distances in ångströms, so a force is in
/// kcal/mol/Å.
///
/// A potential is for a fixed number of atoms, [`atoms`](Self::atoms),
/// and works on bare slices of that length, not on a
/// [`Positions`](mm_space::Positions): a simulation moves its atoms many
/// times between the moments anyone asks whether they still make a
/// conformer.
pub trait Potential {
    /// How many atoms this is a potential for.
    fn atoms(&self) -> usize;

    /// The energy with the atoms at `positions`, and the force on each
    /// atom, added to what `forces` holds.
    ///
    /// # Panics
    ///
    /// If `positions` or `forces` is not [`atoms`](Self::atoms) long.
    fn add_forces(&self, positions: &[Point3], forces: &mut [Vec3]) -> f64;

    /// The energy with the atoms at `positions`.
    ///
    /// # Panics
    ///
    /// If `positions` is not [`atoms`](Self::atoms) long.
    fn energy(&self, positions: &[Point3]) -> f64 {
        let mut forces = vec![Vec3::ZERO; positions.len()];
        self.add_forces(positions, &mut forces)
    }
}

impl<P: Potential + ?Sized> Potential for &P {
    fn atoms(&self) -> usize {
        (**self).atoms()
    }

    fn add_forces(&self, positions: &[Point3], forces: &mut [Vec3]) -> f64 {
        (**self).add_forces(positions, forces)
    }

    fn energy(&self, positions: &[Point3]) -> f64 {
        (**self).energy(positions)
    }
}

/// Two potentials for the same atoms, added: the energy is the sum of
/// the two, and so are the forces.
///
/// # Panics
///
/// From any of its methods, if the two are not for as many atoms as
/// each other.
impl<A: Potential, B: Potential> Potential for (A, B) {
    fn atoms(&self) -> usize {
        assert_eq!(self.0.atoms(), self.1.atoms(), "potentials for other atoms");
        self.0.atoms()
    }

    fn add_forces(&self, positions: &[Point3], forces: &mut [Vec3]) -> f64 {
        assert_eq!(self.0.atoms(), self.1.atoms(), "potentials for other atoms");
        self.0.add_forces(positions, forces) + self.1.add_forces(positions, forces)
    }

    fn energy(&self, positions: &[Point3]) -> f64 {
        assert_eq!(self.0.atoms(), self.1.atoms(), "potentials for other atoms");
        self.0.energy(positions) + self.1.energy(positions)
    }
}

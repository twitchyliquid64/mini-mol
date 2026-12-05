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

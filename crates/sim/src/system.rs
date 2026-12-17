//! The state that a minimiser or an integrator advances: the positions
//! of the atoms, and the energy and the forces at those positions.

use mm_space::{NotFinite, Point3, Positions, Vec3};

use crate::Potential;

/// The atoms of a simulation under a [`Potential`]: the position of each
/// atom, the force on each atom, and the energy.
///
/// A `System` calculates the energy and the forces when it is made and
/// after each [`move_atoms`](Self::move_atoms). The energy and the forces
/// therefore always agree with the positions. A
/// [`Minimiser`](crate::Minimiser) or an
/// [`Integrator`](crate::Integrator) decides where the atoms move. It
/// does not evaluate the potential.
///
/// A `System` keeps the state before the last move.
/// [`revert`](Self::revert) restores that state, for a method that
/// rejects a step that increases the energy.
///
/// A `System` owns its potential. To use a potential that you keep, pass
/// a mutable reference: `&mut P` is also a [`Potential`].
///
/// ```
/// use mm_sim::{System, Uff};
/// use mm_space::{Conformer, Point3, Positions, Vec3, add_hydrogens};
///
/// let water = mm_parse::smiles::molecule("O").unwrap();
/// let positions = Positions::new(&water, |_| Point3::ORIGIN).unwrap();
/// let water = add_hydrogens(Conformer::new(&water, &positions).unwrap()).unwrap();
/// let uff = Uff::assign(water.all_atom()).unwrap();
///
/// let mut system = System::new(uff, water.positions()).unwrap();
/// let start = system.energy();
/// // Move the oxygen by 0.5 Å. The bonds are then too long or too short.
/// system.move_atoms(|points, _| points[0] += Vec3::new(0.5, 0.0, 0.0)).unwrap();
/// assert!(system.energy() > start);
/// system.revert();
/// assert_eq!(system.energy(), start);
/// ```
#[derive(Debug, Clone)]
pub struct System<P: Potential> {
    potential: P,
    now: Evaluated,
    /// The state before the last move. It is equal to `now` if no atom
    /// has moved.
    before: Evaluated,
}

/// The positions of the atoms, and the energy and the forces that the
/// potential gives at those positions.
#[derive(Debug, Clone)]
struct Evaluated {
    at: Vec<Point3>,
    forces: Vec<Vec3>,
    energy: f64,
    /// The largest force in `forces`, or NaN if a force is NaN.
    largest_force: f64,
}

impl Evaluated {
    /// Calculates the energy and the forces of `potential` at `at`.
    ///
    /// # Errors
    ///
    /// Returns the error of `potential` if the calculation fails. The
    /// energy and the forces are then not specified.
    fn evaluate<P: Potential>(&mut self, potential: &mut P) -> Result<(), P::Error> {
        self.forces.fill(Vec3::ZERO);
        self.energy = potential.add_forces(&self.at, &mut self.forces)?;
        self.largest_force = largest(self.forces.iter().map(|force| force.length()));
        Ok(())
    }

    /// Copies the positions, the energy and the forces of `other`. The
    /// method does not allocate.
    fn copy_from(&mut self, other: &Evaluated) {
        self.at.copy_from_slice(&other.at);
        self.forces.copy_from_slice(&other.forces);
        self.energy = other.energy;
        self.largest_force = other.largest_force;
    }
}

impl<P: Potential> System<P> {
    /// Makes a system with the atoms at the positions `start`. Calculates
    /// the energy and the forces at `start`.
    ///
    /// # Errors
    ///
    /// Returns the error of `potential` if the calculation at `start`
    /// fails.
    ///
    /// # Panics
    ///
    /// Panics if `start` is not for the same number of atoms as
    /// `potential`.
    pub fn new(mut potential: P, start: &Positions) -> Result<System<P>, P::Error> {
        assert_eq!(
            start.len(),
            potential.atoms(),
            "the positions and the potential are for the same atoms"
        );
        let mut now = Evaluated {
            at: start.as_slice().to_vec(),
            forces: vec![Vec3::ZERO; start.len()],
            energy: 0.0,
            largest_force: 0.0,
        };
        now.evaluate(&mut potential)?;
        Ok(System {
            potential,
            before: now.clone(),
            now,
        })
    }

    /// Moves the atoms, then calculates the energy and the forces at the
    /// new positions.
    ///
    /// `change` receives the positions, which it modifies, and the force
    /// on each atom at the positions before the change.
    ///
    /// The method does not check the result. If a position is not finite
    /// after the change, the energy and the forces are usually not finite.
    ///
    /// # Errors
    ///
    /// Returns the error of the potential if the calculation at the new
    /// positions fails. The system then has the positions, the energy and
    /// the forces from before the change, and [`revert`](Self::revert)
    /// changes nothing.
    pub fn move_atoms(
        &mut self,
        change: impl FnOnce(&mut [Point3], &[Vec3]),
    ) -> Result<(), P::Error> {
        std::mem::swap(&mut self.now, &mut self.before);
        self.now.at.copy_from_slice(&self.before.at);
        change(&mut self.now.at, &self.before.forces);
        self.now
            .evaluate(&mut self.potential)
            .inspect_err(|_| self.now.copy_from(&self.before))
    }

    /// Restores the positions, the energy and the forces from before the
    /// last [`move_atoms`](Self::move_atoms). The method does not
    /// evaluate the potential.
    ///
    /// A second call restores the state after that move. A call before
    /// the first move changes nothing.
    pub fn revert(&mut self) {
        std::mem::swap(&mut self.now, &mut self.before);
    }

    /// Returns the potential.
    pub fn potential(&self) -> &P {
        &self.potential
    }

    /// Returns the number of atoms.
    pub fn len(&self) -> usize {
        self.now.at.len()
    }

    /// Returns `true` if the system has no atoms.
    pub fn is_empty(&self) -> bool {
        self.now.at.is_empty()
    }

    /// Returns the current positions. The method does not check that
    /// they are finite.
    pub fn points(&self) -> &[Point3] {
        &self.now.at
    }

    /// Returns the force on each atom at the current positions, in
    /// kcal/mol/Å. A force that the potential does not define is NaN.
    pub fn forces(&self) -> &[Vec3] {
        &self.now.forces
    }

    /// Returns the energy at the current positions, in kcal/mol.
    pub fn energy(&self) -> f64 {
        self.now.energy
    }

    /// Returns the largest force on any atom at the current positions, in
    /// kcal/mol/Å. Returns NaN if a force is NaN.
    pub fn largest_force(&self) -> f64 {
        self.now.largest_force
    }

    /// Returns the current positions.
    ///
    /// # Errors
    ///
    /// Returns [`NotFinite`] if a coordinate is infinite or NaN.
    pub fn positions(&self) -> Result<Positions, NotFinite> {
        Positions::from_points(self.now.at.iter().copied())
    }
}

/// Returns the largest of `lengths`, or 0 if there are none. Returns NaN
/// if a length is NaN. The function does not use `f64::max`, because
/// `f64::max` ignores NaN.
fn largest(lengths: impl IntoIterator<Item = f64>) -> f64 {
    lengths
        .into_iter()
        .try_fold(0.0, |most: f64, length| {
            (!length.is_nan()).then(|| most.max(length))
        })
        .unwrap_or(f64::NAN)
}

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
/// The method is FIRE (Bitzek et al., Phys. Rev. Lett. 97, 170201,
/// 2006). It gives the atoms velocities and mixes each velocity with
/// the direction of the force. It increases the time step while the
/// motion decreases the energy, and sets the velocities to zero when
/// the motion increases the energy.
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
    const FIRST_STEP: f64 = 0.005;
    const LONGEST_STEP: f64 = 0.04;
    const MIX: f64 = 0.1;
    /// The largest displacement of an atom in one step, in Å.
    const REACH: f64 = 0.1;

    let mut at: Vec<Point3> = start.as_slice().to_vec();
    let count = at.len();
    let mut velocity = vec![Vec3::ZERO; count];
    let mut forces = vec![Vec3::ZERO; count];
    let (mut step, mut mix, mut downhill) = (FIRST_STEP, MIX, 0);
    let mut steps = 0;
    let (energy, force, converged) = loop {
        forces.fill(Vec3::ZERO);
        let energy = potential.add_forces(&at, &mut forces);
        let greatest = forces.iter().map(|f| f.length()).fold(0.0, f64::max);
        if !energy.is_finite() || greatest <= limits.force || steps >= limits.steps {
            break (energy, greatest, greatest <= limits.force);
        }
        steps += 1;

        let power: f64 = forces.iter().zip(&velocity).map(|(f, v)| f.dot(*v)).sum();
        if power > 0.0 {
            // Turn the velocity towards the force.
            let speed = velocity
                .iter()
                .map(|v| v.length_squared())
                .sum::<f64>()
                .sqrt();
            let pull = forces
                .iter()
                .map(|f| f.length_squared())
                .sum::<f64>()
                .sqrt();
            for (v, f) in velocity.iter_mut().zip(&forces) {
                *v = *v * (1.0 - mix) + *f * (mix * speed / pull);
            }
            downhill += 1;
            if downhill > 5 {
                step = (step * 1.1).min(LONGEST_STEP);
                mix *= 0.99;
            }
        } else {
            velocity.fill(Vec3::ZERO);
            step *= 0.5;
            mix = MIX;
            downhill = 0;
        }
        for ((point, v), f) in at.iter_mut().zip(&mut velocity).zip(&forces) {
            *v += *f * step;
            let mut moved = *v * step;
            if moved.length() > REACH {
                moved = moved * (REACH / moved.length());
            }
            *point += moved;
        }
    };
    Ok(Minimised {
        positions: Positions::from_points(at)?,
        energy,
        force,
        steps,
        converged,
    })
}

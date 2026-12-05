//! Finding a shape of lower energy.

use mm_space::{NotFinite, Point3, Positions, Vec3};

use crate::Potential;

/// When to stop minimising.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Limits {
    /// Stop once no atom has a force on it greater than this, in
    /// kcal/mol/Å.
    pub force: f64,
    /// Stop after this many steps, wherever that has got to.
    pub steps: usize,
}

impl Default for Limits {
    /// A force of 0.01 kcal/mol/Å, or 10,000 steps.
    fn default() -> Limits {
        Limits {
            force: 0.01,
            steps: 10_000,
        }
    }
}

/// Where minimising ended.
#[derive(Debug, Clone, PartialEq)]
pub struct Minimised {
    pub positions: Positions,
    /// The energy there, in kcal/mol.
    pub energy: f64,
    /// The greatest force left on any atom, in kcal/mol/Å.
    pub force: f64,
    /// How many steps were taken.
    pub steps: usize,
    /// Whether the force fell below the limit, as against the steps
    /// running out.
    pub converged: bool,
}

/// Moves atoms downhill from `start` until the forces on them are small:
/// to the nearest shape where the energy is lowest, which need not be
/// the lowest there is.
///
/// The result is positions, not a conformer. Make one of it to learn
/// whether the molecule is still the one it was: a start bad enough can
/// push a centre through to its other hand, and that is then an error
/// from [`Conformer::new`](mm_space::Conformer::new), not a wrong
/// molecule carried on with.
///
/// The method is FIRE (Bitzek and others, Phys. Rev. Lett. 97, 170201,
/// 2006): the atoms are given velocities and steered downhill, speeding
/// up while that lowers the energy and stopping dead when it does not.
///
/// # Panics
///
/// If `start` is not for as many atoms as `potential`.
pub fn minimise<P: Potential + ?Sized>(
    potential: &P,
    start: &Positions,
    limits: Limits,
) -> Result<Minimised, NotFinite> {
    const FIRST_STEP: f64 = 0.005;
    const LONGEST_STEP: f64 = 0.04;
    const MIX: f64 = 0.1;
    /// No atom moves further than this in one step, in Å.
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

//! Rigid motions: rotations and translations.

use crate::{Angle, Direction, Point3, Vec3};

/// A rigid motion: a rotation followed by a translation.
///
/// A rigid motion keeps every distance, every angle and every chirality.
/// The constructors make only rotations and translations, so a `Rigid`
/// cannot reflect, scale or shear. A molecule moved by a rigid motion
/// therefore has the same conformation at a different position and
/// orientation.
///
/// ```
/// use mm_space::{Angle, Direction, Point3, Rigid, Vec3};
///
/// let quarter = Rigid::rotation(Direction::Z, Angle::from_degrees(90.0));
/// let moved = quarter.then(Rigid::translation(Vec3::new(0.0, 0.0, 5.0)));
/// let p = moved.apply(Point3::new(1.0, 0.0, 0.0));
/// assert!(p.distance(Point3::new(0.0, 1.0, 5.0)) < 1e-12);
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Rigid {
    /// The rotation, as the rows of a rotation matrix. The rows are
    /// orthonormal and right-handed.
    rows: [Vec3; 3],
    /// The translation, applied after the rotation.
    shift: Vec3,
}

impl Rigid {
    /// The identity motion, which moves no point.
    pub const IDENTITY: Rigid = Rigid {
        rows: [
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        ],
        shift: Vec3::ZERO,
    };

    /// Makes a translation by `step`, with no rotation.
    pub const fn translation(step: Vec3) -> Rigid {
        Rigid {
            shift: step,
            ..Rigid::IDENTITY
        }
    }

    /// Makes a rotation by `angle` about the line through the origin
    /// along `axis`.
    ///
    /// The sign follows the right-hand rule: in a view from the tip of
    /// the axis towards the origin, a positive angle is anticlockwise.
    pub fn rotation(axis: Direction, angle: Angle) -> Rigid {
        // This is Rodrigues' rotation formula.
        let Vec3 { x, y, z } = axis.vector();
        let (sin, cos) = (angle.sin(), angle.cos());
        let t = 1.0 - cos;
        Rigid {
            rows: [
                Vec3::new(t * x * x + cos, t * x * y - sin * z, t * x * z + sin * y),
                Vec3::new(t * x * y + sin * z, t * y * y + cos, t * y * z - sin * x),
                Vec3::new(t * x * z - sin * y, t * y * z + sin * x, t * z * z + cos),
            ],
            shift: Vec3::ZERO,
        }
    }

    /// Makes the rotation that a quaternion represents. The quaternion
    /// is given as its real part followed by its three imaginary parts.
    /// It need not be normalised, but it must not be zero.
    pub(crate) fn from_quaternion([w, x, y, z]: [f64; 4]) -> Rigid {
        let length = (w * w + x * x + y * y + z * z).sqrt();
        let [w, x, y, z] = [w, x, y, z].map(|part| part / length);
        Rigid {
            rows: [
                Vec3::new(
                    1.0 - 2.0 * (y * y + z * z),
                    2.0 * (x * y - w * z),
                    2.0 * (x * z + w * y),
                ),
                Vec3::new(
                    2.0 * (x * y + w * z),
                    1.0 - 2.0 * (x * x + z * z),
                    2.0 * (y * z - w * x),
                ),
                Vec3::new(
                    2.0 * (x * z - w * y),
                    2.0 * (y * z + w * x),
                    1.0 - 2.0 * (x * x + y * y),
                ),
            ],
            shift: Vec3::ZERO,
        }
    }

    /// Makes the rotation that takes the directions `x` and `y` to the x
    /// and y axes. `x` and `y` must be perpendicular unit vectors.
    pub(crate) fn onto_axes(x: Vec3, y: Vec3) -> Rigid {
        Rigid {
            rows: [x, y, x.cross(y)],
            shift: Vec3::ZERO,
        }
    }

    /// Makes a rotation by `angle` about the line through `point` along
    /// `axis`. The sign convention is that of
    /// [`rotation`](Self::rotation).
    pub fn rotation_about(point: Point3, axis: Direction, angle: Angle) -> Rigid {
        let to_origin = Rigid::translation(-point.from_origin());
        to_origin
            .then(Rigid::rotation(axis, angle))
            .then(Rigid::translation(point.from_origin()))
    }

    /// Returns the composition that applies this motion first and then
    /// `next`.
    pub fn then(self, next: Rigid) -> Rigid {
        let columns = self.columns();
        Rigid {
            rows: next.rows.map(|row| {
                Vec3::new(
                    row.dot(columns[0]),
                    row.dot(columns[1]),
                    row.dot(columns[2]),
                )
            }),
            shift: next.turn(self.shift) + next.shift,
        }
    }

    /// Returns the inverse of this motion.
    pub fn inverse(self) -> Rigid {
        // The transpose of a rotation is its inverse.
        let back = Rigid {
            rows: self.columns(),
            shift: Vec3::ZERO,
        };
        Rigid {
            shift: -back.turn(self.shift),
            ..back
        }
    }

    /// Returns the position of `point` after this motion.
    pub fn apply(&self, point: Point3) -> Point3 {
        Point3::ORIGIN + self.turn(point.from_origin()) + self.shift
    }

    /// Returns `step` rotated by the rotation of this motion.
    ///
    /// A vector has no position, so the translation does not change it.
    pub fn turn(&self, step: Vec3) -> Vec3 {
        let [a, b, c] = self.rows;
        Vec3::new(a.dot(step), b.dot(step), c.dot(step))
    }

    fn columns(&self) -> [Vec3; 3] {
        let [a, b, c] = self.rows;
        [
            Vec3::new(a.x, b.x, c.x),
            Vec3::new(a.y, b.y, c.y),
            Vec3::new(a.z, b.z, c.z),
        ]
    }
}

impl Default for Rigid {
    fn default() -> Rigid {
        Rigid::IDENTITY
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: Point3, b: Point3) -> bool {
        a.distance(b) < 1e-12
    }

    fn some_motion() -> Rigid {
        let axis = Vec3::new(1.0, -2.0, 0.5).direction().unwrap();
        Rigid::rotation(axis, Angle::from_degrees(37.0))
            .then(Rigid::translation(Vec3::new(3.0, -1.0, 2.0)))
            .then(Rigid::rotation(Direction::Y, Angle::from_degrees(-110.0)))
    }

    #[test]
    fn a_turn_follows_the_right_hand_rule() {
        let quarter = Rigid::rotation(Direction::Z, Angle::from_degrees(90.0));
        assert!(close(
            quarter.apply(Point3::new(1.0, 0.0, 0.0)),
            Point3::new(0.0, 1.0, 0.0)
        ));
        assert!(close(
            quarter.apply(Point3::new(0.0, 0.0, 7.0)),
            Point3::new(0.0, 0.0, 7.0)
        ));
    }

    #[test]
    fn a_rotation_about_a_point_does_not_move_the_point() {
        let centre = Point3::new(1.0, 1.0, 0.0);
        let half = Rigid::rotation_about(centre, Direction::Z, Angle::STRAIGHT);
        assert!(close(half.apply(centre), centre));
        assert!(close(
            half.apply(Point3::new(2.0, 1.0, 3.0)),
            Point3::new(0.0, 1.0, 3.0)
        ));
    }

    #[test]
    fn then_composes_motions_and_inverse_undoes_a_motion() {
        let motion = some_motion();
        let p = Point3::new(0.3, -4.0, 2.5);
        let turn = Rigid::rotation(Direction::X, Angle::from_degrees(20.0));
        assert!(close(
            motion.then(turn).apply(p),
            turn.apply(motion.apply(p))
        ));
        assert!(close(motion.inverse().apply(motion.apply(p)), p));
        assert!(close(motion.then(motion.inverse()).apply(p), p));
        assert_eq!(Rigid::IDENTITY.apply(p), p);
    }

    #[test]
    fn a_rigid_motion_keeps_distances_and_chirality() {
        let motion = some_motion();
        let [a, b, c, d] = [
            [0.0, 0.0, 0.0],
            [1.5, 0.0, 0.0],
            [0.2, 1.1, 0.0],
            [0.3, 0.4, 0.9],
        ]
        .map(Point3::from);
        let volume = |[a, b, c, d]: [Point3; 4]| (b - a).dot((c - a).cross(d - a));
        let moved = [a, b, c, d].map(|p| motion.apply(p));
        assert!((a.distance(d) - moved[0].distance(moved[3])).abs() < 1e-12);
        // The sign of the volume gives the chirality. A reflection reverses
        // it.
        assert!((volume([a, b, c, d]) - volume(moved)).abs() < 1e-12);
    }
}

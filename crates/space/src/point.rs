//! Points and vectors in space.
//!
//! A [`Point3`] is somewhere and a [`Vec3`] is the step from one place to
//! another, and the arithmetic keeps them apart: the difference of two
//! points is a vector, a point moved by a vector is a point, and two
//! points cannot be added, which would mean nothing.
//!
//! ```
//! use mm_space::{Point3, Vec3};
//!
//! let a = Point3::new(1.0, 0.0, 0.0);
//! let b = Point3::new(1.0, 3.0, 4.0);
//! let step: Vec3 = b - a;
//! assert_eq!(step.length(), 5.0);
//! assert_eq!(a + step, b);
//! assert_eq!(a.distance(b), 5.0);
//! ```

use std::ops::{Add, AddAssign, Div, Mul, Neg, Sub, SubAssign};

/// Where something is, in ångströms along three axes at right angles,
/// right-handed: with x to the right and y up, z comes towards you.
///
/// Laid out as three `f64` in a row, so a slice of points is a flat buffer
/// of coordinates.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
#[repr(C)]
pub struct Point3 {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

impl Point3 {
    /// Where the axes meet.
    pub const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);

    pub const fn new(x: f64, y: f64, z: f64) -> Point3 {
        Point3 { x, y, z }
    }

    /// How far it is to `other`.
    pub fn distance(self, other: Point3) -> f64 {
        (other - self).length()
    }

    /// The point half-way to `other`.
    pub fn midpoint(self, other: Point3) -> Point3 {
        self + (other - self) * 0.5
    }

    /// Whether all three coordinates are numbers, not infinite and not
    /// NaN.
    pub const fn is_finite(self) -> bool {
        self.x.is_finite() && self.y.is_finite() && self.z.is_finite()
    }

    /// The step to here from the origin.
    pub const fn from_origin(self) -> Vec3 {
        Vec3::new(self.x, self.y, self.z)
    }
}

impl From<[f64; 3]> for Point3 {
    fn from([x, y, z]: [f64; 3]) -> Point3 {
        Point3::new(x, y, z)
    }
}

impl From<Point3> for [f64; 3] {
    fn from(point: Point3) -> [f64; 3] {
        [point.x, point.y, point.z]
    }
}

/// The step from one point to another: a direction and a length, in
/// ångströms, with no place of its own.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
#[repr(C)]
pub struct Vec3 {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

impl Vec3 {
    /// The step that goes nowhere.
    pub const ZERO: Vec3 = Vec3::new(0.0, 0.0, 0.0);

    pub const fn new(x: f64, y: f64, z: f64) -> Vec3 {
        Vec3 { x, y, z }
    }

    /// The dot product: how far `other` goes along this, times this one's
    /// length.
    pub fn dot(self, other: Vec3) -> f64 {
        self.x * other.x + self.y * other.y + self.z * other.z
    }

    /// The cross product: at right angles to both, pointing the way a
    /// right-handed screw moves when turned from this towards `other`, and
    /// as long as the area of the parallelogram the two span.
    pub fn cross(self, other: Vec3) -> Vec3 {
        Vec3::new(
            self.y * other.z - self.z * other.y,
            self.z * other.x - self.x * other.z,
            self.x * other.y - self.y * other.x,
        )
    }

    pub fn length(self) -> f64 {
        self.length_squared().sqrt()
    }

    /// The length squared, which is cheaper to find and enough for
    /// comparing two lengths.
    pub fn length_squared(self) -> f64 {
        self.dot(self)
    }

    /// Which way this points, or `None` if it has no length to say, or a
    /// coordinate that is not a finite number.
    pub fn direction(self) -> Option<Direction> {
        let length = self.length();
        (length > 0.0 && length.is_finite()).then(|| Direction(self / length))
    }

    /// Whether all three coordinates are numbers, not infinite and not
    /// NaN.
    pub const fn is_finite(self) -> bool {
        self.x.is_finite() && self.y.is_finite() && self.z.is_finite()
    }
}

impl From<[f64; 3]> for Vec3 {
    fn from([x, y, z]: [f64; 3]) -> Vec3 {
        Vec3::new(x, y, z)
    }
}

impl From<Vec3> for [f64; 3] {
    fn from(step: Vec3) -> [f64; 3] {
        [step.x, step.y, step.z]
    }
}

/// A way to point: a [`Vec3`] of length one.
///
/// Made by [`Vec3::direction`], which has none to give for a vector of no
/// length, so an axis to turn about or a line to measure along is always a
/// real one.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Direction(Vec3);

impl Direction {
    /// Along the x axis.
    pub const X: Direction = Direction(Vec3::new(1.0, 0.0, 0.0));
    /// Along the y axis.
    pub const Y: Direction = Direction(Vec3::new(0.0, 1.0, 0.0));
    /// Along the z axis.
    pub const Z: Direction = Direction(Vec3::new(0.0, 0.0, 1.0));

    /// The step of length one this way.
    pub const fn vector(self) -> Vec3 {
        self.0
    }

    /// The opposite way.
    pub fn reversed(self) -> Direction {
        Direction(-self.0)
    }

    /// How far `step` goes this way: negative if it goes back.
    pub fn along(self, step: Vec3) -> f64 {
        self.0.dot(step)
    }
}

impl From<Direction> for Vec3 {
    fn from(direction: Direction) -> Vec3 {
        direction.0
    }
}

impl Sub for Point3 {
    type Output = Vec3;

    /// The step from `other` to this.
    fn sub(self, other: Point3) -> Vec3 {
        Vec3::new(self.x - other.x, self.y - other.y, self.z - other.z)
    }
}

impl Add<Vec3> for Point3 {
    type Output = Point3;

    fn add(self, step: Vec3) -> Point3 {
        Point3::new(self.x + step.x, self.y + step.y, self.z + step.z)
    }
}

impl Sub<Vec3> for Point3 {
    type Output = Point3;

    fn sub(self, step: Vec3) -> Point3 {
        self + -step
    }
}

impl AddAssign<Vec3> for Point3 {
    fn add_assign(&mut self, step: Vec3) {
        *self = *self + step;
    }
}

impl SubAssign<Vec3> for Point3 {
    fn sub_assign(&mut self, step: Vec3) {
        *self = *self - step;
    }
}

impl Add for Vec3 {
    type Output = Vec3;

    fn add(self, other: Vec3) -> Vec3 {
        Vec3::new(self.x + other.x, self.y + other.y, self.z + other.z)
    }
}

impl Sub for Vec3 {
    type Output = Vec3;

    fn sub(self, other: Vec3) -> Vec3 {
        Vec3::new(self.x - other.x, self.y - other.y, self.z - other.z)
    }
}

impl AddAssign for Vec3 {
    fn add_assign(&mut self, other: Vec3) {
        *self = *self + other;
    }
}

impl SubAssign for Vec3 {
    fn sub_assign(&mut self, other: Vec3) {
        *self = *self - other;
    }
}

impl Neg for Vec3 {
    type Output = Vec3;

    fn neg(self) -> Vec3 {
        Vec3::new(-self.x, -self.y, -self.z)
    }
}

impl Mul<f64> for Vec3 {
    type Output = Vec3;

    fn mul(self, by: f64) -> Vec3 {
        Vec3::new(self.x * by, self.y * by, self.z * by)
    }
}

impl Mul<Vec3> for f64 {
    type Output = Vec3;

    fn mul(self, step: Vec3) -> Vec3 {
        step * self
    }
}

impl Div<f64> for Vec3 {
    type Output = Vec3;

    fn div(self, by: f64) -> Vec3 {
        Vec3::new(self.x / by, self.y / by, self.z / by)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn points_and_steps() {
        let a = Point3::new(1.0, 2.0, 3.0);
        let b = Point3::new(2.0, 4.0, 5.0);
        let step = b - a;
        assert_eq!(step, Vec3::new(1.0, 2.0, 2.0));
        assert_eq!(step.length(), 3.0);
        assert_eq!(a + step, b);
        assert_eq!(b - step, a);
        assert_eq!(a.distance(b), 3.0);
        assert_eq!(a.midpoint(b), Point3::new(1.5, 3.0, 4.0));
        assert_eq!(2.0 * step, step + step);
        assert_eq!(step - step, Vec3::ZERO);
        assert_eq!(<[f64; 3]>::from(a), [1.0, 2.0, 3.0]);
    }

    #[test]
    fn the_axes_are_right_handed() {
        let [x, y, z] = [Direction::X, Direction::Y, Direction::Z].map(Direction::vector);
        assert_eq!(x.cross(y), z);
        assert_eq!(y.cross(z), x);
        assert_eq!(z.cross(x), y);
        assert_eq!(y.cross(x), -z);
        assert_eq!(x.dot(y), 0.0);
    }

    #[test]
    fn only_a_vector_with_a_length_has_a_direction() {
        let direction = Vec3::new(0.0, 3.0, 4.0).direction().unwrap();
        assert_eq!(direction.vector(), Vec3::new(0.0, 0.6, 0.8));
        assert_eq!(direction.along(Vec3::new(1.0, 5.0, 0.0)), 3.0);
        assert_eq!(direction.reversed().vector(), Vec3::new(0.0, -0.6, -0.8));
        assert_eq!(Vec3::ZERO.direction(), None);
        assert_eq!(Vec3::new(f64::NAN, 0.0, 1.0).direction(), None);
        assert_eq!(Vec3::new(f64::INFINITY, 0.0, 1.0).direction(), None);
    }

    #[test]
    fn a_slice_of_points_is_a_flat_buffer() {
        assert_eq!(size_of::<Point3>(), 3 * size_of::<f64>());
        assert_eq!(align_of::<Point3>(), align_of::<f64>());
    }
}

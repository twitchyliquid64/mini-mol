//! Points and vectors in space.
//!
//! A [`Point3`] is a position and a [`Vec3`] is the displacement from one
//! position to another. The arithmetic operators keep the two types
//! apart:
//!
//! - The difference of two points is a vector.
//! - A point plus or minus a vector is a point.
//! - Two points cannot be added, because the sum has no meaning.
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

/// A position in space, as Cartesian coordinates in ångströms.
///
/// The axes are right-handed: if x points right and y points up, z
/// points towards the viewer.
///
/// The layout is three consecutive `f64` values (`repr(C)`), so a slice
/// of points is a flat buffer of coordinates.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
#[repr(C)]
pub struct Point3 {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

impl Point3 {
    /// The origin of the coordinate system.
    pub const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);

    pub const fn new(x: f64, y: f64, z: f64) -> Point3 {
        Point3 { x, y, z }
    }

    /// Returns the distance to `other`.
    pub fn distance(self, other: Point3) -> f64 {
        (other - self).length()
    }

    /// Returns the point halfway between this point and `other`.
    pub fn midpoint(self, other: Point3) -> Point3 {
        self + (other - self) * 0.5
    }

    /// Returns `true` if all three coordinates are finite (neither
    /// infinite nor NaN).
    pub const fn is_finite(self) -> bool {
        self.x.is_finite() && self.y.is_finite() && self.z.is_finite()
    }

    /// Returns the vector from the origin to this point.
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

/// A displacement from one point to another, in ångströms.
///
/// A vector has a direction and a length but no position.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
#[repr(C)]
pub struct Vec3 {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

impl Vec3 {
    /// The zero vector.
    pub const ZERO: Vec3 = Vec3::new(0.0, 0.0, 0.0);

    pub const fn new(x: f64, y: f64, z: f64) -> Vec3 {
        Vec3 { x, y, z }
    }

    /// Returns the dot product with `other`.
    ///
    /// The result is the length of the projection of `other` on this
    /// vector, multiplied by the length of this vector.
    pub fn dot(self, other: Vec3) -> f64 {
        self.x * other.x + self.y * other.y + self.z * other.z
    }

    /// Returns the cross product with `other`.
    ///
    /// The result is perpendicular to both vectors. Its direction follows
    /// the right-hand rule for a rotation from this vector towards
    /// `other`. Its length is the area of the parallelogram that the two
    /// vectors span.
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

    /// Returns the square of the length.
    ///
    /// This is cheaper to calculate than [`length`](Self::length) and is
    /// sufficient to compare two lengths.
    pub fn length_squared(self) -> f64 {
        self.dot(self)
    }

    /// Returns the direction of this vector as a unit vector.
    ///
    /// Returns `None` if the length is zero or is not finite.
    pub fn direction(self) -> Option<Direction> {
        let length = self.length();
        (length > 0.0 && length.is_finite()).then(|| Direction(self / length))
    }

    /// Returns `true` if all three coordinates are finite (neither
    /// infinite nor NaN).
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

/// A direction in space: a [`Vec3`] of length one.
///
/// [`Vec3::direction`] makes a direction and returns `None` for a vector
/// of zero length. A rotation axis or a projection axis of this type is
/// therefore always well defined.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Direction(Vec3);

impl Direction {
    /// The positive x axis.
    pub const X: Direction = Direction(Vec3::new(1.0, 0.0, 0.0));
    /// The positive y axis.
    pub const Y: Direction = Direction(Vec3::new(0.0, 1.0, 0.0));
    /// The positive z axis.
    pub const Z: Direction = Direction(Vec3::new(0.0, 0.0, 1.0));

    /// Returns the unit vector in this direction.
    pub const fn vector(self) -> Vec3 {
        self.0
    }

    /// Returns the opposite direction.
    pub fn reversed(self) -> Direction {
        Direction(-self.0)
    }

    /// Returns the signed length of the projection of `step` on this
    /// direction. The result is negative if `step` points the opposite
    /// way.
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

    /// Returns the vector from `other` to this point.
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

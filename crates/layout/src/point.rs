//! A point in the plane, and the little vector arithmetic layout needs.

use std::ops::{Add, Mul, Neg, Sub};

use mm_core::AtomId;

/// A point in the plane, or the step from one point to another.
///
/// Layout works with x to the right and y **up**, as in mathematics; an
/// image format with y down flips it when drawing.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Point {
    pub x: f64,
    pub y: f64,
}

impl Point {
    pub const fn new(x: f64, y: f64) -> Point {
        Point { x, y }
    }

    /// One unit from the origin at `angle`, in radians anticlockwise from
    /// the x axis.
    pub fn unit(angle: f64) -> Point {
        Point::new(angle.cos(), angle.sin())
    }

    /// The distance from the origin.
    pub fn length(self) -> f64 {
        self.x.hypot(self.y)
    }

    /// The distance to `other`.
    pub fn distance(self, other: Point) -> f64 {
        (self - other).length()
    }

    /// The direction from the origin, in radians anticlockwise from the x
    /// axis, between -π and π.
    pub fn angle(self) -> f64 {
        self.y.atan2(self.x)
    }

    /// Turned anticlockwise about the origin by `angle` radians.
    pub fn rotated(self, angle: f64) -> Point {
        let (sin, cos) = angle.sin_cos();
        Point::new(self.x * cos - self.y * sin, self.x * sin + self.y * cos)
    }

    /// The dot product: how far `other` goes along this, times this one's
    /// length.
    pub fn dot(self, other: Point) -> f64 {
        self.x * other.x + self.y * other.y
    }

    /// Mirrored left to right, in the y axis.
    pub fn mirrored(self) -> Point {
        Point::new(-self.x, self.y)
    }

    /// Mirrored in the line through `a` and `b`.
    pub fn reflected_in(self, a: Point, b: Point) -> Point {
        let axis = b - a;
        let along = axis * (1.0 / axis.length().max(1e-12));
        let p = self - a;
        a + (along * (2.0 * p.dot(along)) - p)
    }

    /// The z component of the cross product: positive when `other` is
    /// anticlockwise of this, which is to its left.
    pub fn cross(self, other: Point) -> f64 {
        self.x * other.y - self.y * other.x
    }
}

impl Add for Point {
    type Output = Point;
    fn add(self, other: Point) -> Point {
        Point::new(self.x + other.x, self.y + other.y)
    }
}

impl Sub for Point {
    type Output = Point;
    fn sub(self, other: Point) -> Point {
        Point::new(self.x - other.x, self.y - other.y)
    }
}

impl Mul<f64> for Point {
    type Output = Point;
    fn mul(self, by: f64) -> Point {
        Point::new(self.x * by, self.y * by)
    }
}

impl Neg for Point {
    type Output = Point;
    fn neg(self) -> Point {
        Point::new(-self.x, -self.y)
    }
}

/// A rigid move of the plane: a point is taken relative to `from`, mirrored
/// left to right if `mirror` says so, turned anticlockwise by `turn`
/// radians, and set down relative to `to`.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Transform {
    pub from: Point,
    pub mirror: bool,
    pub turn: f64,
    pub to: Point,
}

impl Transform {
    pub fn apply(&self, point: Point) -> Point {
        let p = point - self.from;
        let p = if self.mirror { p.mirrored() } else { p };
        p.rotated(self.turn) + self.to
    }
}

/// Moves each of `atoms` from where `points` has it to where `to` sends
/// that point, with atom `i` at `points[i]`.
pub(crate) fn move_atoms(atoms: &[AtomId], points: &mut [Point], to: impl Fn(Point) -> Point) {
    for atom in atoms {
        points[atom.index()] = to(points[atom.index()]);
    }
}

/// How far `point` is from the line segment from `a` to `b`.
pub(crate) fn distance_to_segment(point: Point, a: Point, b: Point) -> f64 {
    let along = b - a;
    let length = along.dot(along);
    if length < 1e-18 {
        return point.distance(a);
    }
    let t = ((point - a).dot(along) / length).clamp(0.0, 1.0);
    point.distance(a + along * t)
}

/// Whether two line segments cross, other than at their ends.
pub(crate) fn crosses((p, q): (Point, Point), (r, s): (Point, Point)) -> bool {
    let side = |a: Point, b: Point, c: Point| (b - a).cross(c - a);
    let (d1, d2) = (side(r, s, p), side(r, s, q));
    let (d3, d4) = (side(p, q, r), side(p, q, s));
    d1 * d2 < -1e-9 && d3 * d4 < -1e-9
}

/// The middle of `points`, or the origin if there are none.
pub(crate) fn centroid(points: impl IntoIterator<Item = Point>) -> Point {
    let (sum, n) = points
        .into_iter()
        .fold((Point::default(), 0usize), |(sum, n), p| (sum + p, n + 1));
    if n == 0 { sum } else { sum * (1.0 / n as f64) }
}

/// How crowded `point` is by `others`: larger the nearer they are, and
/// very large for one on top of it. Used to pick between otherwise equal
/// placements.
pub(crate) fn crowding(point: Point, others: impl IntoIterator<Item = Point>) -> f64 {
    others
        .into_iter()
        .map(|other| {
            let d = point.distance(other);
            1.0 / (d * d + 0.01)
        })
        .sum()
}

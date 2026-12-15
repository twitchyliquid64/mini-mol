//! A 2D point and the vector arithmetic that layout uses.

use std::ops::{Add, Mul, Neg, Sub};

use mm_core::{AtomId, AtomMap};

/// A point in the plane, or the vector from one point to another.
///
/// Layout uses the mathematical convention: x increases to the right and
/// y increases **upwards**. A renderer for an image format in which y
/// increases downwards must invert y.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Point {
    pub x: f64,
    pub y: f64,
}

impl Point {
    pub const fn new(x: f64, y: f64) -> Point {
        Point { x, y }
    }

    /// Returns the unit vector at `angle`, in radians anticlockwise from
    /// the x axis.
    pub fn unit(angle: f64) -> Point {
        Point::new(angle.cos(), angle.sin())
    }

    /// Returns the distance from the origin.
    pub fn length(self) -> f64 {
        self.x.hypot(self.y)
    }

    /// Returns the distance to `other`.
    pub fn distance(self, other: Point) -> f64 {
        (self - other).length()
    }

    /// Returns the direction from the origin, in radians anticlockwise
    /// from the x axis, between -π and π.
    pub fn angle(self) -> f64 {
        self.y.atan2(self.x)
    }

    /// Returns this point rotated anticlockwise about the origin by
    /// `angle` radians.
    pub fn rotated(self, angle: f64) -> Point {
        let (sin, cos) = angle.sin_cos();
        Point::new(self.x * cos - self.y * sin, self.x * sin + self.y * cos)
    }

    /// Returns the dot product with `other`: the length of the projection
    /// of `other` onto this vector, multiplied by the length of this
    /// vector.
    pub fn dot(self, other: Point) -> f64 {
        self.x * other.x + self.y * other.y
    }

    /// Returns this point reflected in the y axis, which negates x.
    pub fn mirrored(self) -> Point {
        Point::new(-self.x, self.y)
    }

    /// Returns this point reflected in the line through `a` and `b`.
    pub fn reflected_in(self, a: Point, b: Point) -> Point {
        let axis = b - a;
        let along = axis * (1.0 / axis.length().max(1e-12));
        let p = self - a;
        a + (along * (2.0 * p.dot(along)) - p)
    }

    /// Returns the z component of the cross product with `other`.
    ///
    /// The result is positive when `other` is anticlockwise from this
    /// vector, that is, on its left.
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

/// A rigid transformation of the plane.
///
/// It subtracts `from` from a point, reflects the result in the y axis if
/// `mirror` is true, rotates it anticlockwise by `turn` radians, and then
/// adds `to`.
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

/// Returns the rigid motion that moves the first point of each pair
/// nearest to its second point, in the least-squares sense. Returns `None`
/// if `pairs` is empty.
///
/// The rotation that best fits two centred sets of points has the angle
/// `atan2(Σ p × q, Σ p · q)`. The residual of that fit decreases as
/// `hypot(Σ p · q, Σ p × q)` increases. The reflection is used only if it
/// increases that value by more than a small tolerance. With one pair,
/// both values are zero, so the motion is a translation.
pub(crate) fn best_fit(pairs: &[(Point, Point)]) -> Option<Transform> {
    if pairs.is_empty() {
        return None;
    }
    let from = centroid(pairs.iter().map(|&(p, _)| p));
    let to = centroid(pairs.iter().map(|&(_, q)| q));
    let sums = |mirror: bool| {
        pairs.iter().fold((0.0, 0.0), |(dot, cross), &(p, q)| {
            let p = p - from;
            let p = if mirror { p.mirrored() } else { p };
            let q = q - to;
            (dot + p.dot(q), cross + p.cross(q))
        })
    };
    let (dot, cross) = sums(false);
    let (mirror_dot, mirror_cross) = sums(true);
    let mirror = mirror_dot.hypot(mirror_cross) > dot.hypot(cross) + 1e-6;
    let (dot, cross) = if mirror {
        (mirror_dot, mirror_cross)
    } else {
        (dot, cross)
    };
    Some(Transform {
        from,
        mirror,
        turn: cross.atan2(dot),
        to,
    })
}

/// Replaces the position in `points` of each atom in `atoms` with the
/// result of `to` for that position.
pub(crate) fn move_atoms(
    atoms: &[AtomId],
    points: &mut AtomMap<Point>,
    to: impl Fn(Point) -> Point,
) {
    for &atom in atoms {
        points[atom] = to(points[atom]);
    }
}

/// Returns the distance from `point` to the line segment from `a` to `b`.
pub(crate) fn distance_to_segment(point: Point, a: Point, b: Point) -> f64 {
    let along = b - a;
    let length = along.dot(along);
    if length < 1e-18 {
        return point.distance(a);
    }
    let t = ((point - a).dot(along) / length).clamp(0.0, 1.0);
    point.distance(a + along * t)
}

/// Returns whether two line segments cross at a point that is not an end
/// of either segment.
pub(crate) fn crosses((p, q): (Point, Point), (r, s): (Point, Point)) -> bool {
    let side = |a: Point, b: Point, c: Point| (b - a).cross(c - a);
    let (d1, d2) = (side(r, s, p), side(r, s, q));
    let (d3, d4) = (side(p, q, r), side(p, q, s));
    d1 * d2 < -1e-9 && d3 * d4 < -1e-9
}

/// Returns the centroid of `points`, or the origin if `points` is empty.
pub(crate) fn centroid(points: impl IntoIterator<Item = Point>) -> Point {
    let (sum, n) = points
        .into_iter()
        .fold((Point::default(), 0usize), |(sum, n), p| (sum + p, n + 1));
    if n == 0 { sum } else { sum * (1.0 / n as f64) }
}

/// Returns a measure of how crowded `point` is by `others`.
///
/// The value is the sum of `1 / (d² + 0.01)` over the distances `d` from
/// `point` to each of `others`. It increases as the points get nearer and
/// is very large for a coincident point. Layout uses it to select between
/// placements that are otherwise equal.
pub(crate) fn crowding(point: Point, others: impl IntoIterator<Item = Point>) -> f64 {
    others
        .into_iter()
        .map(|other| {
            let d = point.distance(other);
            1.0 / (d * d + 0.01)
        })
        .sum()
}

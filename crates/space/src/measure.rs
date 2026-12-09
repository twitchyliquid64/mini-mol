//! Angles between points.

use crate::{Angle, Point3};

/// Returns the angle at `vertex` between the directions to `a` and to
/// `b`, from 0° to 180°.
///
/// Returns `None` if `a` or `b` coincides with `vertex`, because the
/// direction is then undefined.
///
/// ```
/// use mm_space::{Point3, angle};
///
/// let [o, x, y] = [[0.0; 3], [1.0, 0.0, 0.0], [0.0, 2.0, 0.0]].map(Point3::from);
/// assert_eq!(angle(x, o, y).unwrap().degrees(), 90.0);
/// assert_eq!(angle(x, o, o), None);
/// ```
pub fn angle(a: Point3, vertex: Point3, b: Point3) -> Option<Angle> {
    let to_a = (a - vertex).direction()?.vector();
    let to_b = (b - vertex).direction()?.vector();
    // atan2 of the cross and dot products stays accurate near 0° and 180°.
    // An arc cosine of the dot product loses accuracy there.
    Some(Angle::from_radians(
        to_a.cross(to_b).length().atan2(to_a.dot(to_b)),
    ))
}

/// Returns the dihedral angle of the point sequence `a`, `b`, `c`, `d`,
/// from -180° to 180°. This is the rotation of `d` from `a` about the
/// axis from `b` to `c`.
///
/// An angle of 0° has `a` and `d` on the same side (cis, eclipsed). An
/// angle of 180° has them on opposite sides (trans, anti). The sign
/// follows the IUPAC convention: in a view along the axis from `b` to
/// `c`, a positive angle is a clockwise rotation from `a` to `d`.
///
/// Returns `None` if `a`, `b` and `c` are collinear, or `b`, `c` and
/// `d` are, because the angle is then undefined.
///
/// ```
/// use mm_space::{Point3, dihedral};
///
/// let [a, b, c] = [[1.0, 0.0, 0.0], [0.0; 3], [0.0, 0.0, 1.0]].map(Point3::from);
/// let trans = dihedral(a, b, c, Point3::new(-1.0, 0.0, 1.0)).unwrap();
/// assert_eq!(trans.degrees(), 180.0);
/// assert_eq!(dihedral(a, b, c, Point3::new(0.0, 0.0, 2.0)), None);
/// ```
pub fn dihedral(a: Point3, b: Point3, c: Point3, d: Point3) -> Option<Angle> {
    let axis = (c - b).direction()?.vector();
    // Calculate the normals of the two planes.
    let first = (b - a).cross(axis).direction()?.vector();
    let second = axis.cross(d - c).direction()?.vector();
    Some(Angle::from_radians(
        first.cross(second).dot(axis).atan2(first.dot(second)),
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn point(x: f64, y: f64, z: f64) -> Point3 {
        Point3::new(x, y, z)
    }

    #[test]
    fn angles() {
        let o = Point3::ORIGIN;
        let x = point(1.0, 0.0, 0.0);
        assert_eq!(angle(x, o, point(5.0, 0.0, 0.0)), Some(Angle::ZERO));
        assert_eq!(angle(x, o, point(-2.0, 0.0, 0.0)), Some(Angle::STRAIGHT));
        let tetrahedral = angle(point(1.0, 1.0, 1.0), o, point(1.0, -1.0, -1.0)).unwrap();
        assert!((tetrahedral.degrees() - 109.4712).abs() < 1e-4);
        assert_eq!(angle(o, o, x), None);
    }

    #[test]
    fn dihedrals_follow_the_iupac_sign_convention() {
        let a = point(1.0, 0.0, 0.0);
        let b = Point3::ORIGIN;
        let c = point(0.0, 0.0, 1.0);
        let degrees = |d| dihedral(a, b, c, d).unwrap().degrees();
        assert_eq!(degrees(point(3.0, 0.0, 1.0)), 0.0);
        // In a view from b to c, along z, with x to the right, y points
        // down. So a rotation from x to y is clockwise.
        assert_eq!(degrees(point(0.0, 1.0, 1.0)), 90.0);
        assert_eq!(degrees(point(0.0, -1.0, 1.0)), -90.0);
        assert_eq!(degrees(point(-1.0, 0.0, 1.0)), 180.0);
        // The reverse sequence gives the same angle.
        let d = point(0.5, 2.0, 1.5);
        assert!((degrees(d) - dihedral(d, c, b, a).unwrap().degrees()).abs() < 1e-12);

        assert_eq!(dihedral(a, b, b, c), None);
        assert_eq!(dihedral(point(0.0, 0.0, -1.0), b, c, a), None);
    }
}

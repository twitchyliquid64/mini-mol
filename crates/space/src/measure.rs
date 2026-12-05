//! Angles between points.

use crate::{Angle, Point3};

/// The angle at `vertex` between the lines to `a` and to `b`, from 0 to
/// 180°. `None` if either is at `vertex`, where there is no line.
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
    // atan2 of the cross and the dot keeps its accuracy near 0 and 180°,
    // where an arc cosine of the dot loses it.
    Some(Angle::from_radians(
        to_a.cross(to_b).length().atan2(to_a.dot(to_b)),
    ))
}

/// The dihedral angle of four points in a row: how far `d` is turned from
/// `a` about the line from `b` to `c`, from -180° to 180°.
///
/// Zero is `a` and `d` on the same side (cis, eclipsed), 180° on opposite
/// sides (trans, anti). Looking along the line from `b` to `c`, a positive
/// angle has `d` turned clockwise from `a`, as IUPAC has it.
///
/// `None` if `a`, `b` and `c` are in one straight line, or `b`, `c` and
/// `d` are: there is then nothing to turn from, or to.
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
    // At right angles to each of the two planes.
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
    fn dihedrals_are_signed_as_iupac_has_them() {
        let a = point(1.0, 0.0, 0.0);
        let b = Point3::ORIGIN;
        let c = point(0.0, 0.0, 1.0);
        let degrees = |d| dihedral(a, b, c, d).unwrap().degrees();
        assert_eq!(degrees(point(3.0, 0.0, 1.0)), 0.0);
        // Looking from b to c, along z, with x to the right y is down:
        // from x to y is clockwise.
        assert_eq!(degrees(point(0.0, 1.0, 1.0)), 90.0);
        assert_eq!(degrees(point(0.0, -1.0, 1.0)), -90.0);
        assert_eq!(degrees(point(-1.0, 0.0, 1.0)), 180.0);
        // Read from the other end it is the same angle.
        let d = point(0.5, 2.0, 1.5);
        assert!((degrees(d) - dihedral(d, c, b, a).unwrap().degrees()).abs() < 1e-12);

        assert_eq!(dihedral(a, b, b, c), None);
        assert_eq!(dihedral(point(0.0, 0.0, -1.0), b, c, a), None);
    }
}

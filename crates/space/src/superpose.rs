//! Superposition of one set of points on another, and the RMSD between
//! two sets.

use crate::eigen::eigenvectors;
use crate::ensemble::DifferentMolecule;
use crate::positions::Positions;
use crate::{Point3, Rigid, Vec3};

/// The optimal superposition of one set of points on another. This is
/// the return type of [`superposition`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Superposition {
    /// The rigid motion that moves the first set to the least RMSD from
    /// the second set.
    pub motion: Rigid,
    /// The root-mean-square distance between the two sets after the
    /// motion, in ångströms.
    pub rmsd: f64,
}

/// Calculates the root-mean-square distance (RMSD) between the two
/// points of each pair, in ångströms.
///
/// The function does not superpose the points first. Returns `None` if
/// there are no pairs.
///
/// ```
/// use mm_space::{Point3, rmsd};
///
/// let [a, b] = [[0.0; 3], [3.0, 4.0, 0.0]].map(Point3::from);
/// assert_eq!(rmsd(&[(a, b)]), Some(5.0));
/// assert_eq!(rmsd(&[(a, a), (a, b)]), Some(12.5f64.sqrt()));
/// assert_eq!(rmsd(&[]), None);
/// ```
pub fn rmsd(pairs: &[(Point3, Point3)]) -> Option<f64> {
    let squares: f64 = pairs.iter().map(|&(a, b)| (b - a).length_squared()).sum();
    (!pairs.is_empty()).then(|| (squares / pairs.len() as f64).sqrt())
}

/// Calculates the rigid motion that superposes the first point of each
/// pair on the second: the motion that gives the least [`rmsd`] between
/// them.
///
/// Returns `None` if there are no pairs.
///
/// The pairs define the correspondence between the two sets. The sets
/// can be the same atoms in two conformations, or corresponding atoms of
/// two different molecules, such as the α carbons of two proteins. Every
/// pair has equal weight.
///
/// The motion is a [`Rigid`], so it never includes a reflection. The
/// function does not superpose a set on its mirror image, even where a
/// reflection would give a smaller RMSD.
///
/// If the points do not determine a unique motion, the function returns
/// one of the optimal motions. One pair leaves the rotation
/// undetermined, and collinear points leave the rotation about their
/// line undetermined.
///
/// The function uses Horn's quaternion method.
///
/// ```
/// use mm_space::{Angle, Direction, Point3, Rigid, Vec3, superposition};
///
/// let from = [[0.0; 3], [1.5, 0.0, 0.0], [0.0, 2.0, 0.0], [0.3, 0.4, 1.0]].map(Point3::from);
/// let moved = Rigid::rotation(Direction::Y, Angle::from_degrees(50.0))
///     .then(Rigid::translation(Vec3::new(4.0, -2.0, 1.0)));
/// let pairs = from.map(|p| (p, moved.apply(p)));
///
/// let found = superposition(&pairs).unwrap();
/// assert!(found.rmsd < 1e-9);
/// assert!(found.motion.apply(from[3]).distance(moved.apply(from[3])) < 1e-9);
/// ```
pub fn superposition(pairs: &[(Point3, Point3)]) -> Option<Superposition> {
    let (first_from, first_onto) = *pairs.first()?;
    let count = pairs.len() as f64;
    // Calculate the means as displacements from the first pair. These stay
    // small when the points are far from the origin.
    let mean = |points: &mut dyn Iterator<Item = Vec3>| {
        points.fold(Vec3::ZERO, |sum, step| sum + step) / count
    };
    let from = first_from + mean(&mut pairs.iter().map(|&(a, _)| a - first_from));
    let onto = first_onto + mean(&mut pairs.iter().map(|&(_, b)| b - first_onto));

    // Horn's method. The sums of products of the coordinates, each set
    // relative to its own centroid, make a symmetric 4 by 4 matrix. The
    // eigenvector of its largest eigenvalue is the optimal rotation as a
    // quaternion. A quaternion is always a rotation, never a reflection.
    let mut s = [[0.0; 3]; 3];
    for &(a, b) in pairs {
        let (a, b): ([f64; 3], [f64; 3]) = ((a - from).into(), (b - onto).into());
        for i in 0..3 {
            for j in 0..3 {
                s[i][j] += a[i] * b[j];
            }
        }
    }
    let [[xx, xy, xz], [yx, yy, yz], [zx, zy, zz]] = s;
    let matrix = [
        [xx + yy + zz, yz - zy, zx - xz, xy - yx],
        [yz - zy, xx - yy - zz, xy + yx, zx + xz],
        [zx - xz, xy + yx, yy - xx - zz, yz + zy],
        [xy - yx, zx + xz, yz + zy, zz - xx - yy],
    ];
    let turn = Rigid::from_quaternion(largest_eigenvector(matrix));

    let motion = Rigid::translation(Point3::ORIGIN - from)
        .then(turn)
        .then(Rigid::translation(onto - Point3::ORIGIN));
    let moved: Vec<(Point3, Point3)> = pairs.iter().map(|&(a, b)| (motion.apply(a), b)).collect();
    Some(Superposition {
        motion,
        rmsd: rmsd(&moved)?,
    })
}

/// Returns the eigenvector of the largest eigenvalue of a symmetric
/// matrix.
fn largest_eigenvector(a: [[f64; 4]; 4]) -> [f64; 4] {
    let (values, vectors) = eigenvectors(a);
    let largest = (0..4)
        .max_by(|&i, &j| values[i].total_cmp(&values[j]))
        .expect("four of them");
    vectors.map(|row| row[largest])
}

impl Positions {
    /// Calculates the root-mean-square distance (RMSD) between each atom
    /// in these positions and the same atom in `other`, in ångströms.
    ///
    /// The method does not superpose the positions first. It assumes
    /// that the two sets are for the same molecule, with atoms in the
    /// same order. If there are no atoms, returns zero.
    ///
    /// # Errors
    ///
    /// Returns [`DifferentMolecule`] if the two sets have different
    /// numbers of atoms.
    pub fn rmsd(&self, other: &Positions) -> Result<f64, DifferentMolecule> {
        Ok(rmsd(&self.paired(other)?).unwrap_or(0.0))
    }

    /// Calculates the optimal superposition of these positions on
    /// `other`, with each atom paired with the same atom. See
    /// [`superposition`].
    ///
    /// If there are no atoms, returns [`Rigid::IDENTITY`] and an RMSD of
    /// zero.
    ///
    /// # Errors
    ///
    /// Returns [`DifferentMolecule`] if the two sets have different
    /// numbers of atoms.
    ///
    /// # Examples
    ///
    /// ```
    /// use mm_space::{Angle, Direction, Point3, Positions, Rigid};
    ///
    /// let shape = Positions::from_points(
    ///     [[0.0; 3], [1.5, 0.0, 0.0], [2.0, 1.4, 0.0], [3.5, 1.5, 0.6]].map(Point3::from),
    /// )
    /// .unwrap();
    /// let turned = shape.moved(&Rigid::rotation(Direction::X, Angle::from_degrees(80.0))).unwrap();
    /// assert!(shape.rmsd(&turned).unwrap() > 0.5);
    ///
    /// let fit = turned.superposition_onto(&shape).unwrap();
    /// assert!(fit.rmsd < 1e-9);
    /// assert!(turned.moved(&fit.motion).unwrap().rmsd(&shape).unwrap() < 1e-9);
    /// ```
    pub fn superposition_onto(
        &self,
        other: &Positions,
    ) -> Result<Superposition, DifferentMolecule> {
        Ok(
            superposition(&self.paired(other)?).unwrap_or(Superposition {
                motion: Rigid::IDENTITY,
                rmsd: 0.0,
            }),
        )
    }

    fn paired(&self, other: &Positions) -> Result<Vec<(Point3, Point3)>, DifferentMolecule> {
        if self.len() != other.len() {
            return Err(DifferentMolecule {
                expected: self.len(),
                found: other.len(),
            });
        }
        let pairs = self.as_slice().iter().zip(other.as_slice());
        Ok(pairs.map(|(&a, &b)| (a, b)).collect())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Angle, Direction};

    fn shape() -> Vec<Point3> {
        [
            [0.0, 0.0, 0.0],
            [1.5, 0.1, 0.0],
            [2.1, 1.4, 0.2],
            [3.6, 1.5, 0.9],
            [4.0, 2.9, -0.4],
            [0.5, -1.2, 1.1],
        ]
        .map(Point3::from)
        .to_vec()
    }

    fn some_motion() -> Rigid {
        let axis = Vec3::new(1.0, -2.0, 0.5).direction().unwrap();
        Rigid::rotation(axis, Angle::from_degrees(137.0))
            .then(Rigid::translation(Vec3::new(30.0, -10.0, 2.0)))
    }

    #[test]
    fn superposition_recovers_a_rigid_motion_exactly() {
        for degrees in [0.0, 1e-4, 37.0, 90.0, 179.9, 180.0, 270.0] {
            let axis = Vec3::new(0.2, 1.0, -0.7).direction().unwrap();
            let motion = Rigid::rotation(axis, Angle::from_degrees(degrees))
                .then(Rigid::translation(Vec3::new(5.0, 0.0, -8.0)));
            let pairs: Vec<_> = shape().into_iter().map(|p| (p, motion.apply(p))).collect();
            let found = superposition(&pairs).unwrap();
            assert!(found.rmsd < 1e-9, "{degrees}: {}", found.rmsd);
            for &(from, onto) in &pairs {
                assert!(found.motion.apply(from).distance(onto) < 1e-9, "{degrees}");
            }
        }
    }

    #[test]
    fn no_small_motion_lowers_the_rmsd_of_the_superposition() {
        // Make a shape and a distorted copy of it at a different position.
        let mut bent = shape();
        bent[3] += Vec3::new(0.4, -0.3, 0.5);
        bent[5] += Vec3::new(-0.2, 0.6, 0.1);
        let motion = some_motion();
        let pairs: Vec<_> = shape()
            .into_iter()
            .zip(bent)
            .map(|(a, b)| (a, motion.apply(b)))
            .collect();
        let found = superposition(&pairs).unwrap();
        assert!(found.rmsd > 0.1 && found.rmsd < 0.5);

        // Any small additional rotation or translation increases the RMSD.
        let after = |nudge: Rigid| {
            let moved: Vec<_> = pairs
                .iter()
                .map(|&(a, b)| (nudge.apply(found.motion.apply(a)), b))
                .collect();
            rmsd(&moved).unwrap()
        };
        let centre = pairs
            .iter()
            .fold(Vec3::ZERO, |sum, &(_, b)| sum + b.from_origin())
            / 6.0;
        for axis in [Direction::X, Direction::Y, Direction::Z] {
            for sign in [-1.0, 1.0] {
                let turn = Rigid::rotation_about(
                    Point3::ORIGIN + centre,
                    axis,
                    Angle::from_degrees(sign * 2.0),
                );
                assert!(after(turn) > found.rmsd);
                assert!(after(Rigid::translation(axis.vector() * (sign * 0.05))) > found.rmsd);
            }
        }
    }

    #[test]
    fn superposition_does_not_reflect_a_mirror_image() {
        let mirrored: Vec<_> = shape()
            .into_iter()
            .map(|p| (p, Point3::new(-p.x, p.y, p.z)))
            .collect();
        let found = superposition(&mirrored).unwrap();
        assert!(found.rmsd > 0.3);
        // The motion is a rotation, so it keeps the chirality of the shape.
        let volume = |p: [Point3; 4]| (p[1] - p[0]).dot((p[2] - p[0]).cross(p[3] - p[0]));
        let four = [shape()[0], shape()[1], shape()[2], shape()[3]];
        let moved = four.map(|p| found.motion.apply(p));
        assert!((volume(four) - volume(moved)).abs() < 1e-9);
    }

    #[test]
    fn degenerate_point_sets_superpose_and_no_points_give_none() {
        let [a, b, c] = [[1.0, 2.0, 3.0], [2.0, 2.0, 3.0], [4.0, 2.0, 3.0]].map(Point3::from);
        let motion = some_motion();

        // One pair determines only the translation.
        let one = superposition(&[(a, motion.apply(a))]).unwrap();
        assert!(one.rmsd < 1e-9);
        // Test collinear points, and three copies of one point.
        let line = [a, b, c].map(|p| (p, motion.apply(p)));
        assert!(superposition(&line).unwrap().rmsd < 1e-9);
        let same = [(a, b), (a, b), (a, b)];
        let found = superposition(&same).unwrap();
        assert!(found.rmsd < 1e-9 && found.motion.apply(a).distance(b) < 1e-9);

        assert_eq!(superposition(&[]), None);
    }

    #[test]
    fn positions_atom_for_atom() {
        let first = Positions::from_points(shape()).unwrap();
        let second = first.moved(&some_motion()).unwrap();
        assert_eq!(first.rmsd(&first), Ok(0.0));
        assert!(first.rmsd(&second).unwrap() > 10.0);
        let fit = first.superposition_onto(&second).unwrap();
        assert!(fit.rmsd < 1e-9);
        assert!(first.moved(&fit.motion).unwrap().rmsd(&second).unwrap() < 1e-9);

        let fewer = Positions::from_points(shape().into_iter().take(2)).unwrap();
        let err = DifferentMolecule {
            expected: 6,
            found: 2,
        };
        assert_eq!(first.rmsd(&fewer), Err(err));
        assert_eq!(first.superposition_onto(&fewer), Err(err));
        let none = Positions::from_points([]).unwrap();
        assert_eq!(none.rmsd(&none), Ok(0.0));
        assert_eq!(
            none.superposition_onto(&none).unwrap().motion,
            Rigid::IDENTITY
        );
    }
}

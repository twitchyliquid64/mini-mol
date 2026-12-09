//! The position of each atom of a molecule.

use mm_core::{AtomId, AtomMap, AtomRef, Molecule};
use thiserror::Error;

use crate::eigen::eigenvectors;
use crate::{Point3, Rigid, Vec3};

/// The position of each atom of a molecule, in ångströms.
///
/// There is one point for each atom, and every coordinate is finite.
/// The points are indexed by [`AtomId`]. Like the ids, positions are
/// valid only for the molecule they were made for. They hold no
/// reference to that molecule. A [`Conformer`](crate::Conformer) holds a
/// molecule and its positions together.
///
/// Positions are immutable. [`moved`](Self::moved) returns new
/// positions.
///
/// ```
/// use mm_core::{BondOrder, Element, Hydrogens, MoleculeBuilder};
/// use mm_space::{Point3, Positions};
///
/// let mut b = MoleculeBuilder::new();
/// let carbon = b.add_atom(Element::Carbon);
/// let oxygen = b.add_atom(Element::Oxygen);
/// b.add_bond(carbon, oxygen, BondOrder::Triple).unwrap();
/// let monoxide = b.build(Hydrogens::AsStated).unwrap();
///
/// let positions = Positions::new(&monoxide, |atom| match atom.id() == carbon {
///     true => Point3::ORIGIN,
///     false => Point3::new(0.0, 0.0, 1.128),
/// })
/// .unwrap();
/// assert_eq!(positions.position(oxygen).z, 1.128);
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct Positions {
    points: AtomMap<Point3>,
}

/// The error for a position that has an infinite or NaN coordinate.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
#[error("the position of atom {atom} is not finite")]
pub struct NotFinite {
    pub atom: AtomId,
}

impl Positions {
    /// Makes positions for `molecule` by calling `position` once for each
    /// atom, in the order of the molecule's atoms.
    ///
    /// # Errors
    ///
    /// Returns [`NotFinite`] if a returned point has a coordinate that
    /// is infinite or NaN.
    pub fn new(
        molecule: &Molecule,
        position: impl FnMut(AtomRef<'_>) -> Point3,
    ) -> Result<Positions, NotFinite> {
        Positions::from_points(molecule.atoms().map(position))
    }

    /// Makes positions from one point for each atom, in the order of the
    /// molecule's atoms.
    ///
    /// # Errors
    ///
    /// Returns [`NotFinite`] if a point has a coordinate that is infinite
    /// or NaN. The error names the first such atom.
    pub fn from_points(points: impl IntoIterator<Item = Point3>) -> Result<Positions, NotFinite> {
        let points: AtomMap<Point3> = points.into_iter().collect();
        let not_finite = points.iter().find(|(_, point)| !point.is_finite());
        if let Some((atom, _)) = not_finite {
            return Err(NotFinite { atom });
        }
        Ok(Positions { points })
    }

    /// Returns the position of atom `id`.
    ///
    /// # Panics
    ///
    /// Panics if `id` is out of range. This occurs when the id is from a
    /// different molecule.
    pub fn position(&self, id: AtomId) -> Point3 {
        self.points[id]
    }

    /// Iterates over each atom id and its position, in the order of the
    /// molecule's atoms.
    pub fn iter(&self) -> impl ExactSizeIterator<Item = (AtomId, Point3)> + '_ {
        self.points.iter().map(|(id, &point)| (id, point))
    }

    /// Returns the points as a slice, in the order of the molecule's
    /// atoms.
    ///
    /// The slice is a flat buffer of coordinates: x, y and z for each
    /// atom.
    pub fn as_slice(&self) -> &[Point3] {
        self.points.values()
    }

    /// Returns the number of atoms that have a position. This is equal to
    /// the [`len`](Molecule::len) of the molecule.
    pub fn len(&self) -> usize {
        self.points.len()
    }

    pub fn is_empty(&self) -> bool {
        self.points.is_empty()
    }

    /// Returns `true` if the number of positions is equal to the number
    /// of atoms in `molecule`.
    ///
    /// No stricter check is possible, because an [`AtomId`] does not
    /// record the molecule it belongs to.
    pub fn fits(&self, molecule: &Molecule) -> bool {
        self.len() == molecule.len()
    }

    /// Returns the two corners of the axis-aligned bounding box of the
    /// atoms: the corner with the lowest x, y and z, then the corner with
    /// the highest.
    ///
    /// If there are no atoms, returns `None`.
    pub fn bounds(&self) -> Option<(Point3, Point3)> {
        let points = self.as_slice();
        let first = *points.first()?;
        Some(points.iter().fold((first, first), |(min, max), p| {
            (
                Point3::new(min.x.min(p.x), min.y.min(p.y), min.z.min(p.z)),
                Point3::new(max.x.max(p.x), max.y.max(p.y), max.z.max(p.z)),
            )
        }))
    }

    /// Returns the centroid: the mean of the points, with equal weight
    /// for each atom.
    ///
    /// If there are no atoms, returns `None`.
    pub fn centroid(&self) -> Option<Point3> {
        let points = self.as_slice();
        let first = *points.first()?;
        // Sum the displacements from the first point. They stay small
        // when the points are far from the origin.
        let sum = points.iter().fold(Vec3::ZERO, |sum, &p| sum + (p - first));
        Some(first + sum / points.len() as f64)
    }

    /// Returns the rigid motion that aligns the principal axes of the
    /// positions with the coordinate axes.
    ///
    /// The motion moves the centroid to the origin. It puts the axis of
    /// largest extent along x and the axis of smallest extent along z.
    /// A view along the z axis of the [moved](Self::moved) positions
    /// then shows the largest projection of the molecule. For example, a
    /// planar ring lies in the xy plane.
    ///
    /// The extent along an axis is the variance of the atom positions
    /// along it. The axes are the principal axes of inertia for atoms of
    /// equal mass. The sign of each axis is not determined by the
    /// geometry, so the results for one geometry in two orientations can
    /// differ by a rotation of 180°. If there are no atoms, returns
    /// [`Rigid::IDENTITY`].
    pub fn broadside(&self) -> Rigid {
        let Some(centre) = self.centroid() else {
            return Rigid::IDENTITY;
        };
        let mut spread = [[0.0; 3]; 3];
        for &point in self.as_slice() {
            let step: [f64; 3] = (point - centre).into();
            for (i, row) in spread.iter_mut().enumerate() {
                for (j, value) in row.iter_mut().enumerate() {
                    *value += step[i] * step[j];
                }
            }
        }
        let (values, vectors) = eigenvectors(spread);
        let mut order = [0, 1, 2];
        order.sort_by(|&i, &j| values[j].total_cmp(&values[i]));
        // An eigenvector can point either way along its axis. Use the sign
        // that makes its largest component positive, so the result is unique.
        let axis = |n: usize| {
            let axis = [0, 1, 2].map(|row| vectors[row][order[n]]);
            let largest = axis.iter().fold(0.0_f64, |m, x| match x.abs() > m.abs() {
                true => *x,
                false => m,
            });
            Vec3::from(axis) * largest.signum()
        };
        Rigid::translation(-centre.from_origin()).then(Rigid::onto_axes(axis(0), axis(1)))
    }

    /// Returns new positions with `motion` applied to every atom.
    ///
    /// A rigid motion does not change the geometry. If these positions
    /// make a valid [`Conformer`](crate::Conformer) of a molecule, the
    /// moved positions do too.
    /// [`Conformer::moved`](crate::Conformer::moved) returns them in that
    /// form.
    ///
    /// # Errors
    ///
    /// Returns [`NotFinite`] if a moved coordinate overflows `f64`.
    /// This occurs only for coordinates or translations near
    /// `f64::MAX`.
    pub fn moved(&self, motion: &Rigid) -> Result<Positions, NotFinite> {
        Positions::from_points(self.as_slice().iter().map(|&p| motion.apply(p)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn points(points: &[[f64; 3]]) -> Result<Positions, NotFinite> {
        Positions::from_points(points.iter().copied().map(Point3::from))
    }

    #[test]
    fn every_position_is_finite() {
        let err = points(&[[0.0; 3], [1.0, f64::NAN, 0.0]]).unwrap_err();
        assert_eq!(err.atom.index(), 1);
        let err = points(&[[f64::INFINITY, 0.0, 0.0]]).unwrap_err();
        assert_eq!(err.to_string(), "the position of atom 0 is not finite");
        assert!(points(&[]).unwrap().is_empty());

        let far = points(&[[f64::MAX, 0.0, 0.0]]).unwrap();
        let further = Rigid::translation(Vec3::new(f64::MAX, 0.0, 0.0));
        assert!(far.moved(&further).is_err());
    }

    #[test]
    fn bounds_and_centroid() {
        let positions = points(&[[1.0, 5.0, -1.0], [3.0, 2.0, 0.0], [2.0, 2.0, 4.0]]).unwrap();
        assert_eq!(
            positions.bounds(),
            Some((Point3::new(1.0, 2.0, -1.0), Point3::new(3.0, 5.0, 4.0)))
        );
        assert_eq!(positions.centroid(), Some(Point3::new(2.0, 3.0, 1.0)));
        let none = points(&[]).unwrap();
        assert_eq!((none.bounds(), none.centroid()), (None, None));

        let moved = positions
            .moved(&Rigid::translation(Vec3::new(0.0, 0.0, 10.0)))
            .unwrap();
        assert_eq!(moved.centroid(), Some(Point3::new(2.0, 3.0, 11.0)));
        assert_eq!(moved.len(), 3);
    }

    #[test]
    fn broadside_puts_the_longest_axis_along_x_and_the_shortest_along_z() {
        use crate::Angle;

        // Make a slab 8 Å long, 3 Å wide and 1 Å thick, in two orientations.
        let corners = (0..8).map(|n| {
            let side = |bit: usize, size: f64| if n >> bit & 1 == 1 { size } else { 0.0 };
            Point3::new(side(0, 1.0), side(1, 8.0), side(2, 3.0))
        });
        let slab = Positions::from_points(corners).unwrap();
        let axis = Vec3::new(1.0, 2.0, -0.5).direction().unwrap();
        let turned = slab
            .moved(&Rigid::rotation(axis, Angle::from_degrees(50.0)))
            .unwrap();
        for positions in [&slab, &turned] {
            let on = positions.moved(&positions.broadside()).unwrap();
            let (low, high) = on.bounds().unwrap();
            let size: [f64; 3] = (high - low).into();
            for (found, expected) in size.iter().zip([8.0, 3.0, 1.0]) {
                assert!((found - expected).abs() < 1e-9, "{size:?}");
            }
            assert!(on.centroid().unwrap().distance(Point3::ORIGIN) < 1e-9);
            // The result is the slab after a rotation, with no reflection.
            let back = slab.superposition_onto(&on).unwrap();
            assert!(back.rmsd < 1e-9);
        }

        let none = points(&[]).unwrap();
        assert_eq!(none.broadside(), Rigid::IDENTITY);
        let one = points(&[[4.0, 5.0, 6.0]]).unwrap();
        let on = one.moved(&one.broadside()).unwrap();
        assert!(
            on.position(on.iter().next().unwrap().0)
                .distance(Point3::ORIGIN)
                < 1e-12
        );
    }
}

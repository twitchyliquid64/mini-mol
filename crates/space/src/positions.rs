//! Where each atom of a molecule is.

use mm_core::{AtomId, AtomMap, AtomRef, Molecule};
use thiserror::Error;

use crate::eigen::eigenvectors;
use crate::{Point3, Rigid, Vec3};

/// Where each atom of a molecule is: a point for every atom, each a
/// finite number of ångströms along each axis.
///
/// Every point is held against its atom's [`AtomId`]. Like those ids,
/// positions are meaningful only for the molecule they were made for, and
/// they do not hold it: a [`Conformer`](crate::Conformer) is the two
/// together.
///
/// Positions do not change once made. [`moved`](Self::moved) gives new
/// ones.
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

/// An atom was given a position with a coordinate that is infinite or not
/// a number.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
#[error("the position of atom {atom} is not finite")]
pub struct NotFinite {
    pub atom: AtomId,
}

impl Positions {
    /// Positions for `molecule`: `position` is asked where each atom is.
    pub fn new(
        molecule: &Molecule,
        position: impl FnMut(AtomRef<'_>) -> Point3,
    ) -> Result<Positions, NotFinite> {
        Positions::from_points(molecule.atoms().map(position))
    }

    /// Positions from one point for each atom, in the order of the
    /// molecule's atoms.
    pub fn from_points(points: impl IntoIterator<Item = Point3>) -> Result<Positions, NotFinite> {
        let points: AtomMap<Point3> = points.into_iter().collect();
        let not_finite = points.iter().find(|(_, point)| !point.is_finite());
        if let Some((atom, _)) = not_finite {
            return Err(NotFinite { atom });
        }
        Ok(Positions { points })
    }

    /// Where atom `id` is.
    ///
    /// # Panics
    ///
    /// If `id` is out of range, which means it came from a different molecule.
    pub fn position(&self, id: AtomId) -> Point3 {
        self.points[id]
    }

    /// Every atom and where it is, in the order of the molecule's atoms.
    pub fn iter(&self) -> impl ExactSizeIterator<Item = (AtomId, Point3)> + '_ {
        self.points.iter().map(|(id, &point)| (id, point))
    }

    /// The points alone, in the order of the molecule's atoms: a flat
    /// buffer of coordinates, x, y and z for each atom.
    pub fn as_slice(&self) -> &[Point3] {
        self.points.values()
    }

    /// The number of atoms placed: the molecule's [`len`](Molecule::len).
    pub fn len(&self) -> usize {
        self.points.len()
    }

    pub fn is_empty(&self) -> bool {
        self.points.is_empty()
    }

    /// Whether these could be for `molecule`: it has as many atoms. That
    /// is all that can be checked, as an id cannot tell which molecule it
    /// came from.
    pub fn fits(&self, molecule: &Molecule) -> bool {
        self.len() == molecule.len()
    }

    /// The corners of the smallest box along the axes holding every atom,
    /// lowest x, y and z first, or `None` for a molecule of no atoms.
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

    /// The mean of the points, each atom counting the same, or `None` for
    /// a molecule of no atoms.
    pub fn centroid(&self) -> Option<Point3> {
        let points = self.as_slice();
        let first = *points.first()?;
        // Summed as steps from the first point, which stay small where
        // the points are far from the origin.
        let sum = points.iter().fold(Vec3::ZERO, |sum, &p| sum + (p - first));
        Some(first + sum / points.len() as f64)
    }

    /// The motion that brings the shape broadside on: its centroid to
    /// the origin, the way it is longest along x and the way it is
    /// thinnest along z. So whoever looks down the z axis at the
    /// [moved](Self::moved) positions sees as much of the molecule as
    /// can be seen from one side, a flat ring face on.
    ///
    /// How long the shape is each way is by how far its atoms are spread
    /// (the axes are those of its inertia, were every atom the same
    /// weight). Which end of an axis points up it is free to choose, so
    /// a shape and the same shape turned may come out a half turn apart.
    /// For no atoms it is the motion that moves nothing.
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
        // An axis as found points either way along itself: take the way
        // its largest part is positive, so the answer is one thing.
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

    /// Every atom moved by `motion`. The shape is unchanged: if these
    /// make a [`Conformer`](crate::Conformer) of a molecule, so do the
    /// moved ones, and [`Conformer::moved`](crate::Conformer::moved)
    /// gives them as one.
    ///
    /// Fails only if an atom lands somewhere not finite, which takes
    /// coordinates or a shift near the largest number an `f64` holds.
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
    fn broadside_on_is_long_across_and_thin_towards_the_eye() {
        use crate::Angle;

        // A slab 8 long, 3 wide and 1 thick, turned any old way.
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
            // Still the slab: a turn, and no mirror.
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

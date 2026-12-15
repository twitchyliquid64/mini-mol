//! Scalar fields sampled on a regular lattice of points.
//!
//! A [`Lattice`] is a box of points with the same spacing along x, y and
//! z. [`sample`] calculates a field, such as the electron density, at each
//! point and writes the values to a destination. [`Samples`] is the
//! interface of a destination. [`Volume`] is a destination in memory, and
//! [`CubeFile`](crate::CubeFile) is a destination that writes a file.

use mm_space::{Point3, Vec3};
use thiserror::Error;

/// The reason that a [`Lattice`] is not valid.
#[derive(Debug, Clone, PartialEq, Error)]
pub enum InvalidLattice {
    /// The spacing is not a positive finite number.
    #[error("the spacing {spacing} is not a positive finite number")]
    Spacing { spacing: f64 },
    /// The margin is not a finite number, or it is negative.
    #[error("the margin {margin} is not a finite number that is zero or more")]
    Margin { margin: f64 },
    /// A coordinate of the origin or of a point is not a finite number.
    #[error("a coordinate is not a finite number")]
    NotFinite,
    /// The lattice has no points: a count is zero, or there are no points
    /// to put the lattice around.
    #[error("the lattice has no points")]
    NoPoints,
    /// The number of points is larger than `usize::MAX`.
    #[error("the lattice has too many points")]
    TooManyPoints,
}

/// A regular lattice of points in a box. The edges of the box are parallel
/// to the x, y and z axes, and the spacing is the same along each axis.
///
/// The points are in a fixed order: the x index changes slowest and the z
/// index changes fastest. This is the order of a cube file.
///
/// ```
/// use mm_qm::Lattice;
/// use mm_space::Point3;
///
/// let lattice = Lattice::new(Point3::ORIGIN, 0.5, [2, 1, 3]).unwrap();
/// let points: Vec<Point3> = lattice.points().collect();
/// assert_eq!(points.len(), 6);
/// assert_eq!(points[1], Point3::new(0.0, 0.0, 0.5));
/// assert_eq!(points[3], Point3::new(0.5, 0.0, 0.0));
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Lattice {
    origin: Point3,
    spacing: f64,
    counts: [usize; 3],
}

impl Lattice {
    /// Creates a lattice. `origin` is the point with the lowest x, y and
    /// z. `spacing` is the distance between adjacent points, in ångströms.
    /// `counts` is the number of points along x, y and z.
    ///
    /// # Errors
    ///
    /// Returns [`InvalidLattice`] if:
    ///
    /// - a coordinate of `origin` is not finite;
    /// - `spacing` is not a positive finite number;
    /// - a count is zero;
    /// - the number of points is larger than `usize::MAX`.
    pub fn new(
        origin: Point3,
        spacing: f64,
        counts: [usize; 3],
    ) -> Result<Lattice, InvalidLattice> {
        let coordinates: [f64; 3] = origin.into();
        if !coordinates.iter().all(|x| x.is_finite()) {
            return Err(InvalidLattice::NotFinite);
        }
        if !(spacing.is_finite() && spacing > 0.0) {
            return Err(InvalidLattice::Spacing { spacing });
        }
        if counts.contains(&0) {
            return Err(InvalidLattice::NoPoints);
        }
        counts
            .iter()
            .try_fold(1_usize, |product, &count| product.checked_mul(count))
            .ok_or(InvalidLattice::TooManyPoints)?;
        Ok(Lattice {
            origin,
            spacing,
            counts,
        })
    }

    /// Creates the smallest lattice that contains every point of `points`
    /// with at least `margin` on each side. `margin` and `spacing` are in
    /// ångströms.
    ///
    /// For the electron density of a molecule, `points` are the positions
    /// of the atoms. A margin of 3 Å contains the density down to about
    /// 0.001 electrons per cubic bohr. A spacing of 0.2 Å is sufficient
    /// for a smooth surface.
    ///
    /// # Errors
    ///
    /// Returns [`InvalidLattice`] if:
    ///
    /// - there are no points;
    /// - a coordinate of a point is not finite;
    /// - `margin` is negative or not finite;
    /// - `spacing` is not a positive finite number;
    /// - the number of points of the lattice is larger than `usize::MAX`.
    pub fn around(
        points: impl IntoIterator<Item = Point3>,
        margin: f64,
        spacing: f64,
    ) -> Result<Lattice, InvalidLattice> {
        if !(margin.is_finite() && margin >= 0.0) {
            return Err(InvalidLattice::Margin { margin });
        }
        if !(spacing.is_finite() && spacing > 0.0) {
            return Err(InvalidLattice::Spacing { spacing });
        }
        let bounds = points.into_iter().map(<[f64; 3]>::from).fold(
            None,
            |bounds: Option<([f64; 3], [f64; 3])>, point| {
                let (low, high) = bounds.unwrap_or((point, point));
                Some((
                    [0, 1, 2].map(|k| low[k].min(point[k])),
                    [0, 1, 2].map(|k| high[k].max(point[k])),
                ))
            },
        );
        let (low, high) = bounds.ok_or(InvalidLattice::NoPoints)?;
        if !low.iter().chain(&high).all(|x| x.is_finite()) {
            return Err(InvalidLattice::NotFinite);
        }
        let origin = low.map(|x| x - margin);
        let mut counts = [0; 3];
        for k in 0..3 {
            let steps = ((high[k] + margin - origin[k]) / spacing).ceil();
            if steps >= usize::MAX as f64 {
                return Err(InvalidLattice::TooManyPoints);
            }
            counts[k] = steps as usize + 1;
        }
        Lattice::new(Point3::from(origin), spacing, counts)
    }

    /// Returns the point with the lowest x, y and z.
    pub fn origin(&self) -> Point3 {
        self.origin
    }

    /// Returns the distance between adjacent points, in ångströms.
    pub fn spacing(&self) -> f64 {
        self.spacing
    }

    /// Returns the number of points along x, y and z. Each is at least 1.
    pub fn counts(&self) -> [usize; 3] {
        self.counts
    }

    /// Returns the number of points.
    pub fn len(&self) -> usize {
        self.counts.iter().product()
    }

    /// Returns `false`: a lattice has at least one point.
    pub fn is_empty(&self) -> bool {
        false
    }

    /// Returns the point with `index` along x, y and z. The point is
    /// outside the box if an index is not less than its count.
    pub fn point(&self, index: [usize; 3]) -> Point3 {
        let [x, y, z] = index.map(|i| i as f64 * self.spacing);
        self.origin + Vec3::new(x, y, z)
    }

    /// Returns the position of the point with `index` in the order of the
    /// points, or `None` if an index is not less than its count.
    pub fn position(&self, index: [usize; 3]) -> Option<usize> {
        let [nx, ny, nz] = self.counts;
        let [x, y, z] = index;
        (x < nx && y < ny && z < nz).then(|| (x * ny + y) * nz + z)
    }

    /// Returns the points in order: the x index changes slowest and the z
    /// index changes fastest.
    pub fn points(&self) -> impl Iterator<Item = Point3> + '_ {
        let [nx, ny, nz] = self.counts;
        (0..nx).flat_map(move |x| {
            (0..ny).flat_map(move |y| (0..nz).map(move |z| self.point([x, y, z])))
        })
    }
}

/// A destination for the values of a field at the points of a
/// [`Lattice`].
///
/// A destination has its own lattice. [`sample`] writes one value for each
/// point of that lattice, in the order of [`Lattice::points`]. Implement
/// this trait to send the values to a new destination, for example another
/// file format or a surface builder.
pub trait Samples {
    /// The error of a destination that cannot accept a value.
    type Error;

    /// Returns the lattice of the points that the destination expects.
    fn lattice(&self) -> &Lattice;

    /// Accepts the value at the next point of the lattice.
    ///
    /// # Errors
    ///
    /// Returns an error if the destination cannot accept the value.
    fn put(&mut self, value: f64) -> Result<(), Self::Error>;
}

/// Calculates `field` at each point of the lattice of `into` and writes the
/// values to `into`.
///
/// ```
/// use mm_qm::{Lattice, Volume, sample};
/// use mm_space::Point3;
///
/// let lattice = Lattice::new(Point3::ORIGIN, 1.0, [3, 3, 3]).unwrap();
/// let mut volume = Volume::new(lattice);
/// sample(|point| point.distance(Point3::ORIGIN), &mut volume).unwrap();
/// assert_eq!(volume.value([0, 0, 2]), Some(2.0));
/// ```
///
/// # Errors
///
/// Returns the first error of `into`.
pub fn sample<S: Samples>(
    mut field: impl FnMut(Point3) -> f64,
    into: &mut S,
) -> Result<(), S::Error> {
    let lattice = *into.lattice();
    lattice
        .points()
        .try_for_each(|point| into.put(field(point)))
}

/// The error of a [`Volume`] that already has a value for each point of its
/// lattice.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
#[error("the volume already has a value for each point")]
pub struct Full;

/// The values of a field at the points of a [`Lattice`], in memory.
#[derive(Debug, Clone, PartialEq)]
pub struct Volume {
    lattice: Lattice,
    values: Vec<f64>,
}

impl Volume {
    /// Creates a volume with no values. [`sample`] writes the values.
    pub fn new(lattice: Lattice) -> Volume {
        Volume {
            lattice,
            values: Vec::with_capacity(lattice.len()),
        }
    }

    /// Creates a volume with the value of `field` at each point of
    /// `lattice`.
    pub fn of(lattice: Lattice, field: impl FnMut(Point3) -> f64) -> Volume {
        Volume {
            lattice,
            values: lattice.points().map(field).collect(),
        }
    }

    /// Returns the lattice of the points.
    pub fn lattice(&self) -> &Lattice {
        &self.lattice
    }

    /// Returns the values that the volume has, in the order of
    /// [`Lattice::points`].
    pub fn values(&self) -> &[f64] {
        &self.values
    }

    /// Returns the value at the point with `index` along x, y and z, or
    /// `None` if the lattice has no such point or the volume does not have
    /// its value.
    pub fn value(&self, index: [usize; 3]) -> Option<f64> {
        self.values.get(self.lattice.position(index)?).copied()
    }
}

impl Samples for Volume {
    type Error = Full;

    fn lattice(&self) -> &Lattice {
        &self.lattice
    }

    fn put(&mut self, value: f64) -> Result<(), Full> {
        if self.values.len() == self.lattice.len() {
            return Err(Full);
        }
        self.values.push(value);
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_lattice_around_points_contains_them_with_the_margin() {
        let points = [Point3::new(1.0, 0.0, -2.0), Point3::new(1.9, 0.0, 0.0)];
        let lattice = Lattice::around(points, 0.5, 0.25).unwrap();
        assert_eq!(lattice.origin(), Point3::new(0.5, -0.5, -2.5));
        // 1.9 Å along x, 1.0 Å along y and 3.0 Å along z.
        assert_eq!(lattice.counts(), [9, 5, 13]);
        assert_eq!(lattice.len(), 9 * 5 * 13);
        let last = lattice.points().last().unwrap();
        assert_eq!(last, lattice.point([8, 4, 12]));
        let [x, y, z]: [f64; 3] = last.into();
        assert!(x >= 2.4 && y >= 0.5 && z >= 0.5);
    }

    #[test]
    fn the_order_of_the_points_agrees_with_position() {
        let lattice = Lattice::new(Point3::ORIGIN, 1.0, [2, 3, 4]).unwrap();
        for (position, point) in lattice.points().enumerate() {
            let [x, y, z]: [f64; 3] = point.into();
            let index = [x as usize, y as usize, z as usize];
            assert_eq!(lattice.position(index), Some(position));
        }
        assert_eq!(lattice.position([2, 0, 0]), None);
    }

    #[test]
    fn a_lattice_rejects_values_that_are_not_valid() {
        let new = |spacing, counts| Lattice::new(Point3::ORIGIN, spacing, counts);
        assert_eq!(
            new(0.0, [1, 1, 1]),
            Err(InvalidLattice::Spacing { spacing: 0.0 })
        );
        assert_eq!(new(1.0, [1, 0, 1]), Err(InvalidLattice::NoPoints));
        assert_eq!(
            new(1.0, [usize::MAX, 2, 1]),
            Err(InvalidLattice::TooManyPoints)
        );
        assert_eq!(
            Lattice::new(Point3::new(f64::NAN, 0.0, 0.0), 1.0, [1, 1, 1]),
            Err(InvalidLattice::NotFinite)
        );
        assert_eq!(Lattice::around([], 1.0, 1.0), Err(InvalidLattice::NoPoints));
        assert_eq!(
            Lattice::around([Point3::ORIGIN], -1.0, 1.0),
            Err(InvalidLattice::Margin { margin: -1.0 })
        );
        assert_eq!(
            Lattice::around([Point3::ORIGIN], 1.0, 1e-300),
            Err(InvalidLattice::TooManyPoints)
        );
    }

    #[test]
    fn a_volume_accepts_one_value_for_each_point() {
        let lattice = Lattice::new(Point3::ORIGIN, 1.0, [1, 1, 2]).unwrap();
        let mut volume = Volume::new(lattice);
        assert_eq!(volume.value([0, 0, 1]), None);
        sample(|point| point.distance(Point3::ORIGIN), &mut volume).unwrap();
        assert_eq!(volume.values(), [0.0, 1.0]);
        assert_eq!(
            volume,
            Volume::of(lattice, |point| point.distance(Point3::ORIGIN))
        );
        assert_eq!(volume.put(3.0), Err(Full));
    }
}

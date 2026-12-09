//! A spatial grid that finds the atoms near a point without a scan of
//! all atoms.

use std::collections::HashMap;

use mm_core::AtomId;

use crate::Point3;
use crate::positions::Positions;

/// The default side length of a cell, in ångströms. This is approximately
/// the largest distance at which two non-bonded atoms are in contact.
const CELL: f64 = 4.0;

/// The smallest side length of a cell, in ångströms.
const SMALLEST_CELL: f64 = 0.5;

/// A spatial index of the atoms of some [`Positions`].
///
/// The grid sorts the atoms into cubic cells. A query for the atoms near
/// a point then measures distances only to the atoms in nearby cells.
/// To find the atoms within a few ångströms of each of n atoms takes
/// O(n) time with a grid, compared with O(n²) for all pairs. A grid
/// copies the points, so it does not borrow the positions.
///
/// ```
/// use mm_space::{Grid, Point3, Positions};
///
/// let line = Positions::from_points((0..100).map(|i| Point3::new(i as f64, 0.0, 0.0))).unwrap();
/// let grid = Grid::new(&line);
/// let near: Vec<usize> = grid.within(Point3::new(41.6, 0.0, 0.0), 1.5).map(|n| n.atom.index()).collect();
/// assert_eq!(near, [41, 42, 43]);
/// assert_eq!(grid.pairs_within(1.0).len(), 99);
/// ```
#[derive(Debug, Clone)]
pub struct Grid {
    /// The side length of a cell, in ångströms.
    cell: f64,
    /// Each atom and its position. The atoms of one cell are contiguous
    /// and in order of atom id.
    atoms: Vec<(AtomId, Point3)>,
    /// For each cell that contains an atom, the range of its atoms in
    /// `atoms` as (start, end).
    cells: HashMap<[i64; 3], (usize, usize)>,
}

/// An atom that [`Grid::within`] found near a point.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Near {
    pub atom: AtomId,
    /// The position of the atom.
    pub position: Point3,
    /// The distance from the query point to the atom, in ångströms.
    pub distance: f64,
}

impl Grid {
    /// Makes a grid of the atoms of `positions` with a cell side of 4 Å.
    /// This size is suitable for queries with a radius of a few
    /// ångströms.
    pub fn new(positions: &Positions) -> Grid {
        Grid::with_cell(positions, CELL)
    }

    /// Makes a grid of the atoms of `positions` with a cell side of
    /// `side` ångströms.
    ///
    /// The cell side does not limit the query radius. It affects only
    /// the query time, which is shortest when the side is near the most
    /// frequent query radius. If `side` is less than 0.5 Å or is not
    /// finite, the grid uses 0.5 Å.
    pub fn with_cell(positions: &Positions, side: f64) -> Grid {
        let cell = if side >= SMALLEST_CELL && side.is_finite() {
            side
        } else {
            SMALLEST_CELL
        };
        let mut atoms: Vec<([i64; 3], AtomId, Point3)> = positions
            .iter()
            .map(|(atom, at)| (cell_of(at, cell), atom, at))
            .collect();
        atoms.sort_by_key(|&(cell, atom, _)| (cell, atom));

        let mut cells = HashMap::new();
        let mut start = 0;
        for chunk in atoms.chunk_by(|a, b| a.0 == b.0) {
            cells.insert(chunk[0].0, (start, start + chunk.len()));
            start += chunk.len();
        }
        Grid {
            cell,
            atoms: atoms.into_iter().map(|(_, atom, at)| (atom, at)).collect(),
            cells,
        }
    }

    /// Returns the number of atoms in the grid.
    pub fn len(&self) -> usize {
        self.atoms.len()
    }

    pub fn is_empty(&self) -> bool {
        self.atoms.is_empty()
    }

    /// Iterates over every atom at most `radius` ångströms from
    /// `centre`, in unspecified order.
    ///
    /// The iterator is empty if `radius` is negative or NaN, or if a
    /// coordinate of `centre` is not finite.
    pub fn within(&self, centre: Point3, radius: f64) -> impl Iterator<Item = Near> + '_ {
        self.candidates(centre, radius)
            .into_iter()
            .flat_map(|(start, end)| &self.atoms[start..end])
            .filter_map(move |&(atom, position)| {
                let distance = centre.distance(position);
                (distance <= radius).then_some(Near {
                    atom,
                    position,
                    distance,
                })
            })
    }

    /// Returns every pair of atoms at most `distance` ångströms apart,
    /// with the distance between them.
    ///
    /// Each pair occurs once, with the lower atom id first. The pairs
    /// are sorted by atom id.
    pub fn pairs_within(&self, distance: f64) -> Vec<(AtomId, AtomId, f64)> {
        let mut pairs: Vec<_> = self
            .atoms
            .iter()
            .flat_map(|&(atom, at)| {
                self.within(at, distance)
                    .filter(move |near| atom < near.atom)
                    .map(move |near| (atom, near.atom, near.distance))
            })
            .collect();
        pairs.sort_by_key(|&(a, b, _)| (a, b));
        pairs
    }

    /// Returns the cells that can contain an atom within `radius` of
    /// `centre`, as ranges of `atoms`.
    fn candidates(&self, centre: Point3, radius: f64) -> Vec<(usize, usize)> {
        if radius.is_nan() || radius < 0.0 || !centre.is_finite() {
            return Vec::new();
        }
        let reach = Point3::new(radius, radius, radius).from_origin();
        let low = cell_of(centre - reach, self.cell);
        let high = cell_of(centre + reach, self.cell);
        let span = |axis: usize| (high[axis] as i128 - low[axis] as i128 + 1) as u128;
        // If the box spans more cells than the grid has occupied cells,
        // it is faster to check each occupied cell.
        if span(0).saturating_mul(span(1)).saturating_mul(span(2)) > self.cells.len() as u128 {
            let inside =
                |cell: &[i64; 3]| (0..3).all(|axis| (low[axis]..=high[axis]).contains(&cell[axis]));
            return self
                .cells
                .iter()
                .filter(|(cell, _)| inside(cell))
                .map(|(_, &range)| range)
                .collect();
        }
        let mut ranges = Vec::new();
        for x in low[0]..=high[0] {
            for y in low[1]..=high[1] {
                for z in low[2]..=high[2] {
                    ranges.extend(self.cells.get(&[x, y, z]));
                }
            }
        }
        ranges
    }
}

/// Returns the index of the cell that contains `point`. A cell index
/// that does not fit in an `i64` saturates to `i64::MIN` or `i64::MAX`.
fn cell_of(point: Point3, side: f64) -> [i64; 3] {
    [point.x, point.y, point.z].map(|coordinate| (coordinate / side).floor() as i64)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Returns pseudo-random points in a box. The points are the same on
    /// every run.
    fn scattered(count: usize, side: f64) -> Positions {
        let mut state = 0x2545F4914F6CDD1Du64;
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f64 / (1u64 << 53) as f64 * side
        };
        Positions::from_points((0..count).map(|_| Point3::new(next(), next(), next()))).unwrap()
    }

    fn pairs_the_slow_way(positions: &Positions, distance: f64) -> Vec<(AtomId, AtomId, f64)> {
        let mut pairs = Vec::new();
        for (a, at_a) in positions.iter() {
            for (b, at_b) in positions.iter() {
                if a < b && at_a.distance(at_b) <= distance {
                    pairs.push((a, b, at_a.distance(at_b)));
                }
            }
        }
        pairs
    }

    #[test]
    fn pairs_within_agrees_with_a_test_of_every_pair() {
        let positions = scattered(400, 20.0);
        for cell in [0.5, 1.7, 4.0, 9.0, 50.0] {
            let grid = Grid::with_cell(&positions, cell);
            assert_eq!(grid.len(), 400);
            for distance in [0.0, 1.0, 3.3, 8.0, 100.0] {
                let found = grid.pairs_within(distance);
                assert_eq!(
                    found,
                    pairs_the_slow_way(&positions, distance),
                    "{cell} {distance}"
                );
            }
        }
        let all = Grid::new(&positions).pairs_within(f64::INFINITY);
        assert_eq!(all.len(), 400 * 399 / 2);
    }

    #[test]
    fn within_finds_every_atom_near_a_point() {
        let positions = scattered(300, 15.0);
        let grid = Grid::new(&positions);
        let centre = Point3::new(7.0, 8.0, 6.0);
        let mut found: Vec<_> = grid.within(centre, 5.0).collect();
        found.sort_by_key(|near| near.atom);
        let expected: Vec<_> = positions
            .iter()
            .filter(|(_, at)| centre.distance(*at) <= 5.0)
            .map(|(atom, position)| Near {
                atom,
                position,
                distance: centre.distance(position),
            })
            .collect();
        assert!(!expected.is_empty());
        assert_eq!(found, expected);
    }

    #[test]
    fn radii_and_sides_that_make_no_sense() {
        let positions = scattered(50, 5.0);
        let grid = Grid::new(&positions);
        let centre = Point3::new(2.0, 2.0, 2.0);
        assert_eq!(grid.within(centre, -1.0).count(), 0);
        assert_eq!(grid.within(centre, f64::NAN).count(), 0);
        assert_eq!(grid.within(Point3::new(f64::NAN, 0.0, 0.0), 5.0).count(), 0);
        assert_eq!(grid.within(centre, f64::INFINITY).count(), 50);
        for side in [0.0, -3.0, f64::NAN, f64::INFINITY, 1e-300] {
            let grid = Grid::with_cell(&positions, side);
            assert_eq!(grid.pairs_within(2.0), pairs_the_slow_way(&positions, 2.0));
        }
        let empty = Grid::new(&Positions::from_points([]).unwrap());
        assert!(empty.is_empty());
        assert_eq!(empty.within(centre, 10.0).count(), 0);
    }

    #[test]
    fn atoms_far_apart_do_not_make_a_large_grid() {
        let far = [
            [0.0; 3],
            [1.0, 0.0, 0.0],
            [1e12, 0.0, 0.0],
            [1e300, 1e300, -1e300],
        ];
        let positions = Positions::from_points(far.map(Point3::from)).unwrap();
        let grid = Grid::new(&positions);
        assert_eq!(grid.pairs_within(2.0).len(), 1);
        assert_eq!(grid.pairs_within(1e13).len(), 3);
        assert_eq!(
            grid.within(Point3::new(1e300, 1e300, -1e300), 1.0).count(),
            1
        );
    }
}

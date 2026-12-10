//! The 3D shapes of common cages, for the 3D guess
//! ([`Layout::to_3d_guess`](crate::Layout::to_3d_guess)).
//!
//! A 2D drawing of a cage is a projection. The 3D guess cannot get the
//! shape of the cage back from the projection, so it uses the shape from
//! this table.
//!
//! A shape is matched to a ring system by connectivity only. Elements and
//! bond orders are ignored, as for the 2D templates. The bicyclo[2.2.2]octane
//! shape therefore applies to quinuclidine and DABCO, and the adamantane
//! shape applies to amantadine and memantine.
//!
//! The coordinates are approximate. Bond lengths are near one and bond
//! angles are near their typical values. The guess scales each shape to
//! the typical lengths of the bonds of the ring system, and energy
//! minimisation then corrects the remaining errors.

use mm_core::{AtomId, Molecule, RingSystem};
use mm_space::{Point3, Vec3, bond_length, superposition};

use crate::Point;

/// The skeleton and the 3D coordinates of a cage.
struct Shape {
    /// The bonds of the skeleton, as pairs of atom numbers.
    bonds: &'static [(usize, usize)],
    /// One point for each atom, indexed by atom number.
    points: &'static [[f64; 3]],
}

/// Bicyclo[2.2.1]heptane: norbornane, camphor, borneol. Atoms 0 and 3 are
/// the bridgeheads. Atom 6 is the one-atom bridge.
const NORBORNANE: Shape = Shape {
    bonds: &[
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 4),
        (4, 5),
        (5, 0),
        (0, 6),
        (6, 3),
    ],
    points: &[
        [-0.734, 0.000, 0.000],
        [-0.506, 0.809, -0.542],
        [0.506, 0.809, -0.542],
        [0.734, 0.000, 0.000],
        [0.506, -0.809, -0.542],
        [-0.506, -0.809, -0.542],
        [0.000, 0.000, 0.679],
    ],
};

/// Bicyclo[3.2.1]octane: tropane, cocaine, atropine. Atoms 0 and 4 are
/// the bridgeheads. Atom 7 is the one-atom bridge. The six-membered ring
/// is a chair, with atom 2 on the side opposite atom 7.
const TROPANE: Shape = Shape {
    bonds: &[
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 4),
        (4, 5),
        (5, 6),
        (6, 0),
        (0, 7),
        (7, 4),
    ],
    points: &[
        [-0.727, 0.000, 0.000],
        [-0.812, 0.942, -0.325],
        [0.000, 1.299, -0.779],
        [0.812, 0.942, -0.325],
        [0.727, 0.000, 0.000],
        [0.506, -0.812, -0.539],
        [-0.506, -0.812, -0.539],
        [0.000, 0.000, 0.636],
    ],
};

/// Bicyclo[2.2.2]octane: quinuclidine, DABCO. Atoms 0 and 1 are the
/// bridgeheads, on the z axis. Each bridge has two atoms.
const BICYCLOOCTANE: Shape = Shape {
    bonds: &[
        (0, 2),
        (2, 3),
        (3, 1),
        (0, 4),
        (4, 5),
        (5, 1),
        (0, 6),
        (6, 7),
        (7, 1),
    ],
    points: &[
        [0.000, 0.000, 0.833],
        [0.000, 0.000, -0.833],
        [0.943, 0.000, 0.500],
        [0.943, 0.000, -0.500],
        [-0.471, 0.816, 0.500],
        [-0.471, 0.816, -0.500],
        [-0.471, -0.816, 0.500],
        [-0.471, -0.816, -0.500],
    ],
};

/// Bicyclo[2.1.1]hexane. Atoms 0 and 1 are the bridgeheads. Atoms 2 and 3
/// are the two-atom bridge. Atoms 4 and 5 are the one-atom bridges.
const BICYCLOHEXANE: Shape = Shape {
    bonds: &[(0, 2), (2, 3), (3, 1), (0, 4), (4, 1), (0, 5), (5, 1)],
    points: &[
        [-0.685, 0.000, 0.000],
        [0.685, 0.000, 0.000],
        [-0.500, 0.000, -0.983],
        [0.500, 0.000, -0.983],
        [0.000, 0.650, 0.330],
        [0.000, -0.650, 0.330],
    ],
};

/// Adamantane: amantadine, memantine. Atoms 0 to 3 are the bridgeheads,
/// at alternate corners of a cube. Atoms 4 to 9 are the atoms between
/// them, on the axes.
const ADAMANTANE: Shape = Shape {
    bonds: &[
        (0, 4),
        (0, 6),
        (0, 8),
        (1, 4),
        (1, 7),
        (1, 9),
        (2, 5),
        (2, 6),
        (2, 9),
        (3, 5),
        (3, 7),
        (3, 8),
    ],
    points: &[
        [0.577, 0.577, 0.577],
        [0.577, -0.577, -0.577],
        [-0.577, 0.577, -0.577],
        [-0.577, -0.577, 0.577],
        [1.155, 0.000, 0.000],
        [-1.155, 0.000, 0.000],
        [0.000, 1.155, 0.000],
        [0.000, -1.155, 0.000],
        [0.000, 0.000, 1.155],
        [0.000, 0.000, -1.155],
    ],
};

/// Cubane. Atoms 0 to 3 are one face, in order around it. Atoms 4 to 7
/// are the opposite face, and each is bonded to the atom with a number
/// lower by four.
const CUBANE: Shape = Shape {
    bonds: &[
        (0, 1),
        (1, 2),
        (2, 3),
        (3, 0),
        (4, 5),
        (5, 6),
        (6, 7),
        (7, 4),
        (0, 4),
        (1, 5),
        (2, 6),
        (3, 7),
    ],
    points: &[
        [-0.5, -0.5, 0.5],
        [0.5, -0.5, 0.5],
        [0.5, 0.5, 0.5],
        [-0.5, 0.5, 0.5],
        [-0.5, -0.5, -0.5],
        [0.5, -0.5, -0.5],
        [0.5, 0.5, -0.5],
        [-0.5, 0.5, -0.5],
    ],
};

const SHAPES: &[Shape] = &[
    NORBORNANE,
    TROPANE,
    BICYCLOOCTANE,
    BICYCLOHEXANE,
    ADAMANTANE,
    CUBANE,
];

/// The maximum number of mappings of a shape onto a ring system. Cubane
/// has 48 symmetries, the most of the shapes.
const MAX_MAPPINGS: usize = 48;

/// A placement of the shape of a cage on a ring system.
pub(crate) struct Fit {
    /// The position of each atom of the ring system, in ångströms, in the
    /// order of [`RingSystem::atoms`]. The x and y axes are those of the
    /// layout, and the z axis points towards the viewer.
    pub points: Vec<Point3>,
    /// The root-mean-square distance between the positions, projected onto
    /// the plane of the layout, and the drawn positions of the atoms,
    /// scaled to the same size. A small value shows that the placement
    /// looks like the drawing.
    pub rmsd: f64,
}

/// Returns the placements of the shape of a cage on `system`, best fit to
/// the drawing first. `drawn` gives the position of an atom in the
/// layout.
///
/// Each mapping of the shape onto the system gives two placements: the
/// shape and its mirror image. The mirror image of an achiral skeleton
/// has the same shape with a different mapping of atoms, but the two
/// placements put the substituents on different sides. Each placement is
/// the rotation of the shape that best agrees with the drawing. The
/// placements are scaled so that the mean length of the bonds is the
/// mean of their typical lengths ([`bond_length`]).
///
/// The result is empty if no shape matches the skeleton of the system.
pub(crate) fn fits(
    molecule: &Molecule,
    system: &RingSystem,
    drawn: impl Fn(AtomId) -> Point,
) -> Vec<Fit> {
    let Some((shape, mappings)) = SHAPES.iter().find_map(|shape| {
        let mappings = system.skeleton_mappings(molecule, shape.bonds, MAX_MAPPINGS);
        (!mappings.is_empty()).then_some((shape, mappings))
    }) else {
        return Vec::new();
    };
    let atoms = system.atoms();
    let number = |atom: AtomId| {
        atoms
            .binary_search(&atom)
            .expect("the atoms of a bond of the system are in the system")
    };
    let bonds: Vec<(usize, usize)> = system
        .bonds()
        .iter()
        .map(|&id| {
            let (a, b) = molecule.bond(id).atoms();
            (number(a), number(b))
        })
        .collect();
    let typical: f64 = system
        .bonds()
        .iter()
        .map(|&id| bond_length(molecule.bond(id)))
        .sum();
    let total = |points: &[Point3]| -> f64 {
        bonds
            .iter()
            .map(|&(a, b)| points[a].distance(points[b]))
            .sum()
    };
    let drawing: Vec<Point3> = atoms
        .iter()
        .map(|&atom| {
            let point = drawn(atom);
            Point3::new(point.x, point.y, 0.0)
        })
        .collect();
    let drawn_total = total(&drawing);
    // A layout from `Layout::new` can have all atoms of the system at one
    // point. Every rotation then fits equally badly.
    let to_size = if drawn_total > 0.0 {
        typical / drawn_total
    } else {
        0.0
    };
    let target: Vec<Point3> = drawing
        .iter()
        .map(|&point| Point3::ORIGIN + (point - Point3::ORIGIN) * to_size)
        .collect();

    let mut fits: Vec<Fit> = mappings
        .iter()
        .flat_map(|mapping| [false, true].map(|mirror| (mapping, mirror)))
        .map(|(mapping, mirror)| {
            let mut local = vec![Point3::ORIGIN; atoms.len()];
            for (&[x, y, z], &atom) in shape.points.iter().zip(mapping) {
                local[atom] = Point3::new(x, y, if mirror { -z } else { z });
            }
            let scale = typical / total(&local);
            let local: Vec<Point3> = local
                .iter()
                .map(|&point| Point3::ORIGIN + (point - Point3::ORIGIN) * scale)
                .collect();
            let pairs: Vec<(Point3, Point3)> =
                local.iter().copied().zip(target.iter().copied()).collect();
            let found = superposition(&pairs).expect("a ring system has atoms");
            let points: Vec<Point3> = local.iter().map(|&p| found.motion.apply(p)).collect();
            let rmsd = projected_rmsd(&points, &target);
            Fit { points, rmsd }
        })
        .collect();
    fits.sort_by(|a, b| a.rmsd.total_cmp(&b.rmsd));
    fits
}

/// Returns the root-mean-square distance between `points` and `target`
/// in the x-y plane, after `points` move so that the two sets have the
/// same centroid. The z coordinates have no effect.
fn projected_rmsd(points: &[Point3], target: &[Point3]) -> f64 {
    let flat = |p: Point3| Vec3::new(p.x, p.y, 0.0);
    let count = points.len() as f64;
    let centroid = |set: &[Point3]| set.iter().fold(Vec3::ZERO, |sum, &p| sum + flat(p)) / count;
    let shift = centroid(target) - centroid(points);
    let squares: f64 = points
        .iter()
        .zip(target)
        .map(|(&p, &t)| (flat(p) + shift - flat(t)).length_squared())
        .sum();
    (squares / count).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Checks that each shape has a point for each atom, bonds near one in
    /// length, and atoms that are not bonded at least 1.2 apart.
    #[test]
    fn shapes_are_well_formed() {
        for shape in SHAPES {
            let n = shape
                .bonds
                .iter()
                .map(|&(a, b)| a.max(b) + 1)
                .max()
                .unwrap();
            assert_eq!(shape.points.len(), n);
            let p = |i: usize| Point3::from(shape.points[i]);
            for i in 0..n {
                for j in i + 1..n {
                    let distance = p(i).distance(p(j));
                    if shape.bonds.contains(&(i, j)) || shape.bonds.contains(&(j, i)) {
                        assert!((0.95..1.05).contains(&distance), "a bond {distance} long");
                    } else {
                        assert!(distance > 1.2, "atoms {i} and {j} {distance} apart");
                    }
                }
            }
        }
    }
}

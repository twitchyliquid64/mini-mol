//! Counts of the faults of a drawing.
//!
//! [`Quality`](crate::Quality) uses these measures to assess a finished
//! layout. The layout steps use them to select between candidate
//! drawings.
//!
//! The counts of crossings, close pairs and uneven bonds take a slice of
//! points and a slice of bonds, each bond a pair of indices into the
//! points. They therefore apply both to a whole molecule, with its points
//! in atom order ([`AtomMap::values`]), and to a ring system with its own
//! numbering ([`Frame`](crate::frame::Frame)). The other measures take a
//! molecule and its points indexed by atom.

use std::f64::consts::PI;

use mm_core::{AtomId, AtomMap, BondId, BondOrder, Geometry, Molecule};

use crate::BOND_LENGTH;
use crate::point::{Point, crosses, distance_to_segment};

/// Returns each bond of `mol` as the indices of its two atoms, in bond
/// order.
///
/// This is the bond list that the counts below take for a whole molecule,
/// together with the points in atom order ([`AtomMap::values`]). The
/// counts also accept the bonds and points of a ring system with its own
/// numbering.
pub(crate) fn bonds_of(mol: &Molecule) -> Vec<(usize, usize)> {
    mol.bonds()
        .map(|bond| {
            let (a, b) = bond.atoms();
            (a.index(), b.index())
        })
        .collect()
}

/// Returns the number of pairs of `bonds` that cross. Bonds that share an
/// atom do not count.
pub(crate) fn crossings(points: &[Point], bonds: &[(usize, usize)]) -> usize {
    let mut count = 0;
    for (i, &(a, b)) in bonds.iter().enumerate() {
        for &(c, d) in &bonds[i + 1..] {
            if ![c, d].contains(&a)
                && ![c, d].contains(&b)
                && crosses((points[a], points[b]), (points[c], points[d]))
            {
                count += 1;
            }
        }
    }
    count
}

/// Returns the number of pairs of `points` that are less than `nearer`
/// apart.
pub(crate) fn close_pairs(points: &[Point], nearer: f64) -> usize {
    points
        .iter()
        .enumerate()
        .map(|(i, p)| {
            points[i + 1..]
                .iter()
                .filter(|q| p.distance(**q) < nearer)
                .count()
        })
        .sum()
}

/// Returns the number of `bonds` whose length differs from
/// [`BOND_LENGTH`] by more than `tolerance`, which is a fraction of
/// [`BOND_LENGTH`].
pub(crate) fn uneven_bonds(points: &[Point], bonds: &[(usize, usize)], tolerance: f64) -> usize {
    bonds
        .iter()
        .filter(|&&(a, b)| {
            (points[a].distance(points[b]) - BOND_LENGTH).abs() > tolerance * BOND_LENGTH
        })
        .count()
}

/// Returns each pair of an atom and a bond where the atom is not part of
/// the bond and is less than `nearer` from it.
///
/// Each pair holds an index into `points` and an index into `bonds`. The
/// pairs are in atom order.
pub(crate) fn near_bonds<'a>(
    points: &'a [Point],
    bonds: &'a [(usize, usize)],
    nearer: f64,
) -> impl Iterator<Item = (usize, usize)> + 'a {
    points.iter().enumerate().flat_map(move |(i, &p)| {
        bonds
            .iter()
            .enumerate()
            .filter(move |&(_, &(a, b))| {
                a != i && b != i && distance_to_segment(p, points[a], points[b]) < nearer
            })
            .map(move |(bond, _)| (i, bond))
    })
}

/// Returns the number of atoms that are less than `nearer` from one of
/// `bonds` that they are not part of. Each atom counts once.
pub(crate) fn atoms_on_bonds(points: &[Point], bonds: &[(usize, usize)], nearer: f64) -> usize {
    let mut atoms: Vec<usize> = near_bonds(points, bonds, nearer)
        .map(|(atom, _)| atom)
        .collect();
    atoms.dedup();
    atoms.len()
}

/// The angle between the two bonds of an atom, in radians, above which
/// they look like one straight bond with no atom between them.
pub(crate) const STRAIGHT: f64 = 165.0 * PI / 180.0;

/// Returns the angle between two directions, in radians, from 0 to π.
pub(crate) fn angle_between(x: f64, y: f64) -> f64 {
    let d = (x - y).rem_euclid(2.0 * PI);
    d.min(2.0 * PI - d)
}

/// Returns whether `atom` has linear geometry: it has a triple bond, or
/// two or more double bonds.
pub(crate) fn is_linear(mol: &Molecule, atom: AtomId) -> bool {
    let (mut doubles, mut triples) = (0, 0);
    for (bond, _) in mol.atom(atom).bonds() {
        match bond.order() {
            BondOrder::Single => {}
            BondOrder::Double => doubles += 1,
            BondOrder::Triple => triples += 1,
        }
    }
    triples > 0 || doubles > 1
}

/// Returns the number of atoms with exactly two bonds whose bonds are
/// drawn at an angle of more than [`STRAIGHT`], with each atom at its
/// position in `points`.
///
/// Atoms with [linear geometry](is_linear) do not count. A counted atom
/// is not visible, because its two bonds look like one bond.
pub(crate) fn hidden_atoms(mol: &Molecule, points: &AtomMap<Point>) -> usize {
    mol.atoms()
        .filter(|atom| atom.degree() == 2 && !is_linear(mol, atom.id()))
        .filter(|atom| {
            let here = points[atom.id()];
            let mut ways = atom.neighbours().map(|n| (points[n.id()] - here).angle());
            match (ways.next(), ways.next()) {
                (Some(x), Some(y)) => angle_between(x, y) > STRAIGHT,
                _ => false,
            }
        })
        .count()
}

/// Returns the geometry that a drawing shows for atoms at `x` and `y`
/// across the double bond from `a` to `b`. `x` is bonded to `a` and `y`
/// to `b`.
///
/// The geometry is cis if `x` and `y` are on the same side of the line
/// through the bond, and trans otherwise.
pub(crate) fn shown_geometry(a: Point, b: Point, x: Point, y: Point) -> Geometry {
    let axis = b - a;
    if axis.cross(x - a) * axis.cross(y - a) > 0.0 {
        Geometry::Cis
    } else {
        Geometry::Trans
    }
}

/// Counts how a drawing shows the specified cis/trans geometry of
/// `bonds`, with each atom at the position that `at` returns.
///
/// Returns the number of pairs of atoms across those bonds that are drawn
/// with the specified geometry, and the number drawn with the opposite
/// geometry. A pair does not count if `at` returns `None` for either atom
/// of the pair or for either atom of the bond.
pub(crate) fn geometry_tally(
    mol: &Molecule,
    bonds: impl IntoIterator<Item = BondId>,
    at: impl Fn(AtomId) -> Option<Point>,
) -> (usize, usize) {
    let (mut right, mut wrong) = (0, 0);
    for id in bonds {
        let bond = mol.bond(id);
        if bond.stereo().is_none() {
            continue;
        }
        let (a, b) = bond.atoms();
        let (Some(pa), Some(pb)) = (at(a), at(b)) else {
            continue;
        };
        for x in mol.atom(a).neighbours().filter(|n| n.id() != b) {
            for y in mol.atom(b).neighbours().filter(|n| n.id() != a) {
                let (Some(stated), Some(px), Some(py)) =
                    (bond.geometry(x.id(), y.id()), at(x.id()), at(y.id()))
                else {
                    continue;
                };
                if shown_geometry(pa, pb, px, py) == stated {
                    right += 1;
                } else {
                    wrong += 1;
                }
            }
        }
    }
    (right, wrong)
}

/// Returns the number of pairs of atoms across double bonds with
/// specified geometry that are drawn with the opposite geometry, with
/// each atom at its position in `points`.
pub(crate) fn wrong_geometry(mol: &Molecule, points: &AtomMap<Point>) -> usize {
    let bonds = mol.bonds().map(|bond| bond.id());
    geometry_tally(mol, bonds, |atom| Some(points[atom])).1
}

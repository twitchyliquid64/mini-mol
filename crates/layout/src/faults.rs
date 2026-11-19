//! What can be wrong with a drawing, counted: the measures shared by
//! [`Quality`](crate::Quality), which judges a finished layout, and by the
//! steps of layout that choose between drawings.
//!
//! The counts of crossings, close pairs and uneven bonds work on a slice
//! of points and on bonds given as pairs of indices into it, so they serve
//! a whole molecule, with its points in order of atom
//! ([`AtomMap::values`]), and a ring system numbered on its own
//! ([`Frame`](crate::frame::Frame)) alike. The rest ask a molecule, and
//! take its points by atom.

use std::f64::consts::PI;

use mm_core::{AtomId, AtomMap, BondId, BondOrder, Geometry, Molecule};

use crate::BOND_LENGTH;
use crate::point::{Point, crosses, distance_to_segment};

/// Every bond of `mol` as the indices of its two atoms, in order of bond:
/// what the counts below take, with the points in order of atom
/// ([`AtomMap::values`]). They count over the atoms of a ring system
/// numbered on its own just as well.
pub(crate) fn bonds_of(mol: &Molecule) -> Vec<(usize, usize)> {
    mol.bonds()
        .map(|bond| {
            let (a, b) = bond.atoms();
            (a.index(), b.index())
        })
        .collect()
}

/// How many pairs of `bonds` cross, other than at an atom they share.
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

/// How many pairs of `points` are nearer each other than `nearer`.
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

/// How many of `bonds` are further from [`BOND_LENGTH`] than `tolerance`,
/// a fraction of it.
pub(crate) fn uneven_bonds(points: &[Point], bonds: &[(usize, usize)], tolerance: f64) -> usize {
    bonds
        .iter()
        .filter(|&&(a, b)| {
            (points[a].distance(points[b]) - BOND_LENGTH).abs() > tolerance * BOND_LENGTH
        })
        .count()
}

/// Each atom nearer than `nearer` to a bond it is not on, with that bond:
/// indices into `points` and `bonds`, in order of atom.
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

/// How many atoms are nearer than `nearer` to one of `bonds` they are not
/// on. Each atom counts once.
pub(crate) fn atoms_on_bonds(points: &[Point], bonds: &[(usize, usize)], nearer: f64) -> usize {
    let mut atoms: Vec<usize> = near_bonds(points, bonds, nearer)
        .map(|(atom, _)| atom)
        .collect();
    atoms.dedup();
    atoms.len()
}

/// Two bonds of an atom this far from a turn, in radians, read as one
/// straight bond with no atom on it.
pub(crate) const STRAIGHT: f64 = 165.0 * PI / 180.0;

/// The angle between two directions, in radians, from none to π.
pub(crate) fn angle_between(x: f64, y: f64) -> f64 {
    let d = (x - y).rem_euclid(2.0 * PI);
    d.min(2.0 * PI - d)
}

/// Whether `atom` holds its neighbours in a straight line: it has a
/// triple bond, or two double bonds.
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

/// How many atoms with two bonds have them drawn [`STRAIGHT`] through,
/// with each atom where `points` has it, other than those that [hold their bonds
/// so](is_linear). Such an atom cannot be seen: its two bonds read as one.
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

/// How atoms at `x` and `y` are drawn across the double bond from `a` to
/// `b`, `x` being on `a` and `y` on `b`: cis if they are on the same side
/// of the line through the bond.
pub(crate) fn drawn_geometry(a: Point, b: Point, x: Point, y: Point) -> Geometry {
    let axis = b - a;
    if axis.cross(x - a) * axis.cross(y - a) > 0.0 {
        Geometry::Cis
    } else {
        Geometry::Trans
    }
}

/// How the stated cis and trans of `bonds` are drawn, with each atom where
/// `at` has it: how many pairs of atoms across those bonds are drawn as
/// stated, and how many the other way. A pair with an atom `at` has
/// nowhere, or across a bond with an end nowhere, is not counted.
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
                if drawn_geometry(pa, pb, px, py) == stated {
                    right += 1;
                } else {
                    wrong += 1;
                }
            }
        }
    }
    (right, wrong)
}

/// How many pairs of atoms across double bonds with a stated geometry are
/// drawn cis where it is trans, or trans where it is cis, with each atom
/// where `points` has it.
pub(crate) fn wrong_geometry(mol: &Molecule, points: &AtomMap<Point>) -> usize {
    let bonds = mol.bonds().map(|bond| bond.id());
    geometry_tally(mol, bonds, |atom| Some(points[atom])).1
}

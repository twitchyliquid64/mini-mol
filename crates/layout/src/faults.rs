//! What can be wrong with a drawing, counted: the measures shared by
//! [`Quality`](crate::Quality), which judges a finished layout, and by the
//! steps of layout that choose between drawings.
//!
//! Each works on points and on bonds given as pairs of indices into them,
//! so it serves a whole molecule, with atom `i` at `points[i]`, and a ring
//! system on its own ([`Frame`](crate::frame::Frame)) alike.

use mm_core::{AtomId, BondId, Geometry, Molecule};

use crate::BOND_LENGTH;
use crate::point::{Point, crosses, distance_to_segment};

/// Every bond of `mol` as the indices of its two atoms, in order of bond.
pub(crate) fn bonds_of(mol: &Molecule) -> Vec<(usize, usize)> {
    mol.bonds()
        .iter()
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
        for (x, _) in mol.atom(a).neighbours().filter(|(n, _)| n.id() != b) {
            for (y, _) in mol.atom(b).neighbours().filter(|(n, _)| n.id() != a) {
                let (Some(stated), Some(px), Some(py)) =
                    (mol.geometry(id, x.id(), y.id()), at(x.id()), at(y.id()))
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
/// drawn cis where it is trans, or trans where it is cis, with atom `i` at
/// `points[i]`.
pub(crate) fn wrong_geometry(mol: &Molecule, points: &[Point]) -> usize {
    let bonds = mol.bonds_with_ids().map(|(id, _)| id);
    geometry_tally(mol, bonds, |atom| Some(points[atom.index()])).1
}

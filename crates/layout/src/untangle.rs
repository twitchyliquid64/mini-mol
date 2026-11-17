//! Untangling a part laid out with atoms or bonds on top of each other.
//!
//! Every bond that is on no ring is a hinge: what hangs off one end can be
//! flipped over the bond, as a page is turned, or swung about the other
//! end. Flipping keeps every angle; swinging bends one, so it has to buy
//! more. The pass takes whichever move helps most, again and again, until
//! none helps. A move that would draw a stated cis or trans wrongly is
//! never taken.

use std::f64::consts::FRAC_PI_6;

use mm_core::{AtomId, Molecule};

use crate::Point;
use crate::point::distance_to_segment;
use crate::quality::wrong_geometry;
use crate::rings::crosses;

/// Atoms nearer than this, in bond lengths, are pushed apart.
const REACH: f64 = 1.0;

/// What two atoms at no distance cost; less the further apart they are, to
/// nothing at [`REACH`].
const CLASH: f64 = 10.0;

/// Atoms nearer than this to a bond they are not on, in bond lengths, are
/// pushed off it.
const BOND_REACH: f64 = 0.5;

/// What an atom lying on a bond costs; less the further off it is, to
/// nothing at [`BOND_REACH`].
const ON_BOND: f64 = 2.0;

/// What a crossing costs.
const CROSSING: f64 = 10.0;

/// What bending an angle by 30° costs.
const BEND: f64 = 0.4;

/// The most moves made, so that a pathological part cannot run long.
const MAX_MOVES: usize = 200;

/// One way of moving the atoms on one side of a hinge.
#[derive(Debug, Clone, Copy)]
enum Move {
    /// Mirrored in the line of the hinge bond.
    Flip,
    /// Turned about the hinge's fixed end by this many radians.
    Swing(f64),
}

impl Move {
    fn cost(self) -> f64 {
        match self {
            Move::Flip => 0.0,
            Move::Swing(angle) => BEND * (angle.abs() / FRAC_PI_6).round(),
        }
    }
}

/// A bond on no ring, and which of its ends stays put.
struct Hinge {
    /// The end that stays.
    pivot: AtomId,
    /// The end that moves, with everything beyond it.
    end: AtomId,
    /// Every atom on the moving side, `end` included.
    side: Vec<AtomId>,
}

/// Untangles the connected `part` of `mol`, with atom `i` at `points[i]`.
pub(crate) fn untangle(mol: &Molecule, part: &[AtomId], points: &mut [Point]) {
    let mut in_part = vec![false; mol.len()];
    for atom in part {
        in_part[atom.index()] = true;
    }
    // Bonds of the part, as pairs of atom indices.
    let bonds: Vec<(usize, usize)> = mol
        .bonds()
        .iter()
        .map(|b| (b.atoms().0.index(), b.atoms().1.index()))
        .filter(|&(a, _)| in_part[a])
        .collect();
    let hinges = hinges(mol, part);
    if hinges.is_empty() {
        return;
    }
    let moves = [
        Move::Flip,
        Move::Swing(FRAC_PI_6),
        Move::Swing(-FRAC_PI_6),
        Move::Swing(2.0 * FRAC_PI_6),
        Move::Swing(-2.0 * FRAC_PI_6),
    ];

    for _ in 0..MAX_MOVES {
        let wrong_now = wrong_geometry(mol, points);
        let mut best: Option<(f64, usize, Move)> = None;
        for (h, hinge) in hinges.iter().enumerate() {
            let moving = membership(mol.len(), &hinge.side);
            let before = local_cost(points, part, &bonds, &moving);
            for &step in &moves {
                let moved = apply(points, hinge, step);
                let after = local_cost(&moved, part, &bonds, &moving);
                let gain = before - after - step.cost();
                if gain > 1e-6
                    && best.as_ref().is_none_or(|(g, _, _)| gain > *g + 1e-9)
                    && wrong_geometry(mol, &moved) <= wrong_now
                {
                    best = Some((gain, h, step));
                }
            }
        }
        let Some((_, h, step)) = best else { break };
        let moved = apply(points, &hinges[h], step);
        points.copy_from_slice(&moved);
    }
}

/// Every bond of `part` on no ring, each with its smaller side to move.
fn hinges(mol: &Molecule, part: &[AtomId]) -> Vec<Hinge> {
    let mut hinges = Vec::new();
    for bond in mol.bonds() {
        let (a, b) = bond.atoms();
        if !part.contains(&a) {
            continue;
        }
        let id = mol.bond_between(a, b).expect("a bond joins its own atoms");
        if mol.ring_system_of(id).is_some() {
            continue;
        }
        let side_b = beyond(mol, a, b);
        // Nothing hangs off a lone atom at the end of a bond to move but
        // the atom itself, which swinging still can.
        let (pivot, end, side) = if 2 * side_b.len() <= part.len() {
            (a, b, side_b)
        } else {
            (b, a, beyond(mol, b, a))
        };
        hinges.push(Hinge { pivot, end, side });
    }
    hinges
}

/// The atoms reached from `end` without crossing back to `from`, `end`
/// included. Across a bond on no ring that is everything on `end`'s side.
fn beyond(mol: &Molecule, from: AtomId, end: AtomId) -> Vec<AtomId> {
    let mut seen = vec![false; mol.len()];
    seen[from.index()] = true;
    seen[end.index()] = true;
    let mut side = vec![end];
    let mut next = 0;
    while next < side.len() {
        for (neighbour, _) in mol.atom(side[next]).neighbours() {
            if !seen[neighbour.id().index()] {
                seen[neighbour.id().index()] = true;
                side.push(neighbour.id());
            }
        }
        next += 1;
    }
    side
}

fn membership(len: usize, atoms: &[AtomId]) -> Vec<bool> {
    let mut is = vec![false; len];
    for atom in atoms {
        is[atom.index()] = true;
    }
    is
}

/// The positions after moving `hinge`'s side by `step`.
fn apply(points: &[Point], hinge: &Hinge, step: Move) -> Vec<Point> {
    let mut moved = points.to_vec();
    let pivot = points[hinge.pivot.index()];
    let axis = points[hinge.end.index()] - pivot;
    let length = axis.length().max(1e-12);
    let along = axis * (1.0 / length);
    for atom in &hinge.side {
        let p = points[atom.index()] - pivot;
        moved[atom.index()] = pivot
            + match step {
                Move::Flip => {
                    // Mirrored in the line through the pivot along the bond.
                    let t = p.x * along.x + p.y * along.y;
                    along * (2.0 * t) - p
                }
                Move::Swing(angle) => p.rotated(angle),
            };
    }
    moved
}

/// What the atoms in `moving` cost where `points` puts them: their clashes
/// with the rest of `part`, atoms lying on bonds where either moves, and
/// crossings of bonds with a moving end. What
/// lies wholly on either side is the same before and after a move, so is
/// left out where that is cheap to do.
fn local_cost(points: &[Point], part: &[AtomId], bonds: &[(usize, usize)], moving: &[bool]) -> f64 {
    let mut cost = 0.0;
    for &m in part {
        if !moving[m.index()] {
            continue;
        }
        let p = points[m.index()];
        for &other in part {
            if moving[other.index()] {
                continue;
            }
            let d = p.distance(points[other.index()]);
            if d < REACH {
                let short = (REACH - d) / REACH;
                cost += CLASH * short * short;
            }
        }
    }
    // Atoms on bonds, where one or the other moves.
    for &atom in part {
        let i = atom.index();
        for &(a, b) in bonds {
            // All three moving together, or all still, keeps their distance.
            let together = moving[i] == moving[a] && moving[a] == moving[b];
            if a == i || b == i || together {
                continue;
            }
            let d = distance_to_segment(points[i], points[a], points[b]);
            if d < BOND_REACH {
                let short = (BOND_REACH - d) / BOND_REACH;
                cost += ON_BOND * short * short;
            }
        }
    }
    for (i, &(a, b)) in bonds.iter().enumerate() {
        let touches = moving[a] || moving[b];
        for &(c, d) in &bonds[i + 1..] {
            if !(touches || moving[c] || moving[d]) || [c, d].contains(&a) || [c, d].contains(&b) {
                continue;
            }
            if crosses((points[a], points[b]), (points[c], points[d])) {
                cost += CROSSING;
            }
        }
    }
    cost
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_flip_mirrors_in_the_bond() {
        let mol = mm_parse::smiles::parse("CCC").unwrap().into_molecule();
        let ids: Vec<AtomId> = mol.atoms().map(|a| a.id()).collect();
        let points = [
            Point::new(0.0, 0.0),
            Point::new(1.0, 0.0),
            Point::new(1.5, 0.8),
        ];
        let hinge = Hinge {
            pivot: ids[0],
            end: ids[1],
            side: vec![ids[1], ids[2]],
        };
        let moved = apply(&points, &hinge, Move::Flip);
        assert_eq!(moved[1], points[1]);
        assert!((moved[2].y + 0.8).abs() < 1e-12 && (moved[2].x - 1.5).abs() < 1e-12);
    }
}

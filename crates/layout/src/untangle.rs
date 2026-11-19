//! Untangling a part laid out with atoms or bonds on top of each other.
//!
//! Every bond that is on no ring is a hinge: what hangs off one end can be
//! flipped over the bond, as a page is turned, or swung about the other
//! end. Flipping keeps every angle; swinging bends one, so it has to buy
//! more. The pass takes whichever move helps most, again and again, until
//! none helps. A move that would draw a stated cis or trans wrongly is
//! never taken.

use std::f64::consts::FRAC_PI_6;

use mm_core::{AtomId, AtomMap, Molecule};

use crate::faults::wrong_geometry;
use crate::point::{Point, Transform, crosses, distance_to_segment, move_atoms};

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
    /// Whether each atom of the molecule is on the moving side.
    moving: AtomMap<bool>,
}

/// Untangles the connected `part` of `mol`, with each atom where `points`
/// has it.
pub(crate) fn untangle(mol: &Molecule, part: &[AtomId], points: &mut AtomMap<Point>) {
    let in_part = membership(mol, part);
    // Bonds of the part, as pairs of atoms.
    let mut bonds: Vec<(AtomId, AtomId)> = mol.bonds().map(|bond| bond.atoms()).collect();
    bonds.retain(|&(a, _)| in_part[a]);
    let hinges = hinges(mol, part.len(), &in_part);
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
            let before = local_cost(points, part, &bonds, &hinge.moving);
            for &step in &moves {
                let moved = apply(points, hinge, step);
                let after = local_cost(&moved, part, &bonds, &hinge.moving);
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
        *points = moved;
    }
}

/// Every bond on no ring of a part of `size` atoms, which `in_part` marks,
/// each with its smaller side to move.
fn hinges(mol: &Molecule, size: usize, in_part: &AtomMap<bool>) -> Vec<Hinge> {
    let mut hinges = Vec::new();
    for bond in mol.bonds() {
        let (a, b) = bond.atoms();
        if !in_part[a] || bond.is_in_ring() {
            continue;
        }
        let side_b = beyond(mol, a, b);
        // Nothing hangs off a lone atom at the end of a bond to move but
        // the atom itself, which swinging still can.
        let (pivot, end, side) = if 2 * side_b.len() <= size {
            (a, b, side_b)
        } else {
            (b, a, beyond(mol, b, a))
        };
        hinges.push(Hinge {
            pivot,
            end,
            moving: membership(mol, &side),
            side,
        });
    }
    hinges
}

/// The atoms reached from `end` without crossing back to `from`, `end`
/// included. Across a bond on no ring that is everything on `end`'s side.
fn beyond(mol: &Molecule, from: AtomId, end: AtomId) -> Vec<AtomId> {
    let mut seen = AtomMap::new(mol, false);
    seen[from] = true;
    seen[end] = true;
    let mut side = vec![end];
    let mut next = 0;
    while next < side.len() {
        for neighbour in mol.atom(side[next]).neighbours() {
            if !seen[neighbour.id()] {
                seen[neighbour.id()] = true;
                side.push(neighbour.id());
            }
        }
        next += 1;
    }
    side
}

/// Which atoms of `mol` are among `atoms`.
fn membership(mol: &Molecule, atoms: &[AtomId]) -> AtomMap<bool> {
    let mut is = AtomMap::new(mol, false);
    for &atom in atoms {
        is[atom] = true;
    }
    is
}

/// The positions after moving `hinge`'s side by `step`.
fn apply(points: &AtomMap<Point>, hinge: &Hinge, step: Move) -> AtomMap<Point> {
    let mut moved = points.clone();
    let pivot = points[hinge.pivot];
    let end = points[hinge.end];
    match step {
        Move::Flip => move_atoms(&hinge.side, &mut moved, |p| p.reflected_in(pivot, end)),
        Move::Swing(turn) => {
            let swing = Transform {
                from: pivot,
                mirror: false,
                turn,
                to: pivot,
            };
            move_atoms(&hinge.side, &mut moved, |p| swing.apply(p));
        }
    }
    moved
}

/// What the atoms in `moving` cost where `points` puts them: their clashes
/// with the rest of `part`, atoms lying on bonds where either moves, and
/// crossings of bonds with a moving end. What
/// lies wholly on either side is the same before and after a move, so is
/// left out where that is cheap to do.
fn local_cost(
    points: &AtomMap<Point>,
    part: &[AtomId],
    bonds: &[(AtomId, AtomId)],
    moving: &AtomMap<bool>,
) -> f64 {
    let mut cost = 0.0;
    for &m in part {
        if !moving[m] {
            continue;
        }
        let p = points[m];
        for &other in part {
            if moving[other] {
                continue;
            }
            let d = p.distance(points[other]);
            if d < REACH {
                let short = (REACH - d) / REACH;
                cost += CLASH * short * short;
            }
        }
    }
    // Atoms on bonds, where one or the other moves.
    for &i in part {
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
        let points: AtomMap<Point> = AtomMap::from(vec![
            Point::new(0.0, 0.0),
            Point::new(1.0, 0.0),
            Point::new(1.5, 0.8),
        ]);
        let hinge = Hinge {
            pivot: ids[0],
            end: ids[1],
            side: vec![ids[1], ids[2]],
            moving: vec![false, true, true].into(),
        };
        let moved = apply(&points, &hinge, Move::Flip);
        assert_eq!(moved[ids[1]], points[ids[1]]);
        let flipped = moved[ids[2]];
        assert!((flipped.y + 0.8).abs() < 1e-12 && (flipped.x - 1.5).abs() < 1e-12);
    }
}

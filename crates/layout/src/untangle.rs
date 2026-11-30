//! Untangling a part laid out with atoms or bonds on top of each other.
//!
//! Every bond that is on no ring is a hinge: what hangs off one end can be
//! flipped over the bond, as a page is turned, or swung about the other
//! end. Flipping keeps every angle; swinging bends one, so it has to buy
//! more. The pass takes whichever move helps most, again and again, until
//! none helps. A move that would draw a stated cis or trans wrongly is
//! never taken.
//!
//! A move is judged by what it does to the faults between the side that
//! moves and the side that stays: the faults within either side move with
//! it and are the same after. Only things near each other can be at
//! fault, so they are looked for by place ([`Near`]) and not by trying
//! every pair, and a hinge with no fault across it has nothing to gain
//! from any move and is passed over. That keeps a molecule of hundreds of
//! atoms, a long peptide say, from taking a minute.

use std::f64::consts::FRAC_PI_6;

use mm_core::{AtomId, AtomMap, Molecule};

use crate::faults::wrong_geometry;
use crate::point::{Point, crosses, distance_to_segment, move_atoms};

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

/// The least a move must gain to be worth making.
const MIN_GAIN: f64 = 1e-6;

/// What two atoms `distance` apart cost.
fn clash(distance: f64) -> f64 {
    if distance < REACH {
        let short = (REACH - distance) / REACH;
        CLASH * short * short
    } else {
        0.0
    }
}

/// What an atom `distance` from a bond it is not on costs.
fn on_bond(distance: f64) -> f64 {
    if distance < BOND_REACH {
        let short = (BOND_REACH - distance) / BOND_REACH;
        ON_BOND * short * short
    } else {
        0.0
    }
}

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
    /// Every bond with an end on the moving side, the hinge's own
    /// included: they all move as one.
    bonds: Vec<(AtomId, AtomId)>,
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
    let hinges = hinges(mol, part.len(), &in_part, &bonds);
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
        let near = Near::new(points, part, &bonds);
        let before = near.costs(part, &hinges);
        let wrong_now = wrong_geometry(mol, points);
        let mut best: Option<(f64, usize, Move)> = None;
        for (h, hinge) in hinges.iter().enumerate() {
            for &step in &moves {
                // What a move has to gain more than: the best so far, the
                // first found winning where two gain the same.
                let floor = best.map_or(MIN_GAIN, |(gain, _, _)| gain + 1e-9);
                // No move leaves less than nothing wrong, so this one gains
                // at most what is wrong now, less what it costs.
                let enough = before[h] - step.cost() - floor;
                if enough <= 0.0 {
                    continue;
                }
                let moved = apply(points, hinge, step);
                let Some(after) = near.cost(&moved, hinge, enough) else {
                    continue;
                };
                let gain = before[h] - after - step.cost();
                if gain > floor && wrong_geometry(mol, &moved) <= wrong_now {
                    best = Some((gain, h, step));
                }
            }
        }
        let Some((_, h, step)) = best else { break };
        let moved = apply(points, &hinges[h], step);
        *points = moved;
    }
}

/// Every bond on no ring of a part of `size` atoms, which `in_part` marks
/// and whose bonds are `bonds`, each with its smaller side to move.
fn hinges(
    mol: &Molecule,
    size: usize,
    in_part: &AtomMap<bool>,
    bonds: &[(AtomId, AtomId)],
) -> Vec<Hinge> {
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
        let moving = membership(mol, &side);
        hinges.push(Hinge {
            pivot,
            end,
            bonds: bonds
                .iter()
                .copied()
                .filter(|&(a, b)| moving[a] || moving[b])
                .collect(),
            moving,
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
            // As `Point::rotated` turns a point, with the sine and cosine
            // found once for the whole side.
            let (sin, cos) = turn.sin_cos();
            move_atoms(&hinge.side, &mut moved, |p| {
                let p = p - pivot;
                Point::new(p.x * cos - p.y * sin, p.x * sin + p.y * cos) + pivot
            });
        }
    }
    moved
}

/// The atoms and bonds of a part by where they are, to find those near a
/// place without looking at them all: a grid of square cells, each
/// holding the atoms in it and the bonds whose middle is in it.
struct Near<'a> {
    /// Where each atom is.
    points: &'a AtomMap<Point>,
    /// The part's bonds.
    bonds: &'a [(AtomId, AtomId)],
    /// The lowest x and y of any atom of the part.
    corner: Point,
    /// The width and height of a cell.
    cell: f64,
    columns: usize,
    rows: usize,
    /// The atoms in each cell, row by row.
    atoms: Vec<Vec<AtomId>>,
    /// The bonds with their middle in each cell, as indices into `bonds`.
    middles: Vec<Vec<usize>>,
    /// Half the length of the longest bond: no part of a bond is further
    /// than this from its middle.
    half_bond: f64,
}

impl<'a> Near<'a> {
    /// The atoms of `part` and its `bonds`, each where `points` has it.
    fn new(points: &'a AtomMap<Point>, part: &[AtomId], bonds: &'a [(AtomId, AtomId)]) -> Self {
        let (mut low, mut high) = (points[part[0]], points[part[0]]);
        for &atom in part {
            let p = points[atom];
            low = Point::new(low.x.min(p.x), low.y.min(p.y));
            high = Point::new(high.x.max(p.x), high.y.max(p.y));
        }
        let (width, height) = (high.x - low.x, high.y - low.y);
        // Cells as wide as an atom reaches, so few are looked in, or wider
        // where that would make many more cells than there are atoms.
        let cell = REACH.max((width * height / (4.0 * part.len() as f64)).sqrt());
        let mut near = Near {
            points,
            bonds,
            corner: low,
            cell,
            columns: (width / cell) as usize + 1,
            rows: (height / cell) as usize + 1,
            atoms: Vec::new(),
            middles: Vec::new(),
            half_bond: 0.0,
        };
        near.atoms = vec![Vec::new(); near.columns * near.rows];
        near.middles = vec![Vec::new(); near.columns * near.rows];
        for &atom in part {
            let cell = near.cell_of(points[atom]);
            near.atoms[cell].push(atom);
        }
        for (i, &(a, b)) in bonds.iter().enumerate() {
            let (p, q) = (points[a], points[b]);
            let cell = near.cell_of((p + q) * 0.5);
            near.middles[cell].push(i);
            near.half_bond = near.half_bond.max(p.distance(q) / 2.0);
        }
        near
    }

    /// The cell `point`, which is among the part's atoms, is in.
    fn cell_of(&self, point: Point) -> usize {
        let column = (((point.x - self.corner.x) / self.cell) as usize).min(self.columns - 1);
        let row = (((point.y - self.corner.y) / self.cell) as usize).min(self.rows - 1);
        row * self.columns + column
    }

    /// Every cell that reaches into the box from `low` to `high`, grown
    /// by `margin` on each side.
    fn cells(&self, low: Point, high: Point, margin: f64) -> impl Iterator<Item = usize> + '_ {
        // Which of `count` cells from `corner` on lie between `from` and
        // `to`.
        let span = |from: f64, to: f64, corner: f64, count: usize| {
            let first = ((from - margin - corner) / self.cell).floor().max(0.0);
            let last = ((to + margin - corner) / self.cell)
                .floor()
                .min(count as f64 - 1.0);
            if first <= last {
                first as usize..last as usize + 1
            } else {
                0..0
            }
        };
        let columns = span(low.x, high.x, self.corner.x, self.columns);
        let rows = span(low.y, high.y, self.corner.y, self.rows);
        rows.flat_map(move |row| {
            columns
                .clone()
                .map(move |column| row * self.columns + column)
        })
    }

    /// Every atom within `reach` of the box from `low` to `high`, and
    /// some a little further off.
    fn atoms_near(&self, low: Point, high: Point, reach: f64) -> impl Iterator<Item = AtomId> + '_ {
        self.cells(low, high, reach + 1e-9)
            .flat_map(|cell| self.atoms[cell].iter().copied())
    }

    /// Every bond that comes within `reach` of the box from `low` to
    /// `high`, and some a little further off, as indices into `bonds`.
    fn bonds_near(&self, low: Point, high: Point, reach: f64) -> impl Iterator<Item = usize> + '_ {
        self.cells(low, high, reach + self.half_bond + 1e-9)
            .flat_map(|cell| self.middles[cell].iter().copied())
    }

    /// What is wrong across each of `hinges` as things stand: what
    /// [`cost`](Near::cost) says of it with nothing moved.
    ///
    /// Every fault of `part` is found once, and counted against each
    /// hinge it lies across.
    fn costs(&self, part: &[AtomId], hinges: &[Hinge]) -> Vec<f64> {
        let mut costs = vec![0.0; hinges.len()];
        // A fault between two things, each an atom twice over or the two
        // ends of a bond. A bond moves if either end does.
        let mut count = |cost: f64, x: (AtomId, AtomId), y: (AtomId, AtomId)| {
            if cost > 0.0 {
                for (hinge, total) in hinges.iter().zip(&mut costs) {
                    let moving = &hinge.moving;
                    if (moving[x.0] || moving[x.1]) != (moving[y.0] || moving[y.1]) {
                        *total += cost;
                    }
                }
            }
        };
        for &atom in part {
            let p = self.points[atom];
            for other in self.atoms_near(p, p, REACH) {
                if atom.index() < other.index() {
                    let cost = clash(p.distance(self.points[other]));
                    count(cost, (atom, atom), (other, other));
                }
            }
            for bond in self.bonds_near(p, p, BOND_REACH) {
                let (a, b) = self.bonds[bond];
                if a != atom && b != atom {
                    let d = distance_to_segment(p, self.points[a], self.points[b]);
                    count(on_bond(d), (atom, atom), (a, b));
                }
            }
        }
        for (i, &(a, b)) in self.bonds.iter().enumerate() {
            let (p, q) = (self.points[a], self.points[b]);
            let (low, high) = corners(p, q);
            for other in self.bonds_near(low, high, 0.0) {
                let (c, d) = self.bonds[other];
                if i < other
                    && ![c, d].contains(&a)
                    && ![c, d].contains(&b)
                    && crosses((p, q), (self.points[c], self.points[d]))
                {
                    count(CROSSING, (a, b), (c, d));
                }
            }
        }
        costs
    }

    /// What is wrong across `hinge` with its side where `moved` has it:
    /// the clashes of its moving atoms with those that stay, atoms of
    /// either side lying on bonds of the other, and bonds of one side
    /// crossing bonds of the other. `None` if that comes to `enough` or
    /// more, which is found without counting it all.
    ///
    /// What lies wholly on either side is the same before and after a
    /// move, so is left out. The hinge's own bond moves with its side.
    fn cost(&self, moved: &AtomMap<Point>, hinge: &Hinge, enough: f64) -> Option<f64> {
        let stays = |atom: AtomId| !hinge.moving[atom];
        let mut cost = 0.0;
        for &atom in &hinge.side {
            let p = moved[atom];
            for other in self.atoms_near(p, p, REACH) {
                if stays(other) {
                    cost += clash(p.distance(self.points[other]));
                }
            }
            for bond in self.bonds_near(p, p, BOND_REACH) {
                let (a, b) = self.bonds[bond];
                if stays(a) && stays(b) {
                    let d = distance_to_segment(p, self.points[a], self.points[b]);
                    cost += on_bond(d);
                }
            }
            if cost >= enough {
                return None;
            }
        }
        for &(a, b) in &hinge.bonds {
            let (p, q) = (moved[a], moved[b]);
            let (low, high) = corners(p, q);
            for atom in self.atoms_near(low, high, BOND_REACH) {
                if stays(atom) && atom != a && atom != b {
                    cost += on_bond(distance_to_segment(self.points[atom], p, q));
                }
            }
            for other in self.bonds_near(low, high, 0.0) {
                let (c, d) = self.bonds[other];
                if stays(c)
                    && stays(d)
                    && ![c, d].contains(&a)
                    && ![c, d].contains(&b)
                    && crosses((p, q), (self.points[c], self.points[d]))
                {
                    cost += CROSSING;
                }
            }
            if cost >= enough {
                return None;
            }
        }
        Some(cost)
    }
}

/// The lowest x and y of two points, and the highest.
fn corners(p: Point, q: Point) -> (Point, Point) {
    (
        Point::new(p.x.min(q.x), p.y.min(q.y)),
        Point::new(p.x.max(q.x), p.y.max(q.y)),
    )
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
            bonds: vec![(ids[0], ids[1]), (ids[1], ids[2])],
            moving: vec![false, true, true].into(),
        };
        let moved = apply(&points, &hinge, Move::Flip);
        assert_eq!(moved[ids[1]], points[ids[1]]);
        let flipped = moved[ids[2]];
        assert!((flipped.y + 0.8).abs() < 1e-12 && (flipped.x - 1.5).abs() < 1e-12);
    }

    /// What the atoms in `moving` cost where `points` puts them, found
    /// the plain way, by trying every pair: their clashes with the rest
    /// of `part`, atoms lying on bonds where either moves, and crossings
    /// of bonds with a moving end. It counts some of what lies wholly on
    /// the moving side, which [`Near::cost`] leaves out; that is the same
    /// before and after a move, so both find the same gain.
    fn plain_cost(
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
                if !(touches || moving[c] || moving[d])
                    || [c, d].contains(&a)
                    || [c, d].contains(&b)
                {
                    continue;
                }
                if crosses((points[a], points[b]), (points[c], points[d])) {
                    cost += CROSSING;
                }
            }
        }
        cost
    }

    /// The part, its bonds and its hinges, for a molecule in one part.
    fn whole(mol: &Molecule) -> (Vec<AtomId>, Vec<(AtomId, AtomId)>, Vec<Hinge>) {
        let part: Vec<AtomId> = mol.atoms().map(|a| a.id()).collect();
        let bonds: Vec<(AtomId, AtomId)> = mol.bonds().map(|bond| bond.atoms()).collect();
        let hinges = hinges(mol, part.len(), &membership(mol, &part), &bonds);
        (part, bonds, hinges)
    }

    /// Molecules drawn on top of themselves: every atom is put on a
    /// spiral tight enough that most are near many others.
    fn tangled() -> Vec<(Molecule, AtomMap<Point>)> {
        [
            "CCCCCCCCCCCCCCCCCCCC",
            "CC(C)(C)CC(CC(C)C)(CC(C)(C)C)CCC(C)C",
            "c1ccccc1CC(Cc1ccccc1)C(=O)NC(Cc1ccc(O)cc1)C(=O)NCC(=O)N1CCCC1C(=O)O",
            "CC(C)C[C@H](NC(=O)[C@H](CCCCN)NC(=O)[C@@H](N)CO)C(=O)N[C@@H](Cc1c[nH]c2ccccc12)C(=O)O",
        ]
        .into_iter()
        .map(|smiles| {
            let mol = mm_parse::smiles::parse(smiles).unwrap().into_molecule();
            let points: Vec<Point> = (0..mol.len())
                .map(|i| Point::unit(i as f64 * 0.7) * (0.4 + 0.25 * i as f64).sqrt())
                .collect();
            (mol, AtomMap::from(points))
        })
        .collect()
    }

    #[test]
    fn a_move_gains_what_trying_every_pair_says_it_does() {
        let moves = [
            Move::Flip,
            Move::Swing(FRAC_PI_6),
            Move::Swing(-2.0 * FRAC_PI_6),
        ];
        let mut gains = 0;
        for (mol, points) in tangled() {
            let (part, bonds, hinges) = whole(&mol);
            let near = Near::new(&points, &part, &bonds);
            let before = near.costs(&part, &hinges);
            for (hinge, before) in hinges.iter().zip(before) {
                let plain_before = plain_cost(&points, &part, &bonds, &hinge.moving);
                for step in moves {
                    let moved = apply(&points, hinge, step);
                    let after = near.cost(&moved, hinge, f64::INFINITY).unwrap();
                    let plain = plain_before - plain_cost(&moved, &part, &bonds, &hinge.moving);
                    assert!(
                        (before - after - plain).abs() < 1e-9,
                        "{} against {plain}",
                        before - after
                    );
                    gains += usize::from(plain.abs() > 1e-6);
                }
            }
        }
        // The drawings are tangled enough for this to have tested something.
        assert!(gains > 100, "{gains}");
    }

    #[test]
    fn what_is_wrong_now_is_what_moving_nothing_costs() {
        for (mol, points) in tangled() {
            let (part, bonds, hinges) = whole(&mol);
            let near = Near::new(&points, &part, &bonds);
            let now = near.costs(&part, &hinges);
            assert!(now.iter().any(|&cost| cost > 1.0));
            for (hinge, now) in hinges.iter().zip(now) {
                let unmoved = near.cost(&points, hinge, f64::INFINITY).unwrap();
                assert!((now - unmoved).abs() < 1e-9, "{now} against {unmoved}");
            }
        }
    }

    #[test]
    fn counting_stops_at_enough() {
        let (mol, points) = tangled().remove(0);
        let (part, bonds, hinges) = whole(&mol);
        let near = Near::new(&points, &part, &bonds);
        let (hinge, cost) = hinges
            .iter()
            .map(|hinge| (hinge, near.cost(&points, hinge, f64::INFINITY).unwrap()))
            .find(|&(_, cost)| cost > 1.0)
            .unwrap();
        assert_eq!(near.cost(&points, hinge, cost), None);
        assert_eq!(near.cost(&points, hinge, cost + 1e-9), Some(cost));
    }
}

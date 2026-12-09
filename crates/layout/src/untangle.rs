//! Removal of overlaps between atoms and bonds in a connected component.
//!
//! Every acyclic bond is a hinge. The atoms on one side of it can be
//! reflected in the bond (a flip), or rotated about the atom at the other
//! end (a swing). A flip keeps every bond angle. A swing changes one bond
//! angle, so it has a cost and must remove more faults to be selected.
//! The pass repeatedly applies the move with the largest gain until no
//! move has a gain. A move that increases the number of incorrectly drawn
//! cis/trans geometries is never applied.
//!
//! The gain of a move depends only on the faults between the side that
//! moves and the side that does not. The faults inside each side are the
//! same before and after the move. Only atoms and bonds that are close
//! together can cause a fault, so a spatial grid ([`Near`]) finds them
//! without a test of every pair. A hinge with no fault across it has no
//! possible gain and is skipped. These measures keep the pass fast for a
//! molecule of hundreds of atoms, such as a long peptide, which
//! otherwise takes about a minute.

use std::f64::consts::FRAC_PI_6;

use mm_core::{AtomId, AtomMap, Molecule};

use crate::faults::wrong_geometry;
use crate::point::{Point, crosses, distance_to_segment, move_atoms};

/// The distance, in bond lengths, below which two atoms have a clash
/// cost.
const REACH: f64 = 1.0;

/// The cost of two atoms at zero distance. The cost decreases with
/// distance, to zero at [`REACH`].
const CLASH: f64 = 10.0;

/// The distance, in bond lengths, below which an atom has a cost for
/// being near a bond that it is not part of.
const BOND_REACH: f64 = 0.5;

/// The cost of an atom at zero distance from a bond. The cost decreases
/// with distance, to zero at [`BOND_REACH`].
const ON_BOND: f64 = 2.0;

/// The cost of a bond crossing.
const CROSSING: f64 = 10.0;

/// The cost of changing a bond angle by 30°.
const BEND: f64 = 0.4;

/// The maximum number of moves, which bounds the run time for a
/// pathological component.
const MAX_MOVES: usize = 200;

/// The minimum gain for a move to be applied.
const MIN_GAIN: f64 = 1e-6;

/// Returns the cost of two atoms that are `distance` apart.
fn clash(distance: f64) -> f64 {
    if distance < REACH {
        let short = (REACH - distance) / REACH;
        CLASH * short * short
    } else {
        0.0
    }
}

/// Returns the cost of an atom that is `distance` from a bond that it is
/// not part of.
fn on_bond(distance: f64) -> f64 {
    if distance < BOND_REACH {
        let short = (BOND_REACH - distance) / BOND_REACH;
        ON_BOND * short * short
    } else {
        0.0
    }
}

/// A move of the atoms on one side of a hinge.
#[derive(Debug, Clone, Copy)]
enum Move {
    /// A reflection in the line of the hinge bond.
    Flip,
    /// A rotation about the fixed atom of the hinge by this angle, in
    /// radians.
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

/// An acyclic bond, with the choice of which of its atoms is fixed.
struct Hinge {
    /// The atom of the bond that is fixed.
    pivot: AtomId,
    /// The atom of the bond that moves, together with every atom beyond
    /// it.
    end: AtomId,
    /// Every atom on the moving side, including `end`.
    side: Vec<AtomId>,
    /// Every bond with an atom on the moving side, including the hinge
    /// bond.
    bonds: Vec<(AtomId, AtomId)>,
    /// Whether each atom of the molecule is on the moving side.
    moving: AtomMap<bool>,
}

/// Removes overlaps in the connected component `part` of `mol`, and
/// updates the positions in `points`.
pub(crate) fn untangle(mol: &Molecule, part: &[AtomId], points: &mut AtomMap<Point>) {
    let in_part = membership(mol, part);
    // The bonds of the part, as pairs of atoms.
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
                // A move must gain more than the best gain so far. If two
                // moves have the same gain, keep the first move found.
                let floor = best.map_or(MIN_GAIN, |(gain, _, _)| gain + 1e-9);
                // The cost after a move cannot be less than zero. Thus the
                // gain is at most the current cost minus the cost of the move.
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

/// Returns a hinge for every acyclic bond of a component, with the
/// smaller side of each bond as the moving side.
///
/// The component has `size` atoms, `in_part` marks its atoms, and `bonds`
/// holds its bonds.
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
        // Keep bonds to terminal atoms too. The moving side is then only
        // the terminal atom, and a swing can still move it.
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

/// Returns the atoms reachable from `end` without passing through `from`,
/// including `end`. For an acyclic bond, these are all the atoms on the
/// `end` side of the bond.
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

/// Returns a map that is true for each atom of `mol` that is in `atoms`.
fn membership(mol: &Molecule, atoms: &[AtomId]) -> AtomMap<bool> {
    let mut is = AtomMap::new(mol, false);
    for &atom in atoms {
        is[atom] = true;
    }
    is
}

/// Returns the positions after `step` is applied to the moving side of
/// `hinge`.
fn apply(points: &AtomMap<Point>, hinge: &Hinge, step: Move) -> AtomMap<Point> {
    let mut moved = points.clone();
    let pivot = points[hinge.pivot];
    let end = points[hinge.end];
    match step {
        Move::Flip => move_atoms(&hinge.side, &mut moved, |p| p.reflected_in(pivot, end)),
        Move::Swing(turn) => {
            // Rotate as `Point::rotated` does, but calculate the sine and
            // cosine only once for the whole side.
            let (sin, cos) = turn.sin_cos();
            move_atoms(&hinge.side, &mut moved, |p| {
                let p = p - pivot;
                Point::new(p.x * cos - p.y * sin, p.x * sin + p.y * cos) + pivot
            });
        }
    }
    moved
}

/// A spatial index of the atoms and bonds of a component, for finding
/// those near a position without a scan of all of them.
///
/// The index is a grid of square cells. Each cell holds the atoms in it
/// and the bonds whose midpoint is in it.
struct Near<'a> {
    /// The position of each atom.
    points: &'a AtomMap<Point>,
    /// The bonds of the component.
    bonds: &'a [(AtomId, AtomId)],
    /// The minimum x and y over the atoms of the component.
    corner: Point,
    /// The width and height of a cell.
    cell: f64,
    columns: usize,
    rows: usize,
    /// The atoms in each cell, row by row.
    atoms: Vec<Vec<AtomId>>,
    /// The bonds whose midpoint is in each cell, as indices into `bonds`.
    middles: Vec<Vec<usize>>,
    /// Half the length of the longest bond. No point of a bond is further
    /// than this from its midpoint.
    half_bond: f64,
}

impl<'a> Near<'a> {
    /// Builds the index of the atoms of `part` and its `bonds`, at their
    /// positions in `points`.
    fn new(points: &'a AtomMap<Point>, part: &[AtomId], bonds: &'a [(AtomId, AtomId)]) -> Self {
        let (mut low, mut high) = (points[part[0]], points[part[0]]);
        for &atom in part {
            let p = points[atom];
            low = Point::new(low.x.min(p.x), low.y.min(p.y));
            high = Point::new(high.x.max(p.x), high.y.max(p.y));
        }
        let (width, height) = (high.x - low.x, high.y - low.y);
        // A cell is as wide as the reach of an atom, so a search checks
        // few cells. Cells are wider if that gives many more cells than atoms.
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

    /// Returns the index of the cell that contains `point`, which must be
    /// within the bounding box of the atoms of the component.
    fn cell_of(&self, point: Point) -> usize {
        let column = (((point.x - self.corner.x) / self.cell) as usize).min(self.columns - 1);
        let row = (((point.y - self.corner.y) / self.cell) as usize).min(self.rows - 1);
        row * self.columns + column
    }

    /// Returns every cell that overlaps the box from `low` to `high`,
    /// expanded by `margin` on each side.
    fn cells(&self, low: Point, high: Point, margin: f64) -> impl Iterator<Item = usize> + '_ {
        // Returns the cells between `from` and `to`, out of `count` cells
        // that start at `corner`.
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

    /// Returns every atom within `reach` of the box from `low` to `high`.
    /// The result can also include some atoms slightly further away.
    fn atoms_near(&self, low: Point, high: Point, reach: f64) -> impl Iterator<Item = AtomId> + '_ {
        self.cells(low, high, reach + 1e-9)
            .flat_map(|cell| self.atoms[cell].iter().copied())
    }

    /// Returns every bond that comes within `reach` of the box from `low`
    /// to `high`, as indices into `bonds`. The result can also include
    /// some bonds slightly further away.
    fn bonds_near(&self, low: Point, high: Point, reach: f64) -> impl Iterator<Item = usize> + '_ {
        self.cells(low, high, reach + self.half_bond + 1e-9)
            .flat_map(|cell| self.middles[cell].iter().copied())
    }

    /// Returns the current cost across each of `hinges`. Each value is
    /// equal to the result of [`cost`](Near::cost) for the unmoved
    /// positions.
    ///
    /// Each fault of `part` is found once and added to the cost of every
    /// hinge that separates its two members.
    fn costs(&self, part: &[AtomId], hinges: &[Hinge]) -> Vec<f64> {
        let mut costs = vec![0.0; hinges.len()];
        // Counts a fault between two items. An item is a bond, given as its
        // two ends, or an atom, given twice. A bond moves if either end moves.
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

    /// Returns the cost across `hinge` with its moving side at the
    /// positions in `moved`.
    ///
    /// The cost is the sum of the clashes between moving atoms and fixed
    /// atoms, atoms of one side near bonds of the other side, and
    /// crossings between bonds of the two sides. If the cost reaches
    /// `enough`, the function stops early and returns `None`.
    ///
    /// Faults that are entirely on one side are the same before and after
    /// a move, so they are not included. The hinge bond belongs to the
    /// moving side.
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

/// Returns the corners of the bounding box of two points: the minimum x
/// and y, and the maximum x and y.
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

    /// Returns the cost of the atoms in `moving` at their positions in
    /// `points`, calculated by a test of every pair.
    ///
    /// The cost is the sum of their clashes with the other atoms of
    /// `part`, atoms near bonds where the atom or the bond moves, and
    /// crossings of bonds that have a moving atom. It includes some
    /// faults that are entirely on the moving side, which [`Near::cost`]
    /// omits. Those faults are the same before and after a move, so both
    /// methods give the same gain.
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
        // Atoms on bonds, where either the atom or the bond moves.
        for &i in part {
            for &(a, b) in bonds {
                // If all three move or none moves, the distance is the same.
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

    /// Returns the component, its bonds and its hinges, for a molecule
    /// that is one connected component.
    fn whole(mol: &Molecule) -> (Vec<AtomId>, Vec<(AtomId, AtomId)>, Vec<Hinge>) {
        let part: Vec<AtomId> = mol.atoms().map(|a| a.id()).collect();
        let bonds: Vec<(AtomId, AtomId)> = mol.bonds().map(|bond| bond.atoms()).collect();
        let hinges = hinges(mol, part.len(), &membership(mol, &part), &bonds);
        (part, bonds, hinges)
    }

    /// Returns molecules with heavily overlapping coordinates. Every atom
    /// is on a spiral that is tight enough for most atoms to be near many
    /// others.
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
    fn the_grid_gives_the_same_gain_as_a_test_of_every_pair() {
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
        // The drawings are tangled enough to make this test meaningful.
        assert!(gains > 100, "{gains}");
    }

    #[test]
    fn the_current_cost_equals_the_cost_of_the_unmoved_positions() {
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
    fn the_cost_is_none_when_it_reaches_the_limit() {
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

//! Layout of one ring system separately, before it is placed in the
//! molecule.

use std::cmp::Reverse;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

use mm_core::{Molecule, RingSystem};

use crate::faults::{
    STRAIGHT, angle_between, atoms_on_bonds, close_pairs, crossings, geometry_tally, near_bonds,
    uneven_bonds,
};
use crate::frame::Frame;
use crate::point::{Point, centroid, crowding};
use crate::quality::{ON_BOND, TOO_CLOSE};
use crate::templates;

/// The candidate drawings of one ring system, before it is placed in the
/// molecule.
pub(crate) struct SystemLayout<'m> {
    pub frame: Frame<'m>,
    /// The candidate drawings, preferred drawing first. Each drawing has
    /// its own coordinate frame and holds one point for each atom, indexed
    /// by atom number in `frame`. If there are several, assembly uses the
    /// one that gives the best layout of the whole molecule.
    pub drawings: Vec<Vec<Point>>,
    /// Whether the drawings come from a template. A template has a fixed
    /// orientation.
    pub from_template: bool,
}

/// Returns the candidate drawings of `system`.
///
/// If a template matches the skeleton of the system, the drawings come
/// from the template. Otherwise the system is laid out ring by ring.
pub(crate) fn layout_system<'m>(mol: &'m Molecule, system: &'m RingSystem) -> SystemLayout<'m> {
    let frame = Frame::new(mol, system);
    let drawings = templates::drawings(&frame);
    if !drawings.is_empty() {
        return SystemLayout {
            frame,
            drawings,
            from_template: true,
        };
    }

    let rings = &frame.rings;
    let mut placed: Vec<Option<Point>> = vec![None; frame.len()];

    // Start with the ring that is fused to the most other rings. The other
    // rings are then added outwards from the middle.
    let ring_bonds = |i: usize| mol.ring(system.rings()[i]).bonds();
    let fused = |i: usize| {
        (0..rings.len())
            .filter(|&j| j != i && ring_bonds(i).iter().any(|b| ring_bonds(j).contains(b)))
            .count()
    };
    if let Some(first) = (0..rings.len()).max_by_key(|&i| (fused(i), Reverse(i))) {
        polygon(&rings[first], 0, Point::default(), FRAC_PI_2, &mut placed);
    }

    // Then place the unfinished ring that has the most placed atoms. It is
    // the most constrained ring, so it goes next.
    loop {
        let count = |ring: &[usize]| ring.iter().filter(|&&a| placed[a].is_some()).count();
        let next = rings
            .iter()
            .enumerate()
            .filter(|(_, ring)| count(ring) < ring.len())
            .max_by_key(|&(i, ring)| (count(ring), Reverse(i)));
        let Some((_, ring)) = next else { break };
        close(&frame, ring, &mut placed);
    }
    let placed: Vec<Point> = placed
        .into_iter()
        .map(|p| p.expect("every atom of a ring system is on a ring"))
        .collect();

    // This method can give a bridged system with stretched bonds or with
    // atoms on top of each other. In that case, lay out the whole system
    // again. This gives some candidate drawings.
    let mut drawings = if is_clean(&frame, &placed) {
        vec![placed]
    } else {
        relax(&frame, &placed)
    };
    for drawing in &mut drawings {
        keep_ring_geometry(&frame, drawing);
    }
    SystemLayout {
        frame,
        drawings,
        from_template: false,
    }
}

/// Corrects the double bonds of the system that `drawing` shows with the
/// opposite of their specified cis/trans geometry.
///
/// A ring drawn as a regular polygon has every double bond in it cis, so
/// a ring such as trans-cyclodecene needs this correction. One atom of
/// the double bond is reflected in the line through its two neighbours in
/// the ring. The reflection keeps every bond length and turns that corner
/// of the ring inwards.
///
/// Either atom of the bond is a candidate if it has exactly two
/// neighbours in the ring system. The function uses the candidate that
/// leaves the fewest incorrect geometries, then the fewest faults, and
/// then the one with the fewest substituents. It makes no change if no
/// candidate reduces the number of incorrect geometries without adding
/// faults.
fn keep_ring_geometry(frame: &Frame, drawing: &mut [Point]) {
    let mol = frame.mol;
    for &id in frame.system.bonds() {
        if mol.bond(id).stereo().is_none() || wrong_in_system(frame, drawing) == 0 {
            continue;
        }
        let (a, b) = mol.bond(id).atoms();
        let before = (wrong_in_system(frame, drawing), faults(frame, drawing));
        let mut best: Option<((usize, usize, usize), usize, Point)> = None;
        for (moved, other) in [(a, b), (b, a)] {
            let on_rings: Vec<usize> = frame.beside(moved).collect();
            let (Some(moved_at), Some(other_at), &[x, y]) =
                (frame.number(moved), frame.number(other), &on_rings[..])
            else {
                continue;
            };
            let far = if x == other_at { y } else { x };
            let old = drawing[moved_at];
            let to = old.reflected_in(drawing[far], drawing[other_at]);
            drawing[moved_at] = to;
            let after = (
                wrong_in_system(frame, drawing),
                faults(frame, drawing),
                mol.atom(moved).degree() - 2,
            );
            drawing[moved_at] = old;
            if after.0 < before.0
                && after.1 <= before.1
                && best.as_ref().is_none_or(|(score, _, _)| after < *score)
            {
                best = Some((after, moved_at, to));
            }
        }
        if let Some((_, moved_at, to)) = best {
            drawing[moved_at] = to;
        }
    }
}

/// Returns the number of pairs of atoms of the system, across a double
/// bond with specified geometry, that `drawing` shows with the opposite
/// geometry.
fn wrong_in_system(frame: &Frame, drawing: &[Point]) -> usize {
    let bonds = frame.system.bonds().iter().copied();
    geometry_tally(frame.mol, bonds, |atom| {
        frame.number(atom).map(|i| drawing[i])
    })
    .1
}

/// Returns the number of faults of `drawing` as a drawing of the system
/// alone: bond crossings, pairs of atoms that are too close, and atoms on
/// bonds.
fn faults(frame: &Frame, drawing: &[Point]) -> usize {
    crossings(drawing, &frame.bonds)
        + close_pairs(drawing, TOO_CLOSE)
        + near_bonds(drawing, &frame.bonds, ON_BOND).count()
}

/// Places `ring` as a regular polygon with unit sides.
///
/// The atom at index `anchor` of `ring` is at `at`, and the centre of the
/// ring is in direction `inward` from it. Atoms that are already placed
/// keep their positions.
fn polygon(ring: &[usize], anchor: usize, at: Point, inward: f64, placed: &mut [Option<Point>]) {
    let n = ring.len();
    let radius = 0.5 / (PI / n as f64).sin();
    let centre = at + Point::unit(inward) * radius;
    for step in 0..n {
        let angle = inward + PI + TAU * step as f64 / n as f64;
        placed[ring[(anchor + step) % n]].get_or_insert(centre + Point::unit(angle) * radius);
    }
}

/// Places the atoms of `ring` that are not yet placed.
///
/// Each run of consecutive unplaced atoms is placed on an arc between the
/// placed atoms at its two ends.
fn close(frame: &Frame, ring: &[usize], placed: &mut [Option<Point>]) {
    let n = ring.len();
    let is_placed: Vec<bool> = ring.iter().map(|&a| placed[a].is_some()).collect();
    let anchors = is_placed.iter().filter(|&&p| p).count();

    // If the ring shares no bond with the placed atoms, draw it as a polygon
    // that points away from them. The rings of a ring system always share
    // bonds, so this case is only a fallback.
    if anchors <= 1 {
        let anchor = is_placed.iter().position(|&p| p).unwrap_or(0);
        let (at, inward) = match placed[ring[anchor]] {
            Some(at) => {
                let beside = frame
                    .beside(frame.atoms()[ring[anchor]])
                    .filter_map(|i| placed[i]);
                (at, (at - centroid(beside)).angle())
            }
            None => (Point::default(), FRAC_PI_2),
        };
        polygon(ring, anchor, at, inward, placed);
        return;
    }

    let at = |placed: &[Option<Point>], step: usize| {
        placed[ring[step % n]].expect("the ends of a run are placed")
    };
    let start = is_placed
        .iter()
        .position(|&p| p)
        .expect("at least two atoms are placed");
    let mut step = 1;
    while step < n {
        if is_placed[(start + step) % n] {
            step += 1;
            continue;
        }
        let from = at(placed, start + step - 1);
        let mut run = Vec::new();
        while !is_placed[(start + step) % n] {
            run.push(ring[(start + step) % n]);
            step += 1;
        }
        let to = at(placed, start + step);

        // The arc can bulge to either side of the line between its ends. Use
        // the side with more room.
        let score = |points: &[Point]| -> f64 {
            points
                .iter()
                .map(|&p| crowding(p, placed.iter().flatten().copied()))
                .sum()
        };
        let left = arc(from, to, run.len(), 1.0);
        let right = arc(from, to, run.len(), -1.0);
        let points = if score(&right) < score(&left) {
            right
        } else {
            left
        };
        for (atom, point) in run.into_iter().zip(points) {
            placed[atom] = Some(point);
        }
    }
}

/// Returns `count` points on a circular arc from `from` to `to`.
///
/// Each step along the arc, including the steps to `from` and `to`, is
/// one bond length. `side` is 1 for an arc that curves to the left of the
/// line from `from` to `to`, and -1 for an arc that curves to the right.
///
/// If `from` and `to` are too far apart for such an arc, or coincide, the
/// points are spaced evenly on the straight line between them.
fn arc(from: Point, to: Point, count: usize, side: f64) -> Vec<Point> {
    let steps = (count + 1) as f64;
    let chord = from.distance(to);
    if chord >= steps - 1e-9 || chord < 1e-9 {
        return (1..=count)
            .map(|i| from + (to - from) * (i as f64 / steps))
            .collect();
    }

    // Find the angle that one bond spans at the centre of the circle. The
    // chord of `steps` bonds decreases as this angle increases. It is
    // `steps` when the arc is flat and zero when the arc closes.
    let span = |angle: f64| (steps * angle / 2.0).sin() / (angle / 2.0).sin();
    let (mut low, mut high) = (1e-9, TAU / steps);
    for _ in 0..60 {
        let mid = (low + high) / 2.0;
        if span(mid) > chord {
            low = mid;
        } else {
            high = mid;
        }
    }
    let angle = (low + high) / 2.0;
    let radius = 0.5 / (angle / 2.0).sin();

    let along = (to - from) * (1.0 / chord);
    let normal = Point::new(-along.y, along.x) * side;
    let middle = (from + to) * 0.5;
    let centre = middle - normal * (radius * (steps * angle / 2.0).cos());
    let first = (from - centre).angle();
    (1..=count)
        .map(|i| centre + Point::unit(first - side * angle * i as f64) * radius)
        .collect()
}

/// The angle between two bonds of an atom, in radians, below which they
/// look like one bond.
const SQUASHED: f64 = 35.0 * PI / 180.0;

/// Returns whether `drawing` has none of these faults: a bond length more
/// than 5% from one unit, atoms too close together, an atom too close to
/// a bond, crossed bonds, or a substituted atom enclosed by a ring.
fn is_clean(frame: &Frame, drawing: &[Point]) -> bool {
    uneven_bonds(drawing, &frame.bonds, 0.05) == 0
        && close_pairs(drawing, TOO_CLOSE) == 0
        && crossings(drawing, &frame.bonds) == 0
        && enclosed(frame, drawing) == 0
        && near_bonds(drawing, &frame.bonds, ON_BOND).next().is_none()
}

/// Returns the number of bonds that leave the system from an atom that
/// its rings enclose in `drawing`. A substituent on such an atom must
/// cross the bonds of the ring.
///
/// For each gap between the ring bonds of an atom, a probe point is half
/// a bond length from the atom along the bisector of the gap. The atom is
/// enclosed if every probe point is inside a ring. For example, the
/// bridging nitrogen of tropane can be enclosed although it is a member
/// of both rings.
fn enclosed(frame: &Frame, drawing: &[Point]) -> usize {
    let outlines: Vec<Vec<Point>> = frame
        .rings
        .iter()
        .map(|ring| ring.iter().map(|&a| drawing[a]).collect())
        .collect();
    let mut count = 0;
    for (i, &atom) in frame.atoms().iter().enumerate() {
        let inward: Vec<usize> = frame.beside(atom).collect();
        let outward = frame.mol.atom(atom).degree() - inward.len();
        if outward == 0 || inward.is_empty() {
            continue;
        }
        let at = drawing[i];
        let mut angles: Vec<f64> = inward
            .iter()
            .map(|&n| (drawing[n] - at).angle().rem_euclid(TAU))
            .collect();
        angles.sort_by(f64::total_cmp);
        // The atom is not enclosed if the probe point of at least one gap is
        // outside every ring. At a ring fusion, two of the three gaps lead
        // into rings.
        let way_out = angles.iter().enumerate().any(|(i, &angle)| {
            let gap = match angles.get(i + 1) {
                Some(next) => next - angle,
                None => angles[0] + TAU - angle,
            };
            let probe = at + Point::unit(angle + gap / 2.0) * 0.5;
            !outlines.iter().any(|outline| contains(outline, probe))
        });
        if !way_out {
            count += outward;
        }
    }
    count
}

/// Returns whether `point` is inside the polygon `outline`. Uses the
/// parity of the number of edges that a ray in the +x direction crosses.
fn contains(outline: &[Point], point: Point) -> bool {
    let mut inside = false;
    for (i, &a) in outline.iter().enumerate() {
        let b = outline[(i + 1) % outline.len()];
        if (a.y > point.y) != (b.y > point.y) {
            let x = a.x + (point.y - a.y) / (b.y - a.y) * (b.x - a.x);
            if x > point.x {
                inside = !inside;
            }
        }
    }
    inside
}

/// Lays out the system again as a whole, and returns the best candidate
/// drawings, best first.
///
/// The main method is stress majorisation. It moves the atoms until the
/// distance between each pair is as close as possible to the number of
/// bonds between them. It converges to a local minimum near its starting
/// positions, which can keep crossed bonds, so it runs from several
/// starts:
///
/// - the positions in `drawing`;
/// - for each of the 4 largest rings, that ring as the outline with the
///   other atoms clustered inside it;
/// - for each of the 8 largest rings, the Tutte embedding with that ring
///   as the outline. This start is relaxed twice, once with all atoms
///   free and once with the outline fixed. The fixed outline spreads the
///   inner atoms but keeps them inside. The unrelaxed Tutte embedding is
///   also a candidate.
///
/// Each candidate is scaled to a mean bond length of one. The candidates
/// are ranked by weighted faults and then by stress, which is the
/// deviation from the target distances. The weights are 3 for a crossed
/// bond or a substituted atom enclosed by a ring, 2 for an atom on a bond
/// or an atom with [badly bent](badly_bent) bonds, and 1 for a pair of
/// atoms that are too close.
///
/// The function returns the best [`RELAXED_KEPT`] candidates, because the
/// best drawing for the molecule can depend on the substituents of the
/// system.
///
/// The result does not have regular polygons. For a cage that has no
/// template, it gives the usual drawing, with one ring as the outline and
/// the other atoms inside. For example, bicyclo[1.1.1]pentane is a
/// rhombus with a bridge across it.
fn relax(frame: &Frame, drawing: &[Point]) -> Vec<Vec<Point>> {
    let n = frame.len();
    let bonds = &frame.bonds;
    let hops = hops(n, bonds);

    let mut rings: Vec<&Vec<usize>> = frame.rings.iter().collect();
    rings.sort_by_key(|ring| (Reverse(ring.len()), *ring));

    // Make the start positions. The first is the given positions, relaxed.
    // For each of the largest rings as the outline, add the Tutte embedding
    // inside it, without and with relaxation.
    let mut candidates: Vec<Vec<Point>> = vec![majorise(drawing.to_vec(), &hops, &[])];
    for ring in rings.iter().take(4) {
        // Put the ring on the outline. Put the other atoms close together
        // in the middle, spread a little.
        let k = ring.len();
        let radius = 0.5 / (PI / k as f64).sin();
        let mut start = vec![Point::default(); n];
        for (i, point) in start.iter_mut().enumerate() {
            *point = Point::unit(TAU * i as f64 / n as f64) * (radius * 0.3);
        }
        for (i, &atom) in ring.iter().enumerate() {
            start[atom] = Point::unit(TAU * i as f64 / k as f64) * radius;
        }
        candidates.push(majorise(start, &hops, &[]));
    }
    for ring in rings.iter().take(8) {
        let start = tutte(ring, n, bonds);
        let outline: Vec<bool> = (0..n).map(|i| ring.contains(&i)).collect();
        candidates.push(majorise(start.clone(), &hops, &[]));
        candidates.push(majorise(start.clone(), &hops, &outline));
        candidates.push(start);
    }

    let mut ranked: Vec<(usize, f64, Vec<Point>)> = candidates
        .into_iter()
        .map(|points| {
            let points = scaled(points, bonds);
            // A crossing costs as much as three pairs of atoms that are too
            // close.
            let faults = 3 * crossings(&points, bonds)
                + 2 * atoms_on_bonds(&points, bonds, ON_BOND)
                + 2 * badly_bent(&points, bonds)
                + close_pairs(&points, TOO_CLOSE)
                + 3 * enclosed(frame, &points);
            (faults, stress(&points, &hops), points)
        })
        .collect();
    ranked.sort_by(|x, y| x.0.cmp(&y.0).then(x.1.total_cmp(&y.1)));
    // Drawings that differ only by a rotation or a reflection have the
    // same stress. Keep only one of them.
    ranked.dedup_by(|x, y| x.0 == y.0 && (x.1 - y.1).abs() < 1e-6);
    ranked
        .into_iter()
        .take(RELAXED_KEPT)
        .map(|(_, _, points)| points)
        .collect()
}

/// The maximum number of drawings that [`relax`] returns.
const RELAXED_KEPT: usize = 3;

/// Returns the number of atoms of a ring system whose bonds are drawn at
/// misleading angles.
///
/// An atom counts if it has exactly two bonds and they are almost
/// collinear ([`STRAIGHT`]), which hides the atom. It also counts if two
/// of its bonds are less than [`SQUASHED`] apart, which makes them look
/// like one bond.
fn badly_bent(points: &[Point], bonds: &[(usize, usize)]) -> usize {
    let mut directions = vec![Vec::new(); points.len()];
    for &(a, b) in bonds {
        directions[a].push((points[b] - points[a]).angle());
        directions[b].push((points[a] - points[b]).angle());
    }
    directions
        .iter()
        .filter(|angles| {
            let straight = angles.len() == 2 && angle_between(angles[0], angles[1]) > STRAIGHT;
            let squashed = angles.iter().enumerate().any(|(i, &x)| {
                angles[i + 1..]
                    .iter()
                    .any(|&y| angle_between(x, y) < SQUASHED)
            });
            straight || squashed
        })
        .count()
}

/// Returns `points` scaled so that the mean length of `bonds` is one.
fn scaled(points: Vec<Point>, bonds: &[(usize, usize)]) -> Vec<Point> {
    let total: f64 = bonds
        .iter()
        .map(|&(a, b)| points[a].distance(points[b]))
        .sum();
    let scale = bonds.len() as f64 / total.max(1e-9);
    points.into_iter().map(|p| p * scale).collect()
}

/// Returns the Tutte embedding of a ring system: `outline` is a regular
/// polygon, and every other atom is at the centroid of its neighbours.
///
/// If the outline is a face of some planar drawing of the system, as it
/// is for cubane and adamantane, the embedding has no crossings.
fn tutte(outline: &[usize], n: usize, bonds: &[(usize, usize)]) -> Vec<Point> {
    let k = outline.len();
    let radius = 0.5 / (PI / k as f64).sin();
    let mut points = vec![Point::default(); n];
    let mut fixed = vec![false; n];
    for (i, &atom) in outline.iter().enumerate() {
        points[atom] = Point::unit(FRAC_PI_2 + TAU * i as f64 / k as f64) * radius;
        fixed[atom] = true;
    }
    let mut neighbours = vec![Vec::new(); n];
    for &(a, b) in bonds {
        neighbours[a].push(b);
        neighbours[b].push(a);
    }
    for _ in 0..500 {
        let mut moved: f64 = 0.0;
        for i in 0..n {
            if fixed[i] || neighbours[i].is_empty() {
                continue;
            }
            let middle = centroid(neighbours[i].iter().map(|&j| points[j]));
            moved = moved.max(middle.distance(points[i]));
            points[i] = middle;
        }
        if moved < 1e-9 {
            break;
        }
    }
    points
}

/// Returns the topological distance (the number of bonds on the shortest
/// path) between each pair of `n` atoms connected by `bonds`.
fn hops(n: usize, bonds: &[(usize, usize)]) -> Vec<Vec<usize>> {
    let mut neighbours = vec![Vec::new(); n];
    for &(a, b) in bonds {
        neighbours[a].push(b);
        neighbours[b].push(a);
    }
    let mut hops = vec![vec![usize::MAX; n]; n];
    for (from, row) in hops.iter_mut().enumerate() {
        row[from] = 0;
        let mut queue = std::collections::VecDeque::from([from]);
        while let Some(at) = queue.pop_front() {
            for &next in &neighbours[at] {
                if row[next] == usize::MAX {
                    row[next] = row[at] + 1;
                    queue.push_back(next);
                }
            }
        }
    }
    hops
}

/// Returns the stress of `points`: the sum over pairs of the squared
/// difference between the distance and the target distance in `hops`,
/// divided by the squared target distance. [`majorise`] uses the same
/// weights.
fn stress(points: &[Point], hops: &[Vec<usize>]) -> f64 {
    let mut total = 0.0;
    for i in 0..points.len() {
        for j in i + 1..points.len() {
            let target = hops[i][j] as f64;
            let off = points[i].distance(points[j]) - target;
            total += off * off / (target * target);
        }
    }
    total
}

/// Moves `points` towards the target distances in `hops` with the SMACOF
/// iteration.
///
/// The points marked in `fixed` do not move. If `fixed` is empty, all
/// points move.
fn majorise(mut points: Vec<Point>, hops: &[Vec<usize>], fixed: &[bool]) -> Vec<Point> {
    let is_fixed = |i: usize| fixed.get(i).copied().unwrap_or(false);
    let n = points.len();
    // Majorisation cannot separate two atoms at the same position. Thus,
    // first move each atom a small distance in a direction set by its index.
    for (i, point) in points.iter_mut().enumerate() {
        if !is_fixed(i) {
            *point = *point + Point::unit(TAU * i as f64 / n as f64) * 0.05;
        }
    }
    for _ in 0..300 {
        let mut next = points.clone();
        for i in (0..n).filter(|&i| !is_fixed(i)) {
            let mut sum = Point::default();
            let mut weights = 0.0;
            for j in 0..n {
                if i == j {
                    continue;
                }
                let target = hops[i][j] as f64;
                let weight = 1.0 / (target * target);
                let gap = points[i] - points[j];
                let length = gap.length().max(1e-9);
                sum = sum + (points[j] + gap * (target / length)) * weight;
                weights += weight;
            }
            next[i] = sum * (1.0 / weights);
        }
        let moved = next
            .iter()
            .zip(&points)
            .map(|(a, b)| a.distance(*b))
            .fold(0.0, f64::max);
        points = next;
        if moved < 1e-6 {
            break;
        }
    }
    points
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn an_arc_across_one_bond_is_a_regular_polygon() {
        // Four more atoms on a bond make a hexagon.
        let from = Point::new(0.0, 0.0);
        let to = Point::new(1.0, 0.0);
        let points = arc(from, to, 4, 1.0);
        let mut all = vec![from];
        all.extend(&points);
        all.push(to);
        for pair in all.windows(2) {
            assert!((pair[0].distance(pair[1]) - 1.0).abs() < 1e-6);
        }
        // The arc bulges to the left of the line, which is up.
        assert!(points.iter().all(|p| p.y > 0.0));
        let centre = centroid(all.iter().copied());
        for p in &all {
            assert!((p.distance(centre) - 1.0).abs() < 1e-6);
        }
    }

    #[test]
    fn an_arc_too_short_to_bend_is_a_straight_line() {
        let points = arc(Point::new(0.0, 0.0), Point::new(3.0, 0.0), 1, 1.0);
        assert_eq!(points, vec![Point::new(1.5, 0.0)]);
    }
}

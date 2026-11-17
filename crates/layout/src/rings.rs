//! Laying out one ring system on its own, before it is placed in the
//! molecule.

use std::cmp::Reverse;
use std::collections::BTreeMap;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

use mm_core::{AtomId, Molecule, Ring, RingSystem};

use crate::point::{Point, centroid, crowding};

/// Coordinates for the atoms of `system`, in a frame of its own.
pub(crate) fn layout_system(mol: &Molecule, system: &RingSystem) -> BTreeMap<AtomId, Point> {
    let rings: Vec<&Ring> = system.rings().iter().map(|&i| &mol.rings()[i]).collect();
    let mut placed = BTreeMap::new();

    // Start from the ring fused to the most others, so the rest grow
    // outwards from the middle.
    let fused = |i: usize| {
        rings
            .iter()
            .enumerate()
            .filter(|&(j, other)| {
                j != i && rings[i].bonds().iter().any(|b| other.bonds().contains(b))
            })
            .count()
    };
    let Some(first) = (0..rings.len()).max_by_key(|&i| (fused(i), Reverse(i))) else {
        return placed;
    };
    polygon(rings[first], 0, Point::default(), FRAC_PI_2, &mut placed);

    // Then whichever unfinished ring has the most atoms placed already: it
    // is the most constrained, so it goes first.
    loop {
        let count = |ring: &Ring| {
            ring.atoms()
                .iter()
                .filter(|a| placed.contains_key(a))
                .count()
        };
        let next = rings
            .iter()
            .enumerate()
            .filter(|(_, ring)| count(ring) < ring.len())
            .max_by_key(|&(i, ring)| (count(ring), Reverse(i)));
        let Some((_, ring)) = next else { break };
        close(mol, ring, &mut placed);
    }

    // A bridged system can come out of that with bonds stretched or atoms
    // on top of one another. If so, it is laid out again as a whole.
    if !is_clean(mol, system, &placed) {
        relax(mol, system, &mut placed);
    }
    placed
}

/// Places `ring` as a regular polygon, with the atom at `anchor` in the
/// ring's order at `at` and the ring's centre in direction `inward` from it.
/// Atoms already placed are left where they are.
fn polygon(
    ring: &Ring,
    anchor: usize,
    at: Point,
    inward: f64,
    placed: &mut BTreeMap<AtomId, Point>,
) {
    let n = ring.len();
    let radius = 0.5 / (PI / n as f64).sin();
    let centre = at + Point::unit(inward) * radius;
    for step in 0..n {
        let angle = inward + PI + TAU * step as f64 / n as f64;
        let atom = ring.atoms()[(anchor + step) % n];
        placed
            .entry(atom)
            .or_insert(centre + Point::unit(angle) * radius);
    }
}

/// Places the atoms of `ring` not yet placed. Each run of them is strung
/// between the placed atoms either side of it.
fn close(mol: &Molecule, ring: &Ring, placed: &mut BTreeMap<AtomId, Point>) {
    let atoms = ring.atoms();
    let n = atoms.len();
    let is_placed: Vec<bool> = atoms.iter().map(|a| placed.contains_key(a)).collect();
    let anchors = is_placed.iter().filter(|&&p| p).count();

    // Sharing no bond with what is placed: a polygon pointing away from it.
    // A ring system's rings always share bonds, so this is only a fallback.
    if anchors <= 1 {
        let anchor = is_placed.iter().position(|&p| p).unwrap_or(0);
        let (at, inward) = match placed.get(&atoms[anchor]) {
            Some(&at) => {
                let beside = mol
                    .atom(atoms[anchor])
                    .neighbours()
                    .filter_map(|(n, _)| placed.get(&n.id()).copied());
                (at, (at - centroid(beside)).angle())
            }
            None => (Point::default(), FRAC_PI_2),
        };
        polygon(ring, anchor, at, inward, placed);
        return;
    }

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
        let from = placed[&atoms[(start + step - 1) % n]];
        let mut run = Vec::new();
        while !is_placed[(start + step) % n] {
            run.push(atoms[(start + step) % n]);
            step += 1;
        }
        let to = placed[&atoms[(start + step) % n]];

        // The arc can bulge either side of the line between its ends: take
        // the side with more room.
        let score = |points: &[Point]| -> f64 {
            points
                .iter()
                .map(|&p| crowding(p, placed.values().copied()))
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
            placed.insert(atom, point);
        }
    }
}

/// `count` points strung from `from` to `to` on a circular arc, so that
/// every step along it, the ends included, is one bond long. `side` is 1 for
/// an arc bulging to the left of the line from `from` to `to`, -1 for the
/// right.
///
/// If the ends are too far apart for that, the points are spaced evenly on
/// the straight line between them.
fn arc(from: Point, to: Point, count: usize, side: f64) -> Vec<Point> {
    let steps = (count + 1) as f64;
    let chord = from.distance(to);
    if chord >= steps - 1e-9 || chord < 1e-9 {
        return (1..=count)
            .map(|i| from + (to - from) * (i as f64 / steps))
            .collect();
    }

    // The angle one bond spans at the circle's centre. The chord that
    // `steps` bonds span falls steadily as it grows, from `steps` when the
    // arc is flat to nothing when it closes on itself.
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

/// Whether every bond of `system` is about one long, no two of its atoms
/// are much closer than a bond, and no two of its bonds cross.
fn is_clean(mol: &Molecule, system: &RingSystem, placed: &BTreeMap<AtomId, Point>) -> bool {
    let bonds_fine = system.bonds().iter().all(|&id| {
        let (a, b) = mol.bond(id).atoms();
        (placed[&a].distance(placed[&b]) - 1.0).abs() < 0.05
    });
    let points: Vec<Point> = placed.values().copied().collect();
    let apart = points
        .iter()
        .enumerate()
        .all(|(i, p)| points[i + 1..].iter().all(|q| p.distance(*q) > 0.6));
    let lines: Vec<(AtomId, AtomId)> = system
        .bonds()
        .iter()
        .map(|&id| mol.bond(id).atoms())
        .collect();
    let uncrossed = lines.iter().enumerate().all(|(i, &(a, b))| {
        lines[i + 1..].iter().all(|&(c, d)| {
            [c, d].contains(&a)
                || [c, d].contains(&b)
                || !crosses((placed[&a], placed[&b]), (placed[&c], placed[&d]))
        })
    });
    bonds_fine && apart && uncrossed
}

/// Whether two line segments cross, other than at their ends.
pub(crate) fn crosses((p, q): (Point, Point), (r, s): (Point, Point)) -> bool {
    let side = |a: Point, b: Point, c: Point| (b - a).cross(c - a);
    let (d1, d2) = (side(r, s, p), side(r, s, q));
    let (d3, d4) = (side(p, q, r), side(p, q, s));
    d1 * d2 < -1e-9 && d3 * d4 < -1e-9
}

/// Lays `system` out again by stress majorisation: atoms are moved until
/// the distance between each pair is as near as it can be to the number of
/// bonds between them.
///
/// That settles on whatever arrangement is nearest where it starts, crossed
/// bonds and all, so it is started several ways: from the positions given,
/// and with each of the larger rings as the outline and the other atoms
/// inside it. The one with fewest crossed bonds wins, then the one closest
/// to its target distances.
///
/// It does not make regular polygons, but it draws cages the usual way:
/// cubane as a square within a square, bicyclo[2.2.2]octane as a hexagon
/// with a bridge across.
fn relax(mol: &Molecule, system: &RingSystem, placed: &mut BTreeMap<AtomId, Point>) {
    let atoms = system.atoms();
    let n = atoms.len();
    let index: BTreeMap<AtomId, usize> = atoms.iter().enumerate().map(|(i, &a)| (a, i)).collect();
    let bonds: Vec<(usize, usize)> = system
        .bonds()
        .iter()
        .map(|&id| {
            let (a, b) = mol.bond(id).atoms();
            (index[&a], index[&b])
        })
        .collect();
    let hops = hops(n, &bonds);

    let mut starts: Vec<Vec<Point>> = vec![atoms.iter().map(|a| placed[a]).collect()];
    let mut rings: Vec<&Ring> = system.rings().iter().map(|&i| &mol.rings()[i]).collect();
    rings.sort_by_key(|ring| (Reverse(ring.len()), ring.atoms().to_vec()));
    for ring in rings.iter().take(4) {
        let k = ring.len();
        let radius = 0.5 / (PI / k as f64).sin();
        let mut start = vec![Point::default(); n];
        for (i, atom) in ring.atoms().iter().enumerate() {
            start[index[atom]] = Point::unit(TAU * i as f64 / k as f64) * radius;
        }
        // The atoms off the outline start near the middle, spread a little.
        for (i, atom) in atoms.iter().enumerate() {
            if !ring.contains(*atom) {
                start[i] = Point::unit(TAU * i as f64 / n as f64) * (radius * 0.3);
            }
        }
        starts.push(start);
    }

    let best = starts
        .into_iter()
        .map(|start| {
            let points = majorise(start, &hops);
            let crossed = bonds
                .iter()
                .enumerate()
                .map(|(i, &(a, b))| {
                    bonds[i + 1..]
                        .iter()
                        .filter(|&&(c, d)| {
                            ![c, d].contains(&a)
                                && ![c, d].contains(&b)
                                && crosses((points[a], points[b]), (points[c], points[d]))
                        })
                        .count()
                })
                .sum::<usize>();
            let stress = stress(&points, &hops);
            (crossed, stress, points)
        })
        .min_by(|x, y| x.0.cmp(&y.0).then(x.1.total_cmp(&y.1)))
        .expect("there is always the first start");
    let points = best.2;

    // Scaled so the bonds are one long on average.
    let total: f64 = bonds
        .iter()
        .map(|&(a, b)| points[a].distance(points[b]))
        .sum();
    let scale = bonds.len() as f64 / total;
    for (&atom, point) in atoms.iter().zip(points) {
        placed.insert(atom, point * scale);
    }
}

/// The number of bonds between each pair of `n` atoms joined by `bonds`.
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

/// How far `points` are from being `hops` apart, weighted as majorisation
/// weights them.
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

/// Moves `points` towards being `hops` apart, by the SMACOF iteration.
fn majorise(mut points: Vec<Point>, hops: &[Vec<usize>]) -> Vec<Point> {
    let n = points.len();
    // Majorisation cannot pull apart two atoms in the same place, so each is
    // first nudged a little round a circle by index.
    for (i, point) in points.iter_mut().enumerate() {
        *point = *point + Point::unit(TAU * i as f64 / n as f64) * 0.05;
    }
    for _ in 0..300 {
        let mut next = vec![Point::default(); n];
        for i in 0..n {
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
        // Bulging left of the line, which is up.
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

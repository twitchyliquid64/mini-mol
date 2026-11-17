//! Laying out one ring system on its own, before it is placed in the
//! molecule.

use std::cmp::Reverse;
use std::collections::BTreeMap;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

use mm_core::{AtomId, Molecule, Ring, RingSystem};

use crate::point::{Point, centroid, crowding, distance_to_segment};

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

/// How near two atoms of a ring system can be, in bond lengths, before its
/// layout is done again. The nearest in any regular layout are across a
/// four-membered ring, √2 apart.
const CLEAR: f64 = 0.8;

/// An atom on two ring bonds this far from a turn, in radians, reads as
/// one straight bond.
const STRAIGHT: f64 = 165.0 * PI / 180.0;

/// Two bonds of an atom nearer than this, in radians, read as one.
const SQUASHED: f64 = 35.0 * PI / 180.0;

/// How near an atom can be to a bond of its ring system it is not on.
const CLEAR_OF_BONDS: f64 = 0.6;

/// Whether every bond of `system` is about one long, its atoms and bonds
/// are well clear of each other, no two of its bonds cross, and no atom
/// with something hanging off it is shut in.
fn is_clean(mol: &Molecule, system: &RingSystem, placed: &BTreeMap<AtomId, Point>) -> bool {
    let bonds_fine = system.bonds().iter().all(|&id| {
        let (a, b) = mol.bond(id).atoms();
        (placed[&a].distance(placed[&b]) - 1.0).abs() < 0.05
    });
    let points: Vec<Point> = placed.values().copied().collect();
    let apart = points
        .iter()
        .enumerate()
        .all(|(i, p)| points[i + 1..].iter().all(|q| p.distance(*q) > CLEAR));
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
    let atoms = system.atoms();
    let points: Vec<Point> = atoms.iter().map(|a| placed[a]).collect();
    let rings: Vec<&Ring> = system.rings().iter().map(|&i| &mol.rings()[i]).collect();
    let index: BTreeMap<AtomId, usize> = atoms.iter().enumerate().map(|(i, &a)| (a, i)).collect();
    let none_enclosed = enclosed(mol, system, &rings, &index, &points) == 0;
    let ring_bonds: Vec<(usize, usize)> = lines.iter().map(|(a, b)| (index[a], index[b])).collect();
    let off_bonds = points.iter().enumerate().all(|(i, &p)| {
        ring_bonds.iter().all(|&(a, b)| {
            a == i || b == i || distance_to_segment(p, points[a], points[b]) > CLEAR_OF_BONDS
        })
    });
    bonds_fine && apart && uncrossed && none_enclosed && off_bonds
}

/// How many bonds leave `system` from an atom shut in by its rings, with
/// atom `atoms[i]` at `points[i]`. What hangs off such an atom has nowhere
/// to go but over the ring's bonds.
///
/// An atom is shut in if every way out, half a bond along the middle of a
/// gap between its ring bonds, is inside a ring. The nitrogen bridging
/// tropane is, though it is on both of its rings.
fn enclosed(
    mol: &Molecule,
    system: &RingSystem,
    rings: &[&Ring],
    index: &BTreeMap<AtomId, usize>,
    points: &[Point],
) -> usize {
    let outlines: Vec<Vec<Point>> = rings
        .iter()
        .map(|ring| ring.atoms().iter().map(|a| points[index[a]]).collect())
        .collect();
    let mut count = 0;
    for &atom in system.atoms() {
        let (inward, outward): (Vec<_>, Vec<_>) = mol
            .atom(atom)
            .neighbours()
            .partition(|(n, _)| index.contains_key(&n.id()));
        if outward.is_empty() || inward.is_empty() {
            continue;
        }
        let at = points[index[&atom]];
        let mut angles: Vec<f64> = inward
            .iter()
            .map(|(n, _)| (points[index[&n.id()]] - at).angle().rem_euclid(TAU))
            .collect();
        angles.sort_by(f64::total_cmp);
        // A way out down the middle of any gap between its ring bonds will
        // do: at a ring fusion, two of the three lead into rings.
        let way_out = angles.iter().enumerate().any(|(i, &angle)| {
            let gap = match angles.get(i + 1) {
                Some(next) => next - angle,
                None => angles[0] + TAU - angle,
            };
            let probe = at + Point::unit(angle + gap / 2.0) * 0.5;
            !outlines.iter().any(|outline| contains(outline, probe))
        });
        if !way_out {
            count += outward.len();
        }
    }
    count
}

/// Whether `point` is inside the polygon `outline`, by counting how many of
/// its edges a ray to the right crosses.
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
/// with each of the larger rings as the outline and the other atoms bunched
/// inside it, and from the Tutte embedding with each of the larger rings as
/// the outline, which is also a candidate as it is. The one with fewest
/// faults wins: a crossed bond or a substituted atom shut inside a ring
/// counting three, an atom lying on a bond or with its bonds drawn straight
/// through or squashed together two, and a pair of atoms too close one. Then the one closest to its target distances. Each Tutte start is also relaxed with
/// its outline held still, which spreads the atoms inside without letting
/// them out.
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

    let mut rings: Vec<&Ring> = system.rings().iter().map(|&i| &mol.rings()[i]).collect();
    rings.sort_by_key(|ring| (Reverse(ring.len()), ring.atoms().to_vec()));

    // Where to start from: the positions given, relaxed; and with each of
    // the larger rings as the outline, the Tutte embedding inside it, as it
    // is and relaxed.
    let mut candidates: Vec<Vec<Point>> = vec![majorise(
        atoms.iter().map(|a| placed[a]).collect(),
        &hops,
        &[],
    )];
    for ring in rings.iter().take(4) {
        // The ring as the outline, and the atoms off it bunched in the
        // middle, spread a little.
        let k = ring.len();
        let radius = 0.5 / (PI / k as f64).sin();
        let mut start = vec![Point::default(); n];
        for (i, point) in start.iter_mut().enumerate() {
            *point = Point::unit(TAU * i as f64 / n as f64) * (radius * 0.3);
        }
        for (i, atom) in ring.atoms().iter().enumerate() {
            start[index[atom]] = Point::unit(TAU * i as f64 / k as f64) * radius;
        }
        candidates.push(majorise(start, &hops, &[]));
    }
    for ring in rings.iter().take(8) {
        let start = tutte(ring, n, &index, &bonds);
        let outline: Vec<bool> = atoms.iter().map(|a| ring.contains(*a)).collect();
        candidates.push(majorise(start.clone(), &hops, &[]));
        candidates.push(majorise(start.clone(), &hops, &outline));
        candidates.push(start);
    }

    let best = candidates
        .into_iter()
        .map(|points| {
            let points = scaled(points, &bonds);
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
            let close = points
                .iter()
                .enumerate()
                .map(|(i, p)| {
                    points[i + 1..]
                        .iter()
                        .filter(|q| p.distance(**q) < 0.6)
                        .count()
                })
                .sum::<usize>();
            let enclosed = enclosed(mol, system, &rings, &index, &points);
            let stress = stress(&points, &hops);
            let on_bonds = crate::quality::atoms_on_bonds(bonds.iter().copied(), &points);
            let bent = badly_bent(&points, &bonds);
            // A crossing is worse than a pair of atoms too close, but not
            // than a dozen.
            let faults = 3 * crossed + 2 * on_bonds + 2 * bent + close + 3 * enclosed;
            (faults, stress, points)
        })
        .min_by(|x, y| x.0.cmp(&y.0).then(x.1.total_cmp(&y.1)))
        .expect("there is always the first start");
    for (&atom, point) in atoms.iter().zip(best.2) {
        placed.insert(atom, point);
    }
}

/// How many atoms of a ring system have bonds that read wrongly: an atom on
/// two bonds drawn straight through, which looks like no atom at all, or
/// two bonds so close together they look like one.
fn badly_bent(points: &[Point], bonds: &[(usize, usize)]) -> usize {
    let mut directions = vec![Vec::new(); points.len()];
    for &(a, b) in bonds {
        directions[a].push((points[b] - points[a]).angle());
        directions[b].push((points[a] - points[b]).angle());
    }
    let between = |x: f64, y: f64| {
        let d = (x - y).rem_euclid(TAU);
        d.min(TAU - d)
    };
    directions
        .iter()
        .filter(|angles| {
            let straight = angles.len() == 2 && between(angles[0], angles[1]) > STRAIGHT;
            let squashed = angles
                .iter()
                .enumerate()
                .any(|(i, &x)| angles[i + 1..].iter().any(|&y| between(x, y) < SQUASHED));
            straight || squashed
        })
        .count()
}

/// `points` scaled so the `bonds` are one long on average.
fn scaled(points: Vec<Point>, bonds: &[(usize, usize)]) -> Vec<Point> {
    let total: f64 = bonds
        .iter()
        .map(|&(a, b)| points[a].distance(points[b]))
        .sum();
    let scale = bonds.len() as f64 / total.max(1e-9);
    points.into_iter().map(|p| p * scale).collect()
}

/// Tutte's embedding of a ring system: `outline` as a regular polygon, and
/// every other atom at the middle of its neighbours. Where the outline
/// bounds a face of a drawing with no crossings, as it does for cubane and
/// adamantane, this is such a drawing.
fn tutte(
    outline: &Ring,
    n: usize,
    index: &BTreeMap<AtomId, usize>,
    bonds: &[(usize, usize)],
) -> Vec<Point> {
    let k = outline.len();
    let radius = 0.5 / (PI / k as f64).sin();
    let mut points = vec![Point::default(); n];
    let mut fixed = vec![false; n];
    for (i, atom) in outline.atoms().iter().enumerate() {
        points[index[atom]] = Point::unit(FRAC_PI_2 + TAU * i as f64 / k as f64) * radius;
        fixed[index[atom]] = true;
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

/// Moves `points` towards being `hops` apart, by the SMACOF iteration. The
/// points marked in `fixed` stay where they are; with none marked, all
/// move.
fn majorise(mut points: Vec<Point>, hops: &[Vec<usize>], fixed: &[bool]) -> Vec<Point> {
    let is_fixed = |i: usize| fixed.get(i).copied().unwrap_or(false);
    let n = points.len();
    // Majorisation cannot pull apart two atoms in the same place, so each is
    // first nudged a little round a circle by index.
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

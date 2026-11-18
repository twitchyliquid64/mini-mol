//! Putting a molecule together: ring systems and chain atoms placed
//! outwards from a starting point, then each connected part turned to lie
//! along the page, the way round it reads best.

use std::collections::{BTreeMap, VecDeque};
use std::f64::consts::{FRAC_PI_6, PI, TAU};

use mm_core::{AtomId, BondId, BondOrder, Geometry, Molecule};

use crate::point::{Point, centroid, crowding};
use crate::rings::{self, SystemLayout};
use crate::untangle;
use crate::wedges::{self, Wedge, WedgeStyle};
use crate::{Layout, Quality};

/// The gap left between connected parts set side by side, in bond lengths.
const PART_GAP: f64 = 1.5;

/// Something still to be placed that hangs off a placed atom.
#[derive(Clone, Copy)]
enum Branch {
    /// A neighbour across a bond that is on no ring.
    Atom(AtomId),
    /// A ring system the atom is itself on, by index: the atom is a spiro
    /// centre, with another of its ring systems already placed.
    Spiro(usize),
}

struct Assembly<'m> {
    mol: &'m Molecule,
    /// Each ring system's own layout, in the order of
    /// [`Molecule::ring_systems`].
    systems: Vec<BTreeMap<AtomId, Point>>,
    /// Whether each ring system has a right way up, being drawn from a
    /// template.
    upright: Vec<bool>,
    system_placed: Vec<bool>,
    /// The ring systems each atom is on.
    systems_of: Vec<Vec<usize>>,
    position: Vec<Option<Point>>,
    /// The positions given so far in the part being placed.
    placed: Vec<Point>,
}

/// A connected part of the molecule.
struct Part {
    atoms: Vec<AtomId>,
    /// The ring system it was built out from, if that has a right way up:
    /// the part is then turned to show it that way, not to lie along the
    /// page.
    frame: Option<usize>,
}

pub(crate) fn assemble(mol: &Molecule) -> Vec<Point> {
    let layouts: Vec<SystemLayout> = mol
        .ring_systems()
        .iter()
        .map(|system| rings::layout_system(mol, system))
        .collect();

    // Where a ring system can be drawn more than one way, each way is
    // tried with the rest of the molecule laid out round it, one system at
    // a time, and the one with the fewest faults kept.
    let mut choice = vec![0; layouts.len()];
    let mut best = attempt(mol, &layouts, &choice);
    if layouts.iter().any(|l| l.drawings.len() > 1) {
        let mut best_score = score(mol, &best);
        for i in 0..layouts.len() {
            for drawing in 1..layouts[i].drawings.len() {
                let mut trial = choice.clone();
                trial[i] = drawing;
                let points = attempt(mol, &layouts, &trial);
                let trial_score = score(mol, &points);
                if trial_score < best_score {
                    (best, best_score, choice) = (points, trial_score, trial);
                }
            }
        }
    }
    best
}

/// How bad a finished layout looks, for choosing between ways to draw its
/// ring systems: its faults, weighted, then how many double and triple
/// bonds it draws short, then whether it shows more hashed wedges than
/// solid ones. A crossing, or stereo drawn wrongly, outweighs any number of
/// uneven bonds in a cage; of a cage's bonds, those drawn short are behind,
/// and a double bond reads best in front.
fn score(mol: &Molecule, points: &[Point]) -> (usize, usize, bool) {
    let layout = Layout::new(mol, |atom| points[atom.id().index()]);
    let q = Quality::of(mol, &layout);
    let faults = 20 * (q.crossings + q.wrong_geometry + q.wrong_chirality)
        + 6 * (q.close_atoms + q.atoms_on_bonds)
        + q.uneven_bonds;
    let short_multiples = mol
        .bonds()
        .iter()
        .filter(|bond| bond.order() != BondOrder::Single)
        .filter(|bond| {
            let (a, b) = bond.atoms();
            let length = layout.position(a).distance(layout.position(b));
            length < crate::BOND_LENGTH * (1.0 - crate::quality::BOND_TOLERANCE)
        })
        .count();
    let hashed = layout
        .wedges()
        .filter(|(_, w)| w.style == WedgeStyle::Hashed)
        .count();
    (faults, short_multiples, 2 * hashed > layout.wedges().len())
}

/// Lays the molecule out with drawing `choice[i]` of ring system `i`.
fn attempt(mol: &Molecule, layouts: &[SystemLayout], choice: &[usize]) -> Vec<Point> {
    let systems: Vec<BTreeMap<AtomId, Point>> = layouts
        .iter()
        .zip(choice)
        .map(|(layout, &i)| layout.drawings[i].clone())
        .collect();
    let mut systems_of = vec![Vec::new(); mol.len()];
    for (i, system) in mol.ring_systems().iter().enumerate() {
        for atom in system.atoms() {
            systems_of[atom.index()].push(i);
        }
    }
    let mut assembly = Assembly {
        mol,
        system_placed: vec![false; systems.len()],
        upright: layouts.iter().map(|l| l.upright).collect(),
        systems,
        systems_of,
        position: vec![None; mol.len()],
        placed: Vec::new(),
    };

    let mut parts = Vec::new();
    for atom in mol.atoms() {
        if assembly.position[atom.id().index()].is_none() {
            parts.push(assembly.place_part(atom.id()));
        }
    }
    let mut points: Vec<Point> = assembly
        .position
        .into_iter()
        .map(|p| p.expect("every atom is in some part"))
        .collect();
    for part in &parts {
        untangle::untangle(mol, &part.atoms, &mut points);
        if let Some(system) = part.frame {
            set_upright(&assembly.systems[system], &part.atoms, &mut points);
        }
    }
    arrange(mol, &parts, &mut points);
    points
}

/// Turns `part`, and mirrors it if it has to, so that the ring system
/// drawn as `local` lies the way `local` has it. Untangling can have
/// swung it round.
fn set_upright(local: &BTreeMap<AtomId, Point>, part: &[AtomId], points: &mut [Point]) {
    let now_middle = centroid(local.keys().map(|a| points[a.index()]));
    let then_middle = centroid(local.values().copied());
    // The turn that best takes each atom from where it is to where it was,
    // with the atoms' positions first mirrored or not, and how far off it
    // leaves them.
    let fit = |mirror: f64| {
        let (mut sin, mut cos) = (0.0, 0.0);
        for (atom, &then) in local {
            let now = points[atom.index()] - now_middle;
            let now = Point::new(now.x * mirror, now.y);
            let then = then - then_middle;
            sin += now.cross(then);
            cos += now.x * then.x + now.y * then.y;
        }
        let turn = sin.atan2(cos);
        let off: f64 = local
            .iter()
            .map(|(atom, &then)| {
                let now = points[atom.index()] - now_middle;
                Point::new(now.x * mirror, now.y)
                    .rotated(turn)
                    .distance(then - then_middle)
            })
            .sum();
        (off, mirror, turn)
    };
    let (plain, mirrored) = (fit(1.0), fit(-1.0));
    let (_, mirror, turn) = if mirrored.0 < plain.0 {
        mirrored
    } else {
        plain
    };
    for atom in part {
        let p = points[atom.index()] - now_middle;
        points[atom.index()] = Point::new(p.x * mirror, p.y).rotated(turn) + then_middle;
    }
}

impl Assembly<'_> {
    /// Places the connected part of the molecule holding `seed`, and
    /// returns its atoms.
    fn place_part(&mut self, seed: AtomId) -> Part {
        self.placed.clear();

        // The part's atoms, nearest `seed` first.
        let mut members = vec![seed];
        let mut seen = vec![false; self.mol.len()];
        seen[seed.index()] = true;
        let mut next = 0;
        while next < members.len() {
            for (neighbour, _) in self.mol.atom(members[next]).neighbours() {
                if !seen[neighbour.id().index()] {
                    seen[neighbour.id().index()] = true;
                    members.push(neighbour.id());
                }
            }
            next += 1;
        }

        let mut queue = VecDeque::new();
        let largest = members
            .iter()
            .flat_map(|atom| self.systems_of[atom.index()].iter().copied())
            .max_by_key(|&i| (self.systems[i].len(), std::cmp::Reverse(i)));
        let frame = largest.filter(|&system| self.upright[system]);
        match largest {
            // Start from the largest ring system, as it lies.
            Some(system) => {
                let anchor = *self.systems[system]
                    .keys()
                    .next()
                    .expect("a ring system has atoms");
                let at = self.systems[system][&anchor];
                self.place_system(system, anchor, at, None, &mut queue);
            }
            // No rings: start from the atom furthest from `seed`, which is
            // one end of the longest chain.
            None => {
                let start = *members.last().expect("the part holds its seed");
                self.put(start, Point::default());
                queue.push_back(start);
            }
        }
        while let Some(atom) = queue.pop_front() {
            self.grow(atom, &mut queue);
        }
        Part {
            atoms: members,
            frame,
        }
    }

    fn put(&mut self, atom: AtomId, at: Point) {
        self.position[atom.index()] = Some(at);
        self.placed.push(at);
    }

    /// Places everything that hangs off `atom` and is not yet placed.
    fn grow(&mut self, atom: AtomId, queue: &mut VecDeque<AtomId>) {
        let here = self.position[atom.index()].expect("only placed atoms are grown from");

        let mut branches: Vec<Branch> = self.systems_of[atom.index()]
            .iter()
            .filter(|&&system| !self.system_placed[system])
            .map(|&system| Branch::Spiro(system))
            .collect();
        let mut taken = Vec::new();
        for (neighbour, _) in self.mol.atom(atom).neighbours() {
            match self.position[neighbour.id().index()] {
                Some(at) => taken.push((at - here).angle()),
                None => {
                    let bond = self
                        .mol
                        .bond_between(atom, neighbour.id())
                        .expect("neighbours are bonded");
                    // A ring bond's far end comes with its ring system.
                    if self.mol.ring_system_of(bond).is_none() {
                        branches.push(Branch::Atom(neighbour.id()));
                    }
                }
            }
        }
        if branches.is_empty() {
            return;
        }

        // The directions on offer. Where several gaps around the atom are
        // about as wide, as at a ring fusion, each is tried: one may be the
        // inside of a ring.
        let count = branches.len();
        let options: Vec<Vec<f64>> = if taken.is_empty() {
            vec![(0..count).map(|i| TAU * i as f64 / count as f64).collect()]
        } else if taken.len() == 1 && count == 1 && !self.is_linear(atom) {
            // A chain turns 120° one way or the other.
            vec![vec![taken[0] + TAU / 3.0, taken[0] - TAU / 3.0]]
        } else {
            let gaps = gaps(&taken);
            let widest = gaps.iter().map(|g| g.1).fold(0.0, f64::max);
            gaps.into_iter()
                .filter(|&(_, width)| width > widest - 0.2)
                .map(|(start, width)| {
                    (1..=count)
                        .map(|i| start + width * i as f64 / (count + 1) as f64)
                        .collect()
                })
                .collect()
        };

        // Which branch takes which: first whatever draws the most double
        // bonds with their stated geometry, then whatever is least crowded.
        let mut best: Option<(i32, f64, Vec<f64>)> = None;
        for slots in &options {
            for choice in choices(slots.len(), count) {
                let mut stereo = 0;
                let mut crowd = 0.0;
                for (branch, &slot) in branches.iter().zip(&choice) {
                    let direction = Point::unit(slots[slot]);
                    if let Branch::Atom(to) = *branch {
                        stereo += self.geometry_kept(atom, to, direction);
                    }
                    crowd += crowding(here + direction, self.placed.iter().copied());
                }
                let better = match &best {
                    None => true,
                    Some((s, c, _)) => stereo > *s || (stereo == *s && crowd < *c - 1e-9),
                };
                if better {
                    best = Some((stereo, crowd, choice.iter().map(|&i| slots[i]).collect()));
                }
            }
        }
        let (_, _, angles) = best.expect("there is at least one way to place the branches");

        for (branch, angle) in branches.into_iter().zip(angles) {
            match branch {
                Branch::Atom(to) => {
                    let at = here + Point::unit(angle);
                    match self.systems_of[to.index()].first() {
                        Some(&system) => self.place_system(system, to, at, Some(angle), queue),
                        None => {
                            self.put(to, at);
                            queue.push_back(to);
                        }
                    }
                }
                Branch::Spiro(system) => self.place_system(system, atom, here, Some(angle), queue),
            }
        }
    }

    /// Places a whole ring system, with its atom `anchor` at `at`. The
    /// system's body lies in direction `inward` from the anchor, flipped
    /// whichever way is less crowded; with no direction it is placed as it
    /// was laid out.
    fn place_system(
        &mut self,
        system: usize,
        anchor: AtomId,
        at: Point,
        inward: Option<f64>,
        queue: &mut VecDeque<AtomId>,
    ) {
        let local = &self.systems[system];
        let origin = local[&anchor];
        let points: Vec<(AtomId, Point)> = match inward {
            None => local
                .iter()
                .map(|(&a, &p)| (a, at + (p - origin)))
                .collect(),
            Some(inward) => {
                let beside = self
                    .mol
                    .atom(anchor)
                    .neighbours()
                    .filter_map(|(n, _)| local.get(&n.id()).copied());
                let body = (centroid(beside) - origin).angle();
                let place = |flip: f64| -> Vec<(AtomId, Point)> {
                    local
                        .iter()
                        .map(|(&a, &p)| {
                            let p = (p - origin).rotated(-body);
                            (a, at + Point::new(p.x, p.y * flip).rotated(inward))
                        })
                        .collect()
                };
                // Whichever way round keeps more stated cis and trans, and
                // then is less crowded.
                let crowd = |points: &[(AtomId, Point)]| -> f64 {
                    points
                        .iter()
                        .filter(|(a, _)| *a != anchor)
                        .map(|&(_, p)| crowding(p, self.placed.iter().copied()))
                        .sum()
                };
                let (plain, flipped) = (place(1.0), place(-1.0));
                let (kept_plain, kept_flipped) =
                    (self.geometry_score(&plain), self.geometry_score(&flipped));
                if kept_flipped > kept_plain
                    || (kept_flipped == kept_plain && crowd(&flipped) < crowd(&plain) - 1e-9)
                {
                    flipped
                } else {
                    plain
                }
            }
        };
        self.system_placed[system] = true;
        for (atom, point) in points {
            if self.position[atom.index()].is_none() {
                self.put(atom, point);
            }
            queue.push_back(atom);
        }
    }

    /// Whether `atom` holds its neighbours in a straight line: it has a
    /// triple bond, or two double bonds.
    fn is_linear(&self, atom: AtomId) -> bool {
        let (mut doubles, mut triples) = (0, 0);
        for (_, bond) in self.mol.atom(atom).neighbours() {
            match bond.order() {
                BondOrder::Single => {}
                BondOrder::Double => doubles += 1,
                BondOrder::Triple => triples += 1,
            }
        }
        triples > 0 || doubles > 1
    }

    /// How placing `to` in `direction` from its neighbour `atom` sits with
    /// the stated geometry of `atom`'s double bonds: one up for each placed
    /// atom across such a bond that `to` would be rightly cis or trans to,
    /// one down for each it would be wrongly.
    fn geometry_kept(&self, atom: AtomId, to: AtomId, direction: Point) -> i32 {
        let here = self.position[atom.index()].expect("only placed atoms are grown from");
        let mut kept = 0;
        for (end, bond) in self.mol.atom(atom).neighbours() {
            let Some(far) = self.position[end.id().index()] else {
                continue;
            };
            if bond.stereo().is_none() {
                continue;
            }
            let id = self
                .mol
                .bond_between(atom, end.id())
                .expect("neighbours are bonded");
            let axis = far - here;
            for (across, _) in end.neighbours() {
                let (Some(at), Some(geometry)) = (
                    self.position[across.id().index()],
                    self.mol.geometry(id, to, across.id()),
                ) else {
                    continue;
                };
                let same_side = axis.cross(direction) * axis.cross(at - here) > 0.0;
                kept += if same_side == (geometry == Geometry::Cis) {
                    1
                } else {
                    -1
                };
            }
        }
        kept
    }
}

impl Assembly<'_> {
    /// How well the stated geometry of double bonds is drawn, if the atoms
    /// in `candidate` were put where it says and every other atom stays as
    /// placed: one up for each pair of neighbours across such a bond rightly
    /// cis or trans, one down for each wrongly. Pairs with an atom not yet
    /// placed are not counted.
    fn geometry_score(&self, candidate: &[(AtomId, Point)]) -> i32 {
        let at = |atom: AtomId| {
            candidate
                .iter()
                .find(|(a, _)| *a == atom)
                .map(|&(_, p)| p)
                .or(self.position[atom.index()])
        };
        let mut score = 0;
        for bond in self.mol.bonds() {
            if bond.stereo().is_none() {
                continue;
            }
            let (a, b) = bond.atoms();
            let (Some(pa), Some(pb)) = (at(a), at(b)) else {
                continue;
            };
            // Only bonds the candidate touches can change.
            let touched = |atom: AtomId| candidate.iter().any(|(c, _)| *c == atom);
            let id = self
                .mol
                .bond_between(a, b)
                .expect("a bond joins its own atoms");
            let axis = pb - pa;
            for (x, _) in self.mol.atom(a).neighbours().filter(|(n, _)| n.id() != b) {
                for (y, _) in self.mol.atom(b).neighbours().filter(|(n, _)| n.id() != a) {
                    if ![a, b, x.id(), y.id()].into_iter().any(touched) {
                        continue;
                    }
                    let (Some(px), Some(py), Some(geometry)) = (
                        at(x.id()),
                        at(y.id()),
                        self.mol.geometry(id, x.id(), y.id()),
                    ) else {
                        continue;
                    };
                    let same_side = axis.cross(px - pa) * axis.cross(py - pa) > 0.0;
                    score += if same_side == (geometry == Geometry::Cis) {
                        1
                    } else {
                        -1
                    };
                }
            }
        }
        score
    }
}

/// The gaps between `angles` around a point: where each starts, and how far
/// anticlockwise it runs to the next. A lone angle's gap is the whole way
/// round.
fn gaps(angles: &[f64]) -> Vec<(f64, f64)> {
    let mut sorted: Vec<f64> = angles.iter().map(|a| a.rem_euclid(TAU)).collect();
    sorted.sort_by(f64::total_cmp);
    sorted
        .iter()
        .enumerate()
        .map(|(i, &start)| match sorted.get(i + 1) {
            Some(next) => (start, next - start),
            None => (start, sorted[0] + TAU - start),
        })
        .collect()
}

/// The ways to give each of `count` branches its own one of `slots` slots.
/// Every way, for up to three branches; beyond that only the plain one, in
/// order, since nothing with so many neighbours has a geometry to keep.
fn choices(slots: usize, count: usize) -> Vec<Vec<usize>> {
    if count > 3 {
        return vec![(0..count).collect()];
    }
    let mut all: Vec<Vec<usize>> = vec![Vec::new()];
    for _ in 0..count {
        let mut longer = Vec::new();
        for chosen in &all {
            for slot in (0..slots).filter(|s| !chosen.contains(s)) {
                let mut next = chosen.clone();
                next.push(slot);
                longer.push(next);
            }
        }
        all = longer;
    }
    all
}

/// Turns each part to lie along the page, the way round it reads best, and
/// sets the parts side by side, left to right in the order given.
///
/// A part with a right way up, built out from a ring system drawn from a
/// template, is left the way it is.
fn arrange(mol: &Molecule, parts: &[Part], points: &mut [Point]) {
    for part in parts.iter().filter(|part| part.frame.is_none()) {
        level(&part.atoms, points);
    }
    // Wedges are chosen again once the layout is done, but the same bonds
    // whichever way round it is: a mirror image only swaps solid for hashed.
    let wedges = wedges::choose(mol, points);
    for part in parts.iter().filter(|part| part.frame.is_none()) {
        orient(mol, &part.atoms, &wedges, points);
    }
    let mut left = 0.0;
    for part in parts.iter().map(|part| &part.atoms) {
        let (low, high) = span(part.iter().map(|a| points[a.index()].x));
        let (bottom, top) = span(part.iter().map(|a| points[a.index()].y));
        let shift = Point::new(left - low, -(bottom + top) / 2.0);
        for atom in part {
            points[atom.index()] = points[atom.index()] + shift;
        }
        left += high - low + PART_GAP;
    }
}

/// The lowest and highest of `values`.
fn span(values: impl Iterator<Item = f64>) -> (f64, f64) {
    values.fold((f64::INFINITY, f64::NEG_INFINITY), |(low, high), v| {
        (low.min(v), high.max(v))
    })
}

/// Centres `part` on the origin and turns it to lie along the page: its
/// longest direction level, unless it is as long every way. Turned in steps
/// of 30°, which keeps the bonds of hexagons and zigzags at their usual
/// angles.
fn level(part: &[AtomId], points: &mut [Point]) {
    let middle = centroid(part.iter().map(|a| points[a.index()]));
    let (mut xx, mut yy, mut xy) = (0.0, 0.0, 0.0);
    for atom in part {
        let p = points[atom.index()] - middle;
        xx += p.x * p.x;
        yy += p.y * p.y;
        xy += p.x * p.y;
    }
    let spread = (xx - yy).hypot(2.0 * xy);
    let turn = if spread > 1e-6 * (xx + yy).max(1.0) {
        let long = 0.5 * (2.0 * xy).atan2(xx - yy);
        -(long / FRAC_PI_6).round() * FRAC_PI_6
    } else {
        0.0
    };
    debug_assert!(turn.abs() <= PI);
    for atom in part {
        points[atom.index()] = (points[atom.index()] - middle).rotated(turn);
    }
}

/// Picks which way round a levelled `part`, centred on the origin, is
/// drawn, from the four that keep it level: as it is, mirrored left to
/// right or top to bottom, or turned half round.
///
/// 1. More solid wedges than hashed ones: a mirror image swaps them, and
///    solid wedges are what a drawing is usually read by. A steroid comes
///    out with its β groups solid, as it is drawn by convention.
/// 2. Then its rings to the left and its chains to the right, the way a
///    molecule is usually read: cholesterol's rings, then its tail. Turning
///    half round keeps the wedges as they are.
/// 3. If that does not decide it, solid wedges pointing up and hashed ones
///    down, as β and α groups are drawn: testosterone's methyls stand up.
fn orient(mol: &Molecule, part: &[AtomId], wedges: &[(BondId, Wedge)], points: &mut [Point]) {
    let (mut solid, mut hashed) = (0, 0);
    for (_, wedge) in wedges {
        if part.contains(&wedge.narrow) {
            match wedge.style {
                WedgeStyle::Solid => solid += 1,
                WedgeStyle::Hashed => hashed += 1,
            }
        }
    }
    if hashed > solid {
        for atom in part {
            let p = points[atom.index()];
            points[atom.index()] = Point::new(-p.x, p.y);
        }
    }

    // The rings' middle, against the part's, which is the origin. Less
    // than a third of a bond off counts as balanced: biphenyl stays put.
    let rings = part.iter().filter(|a| mol.atom(**a).is_in_ring());
    let (count, sum) = rings.fold((0, 0.0), |(n, x), a| (n + 1, x + points[a.index()].x));
    let rings_at = if count > 0 && count < part.len() {
        sum / count as f64
    } else {
        0.0
    };
    let turn = if rings_at.abs() > 1.0 / 3.0 {
        rings_at > 0.0
    } else {
        // Balanced, as a steroid that is all rings is: solid wedges up and
        // hashed ones down, as β and α groups are drawn.
        let mut up = 0.0;
        for &(id, wedge) in wedges {
            if !part.contains(&wedge.narrow) {
                continue;
            }
            let wide = mol
                .bond(id)
                .other(wedge.narrow)
                .expect("a wedge is on its own bond");
            let rise = (points[wide.index()].y - points[wedge.narrow.index()].y).signum();
            up += match wedge.style {
                WedgeStyle::Solid => rise,
                WedgeStyle::Hashed => -rise,
            };
        }
        up < 0.0
    };
    if turn {
        for atom in part {
            points[atom.index()] = points[atom.index()] * -1.0;
        }
    }
}

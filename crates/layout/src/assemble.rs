//! Assembly of the whole molecule.
//!
//! Ring systems and chain atoms are placed outwards from a starting
//! point. Each connected component is then rotated so that its longest
//! axis is horizontal, and mirrored or rotated by 180° into its preferred
//! orientation.

use std::collections::VecDeque;
use std::f64::consts::{FRAC_PI_6, PI, TAU};

use mm_core::{AtomId, AtomMap, BondId, BondOrder, Molecule, RingSystemId, RingSystemMap};

use crate::faults::{geometry_tally, is_linear};
use crate::point::{Point, Transform, centroid, crowding, move_atoms};
use crate::quality::{LENGTH_TOLERANCE, Quality};
use crate::rings::{self, SystemLayout};
use crate::untangle;
use crate::wedges::{self, Wedge, WedgeStyle};

/// The gap between connected components placed side by side, in bond
/// lengths.
const PART_GAP: f64 = 1.5;

/// A substituent of a placed atom that is not yet placed.
#[derive(Clone, Copy)]
enum Branch {
    /// A neighbour across an acyclic bond.
    Atom(AtomId),
    /// A ring system that contains the atom, by id. The atom is a spiro
    /// centre, and another of its ring systems is already placed.
    Spiro(RingSystemId),
}

struct Assembly<'m> {
    mol: &'m Molecule,
    /// The separate layout of each ring system, in the order of
    /// [`Molecule::ring_systems`].
    layouts: &'m RingSystemMap<SystemLayout<'m>>,
    /// The index of the drawing used for each ring system.
    choice: &'m RingSystemMap<usize>,
    system_placed: RingSystemMap<bool>,
    position: AtomMap<Option<Point>>,
    /// The positions assigned so far in the component that is being
    /// placed.
    placed: Vec<Point>,
}

/// A connected component of the molecule.
struct Part {
    atoms: Vec<AtomId>,
    /// The ring system that placement started from, if that system has a
    /// fixed orientation. The component is then rotated to show the
    /// system in that orientation, and its longest axis is not made
    /// horizontal.
    frame: Option<RingSystemId>,
}

pub(crate) fn assemble(mol: &Molecule) -> AtomMap<Point> {
    let layouts: RingSystemMap<SystemLayout> = mol
        .ring_systems()
        .iter()
        .map(|system| rings::layout_system(mol, system))
        .collect();

    // If a ring system has more than one drawing, try each drawing with
    // the rest of the molecule laid out around it. Do this for one system at
    // a time, and keep the layout with the fewest faults.
    let mut choice = RingSystemMap::new(mol, 0);
    let mut best = attempt(mol, &layouts, &choice);
    if layouts.values().iter().any(|l| l.drawings.len() > 1) {
        let mut best_score = score(mol, &best);
        for system in layouts.ids() {
            for drawing in 1..layouts[system].drawings.len() {
                let mut trial = choice.clone();
                trial[system] = drawing;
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

/// Returns a score for a finished layout, used to select between the
/// drawings of its ring systems. A lower score is better.
///
/// The score compares, in order:
///
/// 1. The weighted sum of the faults. A crossing or incorrectly drawn
///    stereochemistry has weight 20. A close pair of atoms, an atom on a
///    bond or a hidden atom has weight 6. An uneven bond has weight 1, so
///    a crossing or incorrect stereochemistry outweighs many uneven bonds
///    in a cage.
/// 2. The number of double and triple bonds that are drawn short. The
///    short bonds of a cage are the ones at the back, and a multiple bond
///    is clearest at the front.
/// 3. Whether the layout has more hashed wedges than solid wedges.
fn score(mol: &Molecule, points: &AtomMap<Point>) -> (usize, usize, bool) {
    let wedges = wedges::choose(mol, points);
    let q = Quality::measure(mol, points, &wedges);
    let faults = 20 * (q.crossings + q.wrong_geometry + q.wrong_chirality)
        + 6 * (q.close_atoms + q.atoms_on_bonds + q.hidden_atoms)
        + q.uneven_bonds;
    let short_multiples = mol
        .bonds()
        .filter(|bond| bond.order() != BondOrder::Single)
        .filter(|bond| {
            let (a, b) = bond.atoms();
            let length = points[a].distance(points[b]);
            length < crate::BOND_LENGTH * (1.0 - LENGTH_TOLERANCE)
        })
        .count();
    let hashed = wedges
        .iter()
        .filter(|(_, w)| w.style == WedgeStyle::Hashed)
        .count();
    (faults, short_multiples, 2 * hashed > wedges.len())
}

/// Lays out the molecule with drawing `choice[i]` of ring system `i`.
fn attempt(
    mol: &Molecule,
    layouts: &RingSystemMap<SystemLayout>,
    choice: &RingSystemMap<usize>,
) -> AtomMap<Point> {
    let mut assembly = Assembly {
        mol,
        layouts,
        choice,
        system_placed: RingSystemMap::new(mol, false),
        position: AtomMap::new(mol, None),
        placed: Vec::new(),
    };

    let mut parts = Vec::new();
    for atom in mol.atoms() {
        if assembly.position[atom.id()].is_none() {
            parts.push(assembly.place_part(atom.id()));
        }
    }
    let mut points: AtomMap<Point> = assembly
        .position
        .values()
        .iter()
        .map(|p| p.expect("every atom is in some part"))
        .collect();
    for part in &parts {
        untangle::untangle(mol, &part.atoms, &mut points);
        if let Some(system) = part.frame {
            set_upright(
                layouts[system].frame.atoms(),
                assembly.drawing(system),
                &part.atoms,
                &mut points,
            );
        }
    }
    arrange(mol, &parts, &mut points);
    points
}

/// Rotates `part`, and mirrors it if necessary, so that the ring system
/// with atoms `atoms` has the orientation of `local`.
///
/// `local` holds the template position of each atom of `atoms`, in the
/// same order. This step is necessary because untangling can rotate or
/// reflect the ring system.
fn set_upright(atoms: &[AtomId], local: &[Point], part: &[AtomId], points: &mut AtomMap<Point>) {
    let now_middle = centroid(atoms.iter().map(|a| points[*a]));
    let then_middle = centroid(local.iter().copied());
    // Finds the rotation that best moves each atom from its current position
    // to its template position, with or without a reflection first. Also
    // returns the total remaining distance.
    let fit = |mirror: bool| {
        let mut about = Transform {
            from: now_middle,
            mirror,
            turn: 0.0,
            to: Point::default(),
        };
        let (mut sin, mut cos) = (0.0, 0.0);
        for (atom, &then) in atoms.iter().zip(local) {
            let now = points[*atom] - now_middle;
            let now = if mirror { now.mirrored() } else { now };
            let then = then - then_middle;
            sin += now.cross(then);
            cos += now.dot(then);
        }
        about.turn = sin.atan2(cos);
        let off: f64 = atoms
            .iter()
            .zip(local)
            .map(|(atom, &then)| about.apply(points[*atom]).distance(then - then_middle))
            .sum();
        (off, about)
    };
    let ((off_plain, plain), (off_mirrored, mirrored)) = (fit(false), fit(true));
    let about = if off_mirrored < off_plain {
        mirrored
    } else {
        plain
    };
    let upright = Transform {
        to: then_middle,
        ..about
    };
    move_atoms(part, points, |p| upright.apply(p));
}

impl Assembly<'_> {
    /// Returns the drawing selected for ring system `system`: one point
    /// for each of its atoms, indexed by atom number in its frame.
    fn drawing(&self, system: RingSystemId) -> &[Point] {
        &self.layouts[system].drawings[self.choice[system]]
    }

    /// Places the connected component of the molecule that contains
    /// `seed`, and returns it.
    fn place_part(&mut self, seed: AtomId) -> Part {
        self.placed.clear();

        // The atoms of the part, nearest to `seed` first.
        let mut members = vec![seed];
        let mut seen = AtomMap::new(self.mol, false);
        seen[seed] = true;
        let mut next = 0;
        while next < members.len() {
            for neighbour in self.mol.atom(members[next]).neighbours() {
                if !seen[neighbour.id()] {
                    seen[neighbour.id()] = true;
                    members.push(neighbour.id());
                }
            }
            next += 1;
        }

        let mut queue = VecDeque::new();
        let largest = members
            .iter()
            .flat_map(|&atom| self.mol.atom(atom).ring_systems().map(|system| system.id()))
            .max_by_key(|&i| (self.layouts[i].frame.len(), std::cmp::Reverse(i)));
        let frame = largest.filter(|&system| self.layouts[system].from_template);
        match largest {
            // Start from the largest ring system, in its current orientation.
            Some(system) => {
                let anchor = self.layouts[system].frame.atoms()[0];
                let at = self.drawing(system)[0];
                self.place_system(system, anchor, at, None, &mut queue);
            }
            // If there are no rings, start from the atom furthest from `seed`.
            // That atom is one end of the longest chain.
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
        self.position[atom] = Some(at);
        self.placed.push(at);
    }

    /// Places every substituent of `atom` that is not yet placed.
    fn grow(&mut self, atom: AtomId, queue: &mut VecDeque<AtomId>) {
        let here = self.position[atom].expect("only placed atoms are grown from");

        let mut branches: Vec<Branch> = self
            .mol
            .atom(atom)
            .ring_systems()
            .map(|system| system.id())
            .filter(|&system| !self.system_placed[system])
            .map(Branch::Spiro)
            .collect();
        let mut taken = Vec::new();
        for (bond, neighbour) in self.mol.atom(atom).bonds() {
            match self.position[neighbour.id()] {
                Some(at) => taken.push((at - here).angle()),
                // The far end of a ring bond is placed with its ring system.
                None if !bond.is_in_ring() => {
                    branches.push(Branch::Atom(neighbour.id()));
                }
                None => {}
            }
        }
        if branches.is_empty() {
            return;
        }

        // The possible directions. If several gaps around the atom have
        // about the same width, as at a ring fusion, try each of them,
        // because one gap can be the inside of a ring.
        let count = branches.len();
        let options: Vec<Vec<f64>> = if taken.is_empty() {
            vec![(0..count).map(|i| TAU * i as f64 / count as f64).collect()]
        } else if taken.len() == 1 && count == 1 && !is_linear(self.mol, atom) {
            // A chain turns 120° to one side or the other.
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

        // Assign branches to directions. Prefer the assignment that gives the
        // most double bonds their stated geometry, then the least crowded one.
        let mut best: Option<(i32, f64, Vec<f64>)> = None;
        let own_bonds: Vec<BondId> = self
            .mol
            .atom(atom)
            .bonds()
            .map(|(bond, _)| bond.id())
            .collect();
        for slots in &options {
            for choice in choices(slots.len(), count) {
                let mut crowd = 0.0;
                let mut put: Vec<(AtomId, Point)> = Vec::new();
                for (branch, &slot) in branches.iter().zip(&choice) {
                    let at = here + Point::unit(slots[slot]);
                    if let Branch::Atom(to) = *branch {
                        put.push((to, at));
                    }
                    crowd += crowding(at, self.placed.iter().copied());
                }
                let stereo = self.geometry_kept(own_bonds.iter().copied(), |atom| {
                    put.iter().find(|(a, _)| *a == atom).map(|&(_, p)| p)
                });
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
                    match self.mol.atom(to).ring_systems().next() {
                        Some(system) => self.place_system(system.id(), to, at, Some(angle), queue),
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

    /// Places a whole ring system with its atom `anchor` at `at`.
    ///
    /// If `inward` is `Some`, the ring neighbours of the anchor lie in
    /// direction `inward` from it. Of the two mirror-image placements
    /// about that direction, this uses the one that keeps more of the
    /// specified cis/trans geometry and, if they are equal, the one that
    /// is less crowded. If `inward` is `None`, the system keeps the
    /// orientation of its drawing.
    fn place_system(
        &mut self,
        system: RingSystemId,
        anchor: AtomId,
        at: Point,
        inward: Option<f64>,
        queue: &mut VecDeque<AtomId>,
    ) {
        let frame = &self.layouts[system].frame;
        let local = self.drawing(system);
        let anchor_at = frame.number(anchor).expect("the anchor is of the system");
        let origin = local[anchor_at];
        // The position of each atom of the system, by number.
        let points: Vec<Point> = match inward {
            None => local.iter().map(|&p| at + (p - origin)).collect(),
            Some(inward) => {
                let beside = frame.beside(anchor).map(|i| local[i]);
                let body = (centroid(beside) - origin).angle();
                let place = |flip: bool| -> Vec<Point> {
                    local
                        .iter()
                        .map(|&p| {
                            let p = (p - origin).rotated(-body);
                            let p = if flip { Point::new(p.x, -p.y) } else { p };
                            at + p.rotated(inward)
                        })
                        .collect()
                };
                // Use the orientation that keeps more stated cis and trans
                // geometry, then the less crowded one.
                let kept = |points: &[Point]| {
                    let bonds = self.mol.bonds().map(|bond| bond.id());
                    self.geometry_kept(bonds, |atom| frame.number(atom).map(|i| points[i]))
                };
                let crowd = |points: &[Point]| -> f64 {
                    points
                        .iter()
                        .enumerate()
                        .filter(|&(i, _)| i != anchor_at)
                        .map(|(_, &p)| crowding(p, self.placed.iter().copied()))
                        .sum()
                };
                let (plain, flipped) = (place(false), place(true));
                let (kept_plain, kept_flipped) = (kept(&plain), kept(&flipped));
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
        for (&atom, point) in frame.atoms().iter().zip(points) {
            if self.position[atom].is_none() {
                self.put(atom, point);
            }
            queue.push_back(atom);
        }
    }

    /// Returns a score for how a placement draws the specified geometry
    /// of the double bonds in `bonds`.
    ///
    /// Each atom is at the position that `moved` returns or, if `moved`
    /// returns `None`, at its placed position. The score adds 1 for each
    /// pair of atoms across such a bond that is drawn with the specified
    /// geometry, and subtracts 1 for each pair drawn with the opposite
    /// geometry. Pairs with an atom that is not yet placed do not count.
    fn geometry_kept(
        &self,
        bonds: impl IntoIterator<Item = BondId>,
        moved: impl Fn(AtomId) -> Option<Point>,
    ) -> i32 {
        let (right, wrong) =
            geometry_tally(self.mol, bonds, |atom| moved(atom).or(self.position[atom]));
        right as i32 - wrong as i32
    }
}

/// Returns the gaps between `angles` around a point.
///
/// Each gap is its start angle and its width anticlockwise to the next
/// angle, both in radians. For a single angle, the gap is the full turn.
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

/// Returns the assignments of `count` branches to distinct slots out of
/// `slots` slots.
///
/// For up to three branches, returns every assignment. For more than
/// three, returns only the assignment in order, because an atom with that
/// many neighbours has no cis/trans geometry to preserve.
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

/// Orients each component and places the components side by side, from
/// left to right in the order given.
///
/// Each component is rotated so that its longest axis is horizontal
/// ([`level`]) and then put into its preferred orientation ([`orient`]).
/// A component with a fixed orientation, which is one built out from a
/// ring system drawn from a template, is not changed.
fn arrange(mol: &Molecule, parts: &[Part], points: &mut AtomMap<Point>) {
    for part in parts.iter().filter(|part| part.frame.is_none()) {
        level(&part.atoms, points);
    }
    // The wedges are chosen again after the layout is complete. A mirror
    // image only swaps solid and hashed, so the wedged bonds are the same.
    let wedges = wedges::choose(mol, points);
    for part in parts.iter().filter(|part| part.frame.is_none()) {
        orient(mol, &part.atoms, &wedges, points);
    }
    let mut left = 0.0;
    for part in parts.iter().map(|part| &part.atoms) {
        let (low, high) = span(part.iter().map(|a| points[*a].x));
        let (bottom, top) = span(part.iter().map(|a| points[*a].y));
        let shift = Point::new(left - low, -(bottom + top) / 2.0);
        move_atoms(part, points, |p| p + shift);
        left += high - low + PART_GAP;
    }
}

/// Returns the minimum and maximum of `values`.
fn span(values: impl Iterator<Item = f64>) -> (f64, f64) {
    values.fold((f64::INFINITY, f64::NEG_INFINITY), |(low, high), v| {
        (low.min(v), high.max(v))
    })
}

/// Moves the centroid of `part` to the origin and rotates `part` so that
/// its longest principal axis is horizontal.
///
/// If the extent of the component is the same in every direction, the
/// component is not rotated. The rotation is rounded to a multiple of
/// 30°, which keeps the bonds of hexagons and zigzag chains at their
/// usual angles.
fn level(part: &[AtomId], points: &mut AtomMap<Point>) {
    let middle = centroid(part.iter().map(|a| points[*a]));
    let (mut xx, mut yy, mut xy) = (0.0, 0.0, 0.0);
    for atom in part {
        let p = points[*atom] - middle;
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
    let level = Transform {
        from: middle,
        mirror: false,
        turn,
        to: Point::default(),
    };
    move_atoms(part, points, |p| level.apply(p));
}

/// Selects the orientation of `part`, which [`level`] has already centred
/// on the origin and made horizontal.
///
/// The four candidates keep the longest axis horizontal: unchanged,
/// reflected in the y axis, reflected in the x axis, or rotated by 180°.
/// The rules, in order of priority:
///
/// 1. At least as many solid wedges as hashed wedges. A reflection
///    exchanges solid and hashed wedges, and solid wedges are easier to
///    read. For example, a steroid gets solid wedges on its β groups,
///    which is the convention.
/// 2. Rings on the left and chains on the right, which is the usual
///    reading order: for example, the rings of cholesterol and then its
///    side chain. This rule uses a 180° rotation, which does not change
///    the wedges.
/// 3. If rule 2 does not decide, solid wedges point up and hashed wedges
///    point down, which is how β and α groups are drawn. For example, the
///    methyl groups of testosterone point up.
fn orient(
    mol: &Molecule,
    part: &[AtomId],
    wedges: &[(BondId, Wedge)],
    points: &mut AtomMap<Point>,
) {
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
        move_atoms(part, points, Point::mirrored);
    }

    // Find the mean x of the ring atoms. The part is centred on the origin.
    // If the rings are less than a third of a bond off centre, the part is
    // not rotated. For example, biphenyl keeps its orientation.
    let rings = part.iter().filter(|a| mol.atom(**a).is_in_ring());
    let (count, sum) = rings.fold((0, 0.0), |(n, x), a| (n + 1, x + points[*a].x));
    let rings_at = if count > 0 && count < part.len() {
        sum / count as f64
    } else {
        0.0
    };
    let turn = if rings_at.abs() > 1.0 / 3.0 {
        rings_at > 0.0
    } else {
        // If the rings are near the centre, as in a steroid with no side
        // chain, point solid wedges up and hashed wedges down, as β and α
        // groups are drawn.
        let mut up = 0.0;
        for &(id, wedge) in wedges {
            if !part.contains(&wedge.narrow) {
                continue;
            }
            let wide = mol
                .bond(id)
                .other(wedge.narrow)
                .expect("a wedge is on its own bond");
            let rise = (points[wide].y - points[wedge.narrow].y).signum();
            up += match wedge.style {
                WedgeStyle::Solid => rise,
                WedgeStyle::Hashed => -rise,
            };
        }
        up < 0.0
    };
    if turn {
        move_atoms(part, points, |p| -p);
    }
}

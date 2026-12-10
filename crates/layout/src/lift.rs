//! A first guess at 3D positions, made from a 2D layout:
//! [`Layout::to_3d_guess`].

use std::collections::VecDeque;

use mm_core::{AtomId, AtomMap, BondRef, Molecule, RingSystemMap};
use mm_space::{
    Conformer, ConformerError, Grid, Point3, Positions, StereoMismatch, bond_length,
    chirality_volume,
};

use crate::{Layout, Point};

/// The length in ångströms that one unit of the layout becomes for the
/// first atom of each connected component. The position of that atom
/// fixes the position of the component. The bonds of the component get
/// their own lengths ([`bond_length`]).
const SCALE: f64 = 1.5;

/// The distance in ångströms that the wide end of a wedge bond moves out
/// of the plane, towards the viewer for a solid wedge and away from the
/// viewer for a hashed wedge.
const WEDGE_DEPTH: f64 = 1.0;

/// The distance in ångströms that the narrow end of a wedge bond, the
/// tetrahedral centre, moves out of the plane in the opposite direction.
/// If the centre has an implicit hydrogen and its three other neighbours
/// are drawn about 120° apart, the centre is otherwise almost flat, and
/// the position of the hydrogen is not defined. This displacement makes
/// the centre pyramidal, with the hydrogen on the side opposite the
/// wedge.
const CENTRE_DEPTH: f64 = 0.4;

/// The distance in ångströms that each atom moves out of the plane,
/// independent of stereochemistry. The direction alternates between up
/// and down along each path of bonds. A molecule that is exactly flat is
/// a saddle point of the energy for a ring that is not flat, such as
/// cyclohexane. The displacements let minimisation leave the saddle
/// point. In a ring with an even number of atoms they alternate, which is
/// the pattern of a chair, so a six-membered ring becomes a chair and not
/// a twist-boat.
const PUCKER: f64 = 0.25;

/// The distance in ångströms that each neighbour of a spiro atom in its
/// second ring system moves out of the plane. One neighbour moves up and
/// the other moves down. In the layout, the four bonds of a spiro atom
/// are in one plane, which is the geometry of a square-planar atom. A
/// tetrahedral spiro atom has its two rings in perpendicular planes. The
/// displacement turns the second ring towards that geometry, so that
/// minimisation does not start from the planar saddle point.
const SPIRO_TWIST: f64 = 1.0;

/// The smallest distance in ångströms between two atoms that are more
/// than two bonds apart. Two such atoms that are closer after the
/// displacements above move apart along z. Atoms three bonds apart in a
/// chain are at least 2.5 Å apart, so the step does not move them.
const SEPARATION: f64 = 2.2;

/// The largest number of times that the separation step runs. A move can
/// bring an atom near a third atom, so one pass is not always sufficient.
const SEPARATION_PASSES: usize = 4;

/// The smallest magnitude of the chirality volume
/// ([`chirality_volume`]) of a tetrahedral centre in the guess. The
/// stereochemistry check accepts a centre with a magnitude of 0.6 or
/// more, and a regular tetrahedron has 3.08. A centre near 0.6 can invert
/// in the first steps of energy minimisation, because the force field
/// has no term that keeps the configuration.
const MARGIN: f64 = 1.6;

/// The displacements along z, in ångströms, that the repair step tries
/// for each atom.
const REPAIR_STEPS: [f64; 4] = [0.5, -0.5, 1.0, -1.0];

impl Layout<'_> {
    /// Returns 3D positions for the atoms, made from this 2D layout. The
    /// positions are a rough start for energy minimisation, not a
    /// realistic conformation.
    ///
    /// The method keeps the directions of the bonds in the layout and
    /// changes their lengths:
    ///
    /// - A bond that is not in a ring gets its typical length
    ///   ([`bond_length`]).
    /// - Each ring system keeps its drawn shape. The method scales it so
    ///   that the mean length of its bonds is the mean of their typical
    ///   lengths. A benzene ring gets bonds of 1.39 Å and a cyclohexane
    ///   ring bonds of 1.53 Å.
    ///
    /// The atoms then move out of the plane:
    ///
    /// - The wide end of each wedge bond moves towards the viewer
    ///   (positive z) for a solid wedge, and away for a hashed wedge. The
    ///   narrow end, the centre, moves a shorter distance in the opposite
    ///   direction.
    /// - Each atom moves a small distance along z. The direction
    ///   alternates between up and down along each path of bonds, so that
    ///   minimisation can make a ring that is not flat. A six-membered
    ///   ring starts as a flattened chair. The in-plane bond lengths
    ///   include this displacement, so that a bond that is not in a ring
    ///   has its typical length in 3D.
    /// - At a spiro atom, the second ring turns out of the plane of the
    ///   first ring, so that the spiro atom is not square-planar.
    ///
    /// The method then checks the positions against the stereochemistry
    /// of the molecule. A tetrahedral centre must also be far enough from
    /// flat that minimisation does not invert it. If a centre or a double
    /// bond does not agree, or a centre is too flat, the method moves the
    /// atoms near it along z, one at a time. It keeps each move that
    /// decreases the number of disagreements, or that keeps that number
    /// and decreases the number of centres that are too flat. It stops
    /// when no move gives a decrease.
    ///
    /// Next, two atoms more than two bonds apart that are closer than
    /// 2.2 Å move apart along z. This separates atoms that the layout draws
    /// close together, such as the atoms of a cage or of two crowded
    /// substituents. A move that makes the agreement with the
    /// stereochemistry worse is not made. The method then repeats the
    /// check and the repair. The result is deterministic.
    ///
    /// A cage, such as cubane, has stretched bonds in 2D. Its guess is
    /// poor, and minimisation can give a structure with the wrong shape.
    ///
    /// ```
    /// use mm_space::Conformer;
    ///
    /// let alanine = mm_parse::smiles::parse("C[C@H](N)C(=O)O").unwrap().into_molecule();
    /// let positions = mm_layout::layout(&alanine).to_3d_guess().unwrap();
    /// assert!(Conformer::new(&alanine, &positions).is_ok());
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`StereoMismatch`] if no positions that the method tries
    /// agree with the stereochemistry of the molecule. The error lists the
    /// centres and double bonds that disagree at the best positions.
    pub fn to_3d_guess(&self) -> Result<Positions, StereoMismatch> {
        let molecule = self.molecule();
        let mut depth = pucker(molecule);
        let flat = self.planar(&depth);
        for (bond, wedge) in self.wedges() {
            let wide = molecule
                .bond(bond)
                .other(wedge.narrow)
                .expect("the narrow end of a wedge is an atom of its bond");
            depth[wide] += WEDGE_DEPTH * wedge.style.depth();
            depth[wedge.narrow] -= CENTRE_DEPTH * wedge.style.depth();
        }
        twist_spiro_atoms(molecule, &mut depth);
        // Repair first, so that separation starts from positions that agree
        // with the stereochemistry and keeps that agreement.
        let depth = repair(molecule, &flat, depth).0;
        let depth = separate(molecule, &flat, depth);
        repair(molecule, &flat, depth).1.result
    }

    /// Returns the x and y coordinates of each atom in ångströms: the
    /// layout with the bond lengths changed as
    /// [`to_3d_guess`](Self::to_3d_guess) describes. `pucker` is the
    /// displacement of each atom along z that the in-plane length of a
    /// bond allows for.
    ///
    /// A search from the first atom of each connected component places
    /// the atoms. It places a ring system as one unit when it reaches the
    /// first atom of the system, and the far atom of a bond that is not in
    /// a ring when it reaches the near atom. A bond that is not in a ring
    /// is never part of a cycle, so each atom is placed once.
    fn planar(&self, pucker: &AtomMap<f64>) -> AtomMap<Point> {
        let molecule = self.molecule();
        let in_plane = |bond: BondRef<'_>| {
            let (a, b) = bond.atoms();
            let rise = pucker[a] - pucker[b];
            (bond_length(bond).powi(2) - rise.powi(2)).max(0.0).sqrt()
        };
        let scales: RingSystemMap<f64> = molecule
            .ring_systems()
            .iter()
            .map(|system| {
                let (typical, drawn) = system
                    .bonds()
                    .iter()
                    .map(|&id| {
                        let bond = molecule.bond(id);
                        let (a, b) = bond.atoms();
                        (in_plane(bond), self.position(a).distance(self.position(b)))
                    })
                    .fold((0.0, 0.0), |(t, d), (bond_t, bond_d)| {
                        (t + bond_t, d + bond_d)
                    });
                // A layout with all atoms of a system at one point is not
                // possible from `layout`, but `Layout::new` accepts it.
                if drawn > 0.0 { typical / drawn } else { SCALE }
            })
            .collect();

        let mut placed: AtomMap<Option<Point>> = AtomMap::new(molecule, None);
        let mut done: RingSystemMap<bool> = RingSystemMap::new(molecule, false);
        for root in molecule.atoms() {
            if placed[root.id()].is_some() {
                continue;
            }
            placed[root.id()] = Some(self.position(root.id()) * SCALE);
            let mut queue = VecDeque::from([root.id()]);
            while let Some(atom) = queue.pop_front() {
                let at = placed[atom].expect("an atom in the queue has a position");
                let drawn = self.position(atom);
                for system in molecule.atom(atom).ring_systems() {
                    if std::mem::replace(&mut done[system.id()], true) {
                        continue;
                    }
                    let scale = scales[system.id()];
                    for &member in system.atoms() {
                        if placed[member].is_none() {
                            placed[member] = Some(at + (self.position(member) - drawn) * scale);
                            queue.push_back(member);
                        }
                    }
                }
                for (bond, other) in molecule.atom(atom).bonds() {
                    if bond.is_in_ring() || placed[other.id()].is_some() {
                        continue;
                    }
                    let direction = unit(self.position(other.id()) - drawn);
                    placed[other.id()] = Some(at + direction * in_plane(bond));
                    queue.push_back(other.id());
                }
            }
        }
        placed
            .values()
            .iter()
            .map(|point| point.expect("the search reaches every atom"))
            .collect()
    }
}

/// Moves the atoms of the positions with x and y from `flat` and z from
/// `depth` along z, one at a time, to improve the score of their
/// [`Assessment`]. It keeps the best move of the atoms near each centre or
/// double bond that has a fault, and stops when no move improves the
/// score. Returns the final depths and their assessment.
fn repair(
    molecule: &Molecule,
    flat: &AtomMap<Point>,
    mut depth: AtomMap<f64>,
) -> (AtomMap<f64>, Assessment) {
    let mut best = assess(molecule, flat, &depth);
    // Each accepted move decreases the score. The score is a pair of
    // counts that are bounded by the number of centres and double bonds,
    // so the loop ends.
    while best.score() > (0, 0) {
        let moves = best
            .atoms_to_move(molecule)
            .flat_map(|atom| REPAIR_STEPS.iter().map(move |&step| (atom, step)));
        let improved = moves
            .map(|(atom, step)| {
                let mut moved = depth.clone();
                moved[atom] += step;
                let assessment = assess(molecule, flat, &moved);
                (moved, assessment)
            })
            .min_by_key(|(_, assessment)| assessment.score());
        match improved {
            Some((moved, assessment)) if assessment.score() < best.score() => {
                depth = moved;
                best = assessment;
            }
            _ => break,
        }
    }
    (depth, best)
}

/// Moves the neighbours of each spiro atom along z by [`SPIRO_TWIST`].
/// A spiro atom is in two or more ring systems. The function keeps the
/// first ring system of the atom in the plane. In each other system, the
/// neighbour of the spiro atom with the lower id moves up and the other
/// neighbour moves down.
fn twist_spiro_atoms(molecule: &Molecule, depth: &mut AtomMap<f64>) {
    for atom in molecule.atoms() {
        for system in atom.ring_systems().skip(1) {
            let ring_neighbours = atom
                .neighbours()
                .filter(|n| system.atoms().binary_search(&n.id()).is_ok());
            for (neighbour, sign) in ring_neighbours.zip([1.0, -1.0]) {
                depth[neighbour.id()] += sign * SPIRO_TWIST;
            }
        }
    }
}

/// Returns `vector` scaled to unit length, or the unit vector along x if
/// `vector` has no length.
fn unit(vector: Point) -> Point {
    let length = vector.length();
    if length > 1e-9 {
        vector * (1.0 / length)
    } else {
        Point::new(1.0, 0.0)
    }
}

/// Returns the positions with x and y from `flat` and z from `depth`.
fn positions(flat: &AtomMap<Point>, depth: &AtomMap<f64>) -> Positions {
    let points = flat
        .values()
        .iter()
        .zip(depth.values())
        .map(|(point, &z)| Point3::new(point.x, point.y, z));
    Positions::from_points(points).expect("the layout and the depths are finite")
}

/// Moves apart along z each two atoms that are closer than
/// [`SEPARATION`] and more than two bonds apart, and returns the new
/// depths.
///
/// The function tries these moves in order and keeps the first one that
/// does not make the score of the [`Assessment`] worse:
///
/// 1. The higher atom moves up and the other atom moves down, each by
///    half of the missing distance. If the two are at the same height,
///    the atom with the lower id is the higher atom.
/// 2. The opposite: the higher atom moves down and the other atom up.
/// 3. One atom moves the full distance and the other atom does not move.
///    This is necessary when one of the atoms is a stereocentre or holds
///    a wedge, and a move of that atom changes its configuration.
///
/// If every move makes the score worse, the two atoms do not move.
fn separate(molecule: &Molecule, flat: &AtomMap<Point>, mut depth: AtomMap<f64>) -> AtomMap<f64> {
    let score = |depth: &AtomMap<f64>| assess(molecule, flat, depth).score();
    let mut current = score(&depth);
    for _ in 0..SEPARATION_PASSES {
        let close: Vec<(AtomId, AtomId)> = Grid::new(&positions(flat, &depth))
            .pairs_within(SEPARATION)
            .into_iter()
            .map(|(a, b, _)| (a, b))
            .filter(|&(a, b)| !within_two_bonds(molecule, a, b))
            .collect();
        if close.is_empty() {
            break;
        }
        for (a, b) in close {
            let across = flat[a].distance(flat[b]);
            let gap = (SEPARATION.powi(2) - across.powi(2)).max(0.0).sqrt();
            let (upper, lower) = if depth[a] >= depth[b] { (a, b) } else { (b, a) };
            let missing = gap - (depth[upper] - depth[lower]);
            if missing <= 0.0 {
                continue;
            }
            // The distance that the opposite orientation must close.
            let reversed = gap + (depth[upper] - depth[lower]);
            let moves = [
                (missing / 2.0, -missing / 2.0),
                (-reversed / 2.0, reversed / 2.0),
                (missing, 0.0),
                (0.0, -missing),
                (-reversed, 0.0),
                (0.0, reversed),
            ];
            let accepted = moves.into_iter().find_map(|(up, down)| {
                let mut moved = depth.clone();
                moved[upper] += up;
                moved[lower] += down;
                let after = score(&moved);
                (after <= current).then_some((moved, after))
            });
            if let Some((moved, after)) = accepted {
                depth = moved;
                current = after;
            }
        }
    }
    depth
}

/// Returns whether `a` and `b` are the same atom, bonded, or bonded to a
/// common neighbour.
fn within_two_bonds(molecule: &Molecule, a: AtomId, b: AtomId) -> bool {
    a == b
        || molecule
            .atom(a)
            .neighbours()
            .any(|n| n.id() == b || n.neighbours().any(|m| m.id() == b))
}

/// The result of a check of some positions against the stereochemistry of
/// a molecule.
struct Assessment {
    /// The positions, or the centres and double bonds that disagree.
    result: Result<Positions, StereoMismatch>,
    /// The tetrahedral centres whose chirality volume is less than
    /// [`MARGIN`].
    flat_centres: Vec<AtomId>,
}

impl Assessment {
    /// Returns the score of the positions: the number of centres and
    /// double bonds that disagree, then the number of centres that are
    /// too flat. A lower score is better.
    fn score(&self) -> (usize, usize) {
        let disagreements = self
            .result
            .as_ref()
            .err()
            .map_or(0, |mismatch| mismatch.centres.len() + mismatch.bonds.len());
        (disagreements, self.flat_centres.len())
    }

    /// Returns the atoms that the repair step can move to improve the
    /// score: each centre that disagrees or is too flat and its
    /// neighbours, and the two atoms of each double bond that disagrees
    /// and their neighbours. An atom can occur more than once.
    fn atoms_to_move<'m>(&self, molecule: &'m Molecule) -> impl Iterator<Item = AtomId> + 'm {
        let (centres, bonds) = match &self.result {
            Ok(_) => (Vec::new(), Vec::new()),
            Err(mismatch) => (
                mismatch.centres.iter().map(|&(centre, _)| centre).collect(),
                mismatch.bonds.iter().map(|&(bond, _)| bond).collect(),
            ),
        };
        let bond_atoms = bonds.into_iter().flat_map(|bond| {
            let (a, b) = molecule.bond(bond).atoms();
            [a, b]
        });
        let atoms: Vec<AtomId> = centres
            .into_iter()
            .chain(bond_atoms)
            .chain(self.flat_centres.iter().copied())
            .collect();
        atoms.into_iter().flat_map(move |atom| {
            std::iter::once(atom).chain(molecule.atom(atom).neighbours().map(|n| n.id()))
        })
    }
}

/// Checks the positions with x and y from `flat` and z from `depth`
/// against the stereochemistry of `molecule`.
fn assess(molecule: &Molecule, flat: &AtomMap<Point>, depth: &AtomMap<f64>) -> Assessment {
    let positions = positions(flat, depth);
    let flat_centres = molecule
        .stereocentres()
        .iter()
        .filter(|centre| {
            chirality_volume(&positions, centre.centre(), centre.neighbours())
                .is_some_and(|volume| volume.abs() < MARGIN)
        })
        .map(|centre| centre.centre())
        .collect();
    let result = match Conformer::new(molecule, &positions) {
        Ok(_) => Ok(positions),
        Err(ConformerError::Stereo(mismatch)) => Err(mismatch),
        Err(ConformerError::NotForThisMolecule(_)) => {
            unreachable!("the layout has one position for each atom")
        }
    };
    Assessment {
        result,
        flat_centres,
    }
}

/// Returns a displacement along z for each atom: `PUCKER` if the atom is
/// an even number of bonds from the first atom of its connected
/// component, and `-PUCKER` if it is an odd number. The search is
/// breadth-first, so the number is the shortest distance in bonds.
fn pucker(molecule: &Molecule) -> AtomMap<f64> {
    let mut depth: AtomMap<Option<f64>> = molecule.atoms().map(|_| None).collect();
    for root in molecule.atoms() {
        if depth[root.id()].is_some() {
            continue;
        }
        depth[root.id()] = Some(PUCKER);
        let mut queue = VecDeque::from([root.id()]);
        while let Some(atom) = queue.pop_front() {
            let next = -depth[atom].expect("an atom in the queue has a depth");
            for neighbour in molecule.atom(atom).neighbours() {
                if depth[neighbour.id()].is_none() {
                    depth[neighbour.id()] = Some(next);
                    queue.push_back(neighbour.id());
                }
            }
        }
    }
    depth
        .values()
        .iter()
        .map(|depth| depth.expect("the search reaches every atom"))
        .collect()
}

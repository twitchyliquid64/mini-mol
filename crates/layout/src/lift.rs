//! A first guess at 3D positions, made from a 2D layout:
//! [`Layout::to_3d_guess`].

use std::collections::VecDeque;

use mm_core::{AtomId, AtomMap, Molecule};
use mm_space::{Conformer, ConformerError, Point3, Positions, StereoMismatch};

use crate::Layout;

/// The length in ångströms that one unit of the layout becomes. A bond in
/// the layout is one unit long. 1.5 Å is between a single and a double
/// bond between two carbon atoms.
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

impl Layout<'_> {
    /// Returns 3D positions for the atoms, made from this 2D layout. The
    /// positions are a rough start for energy minimisation, not a
    /// realistic conformation.
    ///
    /// The method keeps x and y from the layout and scales them so that a
    /// bond is about 1.5 Å long. The wide end of each wedge bond moves out
    /// of the plane: towards the viewer (positive z) for a solid wedge,
    /// and away for a hashed wedge. The narrow end, the centre, moves a
    /// shorter distance in the opposite direction. Each atom also moves a
    /// small distance along z. The direction alternates between up and
    /// down along each path of bonds, so that minimisation can make a ring
    /// that is not flat. A six-membered ring starts as a flattened chair.
    /// The result is deterministic.
    ///
    /// The method then checks the positions against the stereochemistry
    /// of the molecule. If a tetrahedral centre or a double bond does not
    /// agree, the method moves the atoms near it along z, one at a time.
    /// It keeps each move that decreases the number of disagreements, and
    /// stops when no move decreases it.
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
        for (bond, wedge) in self.wedges() {
            let wide = molecule
                .bond(bond)
                .other(wedge.narrow)
                .expect("the narrow end of a wedge is an atom of its bond");
            depth[wide] += WEDGE_DEPTH * wedge.style.depth();
            depth[wedge.narrow] -= CENTRE_DEPTH * wedge.style.depth();
        }

        let mut best = self.check(&depth);
        // Each accepted move removes at least one disagreement, so the loop
        // runs at most once for each centre and double bond.
        while let Err(mismatch) = &best {
            let moves = near(molecule, mismatch)
                .flat_map(|atom| REPAIR_STEPS.iter().map(move |&step| (atom, step)));
            let improved = moves
                .map(|(atom, step)| {
                    let mut moved = depth.clone();
                    moved[atom] += step;
                    let result = self.check(&moved);
                    (moved, result)
                })
                .min_by_key(|(_, result)| disagreements(result));
            match improved {
                Some((moved, result)) if disagreements(&result) < disagreements(&best) => {
                    depth = moved;
                    best = result;
                }
                _ => break,
            }
        }
        best
    }

    /// Returns the positions of the layout, scaled, with the z coordinate
    /// of each atom from `depth`, if they agree with the stereochemistry of
    /// the molecule.
    fn check(&self, depth: &AtomMap<f64>) -> Result<Positions, StereoMismatch> {
        let points = self
            .iter()
            .map(|(id, point)| Point3::new(point.x * SCALE, point.y * SCALE, depth[id]));
        let positions =
            Positions::from_points(points).expect("the layout and the depths are finite");
        match Conformer::new(self.molecule(), &positions) {
            Ok(_) => Ok(positions),
            Err(ConformerError::Stereo(mismatch)) => Err(mismatch),
            Err(ConformerError::NotForThisMolecule(_)) => {
                unreachable!("the layout has one position for each atom")
            }
        }
    }
}

/// The displacements along z, in ångströms, that the repair step tries
/// for each atom.
const REPAIR_STEPS: [f64; 4] = [0.5, -0.5, 1.0, -1.0];

/// Returns the number of centres and double bonds that disagree.
fn disagreements(result: &Result<Positions, StereoMismatch>) -> usize {
    result
        .as_ref()
        .err()
        .map_or(0, |mismatch| mismatch.centres.len() + mismatch.bonds.len())
}

/// Returns the atoms that the repair step can move to correct `mismatch`:
/// each centre that disagrees and its neighbours, and the two atoms of
/// each double bond that disagrees and their neighbours. An atom can
/// occur more than once.
fn near<'m>(
    molecule: &'m Molecule,
    mismatch: &StereoMismatch,
) -> impl Iterator<Item = AtomId> + 'm {
    let centres = mismatch.centres.iter().map(|&(centre, _)| centre);
    let bonds = mismatch.bonds.iter().flat_map(|&(bond, _)| {
        let (a, b) = molecule.bond(bond).atoms();
        [a, b]
    });
    let atoms: Vec<AtomId> = centres.chain(bonds).collect();
    atoms.into_iter().flat_map(move |atom| {
        std::iter::once(atom).chain(molecule.atom(atom).neighbours().map(|n| n.id()))
    })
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

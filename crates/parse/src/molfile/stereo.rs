//! Stereochemistry from the coordinates and the wedge bonds of a Molfile.
//!
//! The reader looks for stereo only at the possible stereocentres and
//! double bonds of the molecule ([`CheckedMolecule::possible_stereo`]). In 2D and
//! 3D, it does not read a double bond whose stereo field is 3 (a crossed
//! bond), or a double bond with a wavy bond (stereo field 4) at one of its
//! ends. It does not read a centre at the narrow end of a wavy bond.
//!
//! - **3D.** [`perceive_stereo`] reads the other possible centres and
//!   double bonds from the coordinates.
//! - **2D.** A double bond gets its geometry from the 2D coordinates. A
//!   centre gets a configuration only if a solid or hashed wedge starts at
//!   it. The first atom of the bond line is the narrow end of the wedge. To
//!   read the centre, the reader puts each neighbour atom at unit distance
//!   from the centre in its drawn direction. It moves the neighbour at the
//!   wide end of each wedge one unit out of the plane (towards the viewer
//!   for a solid wedge), and reads the configuration of these directions.
//!   `mm_layout` uses the same model to choose its wedges, so the reader
//!   reads each wedge that `mm_layout` draws. A wedge does not change the
//!   directions that the reader uses for other centres.
//! - **No coordinates.** The molecule gets no stereo.
//!
//! Then the reader keeps a configuration only if it gives a different
//! stereoisomer when combined with the other configurations that the reader
//! found ([`CheckedMolecule::effective_stereo`]). For example, the two bridgeheads of
//! quinuclidine have a configuration in the coordinates, but no
//! stereoisomer. RDKit removes the same configurations.

use mm_core::Winding;
use mm_core::{AtomId, BondId, Hydrogens, Molecule, MoleculeBuilder, Neighbour, PossibleStereo};
use mm_space::{Point3, Positions, Vec3, perceive_stereo};

use super::{BondLine, BondMark, Coordinates, coordinates};

/// The molecule with the stereo that a file shows, and what the reader
/// found.
pub(super) struct Read {
    pub(super) molecule: Molecule,
    pub(super) coordinates: Coordinates,
    pub(super) unclear_centres: Vec<AtomId>,
    pub(super) unclear_bonds: Vec<BondId>,
}

/// Reads the stereo of a file with the atoms at `points` and with the
/// bond lines `bonds`. The atoms and bonds of `molecule` are in the order
/// of the file, and `molecule` has no stereo.
pub(super) fn read(molecule: Molecule, points: &[[f64; 3]], bonds: &[(usize, BondLine)]) -> Read {
    let lines: Vec<BondLine> = bonds.iter().map(|&(_, line)| line).collect();
    let possible = molecule
        .as_checked()
        .expect("the reader gives every atom a hydrogen count")
        .possible_stereo();
    let (centres, double_bonds) = readable(&molecule, &possible, &lines);
    let space = points.iter().any(|point| point[2] != 0.0);
    let flat = points
        .iter()
        .any(|point| point[0] != 0.0 || point[1] != 0.0);
    let (stated, mut unclear_centres, mut unclear_bonds) = match (space, flat) {
        (true, _) => {
            let positions = positions(points, |_| 0.0, true);
            let perceived = perceive_stereo(&molecule, &positions, centres, double_bonds)
                .expect("one position for each atom");
            (
                perceived.molecule,
                perceived.unclear_centres,
                perceived.unclear_bonds,
            )
        }
        (false, true) => drawn(&molecule, &centres, double_bonds, points, &lines),
        (false, false) => (molecule.clone(), Vec::new(), Vec::new()),
    };
    unclear_centres.sort();
    unclear_bonds.sort();
    let molecule = effective(&molecule, stated);
    let coordinates = coordinates(&molecule, points);
    Read {
        molecule,
        coordinates,
        unclear_centres,
        unclear_bonds,
    }
}

/// Returns the possible centres and double bonds that the file does not
/// mark as unknown with a wavy or crossed bond.
fn readable(
    molecule: &Molecule,
    possible: &PossibleStereo,
    lines: &[BondLine],
) -> (Vec<AtomId>, Vec<BondId>) {
    let ids: Vec<AtomId> = molecule.atoms().map(|atom| atom.id()).collect();
    let wavy_from = |atom: AtomId| {
        lines
            .iter()
            .any(|line| line.mark == BondMark::Either && ids[line.atoms.0] == atom)
    };
    let centres = possible
        .centres()
        .iter()
        .copied()
        .filter(|&centre| !wavy_from(centre))
        .collect();
    let bonds = possible
        .bonds()
        .iter()
        .copied()
        .filter(|&id| {
            let (a, b) = molecule.bond(id).atoms();
            let wavy_at_end = [a, b].into_iter().any(|end| {
                molecule.atom(end).bonds().any(|(single, _)| {
                    single.id() != id && lines[single.id().index()].mark == BondMark::Either
                })
            });
            lines[id.index()].mark != BondMark::Either && !wavy_at_end
        })
        .collect();
    (centres, bonds)
}

/// Returns `stated` with only the configurations that
/// [`CheckedMolecule::effective_stereo`](mm_core::CheckedMolecule::effective_stereo) keeps. `base` is the same molecule with
/// no stereo.
fn effective(base: &Molecule, stated: Molecule) -> Molecule {
    let kept = stated
        .as_checked()
        .expect("the reader gives every atom a hydrogen count")
        .effective_stereo();
    let stated_bonds = stated
        .bonds()
        .filter(|bond| bond.stereo().is_some())
        .count();
    if kept.centres().len() == stated.stereocentres().len() && kept.bonds().len() == stated_bonds {
        return stated;
    }
    let mut builder = MoleculeBuilder::new();
    builder.append(base, |atom| Some(*atom));
    for centre in stated.stereocentres() {
        if kept.centres().contains(&centre.centre()) {
            builder
                .set_tetrahedral(centre.centre(), centre.neighbours(), centre.winding())
                .expect("a configuration of the same molecule");
        }
    }
    for &id in kept.bonds() {
        let bond = stated.bond(id);
        let stereo = bond.stereo().expect("the kept bonds have a geometry");
        let (a, b) = bond.atoms();
        let (x, y) = stereo.references();
        builder
            .set_bond_stereo((a, x), (b, y), stereo.geometry())
            .expect("a configuration of the same molecule");
    }
    builder
        .build(Hydrogens::AsStated)
        .expect("a copy of a built molecule, with stereo that it had")
}

/// Returns positions for the atoms at `points`. If `keep_z` is false, the
/// z coordinate of each atom is `depth` of its index, and not the z of the
/// file.
fn positions(points: &[[f64; 3]], depth: impl Fn(usize) -> f64, keep_z: bool) -> Positions {
    Positions::from_points(
        points
            .iter()
            .enumerate()
            .map(|(index, &[x, y, z])| Point3::new(x, y, if keep_z { z } else { depth(index) })),
    )
    .expect("the coordinates of the file are finite, and so are the depths")
}

/// Reads the stereo of a 2D drawing at `centres` and `double_bonds`, as
/// the [module documentation](self) describes. Returns the molecule and
/// the unclear centres and bonds.
fn drawn(
    molecule: &Molecule,
    centres: &[AtomId],
    double_bonds: Vec<BondId>,
    points: &[[f64; 3]],
    lines: &[BondLine],
) -> (Molecule, Vec<AtomId>, Vec<BondId>) {
    let ids: Vec<AtomId> = molecule.atoms().map(|atom| atom.id()).collect();
    let flat = positions(points, |_| 0.0, false);
    let perceived =
        perceive_stereo(molecule, &flat, [], double_bonds).expect("one position for each atom");

    let mut builder = MoleculeBuilder::new();
    builder.append(&perceived.molecule, |atom| Some(*atom));
    let mut unclear_centres = Vec::new();
    for &centre in centres {
        // The wedges with their narrow end at this centre: the atom at the
        // wide end, and its depth for a bond of unit length.
        let wedges: Vec<(usize, f64)> = lines
            .iter()
            .filter(|line| ids[line.atoms.0] == centre)
            .filter_map(|line| match line.mark {
                BondMark::Up => Some((line.atoms.1, 1.0)),
                BondMark::Down => Some((line.atoms.1, -1.0)),
                BondMark::None | BondMark::Either => None,
            })
            .collect();
        if wedges.is_empty() {
            continue;
        }
        let depth = |atom: AtomId| {
            wedges
                .iter()
                .find(|&&(wide, _)| wide == atom.index())
                .map_or(0.0, |&(_, depth)| depth)
        };
        let winding = neighbours(&perceived.molecule, centre).and_then(|neighbours| {
            shown_winding(points, centre, neighbours, depth).map(|winding| (neighbours, winding))
        });
        match winding {
            Some((neighbours, winding)) => builder
                .set_tetrahedral(centre, neighbours, winding)
                .expect("the neighbours are those of the centre"),
            None => unclear_centres.push(centre),
        }
    }
    let molecule = builder
        .build(Hydrogens::AsStated)
        .expect("a copy of a built molecule, with stereo that the builder accepted");
    (molecule, unclear_centres, perceived.unclear_bonds)
}

/// Returns the four neighbours of `centre` for a tetrahedral
/// configuration: its neighbour atoms and, if there are three, one
/// implicit hydrogen or (if the atom has no implicit hydrogens) a lone
/// pair. Returns `None` if the atom does not have that connectivity.
fn neighbours(molecule: &Molecule, centre: AtomId) -> Option<[Neighbour; 4]> {
    let atom = molecule.atom(centre);
    let mut neighbours: Vec<Neighbour> = atom.neighbours().map(|n| n.id().into()).collect();
    match (neighbours.len(), atom.hydrogens?) {
        (4, 0) => {}
        (3, 1) => neighbours.push(Neighbour::Hydrogen),
        (3, 0) => neighbours.push(Neighbour::LonePair),
        _ => return None,
    }
    neighbours.try_into().ok()
}

/// The magnitude of the signed volume below which a drawing shows no
/// configuration. `mm_layout` uses the same threshold.
const FLAT: f64 = 0.05;

/// Returns the configuration that a drawing shows for `centre` with
/// `neighbours`, or `None` if the drawing is too flat to show one.
///
/// Each neighbour atom is at unit distance from the centre in its 2D
/// direction, with the z coordinate `depth`. An implicit hydrogen or a
/// lone pair is opposite the sum of the other three directions.
fn shown_winding(
    points: &[[f64; 3]],
    centre: AtomId,
    neighbours: [Neighbour; 4],
    depth: impl Fn(AtomId) -> f64,
) -> Option<Winding> {
    let [cx, cy, _] = points[centre.index()];
    // A neighbour atom at the position of the centre has no direction.
    let direction = |atom: AtomId| {
        let [x, y, _] = points[atom.index()];
        let length = (x - cx).hypot(y - cy);
        (length > 1e-9).then(|| Vec3::new((x - cx) / length, (y - cy) / length, depth(atom)))
    };
    let drawn = neighbours
        .iter()
        .map(|&neighbour| match neighbour {
            Neighbour::Atom(atom) => direction(atom).map(Some),
            Neighbour::Hydrogen | Neighbour::LonePair => Some(None),
        })
        .collect::<Option<Vec<Option<Vec3>>>>()?;
    if drawn.iter().filter(|direction| direction.is_none()).count() > 1 {
        return None;
    }
    let opposite = -drawn.iter().flatten().fold(Vec3::ZERO, |sum, &v| sum + v);
    let ends: Vec<Vec3> = drawn.iter().map(|d| d.unwrap_or(opposite)).collect();
    let [a, b, c, d] = [ends[0], ends[1], ends[2], ends[3]];
    // The sign convention is that of `mm_space::shown_winding`.
    let volume = (b - a).dot((c - a).cross(d - a));
    if volume.abs() < FLAT {
        None
    } else if volume > 0.0 {
        Some(Winding::Clockwise)
    } else {
        Some(Winding::Anticlockwise)
    }
}

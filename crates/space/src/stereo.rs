//! Stereochemistry from coordinates: the configuration of a tetrahedral
//! centre, and the cis or trans geometry of a double bond.
//!
//! A molecule records stereochemistry relative to its atoms
//! ([`Tetrahedral`](mm_core::Tetrahedral), [`BondStereo`](mm_core::BondStereo)).
//! Coordinates define it through the positions of the atoms. This module
//! converts between the two in both directions:
//!
//! - [`Conformer::new`](crate::Conformer::new) checks the coordinates
//!   against the stereochemistry of the molecule, so a conformer cannot
//!   have the coordinates of the mirror image.
//! - [`perceive_stereo`] determines the stereochemistry from the
//!   coordinates and records it on the molecule. Use it for a source
//!   that gives coordinates but no stereo descriptors.
//!
//! Coordinates do not always define the stereochemistry. A centre whose
//! four neighbours are almost coplanar has no configuration, and a
//! double bond twisted by about 90° is neither cis nor trans. The
//! functions report such a case as *not shown* and do not guess a
//! result.

use mm_core::{
    AtomId, BondId, BondOrder, Geometry, Hydrogens, Molecule, MoleculeBuilder, Neighbour, Winding,
};
use thiserror::Error;

use crate::positions::Positions;
use crate::{Angle, Vec3, dihedral};

/// The threshold below which a centre is too flat to have a
/// configuration. The measured value is six times the volume of the
/// tetrahedron whose vertices are the ends of unit vectors along the
/// four bonds. It is 3.08 for a regular tetrahedron and 0 for four
/// coplanar neighbours.
const FLAT: f64 = 0.6;

/// The smallest length of the sum of three unit bond vectors for which
/// the fourth position, opposite the sum, is defined. The length is 1
/// for three bonds of a regular tetrahedron and 0 for three coplanar
/// bonds at 120°.
const PLANAR: f64 = 0.3;

/// The largest twist of a double bond from planar for which the bond is
/// cis or trans.
const TWISTED: Angle = Angle::from_degrees(60.0);

/// The result of reading a tetrahedral centre from coordinates.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Seen {
    Winding(Winding),
    /// The neighbours have positions, but they are too close to one
    /// plane.
    Flat,
    /// No coordinates can define the configuration: more than one of
    /// the four neighbours is an implicit hydrogen or a lone pair, which
    /// have no position.
    NoWayToShow,
}

pub(crate) fn seen(positions: &Positions, centre: AtomId, neighbours: [Neighbour; 4]) -> Seen {
    match volume(positions, centre, neighbours) {
        Ok(volume) if volume.abs() < FLAT => Seen::Flat,
        Ok(volume) if volume > 0.0 => Seen::Winding(Winding::Clockwise),
        Ok(_) => Seen::Winding(Winding::Anticlockwise),
        Err(unshown) => unshown,
    }
}

/// Returns the signed chirality volume of `centre`: six times the volume
/// of the tetrahedron whose vertices are the ends of unit vectors along
/// the bonds to `neighbours`.
///
/// The value is positive if, in a view from the first neighbour, the
/// other three run clockwise, and negative if they run anticlockwise. Its
/// magnitude is 3.08 for a regular tetrahedron and 0 for four coplanar
/// neighbours, so it measures how far the centre is from flat. A centre
/// with a magnitude below 0.6 has no configuration
/// ([`shown_winding`] returns `None`).
///
/// One of the four neighbours can be an implicit hydrogen or a lone pair,
/// which has no position. The function puts it opposite the other three.
///
/// Returns `None` if a neighbour has the same position as the centre, if
/// more than one neighbour has no position, or if one neighbour has no
/// position and the other three are almost coplanar with the centre.
///
/// # Panics
///
/// Panics if `centre` or a neighbour is out of range for the molecule
/// of the positions.
pub fn chirality_volume(
    positions: &Positions,
    centre: AtomId,
    neighbours: [Neighbour; 4],
) -> Option<f64> {
    volume(positions, centre, neighbours).ok()
}

/// Returns the signed chirality volume of `centre` (see
/// [`chirality_volume`]), or the reason that the coordinates show no
/// configuration.
fn volume(positions: &Positions, centre: AtomId, neighbours: [Neighbour; 4]) -> Result<f64, Seen> {
    let at = positions.position(centre);
    let mut atoms = Vec3::ZERO;
    let mut unplaced = 0;
    let mut ends = [None; 4];
    for (end, neighbour) in ends.iter_mut().zip(neighbours) {
        match neighbour {
            Neighbour::Atom(id) => match (positions.position(id) - at).direction() {
                Some(direction) => {
                    atoms += direction.vector();
                    *end = Some(direction.vector());
                }
                // The neighbour has the same position as the centre.
                None => return Err(Seen::Flat),
            },
            Neighbour::Hydrogen | Neighbour::LonePair => unplaced += 1,
        }
    }
    // An implicit hydrogen or a lone pair has no position. Put it
    // opposite the three atoms that have positions.
    let opposite = match unplaced {
        0 => None,
        1 if atoms.length() >= PLANAR => Some(-atoms / atoms.length()),
        1 => return Err(Seen::Flat),
        _ => return Err(Seen::NoWayToShow),
    };
    let [a, b, c, d] = ends.map(|end| end.or(opposite).expect("one end at most is unplaced"));

    // The value is positive if, in a view from `a`, the other three run
    // clockwise. A swap of any two of the four reverses the sign and keeps
    // the magnitude, so the result is correct for every order.
    Ok((b - a).dot((c - a).cross(d - a)))
}

/// Returns the configuration of `centre` in the coordinates, as a
/// winding.
///
/// In a view from the first of `neighbours` towards the centre, the
/// winding is the direction (clockwise or anticlockwise) of the other
/// three neighbours in the given order. A
/// [`Tetrahedral`](mm_core::Tetrahedral) records a centre in the same
/// form, so you can compare the two directly.
///
/// One of the four neighbours can be an implicit hydrogen or a lone
/// pair, which has no position. The function puts it opposite the other
/// three.
///
/// Returns `None` if the coordinates define no configuration:
///
/// - the four neighbours are almost coplanar,
/// - a neighbour has the same position as the centre, or
/// - more than one of the four neighbours has no position.
///
/// # Panics
///
/// Panics if `centre` or a neighbour is out of range for the molecule
/// of the positions.
pub fn shown_winding(
    positions: &Positions,
    centre: AtomId,
    neighbours: [Neighbour; 4],
) -> Option<Winding> {
    match seen(positions, centre, neighbours) {
        Seen::Winding(winding) => Some(winding),
        Seen::Flat | Seen::NoWayToShow => None,
    }
}

/// Returns the geometry of `x` and `y` across the double bond between
/// `a` and `b` in the coordinates, where `x` is bonded to `a` and `y` to
/// `b`.
///
/// The geometry is cis if `x` and `y` are on the same side of the bond
/// and trans if they are on opposite sides.
///
/// Returns `None` if the coordinates define neither: the bond is twisted
/// more than 60° from planar, or `x`, `a` and `b` are collinear, or `a`,
/// `b` and `y` are.
///
/// # Panics
///
/// Panics if any of the four ids is out of range for the molecule of
/// the positions.
pub fn shown_geometry(
    positions: &Positions,
    x: AtomId,
    (a, b): (AtomId, AtomId),
    y: AtomId,
) -> Option<Geometry> {
    let [x, a, b, y] = [x, a, b, y].map(|id| positions.position(id));
    let turn = dihedral(x, a, b, y)?.abs();
    if turn <= TWISTED {
        Some(Geometry::Cis)
    } else if turn >= Angle::STRAIGHT - TWISTED {
        Some(Geometry::Trans)
    } else {
        None
    }
}

/// The way in which coordinates disagree with a stereo element that a
/// molecule specifies.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Disagreement {
    /// The coordinates have the opposite arrangement: the mirror image
    /// of the centre, or cis in place of trans.
    Opposite,
    /// The coordinates define neither arrangement: the centre is almost
    /// planar, or the double bond is twisted by about 90°.
    NotShown,
}

/// The error for coordinates that disagree with the stereochemistry of
/// a molecule. It lists every centre and double bond that disagrees,
/// each with the kind of disagreement.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
#[error(
    "the coordinates do not show the stereo stated at {} and {}",
    count(centres.len(), "tetrahedral centre"),
    count(bonds.len(), "double bond")
)]
pub struct StereoMismatch {
    /// The tetrahedral centres, in order of atom id.
    pub centres: Vec<(AtomId, Disagreement)>,
    /// The double bonds, in order of bond id.
    pub bonds: Vec<(BondId, Disagreement)>,
}

fn count(n: usize, what: &str) -> String {
    match n {
        1 => format!("1 {what}"),
        _ => format!("{n} {what}s"),
    }
}

/// Checks `positions` against every tetrahedral centre and double-bond
/// geometry that `molecule` specifies. `positions` must have one position
/// for each atom of `molecule`. [`Conformer::new`](crate::Conformer::new)
/// makes this check. Use this function to check positions of a molecule
/// that cannot be a conformer, for example a molecule with a wildcard.
///
/// # Errors
///
/// Returns [`StereoMismatch`] with each centre and double bond that
/// disagrees.
pub fn check(molecule: &Molecule, positions: &Positions) -> Result<(), StereoMismatch> {
    let centres: Vec<_> = molecule
        .stereocentres()
        .iter()
        .filter_map(|stated| {
            let disagreement = match seen(positions, stated.centre(), stated.neighbours()) {
                Seen::Winding(winding) if winding == stated.winding() => return None,
                Seen::Winding(_) => Disagreement::Opposite,
                Seen::Flat => Disagreement::NotShown,
                // No coordinates can show this centre, so none disagree.
                Seen::NoWayToShow => return None,
            };
            Some((stated.centre(), disagreement))
        })
        .collect();
    let bonds: Vec<_> = molecule
        .bonds()
        .filter_map(|bond| {
            let stated = bond.stereo()?;
            let (x, y) = stated.references();
            let disagreement = match shown_geometry(positions, x, bond.atoms(), y) {
                Some(geometry) if geometry == stated.geometry() => return None,
                Some(_) => Disagreement::Opposite,
                None => Disagreement::NotShown,
            };
            Some((bond.id(), disagreement))
        })
        .collect();
    if centres.is_empty() && bonds.is_empty() {
        Ok(())
    } else {
        Err(StereoMismatch { centres, bonds })
    }
}

/// A molecule with stereochemistry determined from coordinates. This is
/// the return type of [`perceive_stereo`].
#[derive(Debug, Clone, PartialEq)]
pub struct Perceived {
    /// The molecule, with the same atoms and bonds under the same ids.
    /// At each requested centre and double bond, it records the
    /// stereochemistry of the coordinates.
    pub molecule: Molecule,
    /// The requested centres for which the coordinates define no
    /// configuration, or which do not have the connectivity of a
    /// tetrahedral centre. They are in the order requested.
    pub unclear_centres: Vec<AtomId>,
    /// The requested bonds for which the coordinates define neither cis
    /// nor trans, or which are not double bonds with one or two other
    /// neighbours at each end. They are in the order requested.
    pub unclear_bonds: Vec<BondId>,
}

/// The error for positions used with a molecule that has a different
/// number of atoms.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
#[error("positions for {positions} atoms do not fit a molecule of {molecule} atoms")]
pub struct NotForThisMolecule {
    /// The number of atoms that the positions are for.
    pub positions: usize,
    /// The number of atoms in the molecule.
    pub molecule: usize,
}

/// Determines stereochemistry from `positions` and records it on a copy
/// of `molecule`: the configuration of each of `centres`, and the cis or
/// trans geometry of each of `bonds`.
///
/// Use this function for a source that gives coordinates but no stereo
/// descriptors, such as a structure file. The result agrees with the
/// coordinates at every centre and bond that the function read. The
/// result and `positions` therefore make a valid
/// [`Conformer`](crate::Conformer), unless stereochemistry that
/// `molecule` already specified at other atoms or bonds disagrees with
/// the coordinates.
///
/// The function reads only the centres and bonds that you request. It
/// does not determine which atoms can be stereocentres, because that
/// depends on the symmetry of the molecule. For example, if you request
/// a methyl carbon, the function gives it a configuration, as SMILES
/// does for `[C@H]`. The source usually identifies the stereocentres,
/// as the CCD does.
///
/// The function reads a centre if the atom has one of these:
///
/// - four neighbour atoms and no implicit hydrogens,
/// - three neighbour atoms and one implicit hydrogen, or
/// - three neighbour atoms and no implicit hydrogens. A lone pair then
///   takes the fourth position.
///
/// The function reads a bond if it is a double bond and each end has one
/// or two other neighbours. The result lists as unclear every other
/// requested centre or bond, and every one for which the coordinates
/// define no stereochemistry (see [`shown_winding`] and
/// [`shown_geometry`]). An unclear centre or bond keeps the
/// stereochemistry that `molecule` specified for it.
///
/// # Errors
///
/// Returns [`NotForThisMolecule`] if the number of positions is not
/// equal to the number of atoms in `molecule`.
///
/// # Panics
///
/// Panics if one of `centres` or `bonds` is out of range for
/// `molecule`. This occurs when the id is from a different molecule.
pub fn perceive_stereo(
    molecule: &Molecule,
    positions: &Positions,
    centres: impl IntoIterator<Item = AtomId>,
    bonds: impl IntoIterator<Item = BondId>,
) -> Result<Perceived, NotForThisMolecule> {
    if !positions.fits(molecule) {
        return Err(NotForThisMolecule {
            positions: positions.len(),
            molecule: molecule.len(),
        });
    }
    // An append to an empty builder keeps the id of every atom and bond.
    let mut builder = MoleculeBuilder::new();
    builder.append(molecule, |atom| Some(*atom));

    let mut unclear_centres = Vec::new();
    for centre in centres {
        let read = neighbours(molecule, centre).and_then(|neighbours| {
            let winding = shown_winding(positions, centre, neighbours)?;
            builder.set_tetrahedral(centre, neighbours, winding).ok()
        });
        if read.is_none() {
            unclear_centres.push(centre);
        }
    }

    let mut unclear_bonds = Vec::new();
    for id in bonds {
        let bond = molecule.bond(id);
        let (a, b) = bond.atoms();
        let read = (bond.order() == BondOrder::Double)
            .then_some(())
            .and_then(|()| {
                // `Conformer::new` measures the geometry from the neighbour
                // with the lowest id at each end. Use the same neighbours
                // here.
                let x = reference(molecule, a, b)?;
                let y = reference(molecule, b, a)?;
                let geometry = shown_geometry(positions, x, (a, b), y)?;
                builder.set_bond_stereo((a, x), (b, y), geometry).ok()
            });
        if read.is_none() {
            unclear_bonds.push(id);
        }
    }

    let molecule = builder
        .build(Hydrogens::AsStated)
        .expect("a copy of a built molecule, with stereo the builder has accepted");
    Ok(Perceived {
        molecule,
        unclear_centres,
        unclear_bonds,
    })
}

/// Returns the four neighbours of `centre` if it has the connectivity of
/// a tetrahedral centre. These are its neighbour atoms and, if there are
/// only three, one implicit hydrogen or (if the atom has no implicit
/// hydrogens) a lone pair.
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

/// Returns the neighbour of `end` with the lowest id, other than `other`
/// (the opposite end of the double bond). Returns `None` unless `end`
/// has one or two such neighbours.
fn reference(molecule: &Molecule, end: AtomId, other: AtomId) -> Option<AtomId> {
    let off = || {
        molecule
            .atom(end)
            .neighbours()
            .map(|n| n.id())
            .filter(move |&n| n != other)
    };
    (off().count() <= 2).then(|| off().min()).flatten()
}

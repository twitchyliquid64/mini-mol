//! Stereo as coordinates show it: which hand a tetrahedral centre has, and
//! whether a double bond is cis or trans.
//!
//! A molecule states stereo against its atoms
//! ([`Tetrahedral`](mm_core::Tetrahedral), [`BondStereo`](mm_core::BondStereo))
//! and coordinates show it by where the atoms are. The two meet here, in
//! both directions:
//!
//! - A [`Conformer`](crate::Conformer) is checked against what its
//!   molecule states, so one cannot be made of the mirror image.
//! - [`perceive_stereo`] reads stereo from coordinates and states it on
//!   the molecule, for a source whose coordinates are what is known.
//!
//! Coordinates do not always say. A centre whose four neighbours lie near
//! one plane has no hand to read, and neither has a double bond twisted
//! near a right angle. Those are *not shown*, which is neither one answer
//! nor the other, and nothing here guesses.

use mm_core::{
    AtomId, BondId, BondOrder, Geometry, Hydrogens, Molecule, MoleculeBuilder, Neighbour, Winding,
};
use thiserror::Error;

use crate::positions::Positions;
use crate::{Angle, Vec3, dihedral};

/// Six times the volume of the tetrahedron whose corners are the ends of
/// unit bonds, below which a centre is too flat to have a hand. A regular
/// tetrahedron has 3.08, and four neighbours in a plane 0.
const FLAT: f64 = 0.6;

/// How long the sum of three unit bonds must be for the fourth place,
/// opposite it, to be somewhere. Three bonds of a regular tetrahedron sum
/// to 1, and three in a plane at 120° to 0.
const PLANAR: f64 = 0.3;

/// A double bond turned further than this from flat is neither cis nor
/// trans.
const TWISTED: Angle = Angle::from_degrees(60.0);

/// What coordinates show at a tetrahedral centre.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Seen {
    Winding(Winding),
    /// The neighbours are there, but too near one plane.
    Flat,
    /// No coordinates could show it: more than one of the four is a
    /// hydrogen held as a count or a lone pair, neither of which is
    /// anywhere.
    NoWayToShow,
}

pub(crate) fn seen(positions: &Positions, centre: AtomId, neighbours: [Neighbour; 4]) -> Seen {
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
                // On top of the centre.
                None => return Seen::Flat,
            },
            Neighbour::Hydrogen | Neighbour::LonePair => unplaced += 1,
        }
    }
    // A hydrogen held as a count, or a lone pair, is opposite the three
    // atoms that are placed.
    let opposite = match unplaced {
        0 => None,
        1 if atoms.length() >= PLANAR => Some(-atoms / atoms.length()),
        1 => return Seen::Flat,
        _ => return Seen::NoWayToShow,
    };
    let [a, b, c, d] = ends.map(|end| end.or(opposite).expect("one end at most is unplaced"));

    // Seen from `a`, the other three run clockwise when this is positive.
    // Swapping any two of the four reverses its sign and keeps its size,
    // so every order of the neighbours gives the same answer.
    let volume = (b - a).dot((c - a).cross(d - a));
    if volume.abs() < FLAT {
        Seen::Flat
    } else if volume > 0.0 {
        Seen::Winding(Winding::Clockwise)
    } else {
        Seen::Winding(Winding::Anticlockwise)
    }
}

/// The handedness the coordinates show at `centre`: looking from the
/// first of `neighbours` towards it, the way the other three run in the
/// order given. This is how a [`Tetrahedral`](mm_core::Tetrahedral) holds
/// a centre, so the two compare directly.
///
/// One of the four may be a hydrogen held as a count or a lone pair,
/// which has no position: it is taken to be opposite the other three.
///
/// `None` if the coordinates show no hand: the four lie near one plane, a
/// neighbour is on top of the centre, or more than one of the four has no
/// position.
///
/// # Panics
///
/// If `centre` or a neighbour is not an atom of the molecule the
/// positions are for.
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

/// How the coordinates show `x` and `y` across the double bond between
/// `a` and `b`, where `x` is bonded to `a` and `y` to `b`: cis if they are
/// on the same side, trans if not.
///
/// `None` if the coordinates show neither: the bond is twisted more than
/// 60° from flat, or `x`, `a` and `b` are in a straight line, or `a`, `b`
/// and `y` are.
///
/// # Panics
///
/// If any of the four is not an atom of the molecule the positions are
/// for.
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

/// How coordinates fail to show a stereo arrangement a molecule states.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Disagreement {
    /// They show the other one: the centre's mirror image, or cis for
    /// trans.
    Opposite,
    /// They show neither: the centre is flat, or the double bond twisted
    /// near a right angle.
    NotShown,
}

/// Coordinates do not show the stereo a molecule states: every centre and
/// double bond where they do not, and how.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
#[error(
    "the coordinates do not show the stereo stated at {} and {}",
    count(centres.len(), "tetrahedral centre"),
    count(bonds.len(), "double bond")
)]
pub struct StereoMismatch {
    /// The centres, in order of atom.
    pub centres: Vec<(AtomId, Disagreement)>,
    /// The double bonds, in order of bond.
    pub bonds: Vec<(BondId, Disagreement)>,
}

fn count(n: usize, what: &str) -> String {
    match n {
        1 => format!("1 {what}"),
        _ => format!("{n} {what}s"),
    }
}

/// Checks every centre and double bond `molecule` states against
/// `positions`, which must be for it.
pub(crate) fn check(molecule: &Molecule, positions: &Positions) -> Result<(), StereoMismatch> {
    let centres: Vec<_> = molecule
        .stereocentres()
        .iter()
        .filter_map(|stated| {
            let disagreement = match seen(positions, stated.centre(), stated.neighbours()) {
                Seen::Winding(winding) if winding == stated.winding() => return None,
                Seen::Winding(_) => Disagreement::Opposite,
                Seen::Flat => Disagreement::NotShown,
                // Nothing the coordinates could have got wrong.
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

/// A molecule with stereo read from coordinates: what [`perceive_stereo`]
/// gives.
#[derive(Debug, Clone, PartialEq)]
pub struct Perceived {
    /// The molecule, with the same atoms and bonds under the same ids,
    /// stating what the coordinates show at each centre and double bond
    /// that was asked about.
    pub molecule: Molecule,
    /// The centres asked about where the coordinates show no hand, or
    /// which are not the shape of a centre at all. In the order asked.
    pub unclear_centres: Vec<AtomId>,
    /// The bonds asked about where the coordinates show neither cis nor
    /// trans, or which are not double bonds with one or two neighbours at
    /// each end. In the order asked.
    pub unclear_bonds: Vec<BondId>,
}

/// Positions were put to a molecule they are not for: it has a different
/// number of atoms.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
#[error("positions for {positions} atoms do not fit a molecule of {molecule} atoms")]
pub struct NotForThisMolecule {
    /// How many atoms the positions are for.
    pub positions: usize,
    /// How many the molecule has.
    pub molecule: usize,
}

/// States on `molecule` the stereo that `positions` show: the hand of
/// each of `centres`, and cis or trans across each of `bonds`.
///
/// For a source whose coordinates are what is known, a file of a
/// structure say, where the molecule's stereo is whatever the atoms'
/// places make it. The result agrees with the coordinates wherever it was
/// read from them, so it and `positions` make a
/// [`Conformer`](crate::Conformer) unless stereo `molecule` already stated
/// elsewhere does not.
///
/// It reads where it is told to. Which atoms *could* be stereocentres is
/// a question about the molecule's symmetry that this does not answer:
/// ask about a methyl carbon and it is given a hand, as SMILES would give
/// it one if written `[C@H]`. The source usually says where, as the CCD
/// does.
///
/// A centre is read if it has four neighbours and no other hydrogens, or
/// three and either one hydrogen held as a count or none, a lone pair
/// then taking the fourth place. A bond is read if it is double and each
/// end has one or two other neighbours. Anything else asked about, and
/// anything the coordinates do not show (see [`shown_winding`] and
/// [`shown_geometry`]), is listed as unclear and keeps whatever
/// `molecule` stated there.
///
/// # Panics
///
/// If one of `centres` or `bonds` is out of range, which means it came
/// from a different molecule.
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
    // Copied whole into an empty builder, every atom and bond keeps its id.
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
                // The lowest neighbour of each end is the one the molecule
                // will hold the geometry against, so it is read as it will
                // be checked.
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

/// The four neighbours of `centre` if it is the shape of a tetrahedral
/// centre: its atoms, made up to four by one hydrogen held as a count or,
/// if it is known to have none, a lone pair.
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

/// The lowest neighbour of `end` other than `other`, the far end of its
/// double bond, if it has one such neighbour or two.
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

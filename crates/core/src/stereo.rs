//! Stereochemistry: the spatial arrangement of the atoms of a molecule,
//! where the bonds do not determine it.
//!
//! The crate stores two kinds of configuration. Both refer to the atom ids
//! of the molecule, so they do not depend on the notation the molecule was
//! read from:
//!
//! - [`Tetrahedral`]: the chirality of an atom with four neighbours, on
//!   [`AtomRef::stereo`](crate::AtomRef::stereo).
//! - [`BondStereo`]: the cis/trans configuration of the atoms on the two
//!   sides of a double bond, on [`Bond::stereo`](crate::Bond::stereo).
//!
//! Both record what the source specified. This module does not check that
//! an atom is a true stereocentre. For example, the two methyl groups of
//! `C[C@H](C)O` make its two configurations the same molecule, but the atom
//! keeps the configuration it was written with.
//! [`CheckedMolecule::possible_stereo`](crate::CheckedMolecule::possible_stereo) uses the
//! symmetry classes of the atoms to find the atoms and double bonds that
//! can have a configuration. `mm_algo::cip_labels` gives the R/S and E/Z
//! labels.
//!
//! Neither type describes a drawing. The wedge and hash bonds of a drawing
//! are derived from these types after a 2D layout exists.
//!
//! Each type has one canonical form. The same configuration of the same
//! atoms is always the same value, in whatever order the builder received
//! it.

use thiserror::Error;

use crate::AtomId;

/// One of the four neighbours of a tetrahedral centre.
///
/// The ordering puts atoms first, by id, then the hydrogen, then the lone
/// pair. [`Tetrahedral::neighbours`] returns its neighbours in this order.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Neighbour {
    /// An atom bonded to the centre.
    Atom(AtomId),
    /// The single implicit hydrogen of the centre
    /// ([`Atom::hydrogens`](crate::Atom::hydrogens)), as in `[C@@H]`.
    Hydrogen,
    /// The lone pair of the centre, as on the sulfur of a sulfoxide.
    LonePair,
}

impl From<AtomId> for Neighbour {
    fn from(id: AtomId) -> Neighbour {
        Neighbour::Atom(id)
    }
}

/// The direction of rotation of three neighbours, viewed from the fourth.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Winding {
    Clockwise,
    Anticlockwise,
}

impl Winding {
    pub const fn reversed(self) -> Winding {
        match self {
            Winding::Clockwise => Winding::Anticlockwise,
            Winding::Anticlockwise => Winding::Clockwise,
        }
    }
}

/// The chirality of a tetrahedral centre.
///
/// Viewed from the first of the [`neighbours`](Self::neighbours) towards
/// the centre, the other three neighbours, in order, run in the direction
/// of [`winding`](Self::winding). The neighbours are stored sorted. Two
/// centres with the same neighbours therefore have the same chirality if
/// and only if they have the same winding.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Tetrahedral {
    pub(crate) centre: AtomId,
    pub(crate) neighbours: [Neighbour; 4],
    pub(crate) winding: Winding,
}

impl Tetrahedral {
    /// Creates the canonical form: sorts the neighbours, and reverses the
    /// winding if the sort is an odd permutation. The neighbours must be
    /// distinct.
    pub(crate) fn new(centre: AtomId, neighbours: [Neighbour; 4], winding: Winding) -> Tetrahedral {
        let mut sorted = neighbours;
        sorted.sort();
        Tetrahedral {
            centre,
            neighbours: sorted,
            winding: if is_odd(&neighbours) {
                winding.reversed()
            } else {
                winding
            },
        }
    }

    pub const fn centre(&self) -> AtomId {
        self.centre
    }

    /// Returns the four neighbours, sorted: atoms by id, then the hydrogen,
    /// then the lone pair.
    pub const fn neighbours(&self) -> [Neighbour; 4] {
        self.neighbours
    }

    /// Returns the direction in which the last three
    /// [`neighbours`](Self::neighbours) run, viewed from the first.
    pub const fn winding(&self) -> Winding {
        self.winding
    }

    /// Returns the winding of this centre for its neighbours taken in
    /// `order`: the direction in which the last three of `order` run, viewed
    /// from the first.
    ///
    /// Returns `None` if `order` is not a permutation of the four neighbours
    /// of this centre.
    pub fn winding_of(&self, order: [Neighbour; 4]) -> Option<Winding> {
        let mut sorted = order;
        sorted.sort();
        (sorted == self.neighbours).then(|| {
            if is_odd(&order) {
                self.winding.reversed()
            } else {
                self.winding
            }
        })
    }
}

/// Returns whether sorting `order` is an odd permutation.
fn is_odd(order: &[Neighbour; 4]) -> bool {
    let mut inversions = 0;
    for i in 0..4 {
        for j in i + 1..4 {
            if order[i] > order[j] {
                inversions += 1;
            }
        }
    }
    inversions % 2 == 1
}

/// The relative position of two atoms across a double bond, one atom at
/// each end.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Geometry {
    /// On the same side.
    Cis,
    /// On opposite sides.
    Trans,
}

impl Geometry {
    pub const fn reversed(self) -> Geometry {
        match self {
            Geometry::Cis => Geometry::Trans,
            Geometry::Trans => Geometry::Cis,
        }
    }
}

/// The configuration of a double bond: one reference neighbour at each end,
/// and whether those two neighbours are cis or trans across the bond.
///
/// The reference neighbour at each end is the neighbour with the lowest id.
/// If an end has a second neighbour, that neighbour is on the opposite side.
/// [`Molecule::geometry`](crate::Molecule::geometry) returns the geometry
/// for any pair of neighbours.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct BondStereo {
    pub(crate) references: (AtomId, AtomId),
    pub(crate) geometry: Geometry,
}

impl BondStereo {
    /// Returns the reference neighbour at each end, in the order of
    /// [`Bond::atoms`](crate::Bond::atoms). The first reference is bonded to
    /// the first atom of the bond.
    pub const fn references(&self) -> (AtomId, AtomId) {
        self.references
    }

    /// Returns whether the two [`references`](Self::references) are cis or
    /// trans.
    pub const fn geometry(&self) -> Geometry {
        self.geometry
    }
}

/// The reason a stereo configuration could not be set on a molecule.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
pub enum StereoError {
    #[error("atom {0} is not in this molecule")]
    UnknownAtom(AtomId),
    #[error("the neighbours given for atom {0} are not its four neighbours")]
    NotTheNeighbours(AtomId),
    #[error("atoms {a} and {b} are not joined by a double bond")]
    NotADoubleBond {
        /// One end of the bond.
        a: AtomId,
        /// The other end of the bond.
        b: AtomId,
    },
    #[error("atom {atom} is not a neighbour of atom {end} off the double bond")]
    NotASubstituent {
        /// The atom that was given as a neighbour.
        atom: AtomId,
        /// The end of the double bond.
        end: AtomId,
    },
    #[error("atom {0} has too many neighbours to be the end of a planar double bond")]
    NotPlanar(AtomId),
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn swapping_two_neighbours_reverses_the_winding() {
        let [a, b, c] = [AtomId(0), AtomId(1), AtomId(2)].map(Neighbour::Atom);
        let h = Neighbour::Hydrogen;
        let centre = AtomId(3);
        let t = Tetrahedral::new(centre, [a, h, b, c], Winding::Clockwise);
        assert_eq!(t.neighbours(), [a, b, c, h]);
        assert_eq!(t.winding(), Winding::Clockwise);
        assert_eq!(t.winding_of([a, h, b, c]), Some(Winding::Clockwise));
        assert_eq!(t.winding_of([h, a, b, c]), Some(Winding::Anticlockwise));
        // A cyclic rotation of three neighbours gives the same winding.
        assert_eq!(t.winding_of([a, b, c, h]), Some(Winding::Clockwise));
        assert_eq!(t.winding_of([a, a, b, c]), None);
        assert_eq!(
            t,
            Tetrahedral::new(centre, [h, a, b, c], Winding::Anticlockwise)
        );
    }
}

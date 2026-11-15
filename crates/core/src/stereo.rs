//! Stereochemistry: how a molecule's atoms are arranged in space, where the
//! bonds alone leave that open.
//!
//! Two arrangements are held, each against the molecule's own atom ids, so
//! neither depends on how the molecule was written down:
//!
//! - [`Tetrahedral`]: the handedness of an atom with four neighbours, on
//!   [`AtomRef::stereo`](crate::AtomRef::stereo).
//! - [`BondStereo`]: whether the atoms either side of a double bond are cis
//!   or trans, on [`Bond::stereo`](crate::Bond::stereo).
//!
//! Both are what the source stated. Nothing here checks that an atom is a
//! true stereocentre: `C[C@H](C)O`, whose two methyls make its two forms
//! the same molecule, keeps the orientation it was written with. Telling
//! those apart needs the atoms ranked by symmetry, which belongs with
//! naming, as do the R/S and E/Z labels.
//!
//! Neither says anything about a page. The wedges and hashes of a drawing
//! are chosen from these once there is a 2D layout.
//!
//! Each is kept in one fixed form, so that the same arrangement of the same
//! atoms is always the same value, however it was given to the builder.

use thiserror::Error;

use crate::AtomId;

/// One of the four things around a tetrahedral centre.
///
/// Ordered atoms first, by id, then the hydrogen, then the lone pair: the
/// order [`Tetrahedral::neighbours`] come in.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Neighbour {
    /// An atom bonded to the centre.
    Atom(AtomId),
    /// The centre's one hydrogen held as a count
    /// ([`Atom::hydrogens`](crate::Atom::hydrogens)), as in `[C@@H]`.
    Hydrogen,
    /// The centre's lone pair, as on the sulfur of a sulfoxide.
    LonePair,
}

impl From<AtomId> for Neighbour {
    fn from(id: AtomId) -> Neighbour {
        Neighbour::Atom(id)
    }
}

/// The way round three neighbours run, seen from the fourth.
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

/// The handedness of a tetrahedral centre.
///
/// Look from the first of the [`neighbours`](Self::neighbours) towards the
/// centre: the other three, in order, run [`winding`](Self::winding). The
/// neighbours are kept sorted, so two centres with the same neighbours have
/// the same handedness exactly when they have the same winding.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Tetrahedral {
    pub(crate) centre: AtomId,
    pub(crate) neighbours: [Neighbour; 4],
    pub(crate) winding: Winding,
}

impl Tetrahedral {
    /// Sorts the neighbours, reversing the winding if that took an odd
    /// number of swaps. The neighbours must be distinct.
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

    /// The four neighbours, sorted: atoms by id, then the hydrogen, then the
    /// lone pair.
    pub const fn neighbours(&self) -> [Neighbour; 4] {
        self.neighbours
    }

    /// The way the last three [`neighbours`](Self::neighbours) run, seen
    /// from the first.
    pub const fn winding(&self) -> Winding {
        self.winding
    }

    /// The way the last three of `order` run, seen from its first: the same
    /// centre, read with its neighbours in another order. `None` unless
    /// `order` is this centre's four neighbours.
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

/// Whether sorting `order` takes an odd number of swaps.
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

/// Which sides of a double bond two atoms are on, one at each end.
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

/// The arrangement around a double bond: one neighbour of each end, and
/// whether those two are cis or trans across the bond.
///
/// The neighbour named at each end is the one with the lowest id. Where an
/// end has a second neighbour, it is on the other side;
/// [`Molecule::geometry`](crate::Molecule::geometry) answers for any pair.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct BondStereo {
    pub(crate) references: (AtomId, AtomId),
    pub(crate) geometry: Geometry,
}

impl BondStereo {
    /// The reference neighbour at each end, in the order of
    /// [`Bond::atoms`](crate::Bond::atoms): the first is bonded to the
    /// bond's first atom.
    pub const fn references(&self) -> (AtomId, AtomId) {
        self.references
    }

    /// Whether the two [`references`](Self::references) are cis or trans.
    pub const fn geometry(&self) -> Geometry {
        self.geometry
    }
}

/// Why a stereo arrangement could not be set on a molecule.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
pub enum StereoError {
    #[error("atom {0} is not in this molecule")]
    UnknownAtom(AtomId),
    #[error("the neighbours given for atom {0} are not its four neighbours")]
    NotTheNeighbours(AtomId),
    #[error("atoms {0} and {1} are not joined by a double bond")]
    NotADoubleBond(AtomId, AtomId),
    #[error("atom {0} is not a neighbour of atom {1} off the double bond")]
    NotASubstituent(AtomId, AtomId),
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
        // Turning three of them round is the same view.
        assert_eq!(t.winding_of([a, b, c, h]), Some(Winding::Clockwise));
        assert_eq!(t.winding_of([a, a, b, c]), None);
        assert_eq!(
            t,
            Tetrahedral::new(centre, [h, a, b, c], Winding::Anticlockwise)
        );
    }
}

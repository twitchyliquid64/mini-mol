//! Two-dimensional coordinates for a [`Molecule`], for drawing it.
//!
//! A molecule holds no coordinates: [`layout`] makes some up, the way a
//! chemist would sketch it. Bonds are one unit long ([`BOND_LENGTH`]), rings
//! are regular polygons, and chains zigzag.
//!
//! It works in three steps:
//!
//! 1. **Ring systems**, each on its own. The first ring is a regular
//!    polygon; each further ring is closed with an arc of unit bonds between
//!    the atoms it shares with those already placed. For a ring fused along
//!    one bond that arc is again a regular polygon. A bridged system that
//!    comes out of that with stretched bonds, atoms on top of each other or
//!    bonds crossing is laid out again as a whole, by stress majorisation on
//!    the number of bonds between each pair of atoms.
//! 2. **Assembly.** Starting from the largest ring system (or the end of the
//!    longest chain), atoms are added outwards. What hangs off an atom is
//!    spread over the widest free angle around it, a chain turns 120° at
//!    each atom, and a ring system is swung into place whole. Where a double
//!    bond's geometry is stated ([`Molecule::geometry`]), cis and trans are
//!    drawn as such.
//! 3. **Orientation.** Each connected part is turned to lie along the page,
//!    in steps of 30° so bonds stay at the usual angles, and the parts are
//!    set side by side.
//!
//! [`Quality`] counts what is wrong with a layout, this one's or one from
//! elsewhere: crossed bonds, atoms too close, uneven bonds and cis/trans
//! drawn wrong.
//!
//! Not done yet: wedges for tetrahedral centres, untangling parts that land
//! on top of each other in crowded molecules, and the geometry of double
//! bonds within rings. Bridged polycycles such as morphine and strychnine
//! are legible but can have a crossed bond, and substituents on a bridge
//! can crowd it, as in camphor; templates for common cages would fix most
//! of that.

mod assemble;
mod point;
mod quality;
mod rings;

use mm_core::{AtomId, AtomRef, Molecule};

pub use point::Point;
pub use quality::{BOND_TOLERANCE, Quality, TOO_CLOSE};

/// The length [`layout`] gives every bond, wherever the molecule allows.
pub const BOND_LENGTH: f64 = 1.0;

/// Where each atom of a molecule sits in the plane.
///
/// Every point is held against its atom's [`AtomId`]: look one up with
/// [`position`](Layout::position), or go through them all with
/// [`iter`](Layout::iter). Like an [`AtomId`], a layout is meaningful only
/// for the molecule it was made for.
#[derive(Debug, Clone, PartialEq)]
pub struct Layout {
    /// In the order of the molecule's atoms, so atom `i` is at index `i`.
    atoms: Vec<(AtomId, Point)>,
}

impl Layout {
    /// A layout from coordinates found elsewhere, such as a file:
    /// `position` is asked where each atom of `molecule` is.
    pub fn new(molecule: &Molecule, mut position: impl FnMut(AtomRef<'_>) -> Point) -> Layout {
        Layout {
            atoms: molecule
                .atoms()
                .map(|atom| (atom.id(), position(atom)))
                .collect(),
        }
    }

    /// Where atom `id` is.
    ///
    /// # Panics
    ///
    /// If `id` is out of range, which means it came from a different molecule.
    pub fn position(&self, id: AtomId) -> Point {
        let (atom, point) = self.atoms[id.index()];
        debug_assert_eq!(atom, id);
        point
    }

    /// Every atom and where it is, in the order of the molecule's atoms.
    pub fn iter(&self) -> impl ExactSizeIterator<Item = (AtomId, Point)> + '_ {
        self.atoms.iter().copied()
    }

    /// The number of atoms placed: the molecule's [`len`](Molecule::len).
    pub fn len(&self) -> usize {
        self.atoms.len()
    }

    pub fn is_empty(&self) -> bool {
        self.atoms.is_empty()
    }

    /// Whether this layout could be for `molecule`: it places as many atoms.
    /// That is all a layout can check, as an [`AtomId`] cannot tell which
    /// molecule it came from.
    pub fn fits(&self, molecule: &Molecule) -> bool {
        self.atoms.len() == molecule.len()
    }

    /// The corners of the smallest upright box holding every atom, lowest
    /// x and y first, or `None` for a molecule of no atoms.
    pub fn bounds(&self) -> Option<(Point, Point)> {
        let (_, first) = *self.atoms.first()?;
        Some(self.iter().fold((first, first), |(min, max), (_, p)| {
            (
                Point::new(min.x.min(p.x), min.y.min(p.y)),
                Point::new(max.x.max(p.x), max.y.max(p.y)),
            )
        }))
    }
}

/// Lays `molecule` out in the plane. See the [crate docs](crate) for how.
///
/// The same molecule, built the same way, always gets the same layout.
pub fn layout(molecule: &Molecule) -> Layout {
    let points = assemble::assemble(molecule);
    Layout::new(molecule, |atom| points[atom.id().index()])
}

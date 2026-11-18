//! Two-dimensional coordinates for a [`Molecule`], for drawing it.
//!
//! A molecule holds no coordinates: [`layout`] makes some up, the way a
//! chemist would sketch it. Bonds are one unit long ([`BOND_LENGTH`]), rings
//! are regular polygons, and chains zigzag.
//!
//! It works in five steps:
//!
//! 1. **Ring systems**, each on its own. A system with a common skeleton
//!    is drawn from a template, the way a chemist draws it: norbornane
//!    (camphor), tropane (cocaine) and bicyclo\[2.2.2\]octane (quinuclidine)
//!    in perspective, adamantane, morphinans as in textbooks, and steroids
//!    in their tilted textbook pose. A template is matched by bonds alone,
//!    so it serves every molecule on that skeleton, and offers each of its
//!    poses under each symmetry of the skeleton; which suits the molecule
//!    best is chosen once all of it is laid out, so camphor's methyls and
//!    cocaine's esters end up outside the cage, and norbornene's double
//!    bond on the front bridge, not the short one behind. Any other system is laid out ring by ring: the first ring
//!    is a regular polygon, and each further ring is closed with an arc of
//!    unit bonds between the atoms it shares with those already placed.
//!    For a ring fused along one bond that arc is again a regular polygon.
//!    A bridged system that comes out of that badly (stretched bonds,
//!    atoms near each other or on bonds, bonds crossing, or an atom with
//!    something hanging off it shut inside a ring) is laid out again as a
//!    whole. Candidates come from Tutte embeddings, each with one of the
//!    larger rings as the outline, and from stress majorisation; the few
//!    with fewest faults are kept, and again the one that suits the whole
//!    molecule is used. That draws cubane as a square in a square. Last, a double bond in a ring stated
//!    trans, as in trans-cyclodecene, has one end turned into the ring so
//!    that it is drawn trans.
//! 2. **Assembly.** Starting from the largest ring system (or the end of the
//!    longest chain), atoms are added outwards. What hangs off an atom is
//!    spread over the widest free angle around it, a chain turns 120° at
//!    each atom, and a ring system is swung into place whole. Where a double
//!    bond's geometry is stated ([`Molecule::geometry`]), cis and trans are
//!    drawn as such.
//! 3. **Untangling.** Each bond on no ring is a hinge: what hangs off one
//!    end can be flipped over it, or swung about the other end. The move
//!    that most reduces atoms colliding, atoms lying on bonds and bonds
//!    crossing is made, again and again, until none helps. Stated cis and
//!    trans are kept. This is what keeps the chains of a long, branched
//!    molecule such as atorvastatin or paclitaxel out of each other's way.
//! 4. **Orientation.** A part built out from a template keeps the
//!    template's way up. Any other part is turned to lie along the page, in
//!    steps of 30° so bonds stay at the usual angles, then mirrored or
//!    turned half round to read best: more solid wedges than hashed, rings
//!    on the left and chains on the right, and failing that solid wedges
//!    pointing up. The parts are then set side by side.
//! 5. **Wedges.** Each tetrahedral centre whose handedness is stated gets
//!    one wedged or hashed bond, narrow end at the centre, that shows it.
//!    A bond whose far end is another centre is avoided, then a ring bond,
//!    then one to an atom with more bonds of its own.
//!
//! [`Quality`] counts what is wrong with a layout, this one's or one from
//! elsewhere: crossed bonds, atoms too close or lying on bonds, uneven
//! bonds, and cis/trans or tetrahedral centres drawn wrong.
//!
//! A flat drawing of a cage cannot keep its bonds even, and a morphinan
//! cannot be drawn without one crossed bond: the bridge to its nitrogen
//! has to pass over ring B, as it does in textbooks. Adamantane is drawn
//! with its two back bonds crossed, as in textbooks too: without the
//! crossing it would have atoms half-way along straight lines.

mod assemble;
mod point;
mod quality;
mod rings;
mod templates;
mod untangle;
mod wedges;

use mm_core::{AtomId, AtomRef, BondId, Molecule, Tetrahedral, Winding};

pub use point::Point;
pub use quality::{BOND_TOLERANCE, ON_BOND, Quality, TOO_CLOSE};
pub use wedges::{Wedge, WedgeStyle};

/// The length [`layout`] gives every bond, wherever the molecule allows.
pub const BOND_LENGTH: f64 = 1.0;

/// A molecule as drawn: where each atom sits in the plane, and which bonds
/// are wedged to show the handedness of tetrahedral centres.
///
/// Every point is held against its atom's [`AtomId`]: look one up with
/// [`position`](Layout::position), or go through them all with
/// [`iter`](Layout::iter). Wedges are held against their bond's
/// [`BondId`]. Like those ids, a layout is meaningful only for the molecule
/// it was made for.
#[derive(Debug, Clone, PartialEq)]
pub struct Layout {
    /// In the order of the molecule's atoms, so atom `i` is at index `i`.
    atoms: Vec<(AtomId, Point)>,
    /// Sorted by bond.
    wedges: Vec<(BondId, Wedge)>,
    /// The molecule's number of bonds, for [`fits`](Layout::fits).
    bonds: usize,
}

impl Layout {
    /// A layout from coordinates found elsewhere, such as a file:
    /// `position` is asked where each atom of `molecule` is.
    ///
    /// Wedges are chosen for those coordinates, one for each tetrahedral
    /// centre whose handedness is stated and can be shown: a centre drawn
    /// with its neighbours in a straight line, say, cannot.
    pub fn new(molecule: &Molecule, mut position: impl FnMut(AtomRef<'_>) -> Point) -> Layout {
        let atoms: Vec<(AtomId, Point)> = molecule
            .atoms()
            .map(|atom| (atom.id(), position(atom)))
            .collect();
        let points: Vec<Point> = atoms.iter().map(|&(_, p)| p).collect();
        Layout {
            atoms,
            wedges: wedges::choose(molecule, &points),
            bonds: molecule.bonds().len(),
        }
    }

    /// The wedge on bond `id`, if it has one.
    pub fn wedge(&self, id: BondId) -> Option<Wedge> {
        self.wedges
            .binary_search_by_key(&id, |&(bond, _)| bond)
            .ok()
            .map(|i| self.wedges[i].1)
    }

    /// Every wedged bond and its wedge, in order of bond.
    pub fn wedges(&self) -> impl ExactSizeIterator<Item = (BondId, Wedge)> + '_ {
        self.wedges.iter().copied()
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

    /// Whether this layout could be for `molecule`: it has as many atoms and
    /// bonds. That is all a layout can check, as an id cannot tell which
    /// molecule it came from.
    pub fn fits(&self, molecule: &Molecule) -> bool {
        self.atoms.len() == molecule.len() && self.bonds == molecule.bonds().len()
    }

    /// The handedness the drawing shows tetrahedral centre `centre` with,
    /// read from its wedge, or `None` if it shows none.
    ///
    /// # Panics
    ///
    /// If `centre` is not of the molecule this layout is for.
    pub fn drawn_winding(&self, molecule: &Molecule, centre: &Tetrahedral) -> Option<Winding> {
        let points: Vec<Point> = self.iter().map(|(_, p)| p).collect();
        wedges::drawn_winding(molecule, centre, &points, &self.wedges)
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

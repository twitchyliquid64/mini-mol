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
//!    in perspective, adamantane and morphinans as in textbooks, cubane as
//!    a cube, and steroids in their tilted textbook pose. A template is matched by bonds alone,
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
//!    molecule is used. That draws bicyclo\[1.1.1\]pentane as a rhombus
//!    with a bridge across. Last, a double bond in a ring stated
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
//! elsewhere: crossed bonds, atoms too close or lying on bonds, atoms
//! hidden where their two bonds run straight on, uneven bonds, and
//! cis/trans or tetrahedral centres drawn wrong.
//!
//! A flat drawing of a cage cannot keep its bonds even, and a morphinan
//! cannot be drawn without one crossed bond: the bridge to its nitrogen
//! has to pass over ring B, as it does in textbooks. Adamantane is drawn
//! with its two back bonds crossed, as in textbooks too: without the
//! crossing it would have atoms half-way along straight lines. Cubane,
//! drawn as a cube, has two of its back bonds cross two of its front ones.

mod assemble;
mod faults;
mod frame;
mod point;
mod quality;
mod rings;
mod templates;
mod untangle;
mod wedges;

use std::ops::Deref;

use mm_core::{AtomId, AtomMap, AtomRef, BondId, Geometry, Molecule, Tetrahedral, Winding};

pub use point::Point;
pub use quality::{BOND_TOLERANCE, ON_BOND, Quality, TOO_CLOSE};
pub use wedges::{Wedge, WedgeStyle};

/// The length [`layout`] gives every bond, wherever the molecule allows.
pub const BOND_LENGTH: f64 = 1.0;

/// A molecule as drawn: the molecule, with where each of its atoms sits in
/// the plane and which bonds are wedged to show the handedness of
/// tetrahedral centres.
///
/// A layout borrows the molecule it is of, so whatever draws or measures
/// it has both, and they cannot be mismatched. Its points and wedges are
/// its [`Coordinates`], which it reads straight through to:
/// `layout.position(id)`, `layout.wedge(bond)`. To keep those apart from
/// the molecule, or beside one you own, take them with
/// [`into_coordinates`](Layout::into_coordinates).
#[derive(Debug, Clone, PartialEq)]
pub struct Layout<'m> {
    molecule: &'m Molecule,
    coordinates: Coordinates,
}

impl<'m> Layout<'m> {
    /// A layout from coordinates found elsewhere, such as a file:
    /// `position` is asked where each atom of `molecule` is.
    ///
    /// Wedges are chosen for those coordinates, one for each tetrahedral
    /// centre whose handedness is stated and can be shown: a centre drawn
    /// with its neighbours in a straight line, say, cannot.
    pub fn new(molecule: &'m Molecule, position: impl FnMut(AtomRef<'_>) -> Point) -> Layout<'m> {
        Layout::from_points(molecule, molecule.atoms().map(position).collect())
    }

    /// A layout with each atom of `molecule` where `points` has it.
    fn from_points(molecule: &'m Molecule, points: AtomMap<Point>) -> Layout<'m> {
        Layout {
            molecule,
            coordinates: Coordinates {
                wedges: wedges::choose(molecule, &points),
                points,
                bonds: molecule.bonds().len(),
            },
        }
    }

    /// The molecule this is a layout of.
    pub fn molecule(&self) -> &'m Molecule {
        self.molecule
    }

    /// The points and wedges, without the molecule.
    pub fn coordinates(&self) -> &Coordinates {
        &self.coordinates
    }

    /// The points and wedges on their own, to keep without borrowing the
    /// molecule. [`Coordinates::for_molecule`] makes a layout of them
    /// again.
    pub fn into_coordinates(self) -> Coordinates {
        self.coordinates
    }

    /// The handedness the drawing shows tetrahedral centre `centre` with,
    /// read from its wedge, or `None` if it shows none.
    ///
    /// # Panics
    ///
    /// If `centre` is not of this layout's molecule.
    pub fn drawn_winding(&self, centre: &Tetrahedral) -> Option<Winding> {
        let Coordinates { points, wedges, .. } = &self.coordinates;
        wedges::drawn_winding(self.molecule, centre, points, wedges)
    }

    /// How the drawing shows atoms `x` and `y` across double bond `bond`:
    /// cis if they are on the same side of the line through the bond,
    /// trans if not. `x` is bonded to one end of the bond and `y` to the
    /// other, either way round.
    ///
    /// # Panics
    ///
    /// If `bond`, `x` or `y` is not of this layout's molecule.
    pub fn drawn_geometry(&self, bond: BondId, x: AtomId, y: AtomId) -> Geometry {
        let (a, b) = self.molecule.bond(bond).atoms();
        faults::drawn_geometry(
            self.position(a),
            self.position(b),
            self.position(x),
            self.position(y),
        )
    }
}

impl Deref for Layout<'_> {
    type Target = Coordinates;

    fn deref(&self) -> &Coordinates {
        &self.coordinates
    }
}

/// Where each atom of a molecule sits in the plane, and which of its bonds
/// are wedged: a [`Layout`] without its molecule.
///
/// Every point is held against its atom's [`AtomId`], and every wedge
/// against its bond's [`BondId`]. Like those ids, coordinates are
/// meaningful only for the molecule they were made for, and unlike a
/// layout they do not hold it: [`for_molecule`](Coordinates::for_molecule)
/// puts the two together again.
#[derive(Debug, Clone, PartialEq)]
pub struct Coordinates {
    /// Where each atom is.
    points: AtomMap<Point>,
    /// Sorted by bond.
    wedges: Vec<(BondId, Wedge)>,
    /// The molecule's number of bonds, for [`fits`](Coordinates::fits).
    bonds: usize,
}

/// Coordinates were put to a molecule they are not for: it has a different
/// number of atoms or bonds.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct NotForThisMolecule {
    /// How many atoms and bonds the coordinates are for.
    pub coordinates: (usize, usize),
    /// How many the molecule has.
    pub molecule: (usize, usize),
}

impl std::fmt::Display for NotForThisMolecule {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let (atoms, bonds) = self.coordinates;
        let (has_atoms, has_bonds) = self.molecule;
        write!(
            f,
            "coordinates for {atoms} atoms and {bonds} bonds do not fit a molecule \
             of {has_atoms} atoms and {has_bonds} bonds"
        )
    }
}

impl std::error::Error for NotForThisMolecule {}

impl Coordinates {
    /// These coordinates as a layout of `molecule`, which they must
    /// [fit](Coordinates::fits).
    pub fn for_molecule(self, molecule: &Molecule) -> Result<Layout<'_>, NotForThisMolecule> {
        if !self.fits(molecule) {
            return Err(NotForThisMolecule {
                coordinates: (self.points.len(), self.bonds),
                molecule: (molecule.len(), molecule.bonds().len()),
            });
        }
        Ok(Layout {
            molecule,
            coordinates: self,
        })
    }

    /// Whether these could be for `molecule`: it has as many atoms and
    /// bonds. That is all that can be checked, as an id cannot tell which
    /// molecule it came from.
    pub fn fits(&self, molecule: &Molecule) -> bool {
        self.points.len() == molecule.len() && self.bonds == molecule.bonds().len()
    }

    /// The wedge on bond `id`, if it has one.
    pub fn wedge(&self, id: BondId) -> Option<Wedge> {
        wedges::wedge_on(&self.wedges, id)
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
        self.points[id]
    }

    /// Every atom and where it is, in the order of the molecule's atoms.
    pub fn iter(&self) -> impl ExactSizeIterator<Item = (AtomId, Point)> + '_ {
        self.points.iter().map(|(id, &point)| (id, point))
    }

    /// The number of atoms placed: the molecule's [`len`](Molecule::len).
    pub fn len(&self) -> usize {
        self.points.len()
    }

    pub fn is_empty(&self) -> bool {
        self.points.is_empty()
    }

    /// The corners of the smallest upright box holding every atom, lowest
    /// x and y first, or `None` for a molecule of no atoms.
    pub fn bounds(&self) -> Option<(Point, Point)> {
        let points = self.points.values();
        let first = *points.first()?;
        Some(points.iter().fold((first, first), |(min, max), p| {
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
pub fn layout(molecule: &Molecule) -> Layout<'_> {
    Layout::from_points(molecule, assemble::assemble(molecule))
}

//! Two-dimensional coordinates for drawing a [`Molecule`].
//!
//! A [`Molecule`] has no coordinates. [`layout`] calculates 2D coordinates
//! that follow the conventions of a hand-drawn skeletal formula. Bonds are
//! one unit long ([`BOND_LENGTH`]), rings are regular polygons, and chains
//! zigzag.
//!
//! The layout has five steps:
//!
//! 1. **Ring systems.** Each ring system is laid out separately.
//!
//!    If a ring system has a common skeleton, its coordinates come from a
//!    template that follows the usual drawing convention:
//!
//!    - norbornane (camphor), tropane (cocaine) and bicyclo\[2.2.2\]octane
//!      (quinuclidine) in perspective;
//!    - adamantane and morphinans as textbooks draw them;
//!    - cubane as a cube;
//!    - steroids in the tilted textbook orientation.
//!
//!    A template is matched by connectivity only, so it applies to every
//!    molecule with that skeleton. Each template supplies one or more
//!    poses, and each pose is tried under each symmetry of the skeleton.
//!    The best candidate is selected after the whole molecule is laid
//!    out. As a result, the methyl groups of camphor and the esters of
//!    cocaine are outside the cage, and the double bond of norbornene is
//!    on the front bridge and not on the short bridge behind it.
//!
//!    Any other ring system is laid out ring by ring. The first ring is a
//!    regular polygon. Each further ring is closed with an arc of
//!    unit-length bonds between the atoms it shares with the rings already
//!    placed. For a ring fused along one bond, that arc is also a regular
//!    polygon.
//!
//!    The ring-by-ring result for a bridged system can have these faults:
//!    stretched bonds, atoms close to each other or to bonds, crossed
//!    bonds, or a substituted atom enclosed by a ring. In that case, the
//!    system is laid out again as a whole. The candidates are Tutte
//!    embeddings, each with one of the larger rings as the outer face, and
//!    the results of stress majorisation. The candidates with the fewest
//!    faults are kept, and the best one is again selected after the whole
//!    molecule is laid out. For example, bicyclo\[1.1.1\]pentane is drawn
//!    as a rhombus with a bridge across it.
//!
//!    Finally, if a double bond in a ring is specified as trans (for
//!    example, in trans-cyclodecene), one of its atoms is reflected into
//!    the ring so that the bond is drawn trans.
//! 2. **Assembly.** Placement starts from the largest ring system or, if
//!    there are no rings, from one end of the longest chain. Atoms are
//!    then added outwards. The substituents of an atom are spread over the
//!    widest free angle around it. A chain turns 120° at each atom. A ring
//!    system is placed as a rigid unit. If the molecule specifies the
//!    geometry of a double bond ([`Molecule::geometry`]), the bond is
//!    drawn cis or trans to match.
//! 3. **Untangling.** Each acyclic bond is a hinge. The atoms on one side
//!    of the hinge can be reflected in the bond, or rotated about the atom
//!    at the other end. The step repeatedly applies the move that most
//!    reduces atom overlaps, atoms on bonds and bond crossings, until no
//!    move reduces them. Specified cis and trans geometry is kept. This
//!    step stops the chains of a long, branched molecule such as
//!    atorvastatin or paclitaxel from overlapping.
//! 4. **Orientation.** A connected component that was built out from a
//!    template keeps the orientation of the template. Any other component
//!    is rotated so that its longest axis is horizontal. The rotation is a
//!    multiple of 30°, so bonds keep their usual angles. The component is
//!    then mirrored or rotated by 180° by these rules, in order: more
//!    solid wedges than hashed wedges; rings on the left and chains on the
//!    right; solid wedges pointing up. The components are then placed side
//!    by side.
//! 5. **Wedges.** Each tetrahedral centre with a specified configuration
//!    gets one solid or hashed wedge bond that shows it. The narrow end of
//!    the wedge is at the centre. The preferred bond, in order of
//!    priority, does not lead to another stereocentre, is not a ring bond,
//!    and leads to the neighbour with the fewest bonds.
//!
//! [`Quality`] counts the faults of a layout, whether [`layout`] made it
//! or it came from another source. The faults are crossed bonds, atoms
//! too close together or on bonds, atoms hidden where their two bonds are
//! collinear, bonds of uneven length, and cis/trans geometry or
//! tetrahedral centres drawn incorrectly.
//!
//! [`Layout::to_3d_guess`] lifts a layout into 3D. The result is a rough
//! start for energy minimisation that agrees with the stereochemistry of
//! the molecule.
//!
//! Some faults are unavoidable. A 2D drawing of a cage cannot keep all
//! bond lengths equal. A morphinan always has one crossed bond, because
//! the bridge to its nitrogen must pass over ring B, as in textbook
//! drawings. Adamantane is drawn with its two back bonds crossed, also as
//! in textbooks, because a drawing without the crossing has atoms at the
//! midpoints of straight lines. Cubane, drawn as a cube, has two of its
//! back bonds crossing two of its front bonds.

mod assemble;
mod faults;
mod frame;
mod lift;
mod point;
mod quality;
mod rings;
mod shapes;
mod templates;
mod untangle;
mod wedges;

use std::ops::Deref;

use mm_core::{AtomId, AtomMap, AtomRef, BondId, Geometry, Molecule, Tetrahedral, Winding};
use thiserror::Error;

pub use point::Point;
pub use quality::{LENGTH_TOLERANCE, ON_BOND, Quality, TOO_CLOSE};
pub use wedges::{Wedge, WedgeStyle};

/// The length that [`layout`] gives each bond, where the geometry of the
/// molecule permits it.
pub const BOND_LENGTH: f64 = 1.0;

/// A molecule with 2D coordinates for each atom and the wedge bonds that
/// show the configuration of its tetrahedral centres.
///
/// A `Layout` borrows its molecule. Code that draws or measures the layout
/// therefore has both, and the coordinates always match the molecule. The
/// positions and wedges are stored as [`Coordinates`], and `Layout`
/// dereferences to them: `layout.position(id)`, `layout.wedge(bond)`.
/// To store the coordinates without the borrow, for example next to a
/// molecule that you own, call
/// [`into_coordinates`](Layout::into_coordinates).
#[derive(Debug, Clone, PartialEq)]
pub struct Layout<'m> {
    molecule: &'m Molecule,
    coordinates: Coordinates,
}

impl<'m> Layout<'m> {
    /// Creates a layout from coordinates that come from another source,
    /// such as a file.
    ///
    /// Calls `position` once for each atom of `molecule` to get its
    /// position.
    ///
    /// Chooses the wedges for those coordinates: one for each tetrahedral
    /// centre that has a specified configuration and that the drawing can
    /// show. A centre gets no wedge if, for example, its neighbours are
    /// drawn in a straight line.
    pub fn new(molecule: &'m Molecule, position: impl FnMut(AtomRef<'_>) -> Point) -> Layout<'m> {
        Layout::from_points(molecule, molecule.atoms().map(position).collect())
    }

    /// Creates a layout of `molecule` with each atom at its position in
    /// `points`.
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

    /// Returns a copy of this layout moved by the rigid motion that puts
    /// each given atom nearest to its target point.
    ///
    /// The motion is a rotation and a translation, with a reflection if
    /// the reflection gives a better fit. The fit minimises the sum of the
    /// squared distances between each atom and its target. The shape of
    /// the drawing does not change. The wedges are chosen again for the
    /// new positions, so the drawing shows the same configurations.
    ///
    /// Use this to draw two related molecules in the same orientation,
    /// such as a reactant and its product: the targets are the positions
    /// of the corresponding atoms in the other layout.
    ///
    /// With no targets, the layout does not move. With one target, the
    /// layout moves without a rotation. Targets for an atom more than one
    /// time all count.
    ///
    /// ```
    /// use mm_layout::{Point, layout};
    ///
    /// let ethanol = mm_parse::smiles::molecule("CCO").unwrap();
    /// let drawn = layout(&ethanol);
    /// let ids: Vec<_> = ethanol.atoms().map(|atom| atom.id()).collect();
    /// // Turn the drawing so that the C–O bond is vertical.
    /// let moved = drawn.aligned_to([(ids[1], Point::new(0.0, 0.0)), (ids[2], Point::new(0.0, 1.0))]);
    /// let bond = moved.position(ids[2]) - moved.position(ids[1]);
    /// assert!(bond.x.abs() < 1e-9 && bond.y > 0.0);
    /// ```
    ///
    /// # Panics
    ///
    /// Panics if an atom of `targets` does not belong to the molecule of
    /// this layout.
    pub fn aligned_to(&self, targets: impl IntoIterator<Item = (AtomId, Point)>) -> Layout<'m> {
        let pairs: Vec<(Point, Point)> = targets
            .into_iter()
            .map(|(atom, target)| (self.position(atom), target))
            .collect();
        let Some(motion) = point::best_fit(&pairs) else {
            return self.clone();
        };
        Layout::new(self.molecule, |atom| motion.apply(self.position(atom.id())))
    }

    /// Returns the molecule of this layout.
    pub fn molecule(&self) -> &'m Molecule {
        self.molecule
    }

    /// Returns the positions and wedges, without the molecule.
    pub fn coordinates(&self) -> &Coordinates {
        &self.coordinates
    }

    /// Converts the layout into its positions and wedges, which do not
    /// borrow the molecule.
    ///
    /// [`Coordinates::for_molecule`] converts them back into a layout.
    pub fn into_coordinates(self) -> Coordinates {
        self.coordinates
    }

    /// Returns the configuration that the drawing shows for the
    /// tetrahedral centre `centre`, determined from its wedge.
    ///
    /// If the drawing shows no configuration for the centre, returns
    /// `None`.
    ///
    /// # Panics
    ///
    /// Panics if `centre` does not belong to the molecule of this layout.
    pub fn shown_winding(&self, centre: &Tetrahedral) -> Option<Winding> {
        let Coordinates { points, wedges, .. } = &self.coordinates;
        wedges::shown_winding(self.molecule, centre, points, wedges)
    }

    /// Returns the geometry that the drawing shows for atoms `x` and `y`
    /// across the double bond `bond`.
    ///
    /// The geometry is cis if `x` and `y` are on the same side of the line
    /// through the bond, and trans if they are not. `x` must be bonded to
    /// one atom of the bond and `y` to the other, in either order.
    ///
    /// # Panics
    ///
    /// Panics if `bond`, `x` or `y` does not belong to the molecule of
    /// this layout.
    pub fn shown_geometry(&self, bond: BondId, x: AtomId, y: AtomId) -> Geometry {
        let (a, b) = self.molecule.bond(bond).atoms();
        faults::shown_geometry(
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

/// The 2D position of each atom of a molecule and the wedges on its bonds:
/// a [`Layout`] without its molecule.
///
/// Each position is indexed by the [`AtomId`] of its atom, and each wedge
/// by the [`BondId`] of its bond. Like those ids, coordinates are valid
/// only for the molecule they were made for. Coordinates do not hold a
/// reference to that molecule.
/// [`for_molecule`](Coordinates::for_molecule) combines coordinates with
/// a molecule to make a layout.
#[derive(Debug, Clone, PartialEq)]
pub struct Coordinates {
    /// The position of each atom.
    points: AtomMap<Point>,
    /// Sorted by bond.
    wedges: Vec<(BondId, Wedge)>,
    /// The number of bonds of the molecule, for
    /// [`fits`](Coordinates::fits).
    bonds: usize,
}

/// The numbers of atoms and bonds of a molecule, or of the molecule that a
/// set of coordinates was made for.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Size {
    /// The number of atoms.
    pub atoms: usize,
    /// The number of bonds.
    pub bonds: usize,
}

/// The error returned when coordinates are combined with a molecule that
/// has a different number of atoms or bonds.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
#[error(
    "coordinates for {} atoms and {} bonds do not fit a molecule of {} atoms and {} bonds",
    coordinates.atoms, coordinates.bonds, molecule.atoms, molecule.bonds
)]
pub struct NotForThisMolecule {
    /// The size of the molecule that the coordinates were made for.
    pub coordinates: Size,
    /// The size of the molecule.
    pub molecule: Size,
}

impl Coordinates {
    /// Converts these coordinates into a layout of `molecule`.
    ///
    /// # Errors
    ///
    /// Returns [`NotForThisMolecule`] if the coordinates do not
    /// [fit](Coordinates::fits) `molecule`.
    pub fn for_molecule(self, molecule: &Molecule) -> Result<Layout<'_>, NotForThisMolecule> {
        if !self.fits(molecule) {
            return Err(NotForThisMolecule {
                coordinates: Size {
                    atoms: self.points.len(),
                    bonds: self.bonds,
                },
                molecule: Size {
                    atoms: molecule.len(),
                    bonds: molecule.bonds().len(),
                },
            });
        }
        Ok(Layout {
            molecule,
            coordinates: self,
        })
    }

    /// Returns whether `molecule` has the same number of atoms and bonds
    /// as the molecule these coordinates were made for.
    ///
    /// No stricter check is possible, because an id does not record the
    /// molecule it came from.
    pub fn fits(&self, molecule: &Molecule) -> bool {
        self.points.len() == molecule.len() && self.bonds == molecule.bonds().len()
    }

    /// Returns the wedge on bond `id`, or `None` if the bond has no wedge.
    pub fn wedge(&self, id: BondId) -> Option<Wedge> {
        wedges::wedge_on(&self.wedges, id)
    }

    /// Returns each wedge bond with its wedge, in order of [`BondId`].
    pub fn wedges(&self) -> impl ExactSizeIterator<Item = (BondId, Wedge)> + '_ {
        self.wedges.iter().copied()
    }

    /// Returns the position of atom `id`.
    ///
    /// # Panics
    ///
    /// Panics if `id` is out of range. This occurs only if `id` came from
    /// a different molecule.
    pub fn position(&self, id: AtomId) -> Point {
        self.points[id]
    }

    /// Returns each atom with its position, in the order of the atoms of
    /// the molecule.
    pub fn iter(&self) -> impl ExactSizeIterator<Item = (AtomId, Point)> + '_ {
        self.points.iter().map(|(id, &point)| (id, point))
    }

    /// Returns the number of atoms that have a position. This is equal to
    /// the [`len`](Molecule::len) of the molecule.
    pub fn len(&self) -> usize {
        self.points.len()
    }

    pub fn is_empty(&self) -> bool {
        self.points.is_empty()
    }

    /// Returns the axis-aligned bounding box of the atom positions.
    ///
    /// The first point has the minimum x and y, and the second has the
    /// maximum x and y. If the molecule has no atoms, returns `None`.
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

/// Calculates 2D coordinates for `molecule`. The [crate docs](crate)
/// describe the method.
///
/// The result is deterministic: the same molecule, built in the same way,
/// always gets the same layout.
pub fn layout(molecule: &Molecule) -> Layout<'_> {
    Layout::from_points(molecule, assemble::assemble(molecule))
}

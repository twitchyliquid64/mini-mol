//! The intermediate drawing of a molecule: the positions of the lines of
//! each bond and of the label of each atom, independent of the output
//! format.
//!
//! A [`Scene`] is the part of a drawing that all output formats share.
//! The formats differ in the dimensions of the drawing, which a [`Pen`]
//! specifies, and in how a label is typeset, which the caller supplies
//! as a function.

use mm_core::AtomMap;
use mm_layout::{Layout, Point};

use crate::bond::{self, Shape};
use crate::label::{self, Label};

/// An axis-aligned rectangle in image coordinates, in which y increases
/// downwards.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Rect {
    pub left: f64,
    pub top: f64,
    pub right: f64,
    pub bottom: f64,
}

impl Rect {
    /// Returns the zero-size rectangle at `point`.
    pub(crate) fn at(point: Point) -> Rect {
        Rect {
            left: point.x,
            top: point.y,
            right: point.x,
            bottom: point.y,
        }
    }

    pub(crate) fn union(self, other: Rect) -> Rect {
        Rect {
            left: self.left.min(other.left),
            top: self.top.min(other.top),
            right: self.right.max(other.right),
            bottom: self.bottom.max(other.bottom),
        }
    }

    pub(crate) fn grown(self, by: f64) -> Rect {
        Rect {
            left: self.left - by,
            top: self.top - by,
            right: self.right + by,
            bottom: self.bottom + by,
        }
    }
}

/// The dimensions of drawn bonds, in the units of the image.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Pen {
    /// The drawn length of a bond of length [`mm_layout::BOND_LENGTH`].
    pub bond_length: f64,
    /// The stroke width of a line.
    pub line_width: f64,
    /// The gap between the lines of a double bond.
    pub double_gap: f64,
    /// The width of a wedge at its wide end.
    pub wedge_width: f64,
    /// The spacing between the hash lines of a hashed wedge.
    pub hash_spacing: f64,
}

/// A typeset label: the space it occupies, and the format-specific data
/// `T` that the output format needs to draw it.
#[derive(Debug, Clone)]
pub(crate) struct Placed<T> {
    /// The rectangle that bond lines do not enter. It covers the main
    /// line of the label.
    pub keep_clear: Rect,
    /// The bounding rectangle of the whole label.
    pub extent: Rect,
    pub glyphs: T,
}

/// The drawing of a molecule in image coordinates: scaled to the [`Pen`],
/// with y increasing downwards.
#[derive(Debug, Clone)]
pub(crate) struct Scene<T> {
    /// The shapes of every bond, in bond order.
    pub shapes: Vec<Shape>,
    /// Every label, in atom order.
    pub labels: Vec<Placed<T>>,
    /// The bounding rectangle of every atom and label, or `None` if the
    /// molecule has no atoms. The lines of a bond can extend outside it
    /// by the [`double_gap`](Pen::double_gap) of the pen or by half its
    /// [`wedge_width`](Pen::wedge_width).
    pub extent: Option<Rect>,
}

impl<T> Scene<T> {
    /// Creates the drawing of the molecule of `layout`, with its atoms at
    /// the positions in `layout`.
    ///
    /// `typeset` typesets each label. It takes the label and the position
    /// of its atom in image coordinates.
    pub(crate) fn new(
        layout: &Layout<'_>,
        pen: &Pen,
        mut typeset: impl FnMut(&Label, Point) -> Placed<T>,
    ) -> Scene<T> {
        let molecule = layout.molecule();
        // Scale the points to the page and flip them, because y increases
        // downwards in an image.
        let points: AtomMap<Point> = layout
            .iter()
            .map(|(_, p)| Point::new(p.x * pen.bond_length, -p.y * pen.bond_length))
            .collect();

        let labels: Vec<Option<Placed<T>>> = molecule
            .atoms()
            .map(|atom| {
                let at = points[atom.id()];
                let bonds: Vec<Point> = atom
                    .neighbours()
                    .map(|n| points[n.id()] - at)
                    .filter(|step| step.length() > 1e-9)
                    .map(|step| step * (1.0 / step.length()))
                    .collect();
                label::label(atom, &bonds).map(|label| typeset(&label, at))
            })
            .collect();
        let keep_clear: AtomMap<Option<Rect>> = labels
            .iter()
            .map(|label| label.as_ref().map(|l| l.keep_clear))
            .collect();

        let shapes: Vec<Shape> = molecule
            .bonds()
            .flat_map(|bond| {
                let wedge = layout.wedge(bond.id());
                bond::shapes(bond, wedge, &points, &keep_clear, pen)
            })
            .collect();

        let labels: Vec<Placed<T>> = labels.into_iter().flatten().collect();
        let extent = points
            .values()
            .iter()
            .map(|&p| Rect::at(p))
            .chain(labels.iter().map(|label| label.extent))
            .reduce(Rect::union);
        Scene {
            shapes,
            labels,
            extent,
        }
    }
}

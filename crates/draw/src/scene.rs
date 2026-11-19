//! A drawing before it is any kind of image: where each bond's lines and
//! each atom's label go.
//!
//! A [`Scene`] is the half of drawing that every kind of image shares. What
//! differs between them is how big things are, which a [`Pen`] says, and
//! how a label is set in type, which is asked of whoever makes the scene.

use mm_core::{AtomMap, Molecule};
use mm_layout::{Layout, Point};

use crate::bond::{self, Shape};
use crate::label::{self, Label};

/// An upright box, in image coordinates: y runs down.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Rect {
    pub left: f64,
    pub top: f64,
    pub right: f64,
    pub bottom: f64,
}

impl Rect {
    /// The box that is just `point`.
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

/// The sizes bonds are drawn at, in the units of the image.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Pen {
    /// The length of a bond one [`mm_layout::BOND_LENGTH`] long.
    pub bond_length: f64,
    /// The thickness of a line.
    pub line_width: f64,
    /// The gap between the lines of a double bond.
    pub double_gap: f64,
    /// How wide a wedge is at its wide end.
    pub wedge_width: f64,
    /// How far apart the rungs of a hashed wedge are.
    pub hash_spacing: f64,
}

/// A label set in type: the room it takes, and whatever the image needs
/// to draw it, `T`.
#[derive(Debug, Clone)]
pub(crate) struct Placed<T> {
    /// The box bonds stop short of: the label's main line.
    pub keep_clear: Rect,
    /// The box holding all of it.
    pub extent: Rect,
    pub glyphs: T,
}

/// A molecule's drawing, in image coordinates: scaled to the [`Pen`], with
/// y running down.
#[derive(Debug, Clone)]
pub(crate) struct Scene<T> {
    /// The pieces of every bond, in order of bond.
    pub shapes: Vec<Shape>,
    /// Every label, in order of atom.
    pub labels: Vec<Placed<T>>,
    /// The box holding every atom and label, or `None` if there are no
    /// atoms. A bond's lines can lie outside it by the pen's
    /// [`double_gap`](Pen::double_gap) or half its
    /// [`wedge_width`](Pen::wedge_width).
    pub extent: Option<Rect>,
}

impl<T> Scene<T> {
    /// The drawing of `molecule` with its atoms where `layout` puts them.
    /// `typeset` sets each label in type, given the point its atom is at.
    ///
    /// # Panics
    ///
    /// If `layout` does not [fit](Layout::fits) `molecule`.
    pub(crate) fn new(
        molecule: &Molecule,
        layout: &Layout,
        pen: &Pen,
        mut typeset: impl FnMut(&Label, Point) -> Placed<T>,
    ) -> Scene<T> {
        assert!(layout.fits(molecule), "the layout is not for this molecule");
        // Onto the page: scaled up, and flipped, since y runs down in an
        // image.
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

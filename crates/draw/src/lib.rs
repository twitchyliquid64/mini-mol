//! Drawings of a [`Molecule`](mm_core::Molecule) from the coordinates of
//! its atoms.
//!
//! [`svg()`] draws a skeletal formula as an SVG document. Its input is a
//! [`Layout`]: a molecule with 2D coordinates for its atoms.
//! [`mm_layout::layout`] calculates the coordinates, and [`Layout::new`]
//! accepts coordinates from another source.
//!
//! ```
//! let caffeine = mm_parse::smiles::molecule("Cn1cnc2c1c(=O)n(C)c(=O)n2C").unwrap();
//! let image = mm_draw::svg(&mm_layout::layout(&caffeine));
//! assert!(image.starts_with("<svg"));
//! ```
//!
//! A carbon atom usually has no label. It is drawn as a corner or an end
//! of the bond lines. Every other atom has a label with its element
//! symbol, implicit hydrogens, charge and specified isotope. A carbon also
//! has a label if it has a charge, a specified isotope or no bonds.
//! Aromatic rings are drawn in the Kekulé form that the molecule stores,
//! with alternating single and double bonds.
//!
//! A tetrahedral centre is shown by the wedge that the layout has for it
//! ([`Coordinates::wedge`](mm_layout::Coordinates::wedge)). A solid
//! wedge is a bond towards the viewer, and a hashed wedge is a bond away
//! from the viewer. The narrow end is at the centre.
//!
//! The crate has no font metrics, so label widths are estimates. [`SvgStyle`]
//! holds the settings that you can change.
//!
//! [`text()`] draws the same formula with the characters of a terminal.
//! Bonds are braille dots, and labels are ordinary characters.
//!
//! ```
//! let ethanol = mm_parse::smiles::molecule("CCO").unwrap();
//! let drawing = mm_draw::text(&mm_layout::layout(&ethanol));
//! assert!(drawing.contains("HO"));
//! ```
//!
//! Both functions use the same intermediate drawing of the molecule,
//! which holds the position of the lines of each bond and of the label of
//! each atom. Each function writes that drawing in its own output format.
//!
//! # In three dimensions
//!
//! [`model()`] draws a [`Conformer`], which is a molecule with 3D
//! coordinates, as a ball-and-stick model viewed along the z axis:
//!
//! ```
//! use mm_space::{Conformer, Point3, Positions, add_hydrogens};
//!
//! let water = mm_parse::smiles::molecule("O").unwrap();
//! let positions = Positions::new(&water, |_| Point3::ORIGIN).unwrap();
//! let water = add_hydrogens(Conformer::new(&water, &positions).unwrap()).unwrap();
//!
//! // Rotate the molecule to show its largest projection.
//! let water = water.all_atom();
//! let facing = water.moved(&water.broadside()).unwrap();
//! let image = mm_draw::model(facing.conformer());
//! assert_eq!(image.matches("<circle").count(), 3);
//! ```
//!
//! The same coordinates can also give a skeletal formula, as a projection
//! onto the xy plane. Pass the x and y of each atom to [`Layout::new`].
//!
//! ```
//! use mm_layout::{Layout, Point};
//! use mm_space::{Point3, Positions};
//!
//! let ethanol = mm_parse::smiles::molecule("CCO").unwrap();
//! let points = [[-1.27, 0.25, 0.0], [0.0, -0.57, 0.0], [1.14, 0.29, 0.0]];
//! let positions = Positions::from_points(points.map(Point3::from)).unwrap();
//!
//! // Bonds in a layout are about one unit long. These are about 1.5 Å.
//! let flat = Layout::new(&ethanol, |atom| {
//!     let at = positions.position(atom.id());
//!     Point::new(at.x / 1.5, at.y / 1.5)
//! });
//! assert_eq!(mm_draw::svg(&flat).matches("<line").count(), 2);
//! ```

mod bond;
mod label;
mod model;
#[cfg(feature = "reactions")]
mod reaction;
mod scene;
mod scheme;
mod svg;
mod text;

use mm_core::{AtomId, BondId};
use mm_layout::Layout;
use mm_space::Conformer;

pub use model::{ModelStyle, Paint, Rgb};
#[cfg(feature = "reactions")]
pub use reaction::{StepLabel, reaction_scheme, reaction_scheme_with_states, route_schemes};
pub use scheme::{Item, Scheme, SchemeStyle, Step};

/// The atoms and bonds of a molecule that get a coloured background in a
/// drawing, for example the atoms that a reaction changes. The default
/// highlights nothing.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Highlight {
    pub atoms: Vec<AtomId>,
    pub bonds: Vec<BondId>,
}

/// The appearance of an SVG drawing. Lengths are in SVG user units, which
/// are pixels at the natural size of the image.
#[derive(Debug, Clone, PartialEq)]
pub struct SvgStyle {
    /// The drawn length of a bond of length [`mm_layout::BOND_LENGTH`].
    pub bond_length: f64,
    /// The stroke width of bond lines.
    pub line_width: f64,
    /// The font size of atom labels. Subscripts and superscripts are
    /// smaller.
    pub font_size: f64,
    /// The gap between the lines of a double bond, as a fraction of
    /// [`bond_length`](SvgStyle::bond_length).
    pub double_gap: f64,
    /// The empty margin around the drawing.
    pub padding: f64,
    /// Whether each label has the conventional colour of its element, for
    /// example red for oxygen and blue for nitrogen. If false, all labels
    /// are black.
    pub colour: bool,
    /// The background colour, or `None` for a transparent background.
    pub background: Option<Rgb>,
}

impl Default for SvgStyle {
    fn default() -> SvgStyle {
        SvgStyle {
            bond_length: 36.0,
            line_width: 1.4,
            font_size: 15.0,
            double_gap: 0.14,
            padding: 12.0,
            colour: true,
            background: Some(Rgb::WHITE),
        }
    }
}

/// The appearance of a text drawing.
#[derive(Debug, Clone, PartialEq)]
pub struct TextStyle {
    /// The drawn length of a horizontal bond of length
    /// [`mm_layout::BOND_LENGTH`], in characters. A vertical bond takes
    /// half as many lines, because a character is about twice as tall as
    /// it is wide.
    pub bond_length: f64,
    /// The maximum number of characters in a line, or `None` for no
    /// limit. If the drawing is too wide, its bonds are shortened to fit,
    /// to a minimum of three characters. If the drawing is still too
    /// wide, it exceeds the limit.
    pub columns: Option<usize>,
    /// Whether each label has the conventional colour of its element,
    /// written with ANSI terminal escape codes. Set this to false for
    /// text that does not go to a terminal.
    pub colour: bool,
}

impl Default for TextStyle {
    fn default() -> TextStyle {
        TextStyle {
            bond_length: 8.0,
            columns: None,
            colour: false,
        }
    }
}

/// Draws the molecule of `layout` as an SVG document, with its atoms at
/// the positions in `layout`, in the default [`SvgStyle`].
pub fn svg(layout: &Layout<'_>) -> String {
    svg_with(layout, &SvgStyle::default())
}

/// Draws the molecule of `layout` as an SVG document, as [`svg()`] does,
/// in the given `style`.
pub fn svg_with(layout: &Layout<'_>, style: &SvgStyle) -> String {
    svg::svg(layout, style)
}

/// Draws a reaction scheme as an SVG document, in the default
/// [`SchemeStyle`].
///
/// The items of each part of the scheme are drawn from left to right,
/// with a plus sign between two items. The middles of the items are on
/// one horizontal line, the axis of the row. A reaction arrow separates
/// the parts. The items above an arrow are drawn smaller, and the lines of
/// text below it are centred on it. Each molecule keeps the orientation of
/// its layout. [`Layout::aligned_to`] turns a product to the orientation
/// of its reactant.
///
/// With the `reactions` feature, `reaction_scheme` and `route_schemes`
/// make the scheme of a reaction or a synthesis route of `mm-rxn`.
pub fn scheme_svg(scheme: &Scheme<'_>) -> String {
    scheme_svg_with(scheme, &SchemeStyle::default())
}

/// Draws a reaction scheme as an SVG document, as [`scheme_svg()`] does,
/// in the given `style`.
pub fn scheme_svg_with(scheme: &Scheme<'_>, style: &SchemeStyle) -> String {
    scheme::scheme_svg(scheme, style)
}

/// Draws the molecule of `layout` as text, with its atoms at the
/// positions in `layout`, in the default [`TextStyle`].
///
/// The bonds are lines of braille characters, and the labels are written
/// between them. Each line of the result ends with a newline. If the
/// molecule has no atoms, the result is the empty string.
///
/// The text must be shown in a fixed-width font that has the braille
/// characters, as terminal fonts do. A solid wedge is a line that
/// becomes thicker towards its wide end, and a hashed wedge is a dotted
/// line.
pub fn text(layout: &Layout<'_>) -> String {
    text_with(layout, &TextStyle::default())
}

/// Draws the molecule of `layout` as text, as [`text()`] does, in the
/// given `style`.
pub fn text_with(layout: &Layout<'_>, style: &TextStyle) -> String {
    text::text(layout, style)
}

/// Draws a conformer as a ball-and-stick model in an SVG document, in the
/// default [`ModelStyle`].
///
/// Each atom is a ball and each bond is a stick. The view is along the z
/// axis from positive z, with x to the right and y up. The projection is
/// orthographic, so distant atoms are the same size as near atoms. Parts
/// are drawn in order of increasing z, so near parts cover distant parts.
///
/// To view the model from another direction, rotate the coordinates
/// first. [`Positions::moved`](mm_space::Positions::moved) applies a
/// [`Rigid`](mm_space::Rigid) motion, and
/// [`Positions::broadside`](mm_space::Positions::broadside) returns the
/// motion that shows the largest projection.
///
/// Only explicit atoms are drawn, so implicit hydrogens do not appear.
/// [`add_hydrogens`](mm_space::add_hydrogens) makes them explicit. A
/// double bond is two sticks and a triple bond is three. An aromatic ring
/// is drawn in the Kekulé form that the molecule stores, with alternating
/// single and double bonds.
pub fn model(conformer: Conformer<'_>) -> String {
    model_with(conformer, &ModelStyle::default())
}

/// Draws a conformer as a ball-and-stick model, as [`model()`] does, in
/// the given `style`.
///
/// # Panics
///
/// Panics if the [`Paint::Each`] map of the style was not made for the
/// molecule of the conformer.
pub fn model_with(conformer: Conformer<'_>, style: &ModelStyle) -> String {
    model::model(conformer, style)
}

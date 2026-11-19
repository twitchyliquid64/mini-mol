//! Drawing a [`Molecule`](mm_core::Molecule) as an image, from coordinates
//! for its atoms.
//!
//! [`svg()`] draws a skeletal formula as an SVG document. What it draws is
//! a [`Layout`], a molecule with coordinates for its atoms, which
//! [`mm_layout::layout`] makes up, or [`Layout::new`] takes from elsewhere:
//!
//! ```
//! let caffeine = mm_parse::smiles::parse("Cn1cnc2c1c(=O)n(C)c(=O)n2C").unwrap().into_molecule();
//! let image = mm_draw::svg(&mm_layout::layout(&caffeine));
//! assert!(image.starts_with("<svg"));
//! ```
//!
//! Carbons are the unmarked corners and ends of lines. Every other atom is
//! labelled with its symbol, hydrogens, charge and stated isotope, as is a
//! carbon that is charged, a stated isotope or bonded to nothing. Aromatic
//! rings are drawn as the molecule holds them, with alternating single and
//! double bonds.
//!
//! A tetrahedral centre is shown by the wedge its layout gives it
//! ([`Coordinates::wedge`](mm_layout::Coordinates::wedge)): a filled wedge for a bond towards the viewer, a
//! hashed one for a bond away, narrow at the centre.
//!
//! There is no font to measure text with, so label widths are estimated;
//! see [`Style`] for what can be changed.
//!
//! [`text()`] draws the same formula in the characters of a terminal: bonds
//! in braille dots, and labels as themselves.
//!
//! ```
//! let ethanol = mm_parse::smiles::parse("CCO").unwrap().into_molecule();
//! let drawing = mm_draw::text(&mm_layout::layout(&ethanol));
//! assert!(drawing.contains("HO"));
//! ```
//!
//! Both are made from one drawing of the molecule, which says where each
//! bond's lines and each atom's label go; an image is that drawing written
//! out one way or another.

mod bond;
mod label;
mod scene;
mod svg;
mod text;

use mm_layout::Layout;

/// How an SVG drawing looks. Lengths are in SVG user units, which are
/// pixels at the image's natural size.
#[derive(Debug, Clone, PartialEq)]
pub struct Style {
    /// The length of a bond one [`mm_layout::BOND_LENGTH`] long.
    pub bond_length: f64,
    /// The thickness of bond lines.
    pub line_width: f64,
    /// The size of atom labels. Subscripts and superscripts are smaller.
    pub font_size: f64,
    /// The gap between the lines of a double bond, as a fraction of
    /// [`bond_length`](Style::bond_length).
    pub double_gap: f64,
    /// The empty margin around the drawing.
    pub padding: f64,
    /// Whether labels take their element's usual colour: red oxygen, blue
    /// nitrogen. Otherwise everything is black.
    pub colour: bool,
    /// The colour behind the drawing, as CSS, or `None` to leave it clear.
    pub background: Option<String>,
}

impl Default for Style {
    fn default() -> Style {
        Style {
            bond_length: 36.0,
            line_width: 1.4,
            font_size: 15.0,
            double_gap: 0.14,
            padding: 12.0,
            colour: true,
            background: Some("#ffffff".to_owned()),
        }
    }
}

/// How a drawing in text looks.
#[derive(Debug, Clone, PartialEq)]
pub struct TextStyle {
    /// The length of a bond one [`mm_layout::BOND_LENGTH`] long, in
    /// characters across. A bond drawn up the page takes half as many
    /// lines, a character being about twice as tall as wide.
    pub bond_length: f64,
    /// The most characters a line may take, or `None` for as many as the
    /// drawing wants. A drawing too wide has its bonds shortened to fit,
    /// down to three characters; a molecule too big even then is drawn
    /// wider than asked.
    pub columns: Option<usize>,
    /// Whether labels take their element's usual colour, by the escape
    /// codes a terminal understands. Leave it off for text going anywhere
    /// else.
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

/// Draws a molecule as an SVG document, with its atoms where `layout` puts
/// them, in the default [`Style`].
pub fn svg(layout: &Layout<'_>) -> String {
    svg_with(layout, &Style::default())
}

/// As [`svg()`], in a `style` of your choosing.
pub fn svg_with(layout: &Layout<'_>, style: &Style) -> String {
    svg::svg(layout, style)
}

/// Draws a molecule in text, with its atoms where `layout` puts them, in
/// the default [`TextStyle`]: lines of braille characters for the bonds,
/// with the labels written among them. Each line ends in a newline; a
/// molecule of no atoms is the empty string.
///
/// It wants a font of fixed width with the braille characters in it, as a
/// terminal's has. A solid wedge is drawn as a line that thickens, and a
/// hashed one as a dotted line.
pub fn text(layout: &Layout<'_>) -> String {
    text_with(layout, &TextStyle::default())
}

/// As [`text()`], in a `style` of your choosing.
pub fn text_with(layout: &Layout<'_>, style: &TextStyle) -> String {
    text::text(layout, style)
}

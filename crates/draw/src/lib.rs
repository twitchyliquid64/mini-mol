//! Drawing a [`Molecule`] as an image, from coordinates for its atoms.
//!
//! [`svg`] draws a skeletal formula as an SVG document. The coordinates are
//! a [`Layout`], which [`mm_layout::layout`] makes up, or
//! [`Layout::new`] takes from elsewhere:
//!
//! ```
//! let caffeine = mm_parse::smiles::parse("Cn1cnc2c1c(=O)n(C)c(=O)n2C").unwrap().into_molecule();
//! let image = mm_draw::svg(&caffeine, &mm_layout::layout(&caffeine));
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
//! ([`Layout::wedge`]): a filled wedge for a bond towards the viewer, a
//! hashed one for a bond away, narrow at the centre.
//!
//! There is no font to measure text with, so label widths are estimated;
//! see [`Style`] for what can be changed.

mod bond;
mod label;

use std::fmt::Write as _;

use mm_core::{BondId, Molecule};
use mm_layout::{Layout, Point};

use label::{Anchor, Label, Rect};

/// How a drawing looks. Lengths are in SVG user units, which are pixels at
/// the image's natural size.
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

/// Draws `molecule` as an SVG document, with its atoms where `layout` puts
/// them, in the default [`Style`].
///
/// # Panics
///
/// If `layout` does not [fit](Layout::fits) `molecule`, which means it was
/// made for a different molecule.
pub fn svg(molecule: &Molecule, layout: &Layout) -> String {
    svg_with(molecule, layout, &Style::default())
}

/// As [`svg`], in a `style` of your choosing.
pub fn svg_with(molecule: &Molecule, layout: &Layout, style: &Style) -> String {
    assert!(layout.fits(molecule), "the layout is not for this molecule");
    // Onto the page: scaled up, and flipped, since y runs down in SVG.
    // Indexed by atom, as the layout is.
    let points: Vec<Point> = layout
        .iter()
        .map(|(_, p)| Point::new(p.x * style.bond_length, -p.y * style.bond_length))
        .collect();

    let labels: Vec<Option<Label>> = molecule
        .atoms()
        .map(|atom| {
            let at = points[atom.id().index()];
            let bonds: Vec<Point> = atom
                .neighbours()
                .map(|(n, _)| points[n.id().index()] - at)
                .filter(|step| step.length() > 1e-9)
                .map(|step| step * (1.0 / step.length()))
                .collect();
            label::label(atom, at, &bonds, style)
        })
        .collect();
    let keep_clear: Vec<Option<Rect>> = labels
        .iter()
        .map(|label| label.as_ref().map(|l| l.keep_clear))
        .collect();

    let shapes: Vec<bond::Shape> = (0..molecule.bonds().len())
        .flat_map(|i| {
            let (a, b) = molecule.bonds()[i].atoms();
            let id: BondId = molecule
                .bond_between(a, b)
                .expect("a bond joins its own atoms");
            bond::shapes(molecule, id, layout.wedge(id), &points, &keep_clear, style)
        })
        .collect();

    // The page is whatever holds every atom and label, plus the margin.
    let mut extent: Option<Rect> = None;
    let mut include = |rect: Rect| extent = Some(extent.map_or(rect, |e| e.union(rect)));
    for p in &points {
        include(Rect {
            left: p.x,
            top: p.y,
            right: p.x,
            bottom: p.y,
        });
    }
    for label in labels.iter().flatten() {
        include(label.extent);
    }
    let page = extent
        .unwrap_or(Rect {
            left: 0.0,
            top: 0.0,
            right: 0.0,
            bottom: 0.0,
        })
        .grown(style.padding + style.line_width);
    let (width, height) = (page.right - page.left, page.bottom - page.top);

    let mut out = String::new();
    let _ = writeln!(
        out,
        r#"<svg xmlns="http://www.w3.org/2000/svg" viewBox="{} {} {} {}" width="{}" height="{}">"#,
        num(page.left),
        num(page.top),
        num(width),
        num(height),
        num(width),
        num(height),
    );
    if let Some(background) = &style.background {
        let _ = writeln!(
            out,
            r#"<rect x="{}" y="{}" width="{}" height="{}" fill="{}"/>"#,
            num(page.left),
            num(page.top),
            num(width),
            num(height),
            escape(background),
        );
    }
    if shapes.iter().any(|s| matches!(s, bond::Shape::Line(_))) {
        let _ = writeln!(
            out,
            r##"<g stroke="#000000" stroke-width="{}" stroke-linecap="round">"##,
            num(style.line_width),
        );
        for shape in &shapes {
            if let bond::Shape::Line((from, to)) = shape {
                let _ = writeln!(
                    out,
                    r#"<line x1="{}" y1="{}" x2="{}" y2="{}"/>"#,
                    num(from.x),
                    num(from.y),
                    num(to.x),
                    num(to.y),
                );
            }
        }
        out.push_str("</g>\n");
    }
    if shapes.iter().any(|s| matches!(s, bond::Shape::Polygon(_))) {
        // Wedges, outlined as thick as a line so their points are not lost.
        let _ = writeln!(
            out,
            r##"<g fill="#000000" stroke="#000000" stroke-width="{}" stroke-linejoin="round">"##,
            num(style.line_width / 2.0),
        );
        for shape in &shapes {
            if let bond::Shape::Polygon(corners) = shape {
                let corners: Vec<String> = corners
                    .iter()
                    .map(|p| format!("{},{}", num(p.x), num(p.y)))
                    .collect();
                let _ = writeln!(out, r#"<polygon points="{}"/>"#, corners.join(" "));
            }
        }
        out.push_str("</g>\n");
    }
    if labels.iter().any(Option::is_some) {
        let _ = writeln!(
            out,
            r#"<g font-family="Helvetica, Arial, sans-serif" font-size="{}">"#,
            num(style.font_size),
        );
        for label in labels.iter().flatten() {
            for text in &label.texts {
                let _ = write!(
                    out,
                    r#"<text x="{}" y="{}""#,
                    num(text.at.x),
                    num(text.at.y)
                );
                match text.anchor {
                    Anchor::Start => {}
                    Anchor::Middle => out.push_str(r#" text-anchor="middle""#),
                    Anchor::End => out.push_str(r#" text-anchor="end""#),
                }
                if text.size != style.font_size {
                    let _ = write!(out, r#" font-size="{}""#, num(text.size));
                }
                let _ = writeln!(
                    out,
                    r#" fill="{}">{}</text>"#,
                    label.colour,
                    escape(&text.text)
                );
            }
        }
        out.push_str("</g>\n");
    }
    out.push_str("</svg>\n");
    out
}

/// A number as SVG wants it: two decimal places at most, and no trailing
/// zeros.
fn num(value: f64) -> String {
    let text = format!("{value:.2}");
    let text = text.trim_end_matches('0').trim_end_matches('.');
    if text == "-0" {
        "0".to_owned()
    } else {
        text.to_owned()
    }
}

/// Text made safe to sit in XML, as content or in a quoted attribute.
fn escape(text: &str) -> String {
    text.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_are_written_short() {
        assert_eq!(num(12.0), "12");
        assert_eq!(num(1.50), "1.5");
        assert_eq!(num(-0.001), "0");
        assert_eq!(num(4.12345), "4.12");
    }
}

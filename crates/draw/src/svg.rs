//! Output of a [`Scene`] as an SVG document.

use std::fmt::Write as _;

use mm_core::Element;
use mm_layout::{Layout, Point};

use crate::bond::Shape;
use crate::label::{Label, Level, Run, Stack};
use crate::scene::{Pen, Placed, Rect, Scene};
use crate::{Highlight, Rgb, SvgStyle};

/// The width of a wedge at its wide end, as a fraction of the bond
/// length.
const WEDGE_WIDTH: f64 = 0.18;

/// The spacing between the hash lines of a hashed wedge, as a fraction
/// of the bond length.
const HASH_SPACING: f64 = 0.1;

/// The width of the line under a highlighted bond, as a fraction of the
/// bond length. The disc under a highlighted atom has a radius of three
/// quarters of this width.
const HIGHLIGHT_WIDTH: f64 = 0.36;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Anchor {
    Start,
    Middle,
    End,
}

/// One run of text with its position.
#[derive(Debug, Clone)]
struct Text {
    text: String,
    /// The position of its [`Anchor`], on the baseline.
    at: Point,
    anchor: Anchor,
    /// The font size.
    size: f64,
}

/// A typeset label for SVG output.
#[derive(Debug, Clone)]
struct Type {
    texts: Vec<Text>,
    colour: &'static str,
}

/// A molecule drawn as SVG elements, without the document around them.
#[derive(Debug, Clone)]
pub(crate) struct Drawing {
    /// The SVG elements, in image coordinates.
    pub body: String,
    /// The bounding rectangle of every atom and label, grown by the line
    /// width. For a molecule with no atoms, it is the point at the origin.
    pub extent: Rect,
}

/// Draws the molecule of `layout` as SVG elements. The atoms and bonds of
/// `highlight` get a background of the colour `marker`.
pub(crate) fn drawing(
    layout: &Layout<'_>,
    style: &SvgStyle,
    highlight: &Highlight,
    marker: Rgb,
) -> Drawing {
    let pen = Pen {
        bond_length: style.bond_length,
        line_width: style.line_width,
        double_gap: style.bond_length * style.double_gap,
        wedge_width: style.bond_length * WEDGE_WIDTH,
        hash_spacing: style.bond_length * HASH_SPACING,
    };
    let scene = Scene::new(layout, &pen, |label, at| typeset(label, at, style));
    let mut out = String::new();
    write_highlight(&mut out, layout, style, highlight, marker);
    write_scene(&mut out, &scene, style);
    Drawing {
        body: out,
        extent: scene
            .extent
            .unwrap_or(Rect::at(Point::default()))
            .grown(style.line_width),
    }
}

pub(crate) fn svg(layout: &Layout<'_>, style: &SvgStyle) -> String {
    let drawing = drawing(layout, style, &Highlight::default(), Rgb::WHITE);
    // The page holds all atoms and labels, plus the margin.
    let page = drawing.extent.grown(style.padding);
    let mut out = String::new();
    write_start(&mut out, page, style.background);
    out.push_str(&drawing.body);
    out.push_str("</svg>\n");
    out
}

/// Writes the start tag of an SVG document that shows `page`, and a
/// rectangle of the `background` colour, if there is one.
pub(crate) fn write_start(out: &mut String, page: Rect, background: Option<Rgb>) {
    let (width, height) = (page.right - page.left, page.bottom - page.top);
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
    if let Some(background) = background {
        let _ = writeln!(
            out,
            r#"<rect x="{}" y="{}" width="{}" height="{}" fill="{}"/>"#,
            num(page.left),
            num(page.top),
            num(width),
            num(height),
            background.css(),
        );
    }
}

/// Writes a wide line under each bond of `highlight` and a disc under
/// each atom of `highlight`, in the colour `marker`.
fn write_highlight(
    out: &mut String,
    layout: &Layout<'_>,
    style: &SvgStyle,
    highlight: &Highlight,
    marker: Rgb,
) {
    if highlight.atoms.is_empty() && highlight.bonds.is_empty() {
        return;
    }
    // Scale the points to the page and flip them, as `Scene::new` does.
    let at = |atom| {
        let p = layout.position(atom);
        Point::new(p.x * style.bond_length, -p.y * style.bond_length)
    };
    let _ = writeln!(
        out,
        r#"<g fill="{0}" stroke="{0}" stroke-width="{1}" stroke-linecap="round">"#,
        marker.css(),
        num(style.bond_length * HIGHLIGHT_WIDTH),
    );
    for &bond in &highlight.bonds {
        let (a, b) = layout.molecule().bond(bond).atoms();
        let (from, to) = (at(a), at(b));
        let _ = writeln!(
            out,
            r#"<line x1="{}" y1="{}" x2="{}" y2="{}"/>"#,
            num(from.x),
            num(from.y),
            num(to.x),
            num(to.y),
        );
    }
    for &atom in &highlight.atoms {
        let centre = at(atom);
        let _ = writeln!(
            out,
            r#"<circle cx="{}" cy="{}" r="{}" stroke="none"/>"#,
            num(centre.x),
            num(centre.y),
            num(style.bond_length * HIGHLIGHT_WIDTH * 0.75),
        );
    }
    out.push_str("</g>\n");
}

/// Writes the bond lines, the wedges and the labels of `scene`.
fn write_scene(out: &mut String, scene: &Scene<Type>, style: &SvgStyle) {
    if scene.shapes.iter().any(|s| matches!(s, Shape::Line(_))) {
        let _ = writeln!(
            out,
            r##"<g stroke="#000000" stroke-width="{}" stroke-linecap="round">"##,
            num(style.line_width),
        );
        for shape in &scene.shapes {
            if let Shape::Line((from, to)) = shape {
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
    if scene.shapes.iter().any(|s| matches!(s, Shape::Polygon(_))) {
        // Give the wedges an outline, so that their points stay visible.
        let _ = writeln!(
            out,
            r##"<g fill="#000000" stroke="#000000" stroke-width="{}" stroke-linejoin="round">"##,
            num(style.line_width / 2.0),
        );
        for shape in &scene.shapes {
            if let Shape::Polygon(corners) = shape {
                let corners: Vec<String> = corners
                    .iter()
                    .map(|p| format!("{},{}", num(p.x), num(p.y)))
                    .collect();
                let _ = writeln!(out, r#"<polygon points="{}"/>"#, corners.join(" "));
            }
        }
        out.push_str("</g>\n");
    }
    if !scene.labels.is_empty() {
        let _ = writeln!(
            out,
            r#"<g font-family="Helvetica, Arial, sans-serif" font-size="{}">"#,
            num(style.font_size),
        );
        for label in &scene.labels {
            for text in &label.glyphs.texts {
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
                    label.glyphs.colour,
                    escape(&text.text)
                );
            }
        }
        out.push_str("</g>\n");
    }
}

/// Returns the font size of `run`.
fn size(run: &Run, style: &SvgStyle) -> f64 {
    match run.level {
        Level::Normal => style.font_size,
        Level::Subscript | Level::Superscript => style.font_size * 0.7,
    }
}

fn width(run: &Run, style: &SvgStyle) -> f64 {
    text_width(&run.text, size(run, style))
}

/// Returns the approximate width of `text` at the font size `size`.
pub(crate) fn text_width(text: &str, size: f64) -> f64 {
    text.chars().map(char_width).sum::<f64>() * size
}

/// Returns the distance of the baseline of `run` below the baseline of
/// the line. The value is negative for a superscript.
fn drop(run: &Run, style: &SvgStyle) -> f64 {
    match run.level {
        Level::Normal => 0.0,
        Level::Subscript => style.font_size * 0.22,
        Level::Superscript => -style.font_size * 0.42,
    }
}

/// Typesets `label` for the atom at `at`.
fn typeset(label: &Label, at: Point, style: &SvgStyle) -> Placed<Type> {
    // The symbol is centred on the atom. The rest of the label extends
    // from it to each side.
    let baseline = at.y + style.font_size * 0.36;
    let half = width(&label.symbol, style) / 2.0;
    let mut texts = vec![Text {
        text: label.symbol.text.clone(),
        at: Point::new(at.x, baseline),
        anchor: Anchor::Middle,
        size: style.font_size,
    }];
    let mut right = at.x + half;
    for run in &label.after {
        texts.push(Text {
            text: run.text.clone(),
            at: Point::new(right, baseline + drop(run, style)),
            anchor: Anchor::Start,
            size: size(run, style),
        });
        right += width(run, style);
    }
    let mut left = at.x - half;
    for run in label.before.iter().rev() {
        texts.push(Text {
            text: run.text.clone(),
            at: Point::new(left, baseline + drop(run, style)),
            anchor: Anchor::End,
            size: size(run, style),
        });
        left -= width(run, style);
    }

    let line = Rect {
        left,
        top: at.y - style.font_size * 0.36,
        right,
        bottom: at.y + style.font_size * 0.36,
    };
    let mut extent = Rect {
        top: line.top - style.font_size * 0.3,
        bottom: line.bottom + style.font_size * 0.3,
        ..line
    };

    if let Some((stack, apart)) = &label.apart {
        let shift = style.font_size * if *stack == Stack::Above { -1.0 } else { 1.0 };
        let total: f64 = apart.iter().map(|run| width(run, style)).sum();
        // The H is centred under the symbol, and its count follows it.
        let start = at.x - width(&apart[0], style) / 2.0;
        let mut x = start;
        for run in apart {
            texts.push(Text {
                text: run.text.clone(),
                at: Point::new(x, baseline + shift + drop(run, style)),
                anchor: Anchor::Start,
                size: size(run, style),
            });
            x += width(run, style);
        }
        extent = extent.union(Rect {
            left: start,
            top: at.y + shift - style.font_size * 0.36,
            right: start + total,
            bottom: at.y + shift + style.font_size * 0.66,
        });
    }

    Placed {
        keep_clear: line.grown(style.font_size * 0.14),
        extent,
        glyphs: Type {
            texts,
            colour: if style.colour {
                colour(label.element)
            } else {
                "#000000"
            },
        },
    }
}

/// Returns the conventional colour of the more common elements, darkened
/// for legibility on a white background. Other elements are black. A
/// wildcard (`None`) is black.
fn colour(element: Option<Element>) -> &'static str {
    match element {
        Some(Element::Nitrogen) => "#2233cc",
        Some(Element::Oxygen) => "#cc2222",
        Some(Element::Sulfur) => "#aa7700",
        Some(Element::Phosphorus) => "#cc6600",
        Some(Element::Fluorine | Element::Chlorine) => "#1a8c1a",
        Some(Element::Bromine) => "#992222",
        Some(Element::Iodine) => "#6611aa",
        Some(Element::Boron) => "#b3664d",
        _ => "#000000",
    }
}

/// Returns the approximate width of a character in Helvetica or Arial,
/// as a fraction of the font size.
///
/// The crate has no font metrics. The estimate is accurate enough to
/// centre a symbol and to stop a bond line before it.
fn char_width(c: char) -> f64 {
    match c {
        'I' => 0.28,
        'M' => 0.83,
        'W' => 0.94,
        'i' | 'l' => 0.22,
        'f' | 't' | 'r' => 0.31,
        'm' => 0.83,
        'w' => 0.72,
        '0'..='9' => 0.56,
        '+' | '\u{2212}' => 0.58,
        c if c.is_uppercase() => 0.69,
        _ => 0.53,
    }
}

/// Formats a number for SVG, with at most two decimal places and no
/// trailing zeros.
pub(crate) fn num(value: f64) -> String {
    let text = format!("{value:.2}");
    let text = text.trim_end_matches('0').trim_end_matches('.');
    if text == "-0" {
        "0".to_owned()
    } else {
        text.to_owned()
    }
}

/// Escapes `text` for use in XML, as element content or in a
/// double-quoted attribute.
pub(crate) fn escape(text: &str) -> String {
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

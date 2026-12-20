//! Reaction schemes: molecules joined by plus signs and reaction arrows,
//! with reagents above each arrow and conditions below it. See
//! [`Scheme`].

use std::fmt::Write as _;

use mm_layout::{Layout, Point};

use crate::scene::Rect;
use crate::svg::{self, Drawing, escape, num, text_width};
use crate::{Highlight, Rgb, SvgStyle};

/// One part of a reaction scheme: a drawn molecule or a line of text.
#[derive(Debug, Clone)]
pub enum Item<'a> {
    /// A molecule, drawn at the positions of its layout, with a coloured
    /// background under the atoms and bonds of `highlight`.
    Molecule {
        layout: Layout<'a>,
        highlight: Highlight,
        /// The text before the molecule, such as a stoichiometric
        /// coefficient, or `None` for no text.
        before: Option<String>,
        /// The text after the molecule, such as the symbol of its state,
        /// `(aq)`, or `None` for no text.
        after: Option<String>,
    },
    /// Text, such as the name of a reagent.
    Text(String),
}

impl<'a> Item<'a> {
    /// Returns the item for the molecule of `layout`, with no highlight.
    pub fn molecule(layout: Layout<'a>) -> Item<'a> {
        Item::Molecule {
            layout,
            highlight: Highlight::default(),
            before: None,
            after: None,
        }
    }
}

/// One reaction arrow of a scheme and the molecules after it.
#[derive(Debug, Clone, Default)]
pub struct Step<'a> {
    /// The items above the arrow, such as the reagents. The molecules are
    /// drawn smaller, at the [`SchemeStyle::above_scale`]. The text items
    /// are written on one line, separated by commas, between the arrow and
    /// the molecules.
    pub above: Vec<Item<'a>>,
    /// The lines of text below the arrow, such as the solvent and the
    /// temperature.
    pub below: Vec<String>,
    /// The items after the arrow, such as the products. A plus sign
    /// separates two items.
    pub to: Vec<Item<'a>>,
}

/// A reaction scheme: the starting items, then a sequence of steps. Each
/// step is a reaction arrow and the items that it makes.
///
/// A scheme with one step shows one reaction. A scheme with more steps
/// shows a synthesis in which the items after one arrow are the starting
/// materials of the next.
///
/// ```
/// use mm_draw::{Item, Scheme, Step};
///
/// let alcohol = mm_parse::smiles::molecule("CCO").unwrap();
/// let bromide = mm_parse::smiles::molecule("CCBr").unwrap();
/// let scheme = Scheme {
///     start: vec![Item::molecule(mm_layout::layout(&alcohol))],
///     steps: vec![Step {
///         above: vec![Item::Text("PBr3".to_owned())],
///         below: vec!["Et2O, 0 °C".to_owned()],
///         to: vec![Item::molecule(mm_layout::layout(&bromide))],
///     }],
/// };
/// let image = mm_draw::scheme_svg(&scheme);
/// assert!(image.contains(">PBr</tspan>"));
/// ```
#[derive(Debug, Clone, Default)]
pub struct Scheme<'a> {
    /// The items before the first arrow, such as the reactants. A plus
    /// sign separates two items.
    pub start: Vec<Item<'a>>,
    pub steps: Vec<Step<'a>>,
}

/// The appearance of a drawn [`Scheme`]. Lengths are in SVG user units,
/// which are pixels at the natural size of the image.
#[derive(Debug, Clone, PartialEq)]
pub struct SchemeStyle {
    /// The style of each molecule and of the text. The `padding` is the
    /// margin around the whole scheme, and the `background` is the
    /// background of the whole scheme.
    pub molecule: SvgStyle,
    /// The size of the molecules above an arrow, as a fraction of the size
    /// of the other molecules.
    pub above_scale: f64,
    /// The smallest length of an arrow. An arrow is longer if the items
    /// above it or the text below it need more space.
    pub arrow_length: f64,
    /// The space between two items, and between an item and an arrow.
    pub gap: f64,
    /// The colour under the highlighted atoms and bonds.
    pub highlight: Rgb,
    /// The largest width of a row, or `None` for one row. A scheme that
    /// is wider continues on a new row. A row breaks only before an
    /// arrow, so a row can be wider than this if one step is wider.
    pub max_width: Option<f64>,
}

impl Default for SchemeStyle {
    fn default() -> SchemeStyle {
        SchemeStyle {
            molecule: SvgStyle::default(),
            above_scale: 0.6,
            arrow_length: 72.0,
            gap: 14.0,
            highlight: Rgb(255, 214, 140),
            max_width: None,
        }
    }
}

/// The ratio of the font size of the text above and below an arrow to
/// the font size of the style.
const SMALL_SCALE: f64 = 0.85;

/// The ratio of the distance between two lines of text to their font
/// size.
const LINE_SPACING: f64 = 1.25;

/// The ratio of the font size of a plus sign to the font size of the
/// style.
const PLUS_SCALE: f64 = 1.3;

/// The ratio of the space between the text before a molecule and the
/// molecule to the font size of the text.
const BEFORE_GAP: f64 = 0.25;

/// The ratio of the space between a molecule and the text after it to the
/// font size of the text.
const AFTER_GAP: f64 = 0.15;

/// The ratio of the font size of a subscript to the font size of its
/// text.
const SUB_SCALE: f64 = 0.7;

/// The length of the head of an arrow, as a multiple of the line width.
const HEAD_LENGTH: f64 = 6.0;

/// An item that is ready to place: its SVG elements and its size.
#[derive(Debug, Clone)]
enum Drawn {
    Molecule {
        drawing: Drawing,
        scale: f64,
        /// The text before the molecule and its font size.
        before: Option<(String, f64)>,
        /// The text after the molecule and its font size.
        after: Option<(String, f64)>,
    },
    Text {
        text: String,
        size: f64,
    },
}

impl Drawn {
    fn new(item: &Item<'_>, style: &SchemeStyle, scale: f64) -> Drawn {
        match item {
            Item::Molecule {
                layout,
                highlight,
                before,
                after,
            } => Drawn::Molecule {
                drawing: svg::drawing(layout, &style.molecule, highlight, style.highlight),
                scale,
                before: before
                    .clone()
                    .map(|text| (text, style.molecule.font_size * PLUS_SCALE * scale)),
                after: after
                    .clone()
                    .map(|text| (text, style.molecule.font_size * scale)),
            },
            Item::Text(text) => Drawn::Text {
                text: text.clone(),
                size: style.molecule.font_size * scale,
            },
        }
    }

    /// Returns the width and the height.
    fn size(&self) -> (f64, f64) {
        match self {
            Drawn::Molecule { drawing, scale, .. } => {
                let Rect {
                    left,
                    top,
                    right,
                    bottom,
                } = drawing.extent;
                (
                    self.before_width() + (right - left) * scale + self.after_width(),
                    (bottom - top) * scale,
                )
            }
            Drawn::Text { text, size } => (runs_width(text, *size), size * 1.2),
        }
    }

    /// Returns the width of the text before a molecule, with the space
    /// between the text and the molecule, or 0 if there is no text.
    fn before_width(&self) -> f64 {
        match self {
            Drawn::Molecule {
                before: Some((text, size)),
                ..
            } => text_width(text, *size) + size * BEFORE_GAP,
            Drawn::Molecule { before: None, .. } | Drawn::Text { .. } => 0.0,
        }
    }

    /// Returns the width of the text after a molecule, with the space
    /// between the molecule and the text, or 0 if there is no text.
    fn after_width(&self) -> f64 {
        match self {
            Drawn::Molecule {
                after: Some((text, size)),
                ..
            } => text_width(text, *size) + size * AFTER_GAP,
            Drawn::Molecule { after: None, .. } | Drawn::Text { .. } => 0.0,
        }
    }

    /// Writes the item with the left side of its box at `left` and the
    /// centre of its box at the height `middle`.
    fn write(&self, out: &mut String, left: f64, middle: f64) {
        match self {
            Drawn::Molecule {
                drawing,
                scale,
                before,
                after,
            } => {
                if let Some((text, size)) = after {
                    let (width, _) = self.size();
                    let centre = left + width - text_width(text, *size) / 2.0;
                    write_text(out, text, Point::new(centre, middle), *size);
                }
                if let Some((text, size)) = before {
                    let centre = left + text_width(text, *size) / 2.0;
                    write_text(out, text, Point::new(centre, middle), *size);
                }
                let left = left + self.before_width();
                let extent = drawing.extent;
                let dx = left - extent.left * scale;
                let dy = middle - (extent.top + extent.bottom) / 2.0 * scale;
                let _ = writeln!(
                    out,
                    r#"<g transform="translate({} {}) scale({})">"#,
                    num(dx),
                    num(dy),
                    num(*scale)
                );
                out.push_str(&drawing.body);
                out.push_str("</g>\n");
            }
            Drawn::Text { text, size } => {
                let (width, _) = self.size();
                write_text(out, text, Point::new(left + width / 2.0, middle), *size);
            }
        }
    }
}

/// Returns the runs of `text`: each run with `true` if it is a subscript.
/// A digit that follows a letter, a digit of a subscript or a closing
/// bracket is a subscript, as in K2CO3 and Pd(PPh3)4.
fn runs(text: &str) -> Vec<(String, bool)> {
    let (mut runs, _) = text.chars().fold(
        (Vec::<(String, bool)>::new(), None::<char>),
        |(mut runs, before), c| {
            let sub = c.is_ascii_digit()
                && before.is_some_and(|b| {
                    b.is_alphabetic()
                        || matches!(b, ')' | ']')
                        || (b.is_ascii_digit() && runs.last().is_some_and(|run| run.1))
                });
            match runs.last_mut() {
                Some((run, last)) if *last == sub => run.push(c),
                _ => runs.push((c.to_string(), sub)),
            }
            (runs, Some(c))
        },
    );
    runs.retain(|(run, _)| !run.is_empty());
    runs
}

/// Returns the approximate width of `text` at the font size `size`, with
/// its subscripts.
fn runs_width(text: &str, size: f64) -> f64 {
    runs(text)
        .iter()
        .map(|(run, sub)| text_width(run, if *sub { size * SUB_SCALE } else { size }))
        .sum()
}

/// Writes `text` centred horizontally on `at`, with the middle of its
/// capital letters at the height of `at`. The digits of a formula are
/// subscripts.
fn write_text(out: &mut String, text: &str, at: Point, size: f64) {
    let _ = write!(
        out,
        r##"<text x="{}" y="{}" text-anchor="middle" font-size="{}" fill="#000000">"##,
        num(at.x),
        num(at.y + size * 0.36),
        num(size),
    );
    // A `dy` attribute moves the baseline of the subscript, and the next
    // run moves it back. The `baseline-shift` property is not supported in
    // every browser.
    let drop = size * 0.22;
    runs(text).iter().fold(0.0, |shift: f64, (run, sub)| {
        let to = if *sub { drop } else { 0.0 };
        let _ = write!(out, "<tspan");
        if to != shift {
            let _ = write!(out, r#" dy="{}""#, num(to - shift));
        }
        if *sub {
            let _ = write!(out, r#" font-size="{}""#, num(size * SUB_SCALE));
        }
        let _ = write!(out, ">{}</tspan>", escape(run));
        to
    });
    out.push_str("</text>\n");
}

/// One part of a row: an item, a plus sign or an arrow.
#[derive(Debug, Clone)]
enum Piece {
    Item(Drawn),
    Plus(Drawn),
    Arrow(Arrow),
}

/// A reaction arrow, ready to place.
#[derive(Debug, Clone)]
struct Arrow {
    length: f64,
    /// The molecules above the arrow, drawn smaller.
    structures: Vec<Drawn>,
    /// The text items above the arrow, written on one line between the
    /// arrow and the molecules.
    names: Option<String>,
    /// The lines of text below the arrow.
    below: Vec<String>,
}

impl Arrow {
    /// Returns the height of the line of names above the arrow.
    fn names_height(&self, style: &SchemeStyle) -> f64 {
        self.names
            .as_ref()
            .map_or(0.0, |_| LINE_SPACING * small_size(style))
    }
}

impl Piece {
    /// Returns the width, the extent above the axis of the row and the
    /// extent below it.
    fn size(&self, style: &SchemeStyle) -> (f64, f64, f64) {
        match self {
            Piece::Item(drawn) | Piece::Plus(drawn) => {
                let (width, height) = drawn.size();
                (width, height / 2.0, height / 2.0)
            }
            Piece::Arrow(arrow) => {
                let structures = arrow
                    .structures
                    .iter()
                    .map(|drawn| drawn.size().1)
                    .fold(0.0, f64::max);
                let up = style.gap / 2.0 + arrow.names_height(style) + structures;
                let lines = arrow.below.len() as f64 * LINE_SPACING * small_size(style);
                (arrow.length, up, style.gap / 2.0 + lines)
            }
        }
    }

    /// Writes the piece with its left side at `left` and the axis of the
    /// row at the height `axis`.
    fn write(&self, out: &mut String, left: f64, axis: f64, style: &SchemeStyle) {
        match self {
            Piece::Item(drawn) | Piece::Plus(drawn) => drawn.write(out, left, axis),
            Piece::Arrow(arrow) => {
                let length = arrow.length;
                let line = style.molecule.line_width;
                let head = HEAD_LENGTH * line;
                let end = left + length;
                let _ = writeln!(
                    out,
                    r##"<line x1="{}" y1="{}" x2="{}" y2="{}" stroke="#000000" stroke-width="{}"/>"##,
                    num(left),
                    num(axis),
                    num(end - head / 2.0),
                    num(axis),
                    num(line)
                );
                let _ = writeln!(
                    out,
                    r##"<polygon points="{},{} {},{} {},{}" fill="#000000"/>"##,
                    num(end),
                    num(axis),
                    num(end - head),
                    num(axis - head / 2.5),
                    num(end - head),
                    num(axis + head / 2.5)
                );
                let centre = left + length / 2.0;
                let size = small_size(style);
                let base = axis - style.gap / 2.0;
                if let Some(names) = &arrow.names {
                    let middle = base - LINE_SPACING * size / 2.0;
                    write_text(out, names, Point::new(centre, middle), size);
                }
                // The molecules sit on a common line above the names,
                // centred on the arrow.
                let base = base - arrow.names_height(style);
                let sizes: Vec<(f64, f64)> = arrow.structures.iter().map(Drawn::size).collect();
                arrow.structures.iter().zip(&sizes).fold(
                    centre - spread(&sizes, style) / 2.0,
                    |x, (drawn, &(width, height))| {
                        drawn.write(out, x, base - height / 2.0);
                        x + width + style.gap
                    },
                );
                arrow.below.iter().enumerate().for_each(|(index, text)| {
                    let middle =
                        axis + style.gap / 2.0 + (index as f64 + 0.5) * LINE_SPACING * size;
                    write_text(out, text, Point::new(centre, middle), size);
                });
            }
        }
    }
}

/// Returns the width of items of the given sizes in a row, with a gap
/// between two items.
fn spread(sizes: &[(f64, f64)], style: &SchemeStyle) -> f64 {
    sizes.iter().map(|&(width, _)| width).sum::<f64>()
        + style.gap * sizes.len().saturating_sub(1) as f64
}

/// Returns the font size of the text above and below an arrow.
fn small_size(style: &SchemeStyle) -> f64 {
    style.molecule.font_size * SMALL_SCALE
}

/// Returns the pieces of `items`, with a plus sign between two items.
fn joined(items: &[Item<'_>], style: &SchemeStyle) -> Vec<Piece> {
    let plus = || Drawn::Text {
        text: "+".to_owned(),
        size: style.molecule.font_size * PLUS_SCALE,
    };
    items
        .iter()
        .enumerate()
        .flat_map(|(index, item)| {
            let item = Piece::Item(Drawn::new(item, style, 1.0));
            if index == 0 {
                vec![item]
            } else {
                vec![Piece::Plus(plus()), item]
            }
        })
        .collect()
}

/// Returns the arrow of `step`, long enough for the items above it and
/// the text below it.
fn arrow(step: &Step<'_>, style: &SchemeStyle) -> Piece {
    let structures: Vec<Drawn> = step
        .above
        .iter()
        .filter(|item| matches!(item, Item::Molecule { .. }))
        .map(|item| Drawn::new(item, style, style.above_scale))
        .collect();
    let names: Vec<&str> = step
        .above
        .iter()
        .filter_map(|item| match item {
            Item::Text(text) => Some(text.as_str()),
            Item::Molecule { .. } => None,
        })
        .collect();
    let names = (!names.is_empty()).then(|| names.join(", "));
    let sizes: Vec<(f64, f64)> = structures.iter().map(Drawn::size).collect();
    let text_width = names
        .iter()
        .chain(&step.below)
        .map(|text| runs_width(text, small_size(style)))
        .fold(0.0, f64::max);
    Piece::Arrow(Arrow {
        length: style
            .arrow_length
            .max(spread(&sizes, style) + 2.0 * style.gap)
            .max(text_width + 2.0 * style.gap),
        structures,
        names,
        below: step.below.clone(),
    })
}

/// Returns the width of `pieces` with a gap between two pieces.
fn width(pieces: &[Piece], style: &SchemeStyle) -> f64 {
    pieces.iter().map(|piece| piece.size(style).0).sum::<f64>()
        + style.gap * pieces.len().saturating_sub(1) as f64
}

/// Returns the pieces of `scheme` in rows. Each group of pieces (the
/// starting items, or one arrow and the items after it) goes on the
/// current row if the row stays within the largest width.
fn rows(scheme: &Scheme<'_>, style: &SchemeStyle) -> Vec<Vec<Piece>> {
    let groups = std::iter::once(joined(&scheme.start, style))
        .filter(|group| !group.is_empty())
        .chain(scheme.steps.iter().map(|step| {
            std::iter::once(arrow(step, style))
                .chain(joined(&step.to, style))
                .collect()
        }));
    groups.fold(Vec::new(), |mut rows: Vec<Vec<Piece>>, group| {
        let fits = |row: &Vec<Piece>| {
            style
                .max_width
                .is_none_or(|max| width(row, style) + style.gap + width(&group, style) <= max)
        };
        match rows.last_mut() {
            Some(row) if fits(row) => row.extend(group),
            _ => rows.push(group),
        }
        rows
    })
}

/// Draws `scheme` as an SVG document.
pub(crate) fn scheme_svg(scheme: &Scheme<'_>, style: &SchemeStyle) -> String {
    let rows = rows(scheme, style);
    // The extent of each row above and below its axis.
    let extents: Vec<(f64, f64)> = rows
        .iter()
        .map(|row| {
            row.iter().map(|piece| piece.size(style)).fold(
                (0.0, 0.0),
                |(up, down), (_, piece_up, piece_down)| {
                    (f64::max(up, piece_up), f64::max(down, piece_down))
                },
            )
        })
        .collect();
    let row_gap = 2.0 * style.gap;
    let axes: Vec<f64> = extents
        .iter()
        .scan(0.0, |top, &(up, down)| {
            let axis = *top + up;
            *top = axis + down + row_gap;
            Some(axis)
        })
        .collect();
    let height = axes
        .last()
        .zip(extents.last())
        .map_or(0.0, |(axis, (_, down))| axis + down);
    let page_width = rows.iter().map(|row| width(row, style)).fold(0.0, f64::max);
    let page = Rect {
        left: 0.0,
        top: 0.0,
        right: page_width,
        bottom: height,
    }
    .grown(style.molecule.padding);

    let mut out = String::new();
    svg::write_start(&mut out, page, style.molecule.background);
    let _ = writeln!(
        out,
        r#"<g font-family="Helvetica, Arial, sans-serif" font-size="{}">"#,
        num(style.molecule.font_size)
    );
    rows.iter().zip(&axes).for_each(|(row, &axis)| {
        row.iter().fold(0.0, |left, piece| {
            piece.write(&mut out, left, axis, style);
            left + piece.size(style).0 + style.gap
        });
    });
    out.push_str("</g>\n</svg>\n");
    out
}

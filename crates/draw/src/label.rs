//! Atom labels: which atoms get one, what it says and where each piece of
//! it goes.

use mm_core::{AtomRef, Element};
use mm_layout::Point;

use crate::Style;

/// An upright box, in image coordinates: y runs down.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Rect {
    pub left: f64,
    pub top: f64,
    pub right: f64,
    pub bottom: f64,
}

impl Rect {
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

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Anchor {
    Start,
    Middle,
    End,
}

/// One piece of text, placed.
#[derive(Debug, Clone)]
pub(crate) struct Text {
    pub text: String,
    /// Where its [`Anchor`] is, on the baseline.
    pub at: Point,
    pub anchor: Anchor,
    /// The font size.
    pub size: f64,
}

/// An atom's label.
#[derive(Debug, Clone)]
pub(crate) struct Label {
    pub texts: Vec<Text>,
    /// The box bonds stop short of: the label's main line.
    pub keep_clear: Rect,
    /// The box holding all of it.
    pub extent: Rect,
    pub colour: &'static str,
}

/// How a run of text sits on the line.
#[derive(Clone, Copy, PartialEq)]
enum Level {
    Normal,
    Subscript,
    Superscript,
}

struct Run {
    text: String,
    level: Level,
}

impl Run {
    fn size(&self, style: &Style) -> f64 {
        match self.level {
            Level::Normal => style.font_size,
            Level::Subscript | Level::Superscript => style.font_size * 0.7,
        }
    }

    fn width(&self, style: &Style) -> f64 {
        self.text.chars().map(char_width).sum::<f64>() * self.size(style)
    }

    /// How far below the line's baseline this run's baseline is.
    fn drop(&self, style: &Style) -> f64 {
        match self.level {
            Level::Normal => 0.0,
            Level::Subscript => style.font_size * 0.22,
            Level::Superscript => -style.font_size * 0.42,
        }
    }
}

/// Where an atom's hydrogens are written, relative to its symbol.
#[derive(Clone, Copy, PartialEq, Debug)]
enum Side {
    Right,
    Left,
    Below,
    Above,
}

/// The label for `atom`, drawn at `at`, or `None` if it gets none: a
/// carbon with bonds, no charge and no stated isotope is just the corner
/// where its bonds meet.
///
/// `bonds` are the directions its bonds leave in, as unit vectors.
pub(crate) fn label(atom: AtomRef<'_>, at: Point, bonds: &[Point], style: &Style) -> Option<Label> {
    if atom.element == Element::Carbon
        && atom.charge == 0
        && atom.isotope.is_none()
        && !bonds.is_empty()
    {
        return None;
    }

    let symbol = Run {
        text: atom.element.symbol().to_owned(),
        level: Level::Normal,
    };
    let isotope = atom.isotope.map(|mass| Run {
        text: mass.to_string(),
        level: Level::Superscript,
    });
    let charge = (atom.charge != 0).then(|| {
        let sign = if atom.charge > 0 { '+' } else { '\u{2212}' };
        let size = atom.charge.unsigned_abs();
        Run {
            text: if size == 1 {
                sign.to_string()
            } else {
                format!("{size}{sign}")
            },
            level: Level::Superscript,
        }
    });
    // A count not yet known is not written.
    let mut hydrogens = Vec::new();
    let count = atom.hydrogens.unwrap_or(0);
    if count > 0 {
        hydrogens.push(Run {
            text: "H".to_owned(),
            level: Level::Normal,
        });
    }
    if count > 1 {
        hydrogens.push(Run {
            text: count.to_string(),
            level: Level::Subscript,
        });
    }

    let side = hydrogen_side(atom.element, bonds);
    let stacked = matches!(side, Side::Above | Side::Below);
    let mut before: Vec<Run> = Vec::new();
    let mut after: Vec<Run> = Vec::new();
    let mut apart: Vec<Run> = Vec::new();
    match side {
        Side::Left => before.extend(hydrogens),
        Side::Right => after.extend(hydrogens),
        Side::Above | Side::Below => apart = hydrogens,
    }
    before.extend(isotope);
    after.extend(charge);

    // The symbol is centred on the atom, and the rest runs out from it
    // either way.
    let baseline = at.y + style.font_size * 0.36;
    let half = symbol.width(style) / 2.0;
    let mut texts = vec![Text {
        text: symbol.text.clone(),
        at: Point::new(at.x, baseline),
        anchor: Anchor::Middle,
        size: style.font_size,
    }];
    let mut right = at.x + half;
    for run in &after {
        texts.push(Text {
            text: run.text.clone(),
            at: Point::new(right, baseline + run.drop(style)),
            anchor: Anchor::Start,
            size: run.size(style),
        });
        right += run.width(style);
    }
    let mut left = at.x - half;
    for run in before.iter().rev() {
        texts.push(Text {
            text: run.text.clone(),
            at: Point::new(left, baseline + run.drop(style)),
            anchor: Anchor::End,
            size: run.size(style),
        });
        left -= run.width(style);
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

    if stacked && !apart.is_empty() {
        let shift = style.font_size * if side == Side::Above { -1.0 } else { 1.0 };
        let width: f64 = apart.iter().map(|run| run.width(style)).sum();
        // The H is centred under the symbol; its count trails it.
        let mut x = at.x - apart[0].width(style) / 2.0;
        for run in &apart {
            texts.push(Text {
                text: run.text.clone(),
                at: Point::new(x, baseline + shift + run.drop(style)),
                anchor: Anchor::Start,
                size: run.size(style),
            });
            x += run.width(style);
        }
        let start = at.x - apart[0].width(style) / 2.0;
        extent = extent.union(Rect {
            left: start,
            top: at.y + shift - style.font_size * 0.36,
            right: start + width,
            bottom: at.y + shift + style.font_size * 0.66,
        });
    }

    Some(Label {
        texts,
        keep_clear: line.grown(style.font_size * 0.14),
        extent,
        colour: if style.colour {
            colour(atom.element)
        } else {
            "#000000"
        },
    })
}

/// Which side of the symbol the hydrogens go: the right if nothing is in
/// the way there, else the left, else whichever of the four sides is
/// furthest from any bond.
fn hydrogen_side(element: Element, bonds: &[Point]) -> Side {
    if bonds.is_empty() {
        // On its own, a hydride is written the usual way round: H2O and
        // HCl, but NH3 and CH4.
        return match element {
            Element::Oxygen
            | Element::Sulfur
            | Element::Selenium
            | Element::Fluorine
            | Element::Chlorine
            | Element::Bromine
            | Element::Iodine => Side::Left,
            _ => Side::Right,
        };
    }
    // The smallest angle between a side and any bond, as its cosine: lower
    // is clearer.
    let clear = |side: Point| {
        bonds
            .iter()
            .map(|b| b.x * side.x + b.y * side.y)
            .fold(-1.0, f64::max)
    };
    let sides = [
        (Side::Right, Point::new(1.0, 0.0)),
        (Side::Left, Point::new(-1.0, 0.0)),
        (Side::Below, Point::new(0.0, 1.0)),
        (Side::Above, Point::new(0.0, -1.0)),
    ];
    // Within 80° of a bond counts as in the way.
    let near = 80f64.to_radians().cos();
    sides
        .iter()
        .find(|(side, towards)| matches!(side, Side::Right | Side::Left) && clear(*towards) < near)
        .or_else(|| {
            sides
                .iter()
                .min_by(|a, b| clear(a.1).total_cmp(&clear(b.1)))
        })
        .map_or(Side::Right, |&(side, _)| side)
}

/// The usual colours for the commoner elements, darkened to read on white.
fn colour(element: Element) -> &'static str {
    match element {
        Element::Nitrogen => "#2233cc",
        Element::Oxygen => "#cc2222",
        Element::Sulfur => "#aa7700",
        Element::Phosphorus => "#cc6600",
        Element::Fluorine | Element::Chlorine => "#1a8c1a",
        Element::Bromine => "#992222",
        Element::Iodine => "#6611aa",
        Element::Boron => "#b3664d",
        _ => "#000000",
    }
}

/// Roughly how wide a character is, as a fraction of the font size, in
/// Helvetica or Arial. There is no font to measure here; this is near
/// enough to centre a symbol and stop a bond short of it.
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hydrogens_go_away_from_the_bonds() {
        let right = Point::new(1.0, 0.0);
        let left = Point::new(-1.0, 0.0);
        let up_left = Point::unit(210f64.to_radians());
        let up_right = Point::unit(330f64.to_radians());
        assert_eq!(hydrogen_side(Element::Oxygen, &[left]), Side::Right);
        assert_eq!(hydrogen_side(Element::Oxygen, &[right]), Side::Left);
        // The nitrogen at the foot of a pyrrole: bonds up either side.
        assert_eq!(
            hydrogen_side(Element::Nitrogen, &[up_left, up_right]),
            Side::Below
        );
        assert_eq!(hydrogen_side(Element::Oxygen, &[]), Side::Left);
        assert_eq!(hydrogen_side(Element::Nitrogen, &[]), Side::Right);
    }
}

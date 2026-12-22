//! Atom labels: which atoms have a label, and the content and order of
//! its parts.
//!
//! A [`Label`] holds text only. The output format determines the position
//! of each part, because the positions depend on the character sizes. See
//! [`Placed`](crate::scene::Placed).

use mm_core::{AtomRef, Element};
use mm_layout::Point;

/// The vertical position of a run of text relative to the baseline.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Level {
    Normal,
    Subscript,
    Superscript,
}

/// A part of a label with one [`Level`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Run {
    pub text: String,
    pub level: Level,
}

/// Whether hydrogens on a separate line are above or below the element
/// symbol.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Stack {
    Above,
    Below,
}

/// The content of the label of an atom: its symbol, which is centred on
/// the atom, and the text around the symbol.
///
/// The symbol of an atom of an element is the element symbol. The symbol
/// of a wildcard is `*`, or `R` and its isotope label, as in `R1`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Label {
    /// The element of the atom, or `None` for a wildcard.
    pub element: Option<Element>,
    pub symbol: Run,
    /// The text before the symbol on the same line, in reading order:
    /// the hydrogens, if they are on the left, and then a specified
    /// isotope.
    pub before: Vec<Run>,
    /// The text after the symbol on the same line, in reading order: the
    /// hydrogens, if they are on the right, and then a charge.
    pub after: Vec<Run>,
    /// The hydrogens, if they are on a separate line. This is the case
    /// when bonds are in the way on both the left and the right of the
    /// atom. The H is above or below the symbol, and its count follows
    /// it.
    pub apart: Option<(Stack, Vec<Run>)>,
}

/// The position of the hydrogens of an atom relative to its symbol.
#[derive(Clone, Copy, PartialEq, Debug)]
enum Side {
    Right,
    Left,
    Below,
    Above,
}

/// Returns the label for `atom`, or `None` if the atom has no label.
///
/// A carbon with at least one bond, no charge and no specified isotope
/// has no label. It is drawn as the corner where its bonds meet.
///
/// `bonds` holds the directions of the bonds of the atom, as unit vectors
/// in image coordinates (y increases downwards).
pub(crate) fn label(atom: AtomRef<'_>, bonds: &[Point]) -> Option<Label> {
    if atom.is(Element::Carbon) && atom.charge == 0 && atom.isotope.is_none() && !bonds.is_empty() {
        return None;
    }

    let run = |text: String, level: Level| Run { text, level };
    // The isotope of a wildcard is the label of an attachment point. It is
    // part of the symbol: `R1` for the label 1.
    let isotope = atom
        .isotope
        .filter(|_| !atom.is_wildcard())
        .map(|mass| run(mass.to_string(), Level::Superscript));
    let symbol = match atom.isotope.filter(|_| atom.is_wildcard()) {
        Some(label) => format!("R{label}"),
        None => atom.symbol().to_owned(),
    };
    let charge = (atom.charge != 0).then(|| {
        let sign = if atom.charge > 0 { '+' } else { '\u{2212}' };
        let size = atom.charge.unsigned_abs();
        let text = if size == 1 {
            sign.to_string()
        } else {
            format!("{size}{sign}")
        };
        run(text, Level::Superscript)
    });
    // If the hydrogen count is unknown, do not write it.
    let mut hydrogens = Vec::new();
    let count = atom.hydrogens.unwrap_or(0);
    if count > 0 {
        hydrogens.push(run("H".to_owned(), Level::Normal));
    }
    if count > 1 {
        hydrogens.push(run(count.to_string(), Level::Subscript));
    }

    let mut label = Label {
        element: atom.element(),
        symbol: run(symbol, Level::Normal),
        before: Vec::new(),
        after: Vec::new(),
        apart: None,
    };
    match hydrogen_side(atom.element(), bonds) {
        Side::Left => label.before = hydrogens,
        Side::Right => label.after = hydrogens,
        Side::Above if !hydrogens.is_empty() => label.apart = Some((Stack::Above, hydrogens)),
        Side::Below if !hydrogens.is_empty() => label.apart = Some((Stack::Below, hydrogens)),
        Side::Above | Side::Below => {}
    }
    label.before.extend(isotope);
    label.after.extend(charge);
    Some(label)
}

/// Returns the side of the symbol where the hydrogens are written.
///
/// The side is the right if no bond is within 80° of that direction,
/// otherwise the left by the same test, and otherwise the one of the four
/// sides that is furthest in angle from every bond. For an atom with no
/// bonds, the side follows the usual formula of the hydride: left for
/// H2O and HCl, right for NH3 and CH4.
fn hydrogen_side(element: Option<Element>, bonds: &[Point]) -> Side {
    if bonds.is_empty() {
        // A hydride with no bonds is written in the usual order: H2O and
        // HCl, but NH3 and CH4.
        return match element {
            Some(
                Element::Oxygen
                | Element::Sulfur
                | Element::Selenium
                | Element::Fluorine
                | Element::Chlorine
                | Element::Bromine
                | Element::Iodine,
            ) => Side::Left,
            _ => Side::Right,
        };
    }
    // The cosine of the smallest angle between a side and any bond. A lower
    // value means that the side is further from every bond.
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
    // A side within 80° of a bond is blocked.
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hydrogens_go_away_from_the_bonds() {
        let right = Point::new(1.0, 0.0);
        let left = Point::new(-1.0, 0.0);
        let up_left = Point::unit(210f64.to_radians());
        let up_right = Point::unit(330f64.to_radians());
        assert_eq!(hydrogen_side(Some(Element::Oxygen), &[left]), Side::Right);
        assert_eq!(hydrogen_side(Some(Element::Oxygen), &[right]), Side::Left);
        // The nitrogen at the bottom of a pyrrole has bonds up on each side.
        assert_eq!(
            hydrogen_side(Some(Element::Nitrogen), &[up_left, up_right]),
            Side::Below
        );
        assert_eq!(hydrogen_side(Some(Element::Oxygen), &[]), Side::Left);
        assert_eq!(hydrogen_side(Some(Element::Nitrogen), &[]), Side::Right);
    }
}

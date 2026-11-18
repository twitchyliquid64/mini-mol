//! Atom labels: which atoms get one, and what it says in what order.
//!
//! A [`Label`] is words only. Where each piece of it lands is for whatever
//! draws it to say, as that depends on its letters' sizes: see
//! [`Placed`](crate::scene::Placed).

use mm_core::{AtomRef, Element};
use mm_layout::Point;

/// How a run of text sits on the line.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Level {
    Normal,
    Subscript,
    Superscript,
}

/// A piece of a label, all at one level.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Run {
    pub text: String,
    pub level: Level,
}

/// Whether hydrogens on a line of their own go over the symbol or under.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Stack {
    Above,
    Below,
}

/// What an atom's label says: its symbol, centred on the atom, and what
/// is written round it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Label {
    pub element: Element,
    pub symbol: Run,
    /// What is written before the symbol on its line, in reading order:
    /// hydrogens, if they go on the left, then a stated isotope.
    pub before: Vec<Run>,
    /// What is written after the symbol on its line, in reading order:
    /// hydrogens, if they go on the right, then a charge.
    pub after: Vec<Run>,
    /// Hydrogens written on a line of their own, with bonds either side
    /// of the atom: the H goes over or under the symbol, and its count
    /// trails it.
    pub apart: Option<(Stack, Vec<Run>)>,
}

/// Where an atom's hydrogens are written, relative to its symbol.
#[derive(Clone, Copy, PartialEq, Debug)]
enum Side {
    Right,
    Left,
    Below,
    Above,
}

/// The label for `atom`, or `None` if it gets none: a carbon with bonds, no
/// charge and no stated isotope is just the corner where its bonds meet.
///
/// `bonds` are the directions its bonds leave in, as unit vectors with y
/// running down.
pub(crate) fn label(atom: AtomRef<'_>, bonds: &[Point]) -> Option<Label> {
    if atom.element == Element::Carbon
        && atom.charge == 0
        && atom.isotope.is_none()
        && !bonds.is_empty()
    {
        return None;
    }

    let run = |text: String, level: Level| Run { text, level };
    let isotope = atom
        .isotope
        .map(|mass| run(mass.to_string(), Level::Superscript));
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
    // A count not yet known is not written.
    let mut hydrogens = Vec::new();
    let count = atom.hydrogens.unwrap_or(0);
    if count > 0 {
        hydrogens.push(run("H".to_owned(), Level::Normal));
    }
    if count > 1 {
        hydrogens.push(run(count.to_string(), Level::Subscript));
    }

    let mut label = Label {
        element: atom.element,
        symbol: run(atom.element.symbol().to_owned(), Level::Normal),
        before: Vec::new(),
        after: Vec::new(),
        apart: None,
    };
    match hydrogen_side(atom.element, bonds) {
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

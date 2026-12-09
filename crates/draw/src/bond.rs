//! The lines and polygons that draw each bond.

use mm_core::{AtomId, AtomMap, BondOrder, BondRef};
use mm_layout::{Point, Wedge, WedgeStyle};

use crate::scene::{Pen, Rect};

pub(crate) type Line = (Point, Point);

/// One shape of a drawn bond.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum Shape {
    /// A stroked line.
    Line(Line),
    /// A filled polygon.
    Polygon(Vec<Point>),
}

/// The position of the second line of a double bond.
enum Second {
    /// The two lines are symmetric about the line between the atoms.
    Straddling,
    /// One line is between the atoms, and a shorter line is beside it.
    /// The value is 1 for the left side, in the direction from the first
    /// atom of the bond to the second, and -1 for the right side. Left
    /// and right are as in a y-up coordinate system. In image
    /// coordinates, where y increases downwards, they appear exchanged,
    /// which has no effect on the code that uses this value.
    Beside(f64),
}

/// Returns the shapes for `bond`, between atoms at the positions in
/// `points`.
///
/// The shapes stop at the `keep_clear` rectangle of a label at either
/// end. If `wedge` is `Some` and the bond is single, a wedge replaces the
/// line of the bond.
pub(crate) fn shapes(
    bond: BondRef<'_>,
    wedge: Option<Wedge>,
    points: &AtomMap<Point>,
    keep_clear: &AtomMap<Option<Rect>>,
    pen: &Pen,
) -> Vec<Shape> {
    let (a, b) = bond.atoms();
    if let Some(wedge) = wedge.filter(|_| bond.order() == BondOrder::Single) {
        let wide = if wedge.narrow == a { b } else { a };
        let narrow = wedge.narrow;
        let (Some(start), Some(end)) = (
            clear_of(points[narrow], points[wide], keep_clear[narrow]),
            clear_of(points[wide], points[narrow], keep_clear[wide]),
        ) else {
            return Vec::new();
        };
        return wedge_shapes(start, end, wedge.style, pen);
    }
    lines(bond, points, keep_clear, pen)
        .into_iter()
        .map(Shape::Line)
        .collect()
}

/// Returns the shapes of a wedge with its narrow end at `start` and its
/// wide end at `end`.
fn wedge_shapes(start: Point, end: Point, wedge: WedgeStyle, pen: &Pen) -> Vec<Shape> {
    let length = start.distance(end);
    if length < 1e-9 {
        return Vec::new();
    }
    let along = (end - start) * (1.0 / length);
    let across = Point::new(-along.y, along.x);
    let half = pen.wedge_width / 2.0;
    match wedge {
        WedgeStyle::Solid => vec![Shape::Polygon(vec![
            start,
            end + across * half,
            end - across * half,
        ])],
        // Draw rungs across the wedge. The rungs become wider from the
        // centre to the wide end.
        WedgeStyle::Hashed => {
            let rungs = ((length / pen.hash_spacing).round() as usize).max(3);
            (1..=rungs)
                .map(|i| {
                    let t = i as f64 / rungs as f64;
                    let middle = start + (end - start) * t;
                    let width = (half * t).max(pen.line_width);
                    Shape::Line((middle + across * width, middle - across * width))
                })
                .collect()
        }
    }
}

/// Returns the lines for `bond`, between atoms at the positions in
/// `points`. The lines stop at the `keep_clear` rectangle of a label at
/// either end.
fn lines(
    bond: BondRef<'_>,
    points: &AtomMap<Point>,
    keep_clear: &AtomMap<Option<Rect>>,
    pen: &Pen,
) -> Vec<Line> {
    let (a, b) = bond.atoms();
    let (from, to) = (points[a], points[b]);
    let length = from.distance(to);
    if length < 1e-9 {
        return Vec::new();
    }
    let along = (to - from) * (1.0 / length);
    let normal = Point::new(-along.y, along.x);
    let gap = pen.double_gap;

    let mut lines = Vec::new();
    match bond.order() {
        BondOrder::Single => lines.push((from, to)),
        BondOrder::Double => match second_line(bond, points) {
            Second::Straddling => {
                let off = normal * (gap / 2.0);
                lines.push((from + off, to + off));
                lines.push((from - off, to - off));
            }
            Second::Beside(side) => {
                let off = normal * (gap * side);
                // Shorten the second line, so that it meets the second
                // lines of its neighbours and does not cross them.
                let trim = along * gap.min(length / 4.0);
                lines.push((from, to));
                lines.push((from + off + trim, to + off - trim));
            }
        },
        BondOrder::Triple => {
            let off = normal * gap;
            lines.push((from, to));
            lines.push((from + off, to + off));
            lines.push((from - off, to - off));
        }
    }

    lines
        .into_iter()
        .filter_map(|(start, end)| {
            let start = clear_of(start, end, keep_clear[a])?;
            let end = clear_of(end, start, keep_clear[b])?;
            Some((start, end))
        })
        .collect()
}

/// Returns the position of the second line of the double bond `bond`.
///
/// For a ring bond, the second line is inside the ring. If the bond is
/// in several rings, a six-membered ring is preferred, and then the
/// smallest ring. For a bond with no other neighbours at one end, as in
/// C=O, the lines straddle the bond. Otherwise the second line is on the
/// side that has more neighbours.
fn second_line(bond: BondRef<'_>, points: &AtomMap<Point>) -> Second {
    let (mol, id) = (bond.molecule(), bond.id());
    let (a, b) = bond.atoms();
    let (from, to) = (points[a], points[b]);
    let axis = to - from;
    let side_of = |p: Point| axis.cross(p - from);

    // In a ring, put the second line inside the ring. Prefer a six-membered
    // ring, as the benzene ring of an indole, then the smallest ring.
    let ring = mol
        .rings()
        .iter()
        .filter(|ring| ring.bonds().contains(&id))
        .min_by_key(|ring| (ring.len() != 6, ring.len()));
    if let Some(ring) = ring {
        let n = ring.len() as f64;
        let centre = ring
            .atoms()
            .iter()
            .fold(Point::default(), |sum, &atom| sum + points[atom])
            * (1.0 / n);
        return Second::Beside(if side_of(centre) >= 0.0 { 1.0 } else { -1.0 });
    }

    // At the end of a chain, as in C=O, centre the two lines on the bond.
    // Otherwise, put the second line on the side with more neighbours.
    let others = |atom: AtomId, other: AtomId| {
        mol.atom(atom)
            .neighbours()
            .filter(move |n| n.id() != other)
            .map(|n| points[n.id()])
            .collect::<Vec<_>>()
    };
    let (beside_a, beside_b) = (others(a, b), others(b, a));
    if beside_a.is_empty() || beside_b.is_empty() {
        return Second::Straddling;
    }
    let balance: f64 = beside_a
        .iter()
        .chain(&beside_b)
        .map(|&p| side_of(p).signum())
        .sum();
    Second::Beside(if balance >= 0.0 { 1.0 } else { -1.0 })
}

/// Returns the new start of the line from `start` to `end` after it is
/// clipped to stay outside `rect`.
///
/// If the line meets `rect`, the new start is the point where the line
/// leaves `rect`. If the line does not meet `rect`, or `rect` is `None`,
/// the new start is `start`. If the line ends inside `rect`, returns
/// `None`.
fn clear_of(start: Point, end: Point, rect: Option<Rect>) -> Option<Point> {
    let Some(rect) = rect else { return Some(start) };
    let step = end - start;
    // The part of the line inside the box, as fractions of its length.
    let (mut enter, mut leave) = (0.0f64, 1.0f64);
    for (from, by, low, high) in [
        (start.x, step.x, rect.left, rect.right),
        (start.y, step.y, rect.top, rect.bottom),
    ] {
        if by.abs() < 1e-12 {
            if from < low || from > high {
                return Some(start);
            }
        } else {
            let (t1, t2) = ((low - from) / by, (high - from) / by);
            enter = enter.max(t1.min(t2));
            leave = leave.min(t1.max(t2));
        }
    }
    if enter > leave {
        Some(start)
    } else if leave >= 1.0 {
        None
    } else {
        Some(start + step * leave)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_line_is_cut_back_to_the_edge_of_the_box() {
        let rect = Rect {
            left: -2.0,
            top: -1.0,
            right: 2.0,
            bottom: 1.0,
        };
        let cut = clear_of(Point::new(0.0, 0.0), Point::new(10.0, 0.0), Some(rect)).unwrap();
        assert_eq!(cut, Point::new(2.0, 0.0));
        let cut = clear_of(Point::new(0.0, 0.0), Point::new(0.0, -10.0), Some(rect)).unwrap();
        assert_eq!(cut, Point::new(0.0, -1.0));
        // A line fully inside the box gives nothing to draw.
        assert!(clear_of(Point::new(0.0, 0.0), Point::new(1.0, 0.0), Some(rect)).is_none());
        // A line that does not touch the box does not change.
        let start = Point::new(0.0, 5.0);
        assert_eq!(
            clear_of(start, Point::new(10.0, 5.0), Some(rect)),
            Some(start)
        );
    }
}

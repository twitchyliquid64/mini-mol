//! The lines that make up each bond.

use mm_core::{AtomId, BondId, BondOrder, Molecule};
use mm_layout::{Point, Wedge, WedgeStyle};

use crate::Style;
use crate::label::Rect;

pub(crate) type Line = (Point, Point);

/// One piece of a drawn bond.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum Shape {
    /// A stroked line.
    Line(Line),
    /// A filled outline.
    Polygon(Vec<Point>),
}

/// How wide a wedge is at its wide end, as a fraction of a bond's length.
const WEDGE_WIDTH: f64 = 0.18;

/// How far apart the rungs of a hashed wedge are, as a fraction of a
/// bond's length.
const HASH_SPACING: f64 = 0.1;

/// Where a double bond's second line goes.
enum Second {
    /// Both lines straddle the line between the atoms.
    Straddling,
    /// One line between the atoms, and a shorter one beside it: to the left
    /// going from the bond's first atom to its second for 1, the right for
    /// -1. In image coordinates, where y runs down, that is as seen on the
    /// page mirrored, which matters to nothing here.
    Beside(f64),
}

/// The shapes for bond `id`, between atoms drawn at `points`, stopping
/// short of any label at either end. A `wedge` is drawn in place of a
/// single bond's line.
pub(crate) fn shapes(
    mol: &Molecule,
    id: BondId,
    wedge: Option<Wedge>,
    points: &[Point],
    keep_clear: &[Option<Rect>],
    style: &Style,
) -> Vec<Shape> {
    let bond = mol.bond(id);
    let (a, b) = bond.atoms();
    if let Some(wedge) = wedge.filter(|_| bond.order() == BondOrder::Single) {
        let wide = if wedge.narrow == a { b } else { a };
        let (narrow, wide) = (wedge.narrow.index(), wide.index());
        let (Some(start), Some(end)) = (
            clear_of(points[narrow], points[wide], keep_clear[narrow]),
            clear_of(points[wide], points[narrow], keep_clear[wide]),
        ) else {
            return Vec::new();
        };
        return wedge_shapes(start, end, wedge.style, style);
    }
    lines(mol, id, points, keep_clear, style)
        .into_iter()
        .map(Shape::Line)
        .collect()
}

/// A wedge from its narrow point at `start` to its wide end at `end`.
fn wedge_shapes(start: Point, end: Point, wedge: WedgeStyle, style: &Style) -> Vec<Shape> {
    let length = start.distance(end);
    if length < 1e-9 {
        return Vec::new();
    }
    let along = (end - start) * (1.0 / length);
    let across = Point::new(-along.y, along.x);
    let half = style.bond_length * WEDGE_WIDTH / 2.0;
    match wedge {
        WedgeStyle::Solid => vec![Shape::Polygon(vec![
            start,
            end + across * half,
            end - across * half,
        ])],
        // Rungs across the wedge's outline, widening away from the centre.
        WedgeStyle::Hashed => {
            let rungs = ((length / (style.bond_length * HASH_SPACING)).round() as usize).max(3);
            (1..=rungs)
                .map(|i| {
                    let t = i as f64 / rungs as f64;
                    let middle = start + (end - start) * t;
                    let width = (half * t).max(style.line_width);
                    Shape::Line((middle + across * width, middle - across * width))
                })
                .collect()
        }
    }
}

/// The lines for bond `id`, between atoms drawn at `points`, stopping short
/// of any label at either end.
fn lines(
    mol: &Molecule,
    id: BondId,
    points: &[Point],
    keep_clear: &[Option<Rect>],
    style: &Style,
) -> Vec<Line> {
    let bond = mol.bond(id);
    let (a, b) = bond.atoms();
    let (from, to) = (points[a.index()], points[b.index()]);
    let length = from.distance(to);
    if length < 1e-9 {
        return Vec::new();
    }
    let along = (to - from) * (1.0 / length);
    let normal = Point::new(-along.y, along.x);
    let gap = style.bond_length * style.double_gap;

    let mut lines = Vec::new();
    match bond.order() {
        BondOrder::Single => lines.push((from, to)),
        BondOrder::Double => match second_line(mol, id, points) {
            Second::Straddling => {
                let off = normal * (gap / 2.0);
                lines.push((from + off, to + off));
                lines.push((from - off, to - off));
            }
            Second::Beside(side) => {
                let off = normal * (gap * side);
                // The second line is cut back, to meet its neighbours'
                // second lines rather than cross them.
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
            let start = clear_of(start, end, keep_clear[a.index()])?;
            let end = clear_of(end, start, keep_clear[b.index()])?;
            Some((start, end))
        })
        .collect()
}

/// Which way to draw double bond `id`.
fn second_line(mol: &Molecule, id: BondId, points: &[Point]) -> Second {
    let (a, b) = mol.bond(id).atoms();
    let (from, to) = (points[a.index()], points[b.index()]);
    let axis = to - from;
    let side_of = |p: Point| axis.cross(p - from);

    // In a ring, inside it: a six-membered ring for choice, as the benzene
    // ring of an indole, then the smallest.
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
            .fold(Point::default(), |sum, atom| sum + points[atom.index()])
            * (1.0 / n);
        return Second::Beside(if side_of(centre) >= 0.0 { 1.0 } else { -1.0 });
    }

    // At the end of a chain, as in C=O, straddling. Otherwise on the side
    // more of the neighbours are.
    let others = |atom: AtomId, other: AtomId| {
        mol.atom(atom)
            .neighbours()
            .filter(move |(n, _)| n.id() != other)
            .map(|(n, _)| points[n.id().index()])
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

/// The line from `start` to `end` with its start moved out of `rect`, or
/// `None` if none of it is outside.
fn clear_of(start: Point, end: Point, rect: Option<Rect>) -> Option<Point> {
    let Some(rect) = rect else { return Some(start) };
    let step = end - start;
    // The stretch of the line inside the box, as fractions of its length.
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
        // Wholly inside: nothing left to draw.
        assert!(clear_of(Point::new(0.0, 0.0), Point::new(1.0, 0.0), Some(rect)).is_none());
        // Passing by: left alone.
        let start = Point::new(0.0, 5.0);
        assert_eq!(
            clear_of(start, Point::new(10.0, 5.0), Some(rect)),
            Some(start)
        );
    }
}

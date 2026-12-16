//! Output of a [`Scene`] as terminal characters.
//!
//! Lines are drawn with braille characters. Each character is a cell of
//! two dots by four dots, so a line can set any of eight dots in a
//! character. A terminal character is about twice as tall as it is wide,
//! so the dots are approximately square. Labels are written as ordinary
//! characters, one character in each cell, and replace any line dots in
//! those cells.
//!
//! The unit of the scene is one dot.

use mm_core::Element;
use mm_layout::{Layout, Point};

use crate::TextStyle;
use crate::bond::Shape;
use crate::label::{Label, Level, Run, Stack};
use crate::scene::{Pen, Placed, Rect, Scene};

/// The width and height of a cell, in dots.
const CELL: (i64, i64) = (2, 4);

/// The minimum drawn length of a bond, in dots, whatever the available
/// width. In a shorter bond, the two lines of a double bond merge.
const SHORTEST_BOND: f64 = 6.0;

/// The gap between the lines of a double bond, in dots. This leaves two
/// empty rows of dots between the lines, so that they stay separate when
/// the bond is diagonal.
const DOUBLE_GAP: f64 = 3.0;

/// The number of columns reserved for the labels of atoms at the left
/// and right edges when a drawing is fitted to a width.
const LABEL_ROOM: f64 = 4.0;

/// A typeset label for text output: its characters, each with the column
/// and row of its cell. Columns and rows are counted from the cell that
/// contains the origin of the scene.
#[derive(Debug, Clone)]
struct Type {
    /// The element of the atom, or `None` for a wildcard.
    element: Option<Element>,
    cells: Vec<(i64, i64, char)>,
}

pub(crate) fn text(layout: &Layout<'_>, style: &TextStyle) -> String {
    let bond_length = fitted(layout, style);
    let pen = Pen {
        bond_length,
        line_width: 0.5,
        double_gap: DOUBLE_GAP,
        wedge_width: (0.2 * bond_length).max(2.0),
        hash_spacing: 2.0,
    };
    let scene = Scene::new(layout, &pen, typeset);
    let Some(extent) = scene.extent else {
        return String::new();
    };

    let mut canvas = Canvas::holding(extent.grown(pen.double_gap.max(pen.wedge_width / 2.0)));
    for shape in &scene.shapes {
        match shape {
            Shape::Line((from, to)) => canvas.line(*from, *to),
            Shape::Polygon(corners) => canvas.fill(corners),
        }
    }
    for label in &scene.labels {
        let colour = style.colour.then(|| colour(label.glyphs.element)).flatten();
        for &(column, row, c) in &label.glyphs.cells {
            canvas.write(column, row, c, colour);
        }
    }
    canvas.render()
}

/// Returns the drawn length of a bond, in dots.
///
/// This is the length that `style` specifies, reduced if necessary to
/// fit the drawing in the `columns` of `style`, but not less than
/// [`SHORTEST_BOND`].
fn fitted(layout: &Layout<'_>, style: &TextStyle) -> f64 {
    let wanted = style.bond_length * CELL.0 as f64;
    let (Some(columns), Some((low, high))) = (style.columns, layout.bounds()) else {
        return wanted;
    };
    let across = high.x - low.x;
    if across < 1e-9 {
        return wanted;
    }
    let room = (columns as f64 - LABEL_ROOM) * CELL.0 as f64;
    wanted.min(room / across).max(SHORTEST_BOND)
}

/// The offset, in dots, that is added to a point before it is assigned
/// to a dot.
///
/// A component of a molecule is centred on the origin, so many lines lie
/// on the boundary between two rows of dots, to within rounding error.
/// Without the offset, the row of each end of such a line depends on
/// rounding error.
const NUDGE: f64 = 0.25;

/// Returns the dot that contains `point`, as x and y counts of dots from
/// the origin of the scene.
fn dot_of(point: Point) -> (i64, i64) {
    (
        (point.x + NUDGE).floor() as i64,
        (point.y + NUDGE).floor() as i64,
    )
}

/// Returns the column and row of the cell that contains `point`.
fn cell_of(point: Point) -> (i64, i64) {
    let (x, y) = dot_of(point);
    (x.div_euclid(CELL.0), y.div_euclid(CELL.1))
}

/// Typesets `label` for the atom at `at`.
///
/// A one-letter symbol is in the cell of the atom. A two-letter symbol
/// is centred on the atom as closely as whole cells permit. The other
/// parts of the label are in the cells on each side.
fn typeset(label: &Label, at: Point) -> Placed<Type> {
    let (dot, _) = dot_of(at);
    let (_, row) = cell_of(at);
    let symbol = characters(&label.symbol);
    let before: Vec<char> = label.before.iter().flat_map(characters).collect();
    let after: Vec<char> = label.after.iter().flat_map(characters).collect();
    // Centre the symbol on the atom as closely as whole cells allow.
    let start = ((dot as f64 + 0.5) / CELL.0 as f64 - symbol.len() as f64 / 2.0).round() as i64;
    let first = start - before.len() as i64;

    let line: Vec<char> = before.into_iter().chain(symbol).chain(after).collect();
    let mut cells: Vec<(i64, i64, char)> = line
        .iter()
        .enumerate()
        .map(|(i, &c)| (first + i as i64, row, c))
        .collect();
    let box_of = |column: i64, row: i64, length: usize| Rect {
        left: (column * CELL.0) as f64,
        top: (row * CELL.1) as f64,
        right: ((column + length as i64) * CELL.0) as f64,
        bottom: ((row + 1) * CELL.1) as f64,
    };
    let mut extent = box_of(first, row, line.len());
    // Bonds stop a small distance before the cells of the label. Thus the
    // outer line of a double or triple bond, which passes beside the atom,
    // also stops.
    let keep_clear = Rect {
        left: extent.left - DOUBLE_GAP / 2.0,
        top: extent.top - DOUBLE_GAP - 0.5,
        right: extent.right + DOUBLE_GAP / 2.0,
        bottom: extent.bottom + DOUBLE_GAP + 0.5,
    };

    if let Some((stack, apart)) = &label.apart {
        let row = row + if *stack == Stack::Above { -1 } else { 1 };
        let apart: Vec<char> = apart.iter().flat_map(characters).collect();
        extent = extent.union(box_of(start, row, apart.len()));
        cells.extend(
            apart
                .into_iter()
                .enumerate()
                .map(|(i, c)| (start + i as i64, row, c)),
        );
    }

    Placed {
        keep_clear,
        extent,
        glyphs: Type {
            element: label.element,
            cells,
        },
    }
}

/// Returns the characters that represent `run`, one for each cell.
///
/// Subscript digits, and superscript digits and signs, are replaced by
/// the Unicode subscript and superscript characters.
fn characters(run: &Run) -> Vec<char> {
    run.text
        .chars()
        .map(|c| match (run.level, c) {
            (Level::Subscript, '0'..='9') => small(c, '\u{2080}'),
            (Level::Superscript, '1') => '\u{b9}',
            (Level::Superscript, '2') => '\u{b2}',
            (Level::Superscript, '3') => '\u{b3}',
            (Level::Superscript, '0'..='9') => small(c, '\u{2070}'),
            (Level::Superscript, '+') => '\u{207a}',
            (Level::Superscript, '\u{2212}') => '\u{207b}',
            _ => c,
        })
        .collect()
}

/// Returns the subscript or superscript character for `digit`, from the
/// consecutive block of such characters that starts at `zero`.
fn small(digit: char, zero: char) -> char {
    char::from_u32(zero as u32 + (digit as u32 - '0' as u32)).unwrap_or(digit)
}

/// Returns the conventional colour of the more common elements, as an
/// ANSI colour code.
///
/// Most of the codes are bright colours, which are legible on both dark
/// and light backgrounds. `None` means the default text colour of the
/// terminal. A wildcard (an `element` of `None`) also has the default
/// text colour.
fn colour(element: Option<Element>) -> Option<u8> {
    match element {
        Some(Element::Nitrogen) => Some(94),
        Some(Element::Oxygen) => Some(91),
        Some(Element::Sulfur | Element::Phosphorus | Element::Boron) => Some(93),
        Some(Element::Fluorine | Element::Chlorine) => Some(92),
        Some(Element::Bromine) => Some(31),
        Some(Element::Iodine) => Some(95),
        _ => None,
    }
}

/// The content of one character of a [`Canvas`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Cell {
    /// The dots of lines, as the bits of a braille character. A value of
    /// 0 is an empty cell.
    Dots(u8),
    /// A character of a label, and its colour.
    Letter(char, Option<u8>),
}

/// A grid of characters that can be drawn on by dot or by cell.
struct Canvas {
    /// The column and row of the top-left cell, counted from the origin
    /// of the scene.
    origin: (i64, i64),
    columns: usize,
    /// Row by row.
    cells: Vec<Cell>,
}

impl Canvas {
    /// Creates an empty canvas of whole cells that contains `extent`, a
    /// rectangle in dots.
    fn holding(extent: Rect) -> Canvas {
        let origin = cell_of(Point::new(extent.left, extent.top));
        let (right, bottom) = cell_of(Point::new(extent.right, extent.bottom));
        let columns = (right - origin.0 + 1) as usize;
        let rows = (bottom - origin.1 + 1) as usize;
        Canvas {
            origin,
            columns,
            cells: vec![Cell::Dots(0); columns * rows],
        }
    }

    /// Returns the cell at `column` and `row`, counted from the origin of
    /// the scene, or `None` if the cell is outside the canvas.
    fn cell(&mut self, column: i64, row: i64) -> Option<&mut Cell> {
        let (column, row) = (column - self.origin.0, row - self.origin.1);
        if !(0..self.columns as i64).contains(&column) || row < 0 {
            return None;
        }
        self.cells
            .get_mut(row as usize * self.columns + column as usize)
    }

    /// Sets the dot at `x` and `y`, counted in dots from the origin of
    /// the scene. A dot in a cell that holds a letter, or outside the
    /// canvas, is ignored.
    fn dot(&mut self, x: i64, y: i64) {
        // Braille numbers its dots down the left column, then the right
        // column. The bottom row is an exception, because it was added later.
        const BITS: [[u8; 4]; 2] = [[0x01, 0x02, 0x04, 0x40], [0x08, 0x10, 0x20, 0x80]];
        let bit = BITS[x.rem_euclid(CELL.0) as usize][y.rem_euclid(CELL.1) as usize];
        if let Some(Cell::Dots(dots)) = self.cell(x.div_euclid(CELL.0), y.div_euclid(CELL.1)) {
            *dots |= bit;
        }
    }

    /// Writes `c` in the cell at `column` and `row`, and replaces the
    /// previous content of the cell.
    fn write(&mut self, column: i64, row: i64, c: char, colour: Option<u8>) {
        if let Some(cell) = self.cell(column, row) {
            *cell = Cell::Letter(c, colour);
        }
    }

    /// Draws a line one dot thick between two points, given in dots.
    fn line(&mut self, from: Point, to: Point) {
        let ((mut x, mut y), (x1, y1)) = (dot_of(from), dot_of(to));
        // Bresenham's algorithm: step along the longer axis. Step across
        // when the line is half a dot or more away.
        let (dx, dy) = ((x1 - x).abs(), -(y1 - y).abs());
        let (sx, sy) = ((x1 - x).signum(), (y1 - y).signum());
        let mut drift = dx + dy;
        loop {
            self.dot(x, y);
            if (x, y) == (x1, y1) {
                break;
            }
            let twice = 2 * drift;
            if twice >= dy {
                drift += dy;
                x += sx;
            }
            if twice <= dx {
                drift += dx;
                y += sy;
            }
        }
    }

    /// Fills the polygon with vertices `corners`, given in dots.
    ///
    /// Sets every dot whose centre is inside the polygon, and also draws
    /// the outline, so that a narrow end of the polygon stays visible.
    fn fill(&mut self, corners: &[Point]) {
        let Some(bounds) = corners.iter().map(|&p| Rect::at(p)).reduce(Rect::union) else {
            return;
        };
        let sides = || {
            corners
                .iter()
                .zip(corners.iter().cycle().skip(1))
                .map(|(&a, &b)| (a, b))
        };
        let (left, top) = dot_of(Point::new(bounds.left, bounds.top));
        let (right, bottom) = dot_of(Point::new(bounds.right, bounds.bottom));
        for y in top..=bottom {
            for x in left..=right {
                let middle = Point::new(x as f64 + 0.5 - NUDGE, y as f64 + 0.5 - NUDGE);
                // A point is inside if a ray to the right crosses the outline
                // an odd number of times.
                let crossed = sides()
                    .filter(|(a, b)| {
                        (a.y > middle.y) != (b.y > middle.y)
                            && a.x + (middle.y - a.y) / (b.y - a.y) * (b.x - a.x) > middle.x
                    })
                    .count();
                if crossed % 2 == 1 {
                    self.dot(x, y);
                }
            }
        }
        for (a, b) in sides() {
            self.line(a, b);
        }
    }

    /// Returns the canvas as text, with one line for each row.
    ///
    /// Empty rows at the top and bottom, empty columns on the left, and
    /// trailing empty cells in each row are omitted.
    fn render(&self) -> String {
        let empty = |cell: &Cell| *cell == Cell::Dots(0);
        let rows: Vec<&[Cell]> = self
            .cells
            .chunks(self.columns.max(1))
            .skip_while(|row| row.iter().all(empty))
            .collect();
        let rows = match rows.iter().rposition(|row| !row.iter().all(empty)) {
            Some(last) => &rows[..=last],
            None => return String::new(),
        };
        let margin = rows
            .iter()
            .filter_map(|row| row.iter().position(|cell| !empty(cell)))
            .min()
            .unwrap_or(0);

        let mut out = String::new();
        for row in rows {
            let end = row
                .iter()
                .rposition(|cell| !empty(cell))
                .map_or(0, |i| i + 1);
            let mut current = None;
            for cell in &row[margin.min(end)..end] {
                let (c, colour) = match *cell {
                    Cell::Dots(0) => (' ', None),
                    Cell::Dots(dots) => (
                        char::from_u32(0x2800 + u32::from(dots)).unwrap_or(' '),
                        None,
                    ),
                    Cell::Letter(c, colour) => (c, colour),
                };
                if colour != current {
                    match colour {
                        Some(code) => out.push_str(&format!("\u{1b}[{code}m")),
                        None => out.push_str("\u{1b}[0m"),
                    }
                    current = colour;
                }
                out.push(c);
            }
            if current.is_some() {
                out.push_str("\u{1b}[0m");
            }
            out.push('\n');
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn canvas(columns: f64, rows: f64) -> Canvas {
        Canvas::holding(Rect {
            left: 0.0,
            top: 0.0,
            right: columns * 2.0 - 1.0,
            bottom: rows * 4.0 - 1.0,
        })
    }

    #[test]
    fn dots_use_the_braille_dot_numbering() {
        let mut one = canvas(1.0, 1.0);
        one.dot(0, 0);
        assert_eq!(one.render(), "\u{2801}\n");
        one.dot(1, 3);
        assert_eq!(one.render(), "\u{2881}\n");
        // A cell with all dots set is the full Braille character.
        let mut full = canvas(1.0, 1.0);
        full.fill(&[
            Point::new(0.0, 0.0),
            Point::new(2.0, 0.0),
            Point::new(2.0, 4.0),
            Point::new(0.0, 4.0),
        ]);
        assert_eq!(full.render().chars().next(), Some('\u{28ff}'));
    }

    #[test]
    fn a_line_runs_from_end_to_end() {
        let mut level = canvas(3.0, 1.0);
        level.line(Point::new(0.0, 0.0), Point::new(5.0, 0.0));
        assert_eq!(level.render(), "\u{2809}\u{2809}\u{2809}\n");
        // A diagonal across one and a half cells has a dot in each row.
        let mut slanted = canvas(2.0, 1.0);
        slanted.line(Point::new(0.0, 0.0), Point::new(3.0, 3.0));
        assert_eq!(slanted.render(), "\u{2811}\u{2884}\n");
    }

    #[test]
    fn letters_replace_dots_and_empty_edges_are_trimmed() {
        let mut canvas = canvas(4.0, 3.0);
        canvas.line(Point::new(2.0, 5.0), Point::new(7.0, 5.0));
        canvas.write(2, 1, 'O', Some(91));
        // Dots under the letter are removed, and later dots do not show.
        canvas.dot(4, 5);
        assert_eq!(canvas.render(), "\u{2812}\u{1b}[91mO\u{1b}[0m\u{2812}\n");
    }

    #[test]
    fn small_figures_are_written_small() {
        let run = |text: &str, level| Run {
            text: text.to_owned(),
            level,
        };
        assert_eq!(characters(&run("12", Level::Subscript)), ['₁', '₂']);
        assert_eq!(
            characters(&run("13", Level::Superscript)),
            ['\u{b9}', '\u{b3}']
        );
        assert_eq!(
            characters(&run("2\u{2212}", Level::Superscript)),
            ['²', '⁻']
        );
        assert_eq!(characters(&run("Cl", Level::Normal)), ['C', 'l']);
    }
}

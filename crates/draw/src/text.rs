//! A [`Scene`] drawn in the characters of a terminal.
//!
//! Lines are drawn in braille, each character a cell of two dots by four,
//! so a line can pass through a character at eight places. A terminal's
//! characters are about twice as tall as wide, which makes the dots near
//! enough square. Labels are written as themselves, a character to a
//! cell, over whatever lines pass through.
//!
//! The scene's units are dots.

use mm_core::{Element, Molecule};
use mm_layout::{Layout, Point};

use crate::TextStyle;
use crate::bond::Shape;
use crate::label::{Label, Level, Run, Stack};
use crate::scene::{Pen, Placed, Rect, Scene};

/// How many dots wide a cell is, and how many tall.
const CELL: (i64, i64) = (2, 4);

/// The fewest dots a bond is drawn with, however little room there is:
/// any shorter and a double bond's two lines run together.
const SHORTEST_BOND: f64 = 6.0;

/// The gap between the lines of a double bond, in dots: two clear rows
/// between them, so that they still read as two on a slant.
const DOUBLE_GAP: f64 = 3.0;

/// Columns left for the labels of atoms at the sides, when fitting a
/// drawing to a width.
const LABEL_ROOM: f64 = 4.0;

/// A label as a terminal draws it: characters, each with the column and
/// row of its cell, counted from the cell the scene's origin is in.
#[derive(Debug, Clone)]
struct Type {
    element: Element,
    cells: Vec<(i64, i64, char)>,
}

pub(crate) fn text(molecule: &Molecule, layout: &Layout, style: &TextStyle) -> String {
    let bond_length = fitted(layout, style);
    let pen = Pen {
        bond_length,
        line_width: 0.5,
        double_gap: DOUBLE_GAP,
        wedge_width: (0.2 * bond_length).max(2.0),
        hash_spacing: 2.0,
    };
    let scene = Scene::new(molecule, layout, &pen, typeset);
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

/// How many dots long a bond is drawn: as long as `style` asks, or as
/// long as fits its width, but no shorter than [`SHORTEST_BOND`].
fn fitted(layout: &Layout, style: &TextStyle) -> f64 {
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

/// How far a point is moved, in dots, before it is given a dot. A part of
/// a molecule is centred on the origin, so many a line lies just where two
/// rows of dots meet, give or take the last bit of its arithmetic; without
/// this, each of its ends would fall on either side by chance.
const NUDGE: f64 = 0.25;

/// The dot `point` is in, across and down from the scene's origin.
fn dot_of(point: Point) -> (i64, i64) {
    (
        (point.x + NUDGE).floor() as i64,
        (point.y + NUDGE).floor() as i64,
    )
}

/// The column and row of the cell holding `point`.
fn cell_of(point: Point) -> (i64, i64) {
    let (x, y) = dot_of(point);
    (x.div_euclid(CELL.0), y.div_euclid(CELL.1))
}

/// Sets `label` in type for the atom drawn at `at`: the symbol in the
/// atom's cell, or over it if it has two letters, and the rest in the
/// cells either side.
fn typeset(label: &Label, at: Point) -> Placed<Type> {
    let (dot, _) = dot_of(at);
    let (_, row) = cell_of(at);
    let symbol = characters(&label.symbol);
    let before: Vec<char> = label.before.iter().flat_map(characters).collect();
    let after: Vec<char> = label.after.iter().flat_map(characters).collect();
    // The symbol as near centred on the atom as whole cells allow.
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
    // Bonds stop short of the line's cells, and a little way off them, so
    // that the outer line of a double or triple bond, which passes beside
    // the atom, stops too.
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

/// The characters `run` is written with, one to a cell: a subscript or
/// superscript is written in the small raised and lowered figures there
/// are characters for.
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

/// The small figure for `digit`, in the run of them that starts at `zero`.
fn small(digit: char, zero: char) -> char {
    char::from_u32(zero as u32 + (digit as u32 - '0' as u32)).unwrap_or(digit)
}

/// The usual colours for the commoner elements, as the number of a
/// terminal's bright colour, which reads on a dark background and a light
/// one. `None` is the terminal's own colour for text.
fn colour(element: Element) -> Option<u8> {
    match element {
        Element::Nitrogen => Some(94),
        Element::Oxygen => Some(91),
        Element::Sulfur | Element::Phosphorus | Element::Boron => Some(93),
        Element::Fluorine | Element::Chlorine => Some(92),
        Element::Bromine => Some(31),
        Element::Iodine => Some(95),
        _ => None,
    }
}

/// What is in one character of a [`Canvas`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Cell {
    /// Dots of a line, as the bits of a braille character: none set is
    /// an empty cell.
    Dots(u8),
    /// A character of a label, and its colour.
    Letter(char, Option<u8>),
}

/// A grid of characters to draw on, by dot or by cell.
struct Canvas {
    /// The column and row, counted from the scene's origin, of the cell
    /// at the top left.
    origin: (i64, i64),
    columns: usize,
    /// Row by row.
    cells: Vec<Cell>,
}

impl Canvas {
    /// A blank canvas of whole cells that holds `extent`, a box in dots.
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

    /// The cell at `column` and `row`, counted from the scene's origin,
    /// if the canvas has it.
    fn cell(&mut self, column: i64, row: i64) -> Option<&mut Cell> {
        let (column, row) = (column - self.origin.0, row - self.origin.1);
        if !(0..self.columns as i64).contains(&column) || row < 0 {
            return None;
        }
        self.cells
            .get_mut(row as usize * self.columns + column as usize)
    }

    /// Sets the dot at `x` and `y`, counted in dots from the scene's
    /// origin. A dot where a letter is, or off the canvas, is lost.
    fn dot(&mut self, x: i64, y: i64) {
        // Braille numbers its dots down the left column, then the right,
        // but for the bottom row, which was added later.
        const BITS: [[u8; 4]; 2] = [[0x01, 0x02, 0x04, 0x40], [0x08, 0x10, 0x20, 0x80]];
        let bit = BITS[x.rem_euclid(CELL.0) as usize][y.rem_euclid(CELL.1) as usize];
        if let Some(Cell::Dots(dots)) = self.cell(x.div_euclid(CELL.0), y.div_euclid(CELL.1)) {
            *dots |= bit;
        }
    }

    /// Writes `c` in the cell at `column` and `row`, over anything there.
    fn write(&mut self, column: i64, row: i64, c: char, colour: Option<u8>) {
        if let Some(cell) = self.cell(column, row) {
            *cell = Cell::Letter(c, colour);
        }
    }

    /// Draws a line a dot thick between two points, in dots.
    fn line(&mut self, from: Point, to: Point) {
        let ((mut x, mut y), (x1, y1)) = (dot_of(from), dot_of(to));
        // Bresenham's: step along the longer way, and across whenever
        // the line has drifted half a dot off.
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

    /// Fills the outline with `corners`, in dots: every dot whose middle
    /// is inside, and the outline itself, so that a thin end is not lost.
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
                // Inside if a ray to the right crosses the outline an odd
                // number of times.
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

    /// The canvas as text, a line to a row, with the empty rows above and
    /// below and the empty columns either side left off.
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
    fn dots_are_numbered_as_braille_numbers_them() {
        let mut one = canvas(1.0, 1.0);
        one.dot(0, 0);
        assert_eq!(one.render(), "\u{2801}\n");
        one.dot(1, 3);
        assert_eq!(one.render(), "\u{2881}\n");
        // Every dot of a cell is the full character.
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
        // Down the diagonal of a cell and a half: a dot in each row.
        let mut slanted = canvas(2.0, 1.0);
        slanted.line(Point::new(0.0, 0.0), Point::new(3.0, 3.0));
        assert_eq!(slanted.render(), "\u{2811}\u{2884}\n");
    }

    #[test]
    fn letters_cover_lines_and_empty_edges_are_left_off() {
        let mut canvas = canvas(4.0, 3.0);
        canvas.line(Point::new(2.0, 5.0), Point::new(7.0, 5.0));
        canvas.write(2, 1, 'O', Some(91));
        // Dots under the letter are lost, and later ones do not show.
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

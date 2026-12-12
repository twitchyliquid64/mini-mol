//! XYZ files: elements and 3D positions, with no bonds.
//!
//! Each frame of an XYZ file has a line with the number of atoms, a comment
//! line, and one line for each atom: an element symbol and the x, y and z
//! coordinates in ångströms, separated by whitespace. Text after the z
//! coordinate is ignored. A file can have more than one frame, for example
//! the steps of a trajectory.
//!
//! An XYZ file has no bonds, so a read gives an [`Xyz`] and not a
//! molecule. There are two ways to get a molecule:
//!
//! - If you have the molecule, for example because the file was written
//!   from it, [`Xyz::positions_for`] checks that the elements are those of
//!   its atoms and returns the positions.
//! - If you have only the file, `mm_space::guess_bonds` guesses the bonds
//!   from the distances between the atoms.

use mm_core::{AtomId, Element, Molecule};
use mm_space::{Conformer, Point3, Positions};
use nom::{
    IResult, Parser,
    bytes::complete::{take_till, take_till1, take_while},
    character::complete::char,
    combinator::{cut, eof, map, not, opt, value},
    multi::{count, many0},
    sequence::{delimited, preceded, terminated},
};
use thiserror::Error;

/// One frame of an XYZ file.
#[derive(Debug, Clone, PartialEq)]
pub struct Xyz {
    comment: String,
    elements: Vec<Element>,
    /// One point for each element. Every coordinate is finite.
    points: Vec<Point3>,
}

/// The reason that an XYZ file could not be read.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
#[error("line {line}: {kind}")]
pub struct Error {
    /// The number of the line with the error, from 1.
    pub line: usize,
    pub kind: ErrorKind,
}

#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum ErrorKind {
    #[error("the file ends before the {0}")]
    Truncated(&'static str),
    #[error("the atom count {0:?} is not a whole number")]
    InvalidCount(String),
    #[error("unknown element {0:?}")]
    UnknownElement(String),
    #[error("the coordinate {0:?} is not a finite number")]
    InvalidCoordinate(String),
    #[error("the atom line has fewer than three coordinates")]
    MissingCoordinate,
}

/// The error for an XYZ frame that does not fit a molecule.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
pub enum Mismatch {
    #[error("the frame has {frame} atoms, and the molecule has {molecule}")]
    Count { frame: usize, molecule: usize },
    #[error("atom {atom} is {frame} in the frame and {molecule} in the molecule")]
    Element {
        atom: AtomId,
        frame: Element,
        molecule: Element,
    },
}

impl Xyz {
    /// Returns the second line of the frame, without trailing whitespace.
    pub fn comment(&self) -> &str {
        &self.comment
    }

    /// Returns the element of each atom, in the order of the file.
    pub fn elements(&self) -> &[Element] {
        &self.elements
    }

    /// Returns the position of each atom, in the order of
    /// [`elements`](Self::elements). Every coordinate is finite.
    pub fn points(&self) -> &[Point3] {
        &self.points
    }

    /// Returns the positions of the frame for `molecule`, if the elements
    /// of the frame are those of the atoms of the molecule, in order.
    ///
    /// # Errors
    ///
    /// Returns [`Mismatch`] if the numbers of atoms differ, or for the
    /// first atom whose element differs.
    pub fn positions_for(&self, molecule: &Molecule) -> Result<Positions, Mismatch> {
        if self.elements.len() != molecule.len() {
            return Err(Mismatch::Count {
                frame: self.elements.len(),
                molecule: molecule.len(),
            });
        }
        let differs = molecule
            .atoms()
            .zip(&self.elements)
            .find(|(atom, element)| atom.element != **element);
        if let Some((atom, &frame)) = differs {
            return Err(Mismatch::Element {
                atom: atom.id(),
                frame,
                molecule: atom.element,
            });
        }
        Ok(Positions::from_points(self.points.iter().copied())
            .expect("the reader checks that each coordinate is finite"))
    }
}

/// Parses every frame of `input`. Empty lines after the last frame are
/// ignored.
///
/// # Errors
///
/// Returns an [`Error`](struct@Error) with the line number if a frame is not valid.
pub fn parse(input: &str) -> Result<Vec<Xyz>, Error> {
    match terminated(many0(preceded(not(end), cut(frame))), end).parse(input) {
        Ok((_, frames)) => Ok(frames),
        Err(nom::Err::Error(fail) | nom::Err::Failure(fail)) => Err(fail.into_error(input)),
        Err(nom::Err::Incomplete(_)) => unreachable!("complete parsers only"),
    }
}

/// An error at a position in the input. `at` is the input that remains at
/// that position.
#[derive(Debug, Clone, PartialEq)]
struct Fail<'a> {
    at: &'a str,
    kind: ErrorKind,
}

impl Fail<'_> {
    /// Returns the error with its line number. `self.at` must be a suffix of
    /// `input`.
    fn into_error(self, input: &str) -> Error {
        let line = match self.kind {
            // The file ends before the line that is missing. That line comes
            // after the last line of the file.
            ErrorKind::Truncated(_) => input.lines().count() + 1,
            _ => input[..input.len() - self.at.len()].matches('\n').count() + 1,
        };
        Error {
            line,
            kind: self.kind,
        }
    }
}

impl<'a> nom::error::ParseError<&'a str> for Fail<'a> {
    /// Returns a missing coordinate. Each parser in this module replaces the
    /// nom errors that can get to the caller with a specific kind, so this
    /// kind is only a fallback.
    fn from_error_kind(at: &'a str, _: nom::error::ErrorKind) -> Fail<'a> {
        Fail {
            at,
            kind: ErrorKind::MissingCoordinate,
        }
    }

    /// Keeps the innermost error, because it is the most specific.
    fn append(_: &'a str, _: nom::error::ErrorKind, other: Fail<'a>) -> Fail<'a> {
        other
    }
}

type Parsed<'a, T> = IResult<&'a str, T, Fail<'a>>;

/// Returns an error that stops the parse.
fn fail<T>(at: &str, kind: ErrorKind) -> Parsed<'_, T> {
    Err(nom::Err::Failure(Fail { at, kind }))
}

/// Parses the rest of the input if it contains only whitespace.
fn end(i: &str) -> Parsed<'_, ()> {
    value((), (take_while(char::is_whitespace), eof)).parse(i)
}

/// Parses one frame: the atom count line, the comment line and one line for
/// each atom.
fn frame(i: &str) -> Parsed<'_, Xyz> {
    let (i, atoms) = atom_count(i)?;
    let (i, comment) = preceded(line_start("comment line"), rest_of_line).parse(i)?;
    let (i, (elements, points)) =
        map(count(atom, atoms), |atoms| atoms.into_iter().unzip()).parse(i)?;
    let frame = Xyz {
        comment: comment.trim_end().to_owned(),
        elements,
        points,
    };
    Ok((i, frame))
}

/// Returns a parser that consumes no input and succeeds if a line starts at
/// its input. A line starts at every position before the end of the input.
/// If the input is at its end, the error is [`ErrorKind::Truncated`] with
/// `part`, the name of the line that is missing.
fn line_start<'a>(part: &'static str) -> impl Fn(&'a str) -> Parsed<'a, ()> {
    move |i| {
        if i.is_empty() {
            fail(i, ErrorKind::Truncated(part))
        } else {
            Ok((i, ()))
        }
    }
}

/// Parses the rest of the line and its line break. Returns the text without
/// the line break. A `\r` before the line break stays in the text.
fn rest_of_line(i: &str) -> Parsed<'_, &str> {
    terminated(take_till(|c| c == '\n'), opt(char('\n'))).parse(i)
}

/// Parses the atom count line: a whole number, with optional whitespace
/// around it.
fn atom_count(i: &str) -> Parsed<'_, usize> {
    let (rest, text) = preceded(line_start("atom count"), rest_of_line).parse(i)?;
    let text = text.trim();
    text.parse()
        .map(|atoms| (rest, atoms))
        .or_else(|_| fail(i, ErrorKind::InvalidCount(text.to_owned())))
}

/// Parses an atom line: an element and three coordinates. The parser
/// ignores the text after the z coordinate.
fn atom(i: &str) -> Parsed<'_, (Element, Point3)> {
    map(
        delimited(
            line_start("atom lines"),
            (element, coordinate, coordinate, coordinate),
            rest_of_line,
        ),
        |(element, x, y, z)| (element, Point3::new(x, y, z)),
    )
    .parse(i)
}

/// Parses an element symbol or an atomic number.
fn element(i: &str) -> Parsed<'_, Element> {
    let (rest, symbol) = field(i)?;
    from_symbol(symbol).map_or_else(
        || fail(i, ErrorKind::UnknownElement(symbol.to_owned())),
        |element| Ok((rest, element)),
    )
}

/// Parses a coordinate. The coordinate must be a finite number.
fn coordinate(i: &str) -> Parsed<'_, f64> {
    let (rest, text) = field(i)?;
    text.parse()
        .ok()
        .filter(|x: &f64| x.is_finite())
        .map_or_else(
            || fail(i, ErrorKind::InvalidCoordinate(text.to_owned())),
            |x| Ok((rest, x)),
        )
}

/// Parses the next field of the line, after the whitespace before it. A
/// field is text with no whitespace. If the line has no more fields, the
/// error is [`ErrorKind::MissingCoordinate`].
fn field(i: &str) -> Parsed<'_, &str> {
    let (i, _) = take_while(|c: char| c.is_whitespace() && c != '\n').parse(i)?;
    take_till1(char::is_whitespace)
        .parse(i)
        .or_else(|_: nom::Err<Fail<'_>>| fail(i, ErrorKind::MissingCoordinate))
}

/// Returns the element for an XYZ symbol. The match ignores case (`CL` and
/// `cl` are chlorine). An atomic number, such as `6`, is also accepted.
fn from_symbol(symbol: &str) -> Option<Element> {
    if let Ok(number) = symbol.parse::<u8>() {
        return Element::ALL
            .iter()
            .copied()
            .find(|element| element.atomic_number() == number);
    }
    let mut chars = symbol.chars();
    let first = chars.next()?.to_ascii_uppercase();
    let rest = chars.as_str().to_ascii_lowercase();
    Element::from_symbol(&format!("{first}{rest}"))
}

/// Writes `conformer` as one XYZ frame, with `comment` as the comment line.
/// Only the first line of `comment` is written.
///
/// The frame has the atoms of the molecule. An implicit hydrogen has no
/// position, so it is not written. To write every hydrogen, add them as
/// atoms first (`mm_space::add_hydrogens`).
pub fn write(conformer: Conformer<'_>, comment: &str) -> String {
    let molecule = conformer.molecule();
    let comment = comment.lines().next().unwrap_or("");
    let atoms: String = molecule
        .atoms()
        .map(|atom| {
            let point = conformer.positions().position(atom.id());
            format!(
                "{:<2} {:12.6} {:12.6} {:12.6}\n",
                atom.element.symbol(),
                point.x,
                point.y,
                point.z
            )
        })
        .collect();
    format!("{}\n{comment}\n{atoms}", molecule.len())
}

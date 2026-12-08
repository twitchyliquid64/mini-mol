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
use thiserror::Error;

/// One frame of an XYZ file.
#[derive(Debug, Clone, PartialEq)]
pub struct Xyz {
    /// The second line of the frame, without trailing whitespace.
    pub comment: String,
    pub elements: Vec<Element>,
    /// The position of each atom, in the order of `elements`. Every
    /// coordinate is finite.
    pub points: Vec<Point3>,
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
    #[error("atom {atom} is {frame:?} in the frame and {molecule:?} in the molecule")]
    Element {
        atom: AtomId,
        frame: Element,
        molecule: Element,
    },
}

impl Xyz {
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
/// Returns an [`Error`] with the line number if a frame is not valid.
pub fn parse(input: &str) -> Result<Vec<Xyz>, Error> {
    let lines: Vec<&str> = input.lines().collect();
    let mut frames = Vec::new();
    let mut next = 0;
    while lines[next..].iter().any(|line| !line.trim().is_empty()) {
        let (frame, used) = frame(&lines[next..], next)?;
        frames.push(frame);
        next += used;
    }
    Ok(frames)
}

/// Reads one frame from `lines`. `before` is the number of lines of the
/// file before `lines[0]`. Returns the frame and the number of lines it
/// used.
fn frame(lines: &[&str], before: usize) -> Result<(Xyz, usize), Error> {
    let at = |index: usize| {
        move |kind| Error {
            line: before + index + 1,
            kind,
        }
    };
    let line = |index: usize, part| {
        lines
            .get(index)
            .ok_or(at(index)(ErrorKind::Truncated(part)))
    };
    let count_text = line(0, "atom count")?.trim();
    let count: usize = count_text
        .parse()
        .map_err(|_| at(0)(ErrorKind::InvalidCount(count_text.to_owned())))?;
    let comment = line(1, "comment line")?.trim_end().to_owned();
    let atoms = (0..count)
        .map(|i| {
            let index = i + 2;
            atom(line(index, "atom lines")?).map_err(at(index))
        })
        .collect::<Result<Vec<(Element, Point3)>, Error>>()?;
    let (elements, points) = atoms.into_iter().unzip();
    let frame = Xyz {
        comment,
        elements,
        points,
    };
    Ok((frame, count + 2))
}

/// Reads an atom line: an element symbol and three coordinates.
fn atom(line: &str) -> Result<(Element, Point3), ErrorKind> {
    let mut fields = line.split_whitespace();
    let symbol = fields.next().ok_or(ErrorKind::MissingCoordinate)?;
    let element = element(symbol).ok_or_else(|| ErrorKind::UnknownElement(symbol.to_owned()))?;
    let mut coordinate = || -> Result<f64, ErrorKind> {
        let text = fields.next().ok_or(ErrorKind::MissingCoordinate)?;
        text.parse()
            .ok()
            .filter(|x: &f64| x.is_finite())
            .ok_or_else(|| ErrorKind::InvalidCoordinate(text.to_owned()))
    };
    let point = Point3::new(coordinate()?, coordinate()?, coordinate()?);
    Ok((element, point))
}

/// Returns the element for an XYZ symbol. The match ignores case (`CL` and
/// `cl` are chlorine). An atomic number, such as `6`, is also accepted.
fn element(symbol: &str) -> Option<Element> {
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

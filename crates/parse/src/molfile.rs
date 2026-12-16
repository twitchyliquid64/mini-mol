//! The MDL Molfile format, version V2000: one molecule with optional 2D or
//! 3D coordinates.
//!
//! The format is defined in the CTfile specification (BIOVIA, "CTfile
//! Formats"). A Molfile has a header of three lines (title, program,
//! comment), a counts line, an atom block, a bond block and a property
//! block that ends with `M  END`. The fields of the counts line and of the
//! two blocks are in fixed columns, and this reader reads them by column.
//! For example, the counts line `100100  0  0  0  0  0  0  0  0999 V2000`
//! gives 100 atoms and 100 bonds. Lines can end in LF or CRLF.
//!
//! # What a read gives
//!
//! [`parse`] returns a [`Molfile`]: the molecule, the title and comment
//! lines, and the coordinates. The coordinates are 3D if any z coordinate
//! is not zero, 2D if any x or y coordinate is not zero, and absent if
//! every coordinate is zero ([`Coordinates`]). The `2D`/`3D` field of the
//! program line is not used.
//!
//! - **Charges and isotopes.** The atom block gives a charge code and a
//!   mass difference for each atom. `M  CHG` and `M  ISO` lines override
//!   them: if the file has an `M  CHG` line, the charge field of every atom
//!   is ignored, and the same for `M  ISO` and the mass difference. The
//!   specification gives this rule. The symbols `D` and `T` are hydrogen
//!   with a mass number of 2 and 3.
//! - **Hydrogens.** If the valence field of an atom is set, the implicit
//!   hydrogen count is that valence minus the bond order sum (the value 15
//!   means a valence of zero). Otherwise the count is inferred: for a
//!   neutral atom as [`Hydrogens::Infer`] does, and for a charged atom
//!   from the valences that [`Atom::valences`] gives for its charge. An
//!   atom that has no valences, such as a transition metal, gets no
//!   implicit hydrogens. Every atom of the molecule therefore has a known
//!   count.
//! - **Aromatic bonds** (bond type 4) are added with
//!   [`AromaticOrder::Open`], so the molecule builder assigns single and
//!   double orders, as for the aromatic bonds of SMILES.
//! - **Stereochemistry** comes from the coordinates and the wedge bonds,
//!   not from the parity fields. The atom parity field and the chiral flag
//!   are ignored, as RDKit ignores them. See [`Molfile`] for the rules.
//!
//! # What is refused, and what is skipped
//!
//! A [`Molecule`] cannot hold some features of the format. A file with one
//! of them gives an [`Error`](struct@Error) with its line number: radicals (charge code 4
//! or `M  RAD`), query bond types 5 to 8, atom lists, the query and R-group
//! atom symbols (`A`, `Q`, `*`, `L`, `R#` and others), and V3000.
//!
//! The reader skips every other property line, including the Sgroup lines
//! (`M  STY` and the others) and the old `A`, `V` and `G` lines. This is
//! not an error, because files from ChEMBL and PubChem commonly have
//! Sgroups for display. [`Molfile::skipped`] lists their codes, so that a
//! caller can see that the file had them.
//!
//! # Writing
//!
//! [`write`](fn@write) writes a molecule with no coordinates, [`write_flat`] writes
//! a [`Layout`] with its wedge bonds, and [`write_space`] writes a
//! [`Conformer`]. [`Molfile::write`] writes a Molfile that was read, with
//! its title, comment and coordinates. The writers always write a Kekulé
//! form (bond types 1 to 3), with charges and isotopes in `M  CHG` and
//! `M  ISO` lines. They write the hydrogens as the molecule has them:
//! atoms stay atoms, and implicit hydrogens are not written as atoms. If
//! the reader would infer a different implicit hydrogen count for an atom,
//! the writer sets its valence field. A V2000 Molfile holds at most 999
//! atoms and 999 bonds ([`TooLarge`]).

use mm_core::{
    AromaticOrder, Atom, AtomId, AtomRef, BondError, BondId, BondOrder, BuildError, Element,
    Hydrogens, KekuleError, Molecule, MoleculeBuilder,
};
use mm_layout::{Layout, Point};
use mm_space::{Conformer, Point3, Positions};
use nom::{
    IResult, Parser,
    branch::alt,
    bytes::complete::{tag, take, take_till1, take_while, take_while_m_n},
    combinator::{cut, map_res, opt, peek, success, value},
    error::{ErrorKind as NomErrorKind, FromExternalError, ParseError},
    multi::many0,
    sequence::preceded,
};
use thiserror::Error;

mod stereo;
mod write;

pub use write::{Header, MAX_COUNT, TooLarge, write, write_flat, write_space};

/// A molecule read from a Molfile, with the other content of the file.
#[derive(Debug, Clone, PartialEq)]
pub struct Molfile {
    molecule: Molecule,
    title: String,
    comment: String,
    coordinates: Coordinates,
    skipped: Vec<String>,
    unclear_centres: Vec<AtomId>,
    unclear_bonds: Vec<BondId>,
}

/// The coordinates of a Molfile.
#[derive(Debug, Clone, PartialEq)]
pub enum Coordinates {
    /// Every coordinate in the file is zero.
    None,
    /// No z coordinate is different from zero, and at least one x or y
    /// coordinate is. The wedges of the layout are chosen again from the
    /// stereo of the molecule. They are not the wedges of the file.
    Flat(mm_layout::Coordinates),
    /// At least one z coordinate is different from zero.
    Space(Positions),
}

impl Molfile {
    pub fn molecule(&self) -> &Molecule {
        &self.molecule
    }

    pub fn into_molecule(self) -> Molecule {
        self.molecule
    }

    /// Returns the first line of the header, which is the title of the
    /// molecule. Trailing whitespace is removed.
    pub fn title(&self) -> &str {
        &self.title
    }

    /// Returns the third line of the header, which is a free comment.
    /// Trailing whitespace is removed.
    pub fn comment(&self) -> &str {
        &self.comment
    }

    pub fn coordinates(&self) -> &Coordinates {
        &self.coordinates
    }

    /// Returns the molecule with its 3D coordinates as a conformer, or
    /// `None` if the coordinates are not 3D.
    pub fn conformer(&self) -> Option<Conformer<'_>> {
        match &self.coordinates {
            Coordinates::Space(positions) => Some(
                Conformer::new(&self.molecule, positions)
                    .expect("the stereo of the molecule was read from these positions"),
            ),
            Coordinates::None | Coordinates::Flat(_) => None,
        }
    }

    /// Returns the molecule with its 2D coordinates as a layout, or `None`
    /// if the coordinates are not 2D.
    pub fn layout(&self) -> Option<Layout<'_>> {
        match &self.coordinates {
            Coordinates::Flat(coordinates) => Some(
                coordinates
                    .clone()
                    .for_molecule(&self.molecule)
                    .expect("the coordinates were made for this molecule"),
            ),
            Coordinates::None | Coordinates::Space(_) => None,
        }
    }

    /// Returns the possible stereocentres that the file tries to show but
    /// whose configuration the reader cannot read, in order of id. The
    /// molecule has no configuration at these atoms.
    ///
    /// In 3D, these are the possible stereocentres whose neighbours are
    /// almost in one plane. In 2D, these are the possible stereocentres
    /// with a wedge whose drawing shows no configuration, for example
    /// because the neighbours are in a straight line.
    pub fn unclear_centres(&self) -> &[AtomId] {
        &self.unclear_centres
    }

    /// Returns the possible stereo double bonds whose geometry the
    /// coordinates show as neither cis nor trans, in order of id. The
    /// molecule has no geometry for these bonds.
    pub fn unclear_bonds(&self) -> &[BondId] {
        &self.unclear_bonds
    }

    /// Writes the molecule with its title, comment and coordinates as a
    /// Molfile, with [`write`](fn@write), [`write_flat`] or [`write_space`].
    ///
    /// # Errors
    ///
    /// Returns [`TooLarge`] if the molecule has more than [`MAX_COUNT`]
    /// atoms or bonds.
    pub fn write(&self) -> Result<String, TooLarge> {
        let header = Header {
            title: &self.title,
            comment: &self.comment,
        };
        match (self.layout(), self.conformer()) {
            (Some(layout), _) => write_flat(&layout, header),
            (None, Some(conformer)) => write_space(conformer, header),
            (None, None) => write(&self.molecule, header),
        }
    }

    /// Returns the codes of the property lines that the reader skipped, in
    /// the order of their first line: `"STY"` for `M  STY`. The old lines
    /// that start with `A`, `V` or `G` have the codes `"A"`, `"V"` and
    /// `"G"`. Each code occurs once.
    pub fn skipped(&self) -> &[String] {
        &self.skipped
    }
}

/// The reason that a Molfile could not be read.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
#[error("line {line}: {kind}")]
pub struct Error {
    /// The number of the line with the error, from 1. For an SDF file, it
    /// is the line number in the whole file.
    pub line: usize,
    pub kind: ErrorKind,
}

#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum ErrorKind {
    #[error("the file ends before the {0}")]
    Truncated(&'static str),
    #[error("the {field} {text:?} is not a valid number")]
    InvalidNumber { field: &'static str, text: String },
    #[error("V3000 Molfiles are not supported")]
    V3000,
    #[error("unknown Molfile version {0:?}")]
    UnknownVersion(String),
    #[error("unknown element {0:?}")]
    UnknownElement(String),
    /// The atom symbol is a query atom (`A`, `Q`, `*`, `L` and others) or
    /// an R-group (`R#`). A molecule has only atoms of known elements.
    #[error("the atom symbol {0:?} is a query atom or an R-group, which is not supported")]
    QueryAtom(String),
    #[error("radicals are not supported")]
    Radical,
    #[error("atom lists are not supported")]
    AtomList,
    #[error("unknown charge code {0}")]
    UnknownChargeCode(i32),
    #[error("the mass difference {0} gives no valid mass number")]
    InvalidMassDifference(i32),
    #[error("the valence {0} is not valid")]
    InvalidValence(i32),
    /// The valence field of an atom is less than its bond order sum.
    #[error("the valence {valence} is less than the bond order sum {bond_sum}")]
    ValenceTooLow { valence: u8, bond_sum: u8 },
    #[error("the bond type {0} is a query bond type, which is not supported")]
    QueryBond(i32),
    #[error("unknown bond type {0}")]
    UnknownBondType(i32),
    #[error("the bond stereo value {stereo} is not valid for bond type {bond_type}")]
    InvalidBondStereo { bond_type: i32, stereo: i32 },
    /// A bond or a property line names an atom number that is not in the
    /// atom block.
    #[error("there is no atom {0}")]
    NoSuchAtom(i32),
    #[error("the property line has fewer values than its count")]
    ShortPropertyLine,
    #[error(transparent)]
    Bond(#[from] BondError),
    #[error(transparent)]
    Kekule(#[from] KekuleError),
}

type Kind = ErrorKind;

/// Parses one Molfile.
///
/// The reader stops at the `M  END` line, and ignores any text after it.
/// It also stops at the end of the input or at a line that starts with
/// `>`, if the file has no `M  END` line.
///
/// # Errors
///
/// Returns an [`Error`](struct@Error) with the line number if the file is not a valid
/// V2000 Molfile, or if it has a feature that a molecule cannot hold (see
/// the [module documentation](self)).
pub fn parse(input: &str) -> Result<Molfile, Error> {
    let lines: Vec<&str> = lines(input).collect();
    read(&lines, 0).map(|(molfile, _)| molfile)
}

/// Splits `input` into lines, without the LF or CRLF at the end of each.
/// A line end at the end of the input does not start another line.
pub(crate) fn lines(input: &str) -> impl Iterator<Item = &str> {
    input.lines()
}

/// Reads a Molfile from `lines`. `before` is the number of lines of the
/// file before `lines[0]`, for the line numbers of errors. Returns the
/// Molfile and the number of lines that it used, including `M  END`.
pub(crate) fn read(lines: &[&str], before: usize) -> Result<(Molfile, usize), Error> {
    let mut cursor = Cursor {
        lines,
        next: 0,
        before,
    };
    let title = cursor.next("header")?.1.trim_end().to_owned();
    cursor.next("header")?;
    let comment = cursor.next("header")?.1.trim_end().to_owned();

    let (_, counts) = cursor.read("counts line", counts_line)?;
    let atoms = (0..counts.atoms)
        .map(|_| cursor.read("atom block", atom_line))
        .collect::<Result<Vec<_>, Error>>()?;
    let bonds = (0..counts.bonds)
        .map(|_| cursor.read("bond block", bond_line(atoms.len())))
        .collect::<Result<Vec<_>, Error>>()?;
    let properties = Properties::read(&mut cursor, atoms.len())?;

    let molecule = build(&atoms, &bonds, &properties)?;
    let points: Vec<[f64; 3]> = atoms.iter().map(|(_, atom)| atom.point).collect();
    let read = stereo::read(molecule, &points, &bonds);

    let molfile = Molfile {
        molecule: read.molecule,
        title,
        comment,
        coordinates: read.coordinates,
        skipped: properties.skipped,
        unclear_centres: read.unclear_centres,
        unclear_bonds: read.unclear_bonds,
    };
    Ok((molfile, cursor.next))
}

/// The lines of a Molfile, read in order.
struct Cursor<'l, 'a> {
    lines: &'l [&'a str],
    next: usize,
    before: usize,
}

impl<'a> Cursor<'_, 'a> {
    /// Returns the number of the next line and its text, or an error that
    /// says that the file ends before `part`.
    fn next(&mut self, part: &'static str) -> Result<(usize, &'a str), Error> {
        let number = self.before + self.next + 1;
        let text = self.lines.get(self.next).ok_or(Error {
            line: number,
            kind: Kind::Truncated(part),
        })?;
        self.next += 1;
        Ok((number, text))
    }

    /// Returns the number of the next line and its text, or `None` at the
    /// end of the lines.
    fn try_next(&mut self) -> Option<(usize, &'a str)> {
        self.next("").ok()
    }

    /// Parses the next line with `parser`. Returns the number of the line
    /// and the value that the parser gives.
    ///
    /// # Errors
    ///
    /// Returns an error if the file ends before `part`, or if the parser
    /// refuses the line. The error has the number of the line.
    fn read<T>(
        &mut self,
        part: &'static str,
        parser: impl Parser<&'a [u8], Output = T, Error = Fail>,
    ) -> Result<(usize, T), Error> {
        let (line, text) = self.next(part)?;
        parse_line(parser, text)
            .map(|value| (line, value))
            .map_err(|kind| Error { line, kind })
    }
}

/// The error of a line parser.
#[derive(Debug, Clone, PartialEq)]
enum Fail {
    /// The parser does not match the text. `alt` tries its next branch.
    Mismatch,
    /// The line is not valid.
    Invalid(Kind),
}

impl<I> ParseError<I> for Fail {
    fn from_error_kind(_: I, _: NomErrorKind) -> Fail {
        Fail::Mismatch
    }

    /// Keeps the innermost error, because it is the most specific.
    fn append(_: I, _: NomErrorKind, other: Fail) -> Fail {
        other
    }
}

impl<I> FromExternalError<I, Kind> for Fail {
    fn from_external_error(_: I, _: NomErrorKind, kind: Kind) -> Fail {
        Fail::Invalid(kind)
    }
}

/// The result of a line parser. The input is the bytes of the line for the
/// fields in fixed columns, because the columns count bytes.
type Parsed<I, T> = IResult<I, T, Fail>;

/// Returns an error that refuses the line. `alt` does not try another
/// branch after this error.
fn invalid(kind: Kind) -> nom::Err<Fail> {
    nom::Err::Failure(Fail::Invalid(kind))
}

/// Returns a parser that refuses every line with `kind`.
fn refuse<'a, T>(kind: Kind) -> impl Parser<&'a [u8], Output = T, Error = Fail> {
    move |_| Err(invalid(kind.clone()))
}

/// Parses `line` with `parser`. The parser reads the fields that it needs
/// from the start of the line, and the text after them is ignored.
fn parse_line<'a, T>(
    mut parser: impl Parser<&'a [u8], Output = T, Error = Fail>,
    line: &'a str,
) -> Result<T, Kind> {
    match parser.parse(line.as_bytes()) {
        Ok((_, value)) => Ok(value),
        Err(nom::Err::Error(Fail::Invalid(kind)) | nom::Err::Failure(Fail::Invalid(kind))) => {
            Err(kind)
        }
        // Each line parser ends in a branch that accepts any text.
        Err(nom::Err::Error(Fail::Mismatch) | nom::Err::Failure(Fail::Mismatch)) => {
            unreachable!("the line parsers accept every line")
        }
        Err(nom::Err::Incomplete(_)) => unreachable!("complete parsers only"),
    }
}

/// Returns `bytes` as text. The bytes are a slice of a line, and the line is
/// valid UTF-8. The slice is not valid UTF-8 only if it starts or ends
/// inside a character. In that case the function returns the empty string,
/// as [`str::get`] returns no string for such a range.
fn text(bytes: &[u8]) -> &str {
    std::str::from_utf8(bytes).unwrap_or("")
}

/// Returns a parser that reads the next `width` columns of a line as text,
/// without surrounding whitespace. If the line ends before the last of the
/// columns, the field is shorter or empty.
fn column<'a>(width: usize) -> impl Parser<&'a [u8], Output = &'a str, Error = Fail> {
    take_while_m_n(0, width, |_: u8| true).map(|bytes| text(bytes).trim())
}

/// Returns a parser that skips the next `width` columns of a line.
fn skip<'a>(width: usize) -> impl Parser<&'a [u8], Output = (), Error = Fail> {
    value((), take_while_m_n(0, width, |_: u8| true))
}

/// Returns a parser that reads an integer field of `width` columns. An
/// empty field is zero. `name` is the name of the field for the error.
fn number<'a>(
    width: usize,
    name: &'static str,
) -> impl Parser<&'a [u8], Output = i32, Error = Fail> {
    map_res(column(width), move |text: &str| match text {
        "" => Ok(0),
        text => text.parse().map_err(|_| Kind::InvalidNumber {
            field: name,
            text: text.to_owned(),
        }),
    })
}

/// Parses a coordinate field of the atom block. The value must be finite.
fn coordinate(i: &[u8]) -> Parsed<&[u8], f64> {
    map_res(column(10), |text: &str| {
        text.parse()
            .ok()
            .filter(|x: &f64| x.is_finite())
            .ok_or_else(|| Kind::InvalidNumber {
                field: "coordinate",
                text: text.to_owned(),
            })
    })
    .parse(i)
}

/// The atom and bond counts of the counts line. A negative count is the
/// same as zero: the block has no lines.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Counts {
    atoms: i32,
    bonds: i32,
}

/// Parses the counts line, `aaabbblllfffcccsssxxxrrrpppiiimmmvvvvvv`. The
/// reader uses the atom count `aaa`, the bond count `bbb`, the atom list
/// count `lll` and the version `vvvvvv`.
fn counts_line(i: &[u8]) -> Parsed<&[u8], Counts> {
    // The version determines how to read the other fields, so the parser
    // checks it first.
    let version = map_res(column(6), |version: &str| match version {
        "" | "V2000" => Ok(()),
        "V3000" => Err(Kind::V3000),
        other => Err(Kind::UnknownVersion(other.to_owned())),
    });
    let (i, ()) = peek(preceded(skip(33), version)).parse(i)?;
    let atom_lists = map_res(number(3, "atom list count"), |count| match count {
        0 => Ok(()),
        _ => Err(Kind::AtomList),
    });
    (number(3, "atom count"), number(3, "bond count"), atom_lists)
        .map(|(atoms, bonds, ())| Counts { atoms, bonds })
        .parse(i)
}

/// The charge field of the atom block.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum ChargeCode {
    Charge(i8),
    /// The code 4, a doublet radical.
    Radical,
}

/// One line of the atom block.
#[derive(Debug, Clone, Copy, PartialEq)]
struct AtomLine {
    element: Element,
    /// The isotope that the symbol gives: 2 for `D`, 3 for `T`.
    symbol_isotope: Option<u16>,
    /// The isotope that the mass difference field gives.
    block_isotope: Option<u16>,
    charge: ChargeCode,
    /// The valence field: `None` for 0 (not set), `Some(0)` for 15.
    valence: Option<u8>,
    point: [f64; 3],
}

/// The atom symbols that are queries or R-groups. They name no element.
const QUERY_SYMBOLS: &[&str] = &[
    "A", "AH", "Q", "QH", "X", "XH", "M", "MH", "*", "L", "LP", "R", "R#",
];

/// Parses a line of the atom block,
/// `xxxxx.xxxxyyyyy.yyyyzzzzz.zzzz aaaddcccssshhhbbbvvvHHHrrriiimmmnnneee`.
/// The reader uses the coordinates, the symbol `aaa`, the mass difference
/// `dd`, the charge code `ccc` and the valence `vvv`.
fn atom_line(i: &[u8]) -> Parsed<&[u8], AtomLine> {
    let (i, point) = (coordinate, coordinate, coordinate)
        .map(|(x, y, z)| [x, y, z])
        .parse(i)?;
    let (i, (element, symbol_isotope)) = preceded(skip(1), atom_symbol).parse(i)?;
    let (i, block_isotope) = map_res(number(2, "mass difference"), |difference| {
        mass_number(element, difference)
    })
    .parse(i)?;
    let (i, charge) = map_res(number(3, "charge code"), charge_code).parse(i)?;
    // The stereo parity, the hydrogen count and the stereo care box are not
    // used.
    let (i, valence) = preceded(skip(9), map_res(number(3, "valence"), valence)).parse(i)?;
    let atom = AtomLine {
        element,
        symbol_isotope,
        block_isotope,
        charge,
        valence,
        point,
    };
    Ok((i, atom))
}

/// Parses the atom symbol field. Returns the element and the isotope that
/// the symbol gives.
fn atom_symbol(i: &[u8]) -> Parsed<&[u8], (Element, Option<u16>)> {
    map_res(column(3), |symbol: &str| {
        element(symbol).ok_or_else(|| {
            if QUERY_SYMBOLS.contains(&symbol) {
                Kind::QueryAtom(symbol.to_owned())
            } else {
                Kind::UnknownElement(symbol.to_owned())
            }
        })
    })
    .parse(i)
}

/// Returns the mass number that the mass difference field gives for
/// `element`, or `None` for a difference of zero.
fn mass_number(element: Element, difference: i32) -> Result<Option<u16>, Kind> {
    match difference {
        0 => Ok(None),
        difference => {
            let mass = i32::from(element.most_common_isotope()) + difference;
            u16::try_from(mass)
                .ok()
                .filter(|&mass| mass > 0)
                .map(Some)
                .ok_or(Kind::InvalidMassDifference(difference))
        }
    }
}

fn charge_code(code: i32) -> Result<ChargeCode, Kind> {
    match code {
        0 => Ok(ChargeCode::Charge(0)),
        1 => Ok(ChargeCode::Charge(3)),
        2 => Ok(ChargeCode::Charge(2)),
        3 => Ok(ChargeCode::Charge(1)),
        4 => Ok(ChargeCode::Radical),
        5 => Ok(ChargeCode::Charge(-1)),
        6 => Ok(ChargeCode::Charge(-2)),
        7 => Ok(ChargeCode::Charge(-3)),
        other => Err(Kind::UnknownChargeCode(other)),
    }
}

/// Returns the valence that the valence field gives: `None` for 0 (not
/// set), and `Some(0)` for 15.
fn valence(field: i32) -> Result<Option<u8>, Kind> {
    match field {
        0 => Ok(None),
        15 => Ok(Some(0)),
        // The range is checked, so the cast cannot truncate.
        valence @ 1..=14 => Ok(Some(valence as u8)),
        other => Err(Kind::InvalidValence(other)),
    }
}

/// Returns the element of a Molfile atom symbol, and the isotope that the
/// symbol gives. The match ignores case after the first letter, so `CL`
/// is chlorine.
fn element(symbol: &str) -> Option<(Element, Option<u16>)> {
    match symbol {
        "D" => return Some((Element::Hydrogen, Some(2))),
        "T" => return Some((Element::Hydrogen, Some(3))),
        _ => {}
    }
    let mut chars = symbol.chars();
    let first = chars.next()?;
    if !first.is_ascii_uppercase() {
        return None;
    }
    let rest = chars.as_str().to_ascii_lowercase();
    Element::from_symbol(&format!("{first}{rest}")).map(|element| (element, None))
}

/// The bond types of the bond block that a molecule can hold.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum BondType {
    Kekule(BondOrder),
    /// Type 4.
    Aromatic,
}

/// The stereo field of the bond block.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum BondMark {
    None,
    /// 1 on a single bond: a solid wedge from the first atom.
    Up,
    /// 6 on a single bond: a hashed wedge from the first atom.
    Down,
    /// 4 on a single bond (a wavy bond) or 3 on a double bond (a crossed
    /// bond): the configuration is not known.
    Either,
}

/// One line of the bond block. The atoms are indices into the atom block,
/// from 0.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct BondLine {
    pub(crate) atoms: (usize, usize),
    pub(crate) kind: BondType,
    pub(crate) mark: BondMark,
}

/// Returns a parser for a line of the bond block, `111222tttsssxxxrrrccc`,
/// in a file with `atom_count` atoms. The reader uses the atoms `111` and
/// `222`, the bond type `ttt` and the bond stereo `sss`.
fn bond_line<'a>(atom_count: usize) -> impl Parser<&'a [u8], Output = BondLine, Error = Fail> {
    move |i| {
        let atom = |name| map_res(number(3, name), |number| atom_index(number, atom_count));
        let (i, atoms) = (atom("first atom"), atom("second atom")).parse(i)?;
        let (i, (bond_type, kind)) = map_res(number(3, "bond type"), |bond_type| {
            bond_kind(bond_type).map(|kind| (bond_type, kind))
        })
        .parse(i)?;
        let (i, mark) = map_res(number(3, "bond stereo"), |stereo| {
            bond_mark(bond_type, stereo)
        })
        .parse(i)?;
        Ok((i, BondLine { atoms, kind, mark }))
    }
}

/// Returns the index from 0 of the atom with the number `number` from 1.
fn atom_index(number: i32, atom_count: usize) -> Result<usize, Kind> {
    usize::try_from(number)
        .ok()
        .filter(|n| (1..=atom_count).contains(n))
        .map(|n| n - 1)
        .ok_or(Kind::NoSuchAtom(number))
}

fn bond_kind(bond_type: i32) -> Result<BondType, Kind> {
    match bond_type {
        1 => Ok(BondType::Kekule(BondOrder::Single)),
        2 => Ok(BondType::Kekule(BondOrder::Double)),
        3 => Ok(BondType::Kekule(BondOrder::Triple)),
        4 => Ok(BondType::Aromatic),
        5..=8 => Err(Kind::QueryBond(bond_type)),
        other => Err(Kind::UnknownBondType(other)),
    }
}

/// Returns the mark that the bond stereo field `stereo` gives to a bond of
/// the type `bond_type`.
fn bond_mark(bond_type: i32, stereo: i32) -> Result<BondMark, Kind> {
    match (bond_type, stereo) {
        (_, 0) => Ok(BondMark::None),
        (1, 1) => Ok(BondMark::Up),
        (1, 6) => Ok(BondMark::Down),
        (1, 4) | (2, 3) => Ok(BondMark::Either),
        _ => Err(Kind::InvalidBondStereo { bond_type, stereo }),
    }
}

/// The content of the property block that the reader uses.
#[derive(Debug, Default)]
struct Properties {
    /// `None` if the file has no `M  CHG` line. Atom indices from 0.
    charges: Option<Vec<(usize, i8)>>,
    /// `None` if the file has no `M  ISO` line.
    isotopes: Option<Vec<(usize, u16)>>,
    skipped: Vec<String>,
}

impl Properties {
    fn read(cursor: &mut Cursor<'_, '_>, atom_count: usize) -> Result<Properties, Error> {
        let mut properties = Properties::default();
        while let Some((line, text)) = cursor.try_next() {
            let property =
                parse_line(property_line(atom_count), text).map_err(|kind| Error { line, kind })?;
            match property {
                Property::End => break,
                Property::Data => {
                    // The data is not part of the Molfile. Leave its first
                    // line for the caller.
                    cursor.next -= 1;
                    break;
                }
                Property::Charges(charges) => {
                    properties.charges.get_or_insert_default().extend(charges);
                }
                Property::Isotopes(isotopes) => {
                    properties.isotopes.get_or_insert_default().extend(isotopes);
                }
                Property::Skipped(code) => properties.skip(code),
                Property::SkippedWithNext(code) => {
                    properties.skip(code);
                    cursor.try_next();
                }
                Property::SkipLines(count) => (0..count).for_each(|_| {
                    cursor.try_next();
                }),
                Property::Ignored => {}
            }
        }
        Ok(properties)
    }

    fn skip(&mut self, code: &str) {
        if !self.skipped.iter().any(|skipped| skipped == code) {
            self.skipped.push(code.to_owned());
        }
    }
}

/// One line of the property block.
#[derive(Debug, Clone, PartialEq, Eq)]
enum Property<'a> {
    /// `M  END`, the end of the Molfile.
    End,
    /// A line that starts with `>`: the start of the data of an SDF record,
    /// in a file with no `M  END` line.
    Data,
    /// `M  CHG`: charges, each with the index of its atom from 0.
    Charges(Vec<(usize, i8)>),
    /// `M  ISO`: mass numbers, each with the index of its atom from 0.
    Isotopes(Vec<(usize, u16)>),
    /// A property line that the reader skips, with its code: another
    /// `M  ` line, or a `V` line.
    Skipped(&'a str),
    /// An `A` line (an atom alias) or a `G` line (a group abbreviation),
    /// with its code. The next line is part of it, and the reader also
    /// skips that line.
    SkippedWithNext(&'a str),
    /// `S  SKP`: the reader skips the given number of lines after it.
    SkipLines(i32),
    /// A line with no data that the reader uses.
    Ignored,
}

/// Returns a parser for a line of the property block, in a file with
/// `atom_count` atoms.
fn property_line<'a>(
    atom_count: usize,
) -> impl Parser<&'a [u8], Output = Property<'a>, Error = Fail> {
    let m_line = preceded(
        tag("M  "),
        alt((
            value(Property::End, tag("END")),
            preceded(tag("CHG"), cut(map_res(entries(atom_count), charges))),
            preceded(tag("ISO"), cut(map_res(entries(atom_count), isotopes))),
            preceded(tag("RAD"), refuse(Kind::Radical)),
            preceded(tag("ALS"), refuse(Kind::AtomList)),
            code.map(Property::Skipped),
        )),
    );
    alt((
        value(Property::Data, tag(">")),
        m_line,
        value(Property::SkippedWithNext("A"), tag("A  ")),
        value(Property::SkippedWithNext("G"), tag("G  ")),
        value(Property::Skipped("V"), tag("V  ")),
        preceded(tag("S  SKP"), number(3, "line count")).map(Property::SkipLines),
        success(Property::Ignored),
    ))
}

/// Parses the code of an `M  ` line: the next three columns, without
/// trailing whitespace. A line that ends before the last of the three
/// columns has the empty code.
fn code(i: &[u8]) -> Parsed<&[u8], &str> {
    opt(take(3usize))
        .map(|code: Option<&[u8]>| code.map_or("", text).trim_end())
        .parse(i)
}

/// Returns a parser for the entries of an `M  CHG` or `M  ISO` line after
/// its code: a count, then that many pairs of an atom number and a value.
/// The parser gives each pair with the atom as an index from 0. It reads
/// every value of the line before it checks the count.
fn entries<'a>(
    atom_count: usize,
) -> impl Parser<&'a [u8], Output = Vec<(usize, i32)>, Error = Fail> {
    move |i: &'a [u8]| {
        let (_, values) = many0(property_value).parse(text(i))?;
        let entries = pairs(&values, atom_count).map_err(invalid)?;
        Ok((&i[i.len()..], entries))
    }
}

/// Parses one value of a property line, after optional whitespace.
fn property_value(i: &str) -> Parsed<&str, i32> {
    let (i, value) = preceded(
        take_while(char::is_whitespace),
        take_till1(char::is_whitespace),
    )
    .parse(i)?;
    let value = value.parse().map_err(|_| {
        invalid(Kind::InvalidNumber {
            field: "property value",
            text: value.to_owned(),
        })
    })?;
    Ok((i, value))
}

/// Returns the pairs of the values of an `M  CHG` or `M  ISO` line. The
/// first value is the number of pairs.
fn pairs(values: &[i32], atom_count: usize) -> Result<Vec<(usize, i32)>, Kind> {
    let (&count, rest) = values.split_first().ok_or(Kind::ShortPropertyLine)?;
    let count = usize::try_from(count).map_err(|_| Kind::ShortPropertyLine)?;
    if rest.len() < 2 * count {
        return Err(Kind::ShortPropertyLine);
    }
    rest.as_chunks::<2>()
        .0
        .iter()
        .take(count)
        .map(|&[atom, value]| atom_index(atom, atom_count).map(|index| (index, value)))
        .collect()
}

/// Returns the `M  CHG` property with the charges of `entries`.
fn charges<'a>(entries: Vec<(usize, i32)>) -> Result<Property<'a>, Kind> {
    entries
        .into_iter()
        .map(|(atom, value)| {
            i8::try_from(value)
                .map(|charge| (atom, charge))
                .map_err(|_| Kind::InvalidNumber {
                    field: "charge",
                    text: value.to_string(),
                })
        })
        .collect::<Result<_, _>>()
        .map(Property::Charges)
}

/// Returns the `M  ISO` property with the mass numbers of `entries`.
fn isotopes<'a>(entries: Vec<(usize, i32)>) -> Result<Property<'a>, Kind> {
    entries
        .into_iter()
        .map(|(atom, value)| {
            u16::try_from(value)
                .ok()
                .filter(|&mass| mass > 0)
                .map(|mass| (atom, mass))
                .ok_or(Kind::InvalidNumber {
                    field: "mass number",
                    text: value.to_string(),
                })
        })
        .collect::<Result<_, _>>()
        .map(Property::Isotopes)
}

/// Builds the molecule of the file, without stereo, with a known implicit
/// hydrogen count for every atom.
fn build(
    atoms: &[(usize, AtomLine)],
    bonds: &[(usize, BondLine)],
    properties: &Properties,
) -> Result<Molecule, Error> {
    let mut builder = MoleculeBuilder::new();
    let ids = atoms
        .iter()
        .enumerate()
        .map(|(index, &(line, atom))| {
            let charge = match (&properties.charges, atom.charge) {
                (Some(charges), _) => last(charges, index).unwrap_or(0),
                (None, ChargeCode::Charge(charge)) => charge,
                (None, ChargeCode::Radical) => {
                    return Err(Error {
                        line,
                        kind: Kind::Radical,
                    });
                }
            };
            let isotope = match &properties.isotopes {
                Some(isotopes) => last(isotopes, index),
                None => atom.block_isotope,
            }
            .or(atom.symbol_isotope);
            Ok(builder.add_atom(Atom {
                kind: atom.element.into(),
                charge,
                isotope,
                hydrogens: None,
            }))
        })
        .collect::<Result<Vec<AtomId>, Error>>()?;
    for &(line, bond) in bonds {
        let (a, b) = (ids[bond.atoms.0], ids[bond.atoms.1]);
        match bond.kind {
            BondType::Kekule(order) => builder.add_bond(a, b, order),
            BondType::Aromatic => builder.add_aromatic_bond(a, b, AromaticOrder::Open),
        }
        .map_err(|e| Error {
            line,
            kind: e.into(),
        })?;
    }
    let molecule = builder.build(Hydrogens::Infer).map_err(|e| match e {
        BuildError::Kekule(e) => Error {
            line: atoms[e.atom.index()].0,
            kind: e.into(),
        },
        BuildError::Stereo(e) => unreachable!("no stereo is set: {e}"),
    })?;
    with_hydrogens(molecule, atoms)
}

/// Returns the last value for atom `index` in `entries`.
fn last<T: Copy>(entries: &[(usize, T)], index: usize) -> Option<T> {
    entries
        .iter()
        .rev()
        .find(|&&(atom, _)| atom == index)
        .map(|&(_, value)| value)
}

/// Sets the implicit hydrogen count of each atom of `molecule`, as the
/// [module documentation](self) describes. The aromatic bonds of the
/// molecule already have their Kekulé orders, so the bond order sums are
/// known.
fn with_hydrogens(molecule: Molecule, atoms: &[(usize, AtomLine)]) -> Result<Molecule, Error> {
    let counts = molecule
        .atoms()
        .zip(atoms)
        .map(|(atom, &(line, read))| {
            let bond_sum = atom.bond_sum();
            match read.valence {
                Some(valence) => valence.checked_sub(bond_sum).ok_or(Error {
                    line,
                    kind: Kind::ValenceTooLow { valence, bond_sum },
                }),
                None => Ok(atom
                    .hydrogens
                    .unwrap_or_else(|| charged_hydrogens(atom, bond_sum))),
            }
        })
        .collect::<Result<Vec<u8>, Error>>()?;
    if molecule
        .atoms()
        .zip(&counts)
        .all(|(atom, &count)| atom.hydrogens == Some(count))
    {
        return Ok(molecule);
    }
    let mut builder = MoleculeBuilder::new();
    builder.append(&molecule, |atom| {
        Some(Atom {
            hydrogens: Some(counts[atom.id().index()]),
            ..*atom
        })
    });
    Ok(builder
        .build(Hydrogens::AsStated)
        .expect("a copy of a built molecule with no stereo"))
}

/// Returns the implicit hydrogen count of an atom whose count
/// [`Hydrogens::Infer`] does not give: a charged atom, or an atom with no
/// normal valences. The count fills the bond order sum up to the smallest
/// valence of the atom that is not less than it. It is zero if no such
/// valence exists.
fn charged_hydrogens(atom: AtomRef<'_>, bond_sum: u8) -> u8 {
    atom.valences()
        .iter()
        .find(|&&valence| valence >= bond_sum)
        .map_or(0, |&valence| valence - bond_sum)
}

/// Returns the coordinates of a Molfile from the points of its atoms.
pub(crate) fn coordinates(molecule: &Molecule, points: &[[f64; 3]]) -> Coordinates {
    if points.iter().any(|point| point[2] != 0.0) {
        let positions = Positions::from_points(points.iter().map(|&point| Point3::from(point)))
            .expect("each coordinate was checked to be finite");
        Coordinates::Space(positions)
    } else if points
        .iter()
        .any(|point| point[0] != 0.0 || point[1] != 0.0)
    {
        let layout = Layout::new(molecule, |atom| {
            let [x, y, _] = points[atom.id().index()];
            Point::new(x, y)
        });
        Coordinates::Flat(layout.into_coordinates())
    } else {
        Coordinates::None
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fields_are_read_by_column() {
        let fields = |line: &'static str| {
            (column(3), column(3), column(4))
                .parse(line.as_bytes())
                .unwrap()
                .1
        };
        assert_eq!(fields("100100  0"), ("100", "100", "0"));
        assert_eq!(fields("  1"), ("1", "", ""));
        assert_eq!(fields(""), ("", "", ""));
    }

    #[test]
    fn columns_count_bytes() {
        // The `é` has two bytes. The first field ends inside it, so the
        // first two fields are empty, and the third field starts at byte 4.
        let line = "  é  7";
        let fields = (column(3), column(1), column(3))
            .parse(line.as_bytes())
            .unwrap()
            .1;
        assert_eq!(fields, ("", "", "7"));
    }

    #[test]
    fn property_lines() {
        let read = |line| parse_line(property_line(3), line);
        assert_eq!(read("M  END"), Ok(Property::End));
        assert_eq!(
            read("M  CHG  1   2  -1"),
            Ok(Property::Charges(vec![(1, -1)]))
        );
        assert_eq!(read("M  STY  1   1 SUP"), Ok(Property::Skipped("STY")));
        assert_eq!(read("M  EN"), Ok(Property::Skipped("")));
        assert_eq!(read("A    1"), Ok(Property::SkippedWithNext("A")));
        assert_eq!(read("S  SKP  2"), Ok(Property::SkipLines(2)));
        assert_eq!(read("> <NAME>"), Ok(Property::Data));
        assert_eq!(read("anything"), Ok(Property::Ignored));
        assert_eq!(read("M  RAD  1   1   2"), Err(Kind::Radical));
        assert_eq!(read("M  CHG  2   1   1"), Err(Kind::ShortPropertyLine));
        // Every value is read before the count is checked.
        assert_eq!(
            read("M  CHG  1   9   1 x"),
            Err(Kind::InvalidNumber {
                field: "property value",
                text: "x".to_owned()
            })
        );
    }

    #[test]
    fn element_symbols() {
        assert_eq!(element("C"), Some((Element::Carbon, None)));
        assert_eq!(element("Cl"), Some((Element::Chlorine, None)));
        assert_eq!(element("CL"), Some((Element::Chlorine, None)));
        assert_eq!(element("D"), Some((Element::Hydrogen, Some(2))));
        assert_eq!(element("T"), Some((Element::Hydrogen, Some(3))));
        assert_eq!(element("cl"), None);
        assert_eq!(element("Xx"), None);
        assert_eq!(element(""), None);
    }
}

//! SDF files: a sequence of records, each a Molfile and data fields.
//!
//! Each record is a V2000 Molfile ([`molfile`](crate::molfile)), then data
//! fields, then a line `$$$$`. A data field is a header line that starts
//! with `>` and has the field name between `<` and `>`, as in
//! `> <PUBCHEM_COMPOUND_CID>`, then the lines of the value, then an empty
//! line.
//!
//! [`records`] reads the records one at a time. A record with an error
//! does not stop the reader: the next record starts after the next `$$$$`
//! line. Each error gives the number of its record and the line number in
//! the whole file.

use nom::{
    IResult, Parser,
    branch::alt,
    bytes::complete::{take_till, take_till1},
    character::complete::char,
    combinator::{consumed, map, map_parser, not, opt, value, verify},
    multi::{count, many0, many0_count},
    sequence::{delimited, preceded, terminated},
};
use thiserror::Error;

use crate::molfile::{self, Molfile, TooLarge};

/// One record of an SDF file.
#[derive(Debug, Clone, PartialEq)]
pub struct Record {
    pub molfile: Molfile,
    /// The data fields: each name and its value, in the order of the file.
    /// A value with more than one line has its lines joined with `\n`.
    pub data: Vec<(String, String)>,
}

impl Record {
    /// Returns the value of the first data field with the name `name`.
    pub fn field(&self, name: &str) -> Option<&str> {
        self.data
            .iter()
            .find(|(field, _)| field == name)
            .map(|(_, value)| value.as_str())
    }

    /// Writes the record as SDF text: the Molfile ([`Molfile::write`]),
    /// the data fields and `$$$$`.
    ///
    /// # Errors
    ///
    /// Returns [`TooLarge`] if the molecule has too many atoms or bonds
    /// for a V2000 Molfile.
    pub fn write(&self) -> Result<String, TooLarge> {
        Ok(write([(
            self.molfile.write()?.as_str(),
            self.data.as_slice(),
        )]))
    }
}

/// The reason that a record could not be read.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
#[error("record {record}: {error}")]
pub struct Error {
    /// The number of the record in the file, from 1.
    pub record: usize,
    /// The error in the Molfile of the record. Its line number is the
    /// line number in the whole file.
    pub error: molfile::Error,
}

/// Reads the records of `input` one at a time.
///
/// An empty input, or one with only whitespace after the last `$$$$`,
/// gives no further record. The last record does not need a `$$$$` line.
pub fn records(input: &str) -> impl Iterator<Item = Result<Record, Error>> + '_ {
    let mut rest = input;
    let mut before = 0;
    let mut record = 0;
    std::iter::from_fn(move || {
        let (after, chunk) = chunk(rest).expect("the chunk parser accepts any text");
        rest = after;
        let first = before;
        before += chunk.lines + usize::from(chunk.closed);
        if !chunk.closed && chunk.text.trim().is_empty() {
            return None;
        }
        record += 1;
        let lines: Vec<&str> = molfile::lines(chunk.text).collect();
        let read = molfile::read(&lines, first)
            .map_err(|error| Error { record, error })
            .map(|(molfile, used)| Record {
                molfile,
                data: data(chunk.text, used),
            });
        Some(read)
    })
}

/// Reads every record of `input`.
///
/// # Errors
///
/// Returns the first [`Error`]. Use [`records`] to read the records
/// after an error.
pub fn parse(input: &str) -> Result<Vec<Record>, Error> {
    records(input).collect()
}

type Res<'a, T> = IResult<&'a str, T>;

/// The text of one record, before its `$$$$` line.
struct Chunk<'a> {
    /// The lines of the record, with their line ends.
    text: &'a str,
    /// The number of lines in `text`.
    lines: usize,
    /// `true` if a `$$$$` line ends the record, and `false` if the end of
    /// the input ends it.
    closed: bool,
}

/// Parses the lines of one record and the `$$$$` line after them, if there
/// is one. At the end of the input, it gives an empty chunk.
fn chunk(i: &str) -> Res<'_, Chunk<'_>> {
    map(
        (
            consumed(many0_count(preceded(not(dollars), line))),
            opt(dollars),
        ),
        |((text, lines), end)| Chunk {
            text,
            lines,
            closed: end.is_some(),
        },
    )
    .parse(i)
}

/// Parses the line `$$$$` that ends a record. Whitespace after `$$$$` is
/// accepted.
fn dollars(i: &str) -> Res<'_, &str> {
    verify(line, |line: &str| line.trim_end() == "$$$$").parse(i)
}

/// Parses one line and its line end, and gives the line without its LF or
/// CRLF. The lines are the same as the lines of [`str::lines`], which
/// [`molfile::lines`] uses. The parser fails at the end of the input, so
/// the repeating parsers stop there.
fn line(i: &str) -> Res<'_, &str> {
    alt((
        map(
            terminated(take_till(|c| c == '\n'), char('\n')),
            |line: &str| line.strip_suffix('\r').unwrap_or(line),
        ),
        take_till1(|c| c == '\n'),
    ))
    .parse(i)
}

/// Parses a line that is empty or has only whitespace.
fn blank(i: &str) -> Res<'_, &str> {
    verify(line, |line: &str| line.trim().is_empty()).parse(i)
}

/// Reads the data fields of a record. `text` is the text of the record and
/// `used` is the number of lines of its Molfile. Lines outside a field are
/// ignored.
fn data(text: &str, used: usize) -> Vec<(String, String)> {
    let (_, fields) = preceded(
        count(line, used),
        many0(alt((map(field, Some), value(None, line)))),
    )
    .parse(text)
    .expect("the Molfile uses only lines of the record, and any other line is accepted");
    fields.into_iter().flatten().collect()
}

/// Parses a data field: a header line that starts with `>`, then the lines
/// of the value up to an empty line or the end of the input. The parser
/// also consumes the empty line.
fn field(i: &str) -> Res<'_, (String, String)> {
    map(
        terminated(
            (map_parser(line, header), many0(preceded(not(blank), line))),
            opt(blank),
        ),
        |(name, value)| (name.to_owned(), value.join("\n")),
    )
    .parse(i)
}

/// Parses the header line of a data field, as in `> <NAME>`,
/// `>  <NAME>  (MD-123)` or `> 25  <NAME>`, and gives the name. The name is
/// the text between the first `<` and the next `>`. A header without a
/// name in `<...>` gives an empty name.
fn header(i: &str) -> Res<'_, &str> {
    let name = delimited(
        (take_till(|c| c == '<'), char('<')),
        take_till(|c| c == '>'),
        char('>'),
    );
    preceded(char('>'), map(opt(name), Option::unwrap_or_default)).parse(i)
}

/// Writes SDF text from records, each a Molfile (as the writers of
/// [`molfile`](crate::molfile) return it) and its data fields.
///
/// The writer writes each value line by line, without its empty lines.
/// An empty line ends a field, so a reader would stop the value there.
pub fn write<'a>(records: impl IntoIterator<Item = (&'a str, &'a [(String, String)])>) -> String {
    records
        .into_iter()
        .map(|(molfile, data)| {
            let mut text = molfile.to_owned();
            if !text.ends_with('\n') {
                text.push('\n');
            }
            for (name, value) in data {
                let value: Vec<&str> = value
                    .lines()
                    .filter(|line| !line.trim().is_empty())
                    .collect();
                text += &format!("> <{name}>\n");
                value.iter().for_each(|line| {
                    text += line;
                    text.push('\n');
                });
                text.push('\n');
            }
            text + "$$$$\n"
        })
        .collect()
}

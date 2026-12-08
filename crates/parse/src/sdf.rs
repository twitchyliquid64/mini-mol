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
    let lines: Vec<&str> = molfile::lines(input).collect();
    let mut start = 0;
    let mut record = 0;
    std::iter::from_fn(move || {
        let rest = lines.get(start..)?;
        let length = rest
            .iter()
            .position(|line| line.trim_end() == "$$$$")
            .unwrap_or(rest.len());
        let lines_of_record = &rest[..length];
        let first = start;
        start += length + 1;
        if length == rest.len() && lines_of_record.iter().all(|line| line.trim().is_empty()) {
            return None;
        }
        record += 1;
        let read = molfile::read(lines_of_record, first)
            .map_err(|error| Error { record, error })
            .map(|(molfile, used)| Record {
                molfile,
                data: data(&lines_of_record[used..]),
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

/// Reads the data fields from the lines after the Molfile of a record.
/// Lines outside a field are ignored.
fn data(lines: &[&str]) -> Vec<(String, String)> {
    let mut fields = Vec::new();
    let mut lines = lines.iter();
    while let Some(line) = lines.next() {
        let Some(header) = line.strip_prefix('>') else {
            continue;
        };
        let name = header
            .split_once('<')
            .and_then(|(_, rest)| rest.split_once('>'))
            .map_or("", |(name, _)| name);
        let value: Vec<&str> = lines
            .by_ref()
            .take_while(|line| !line.trim().is_empty())
            .copied()
            .collect();
        fields.push((name.to_owned(), value.join("\n")));
    }
    fields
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

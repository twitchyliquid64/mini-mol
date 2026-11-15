//! CIF, the Crystallographic Information File format that the PDB's
//! Chemical Component Dictionary and mmCIF structure files are written in.
//!
//! A file is a series of data blocks, each opened by `data_NAME`. A block holds
//! items, each a tag naming a category and a column (`_chem_comp.id`) and a
//! value; and tables, opened by `loop_`, listing a category's column tags and
//! then its values row by row. Either way, a block reads here as
//! [`Category`] tables: a category written as plain items is a table of one
//! row.
//!
//! Values are borrowed from the input, never copied, so a large file costs
//! little more than its own text. [`blocks`] reads one block at a time, so a
//! file of thousands of blocks need not be held as one parsed document.
//!
//! Not supported: save frames (`save_`), global blocks (`global_`) and the
//! CIF 2 additions (lists, tables, triple-quoted strings). The dictionaries
//! and structure files the PDB publishes use none of them.

use nom::{
    IResult, Parser,
    branch::alt,
    bytes::complete::{tag, tag_no_case, take_till1, take_until},
    character::complete::{char, line_ending, not_line_ending, space1},
    combinator::{cut, map, not, recognize, value, verify},
    error::ErrorKind as NomErrorKind,
    multi::{many0, many1},
    sequence::{preceded, terminated},
};
use thiserror::Error;

/// One value of a CIF item.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Value<'a> {
    /// `?`: the value exists but is not known.
    Unknown,
    /// `.`: the item has no value here.
    Inapplicable,
    /// Anything else, with its quotes removed. A quoted `'?'` is this, the
    /// text `?`, not [`Value::Unknown`].
    Text(&'a str),
}

impl<'a> Value<'a> {
    /// The text, or `None` for [`Value::Unknown`] and [`Value::Inapplicable`].
    pub fn as_text(self) -> Option<&'a str> {
        match self {
            Value::Text(text) => Some(text),
            Value::Unknown | Value::Inapplicable => None,
        }
    }
}

/// A data block: the block's name, from its `data_NAME` header, and its
/// categories in the order they were written.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Block<'a> {
    pub name: &'a str,
    pub categories: Vec<Category<'a>>,
}

impl<'a> Block<'a> {
    /// The category named `name`, without its leading underscore:
    /// `"chem_comp_atom"`.
    pub fn category(&self, name: &str) -> Option<&Category<'a>> {
        self.categories.iter().find(|c| c.name == name)
    }
}

/// A table of values: a category's columns and its rows.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Category<'a> {
    name: &'a str,
    columns: Vec<&'a str>,
    /// Row-major: row `r`, column `c` is at `r * columns.len() + c`.
    values: Vec<Value<'a>>,
    /// Written as a `loop_`, rather than as single items.
    looped: bool,
}

impl<'a> Category<'a> {
    /// The category's name, without its leading underscore.
    pub fn name(&self) -> &'a str {
        self.name
    }

    /// The column names, in the order they were written.
    pub fn columns(&self) -> &[&'a str] {
        &self.columns
    }

    /// The number of rows.
    pub fn len(&self) -> usize {
        self.values.len() / self.columns.len()
    }

    pub fn is_empty(&self) -> bool {
        self.values.is_empty()
    }

    pub fn rows(&self) -> impl ExactSizeIterator<Item = Row<'_, 'a>> {
        self.values
            .chunks_exact(self.columns.len())
            .map(|values| Row {
                columns: &self.columns,
                values,
            })
    }
}

/// One row of a [`Category`].
#[derive(Debug, Clone, Copy)]
pub struct Row<'c, 'a> {
    columns: &'c [&'a str],
    values: &'c [Value<'a>],
}

impl<'a> Row<'_, 'a> {
    /// The value in `column`, or `None` if the category has no such column.
    pub fn get(&self, column: &str) -> Option<Value<'a>> {
        let i = self.columns.iter().position(|&c| c == column)?;
        Some(self.values[i])
    }
}

/// Why a CIF file could not be read.
#[derive(Debug, Clone, PartialEq, Eq, Error)]
#[error("line {line}: {kind}")]
pub struct Error {
    /// The line the problem was found on, counting from 1.
    pub line: usize,
    pub kind: ErrorKind,
}

#[derive(Debug, Clone, PartialEq, Eq, Error)]
pub enum ErrorKind {
    #[error("expected a data block (`data_NAME`), found {0:?}")]
    ExpectedDataBlock(String),
    #[error("syntax error at {0:?}")]
    Syntax(String),
    #[error("loop of {category} has {values} values, not a whole number of rows of {columns}")]
    RaggedLoop {
        category: String,
        columns: usize,
        values: usize,
    },
    #[error("loop mixes categories {0} and {1}")]
    MixedLoop(String, String),
    #[error("{0} is given more than once")]
    Duplicate(String),
}

/// Reads every data block in `input`.
pub fn parse(input: &str) -> Result<Vec<Block<'_>>, Error> {
    blocks(input).collect()
}

/// Reads the data blocks of `input` one at a time. After the first error the
/// iterator ends.
pub fn blocks(input: &str) -> Blocks<'_> {
    Blocks {
        input,
        rest: input,
        failed: false,
    }
}

/// The iterator [`blocks`] returns.
pub struct Blocks<'a> {
    input: &'a str,
    rest: &'a str,
    failed: bool,
}

impl<'a> Iterator for Blocks<'a> {
    type Item = Result<Block<'a>, Error>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.failed {
            return None;
        }
        let (rest, ()) = ws(self.rest).expect("whitespace never fails");
        if rest.is_empty() {
            return None;
        }
        let result = match raw_block(rest) {
            Ok((rest, (name, items))) => {
                self.rest = rest;
                build_block(self.input, name, items)
            }
            // Failed before reading anything: no `data_` header here.
            Err(nom::Err::Error(e)) if e.input.len() == rest.len() => Err(error_at(
                self.input,
                rest,
                ErrorKind::ExpectedDataBlock(snippet(rest)),
            )),
            Err(nom::Err::Error(e) | nom::Err::Failure(e)) => Err(error_at(
                self.input,
                e.input,
                ErrorKind::Syntax(snippet(e.input)),
            )),
            Err(nom::Err::Incomplete(_)) => unreachable!("complete parsers only"),
        };
        self.failed = result.is_err();
        Some(result)
    }
}

type Res<'a, T> = IResult<&'a str, T>;

/// An item before it is sorted into its category. Each records where it
/// began, for errors.
enum RawItem<'a> {
    Pair(&'a str, &'a str, Value<'a>),
    Loop(&'a str, Vec<&'a str>, Vec<Value<'a>>),
}

/// Whitespace and comments, but not a line break that opens a text field:
/// that belongs to the value.
fn ws(i: &str) -> Res<'_, ()> {
    let comment = value((), (char('#'), not_line_ending));
    let line_break = value((), terminated(line_ending, not(char(';'))));
    value((), many0(alt((value((), space1), comment, line_break)))).parse(i)
}

/// `data_NAME` and the items that follow it.
fn raw_block(i: &str) -> Res<'_, (&str, Vec<RawItem<'_>>)> {
    (
        preceded(tag_no_case("data_"), take_till1(char::is_whitespace)),
        many0(preceded(ws, alt((loop_item, pair_item)))),
    )
        .parse(i)
}

fn pair_item(i: &str) -> Res<'_, RawItem<'_>> {
    let at = i;
    let (i, (tag, value)) = (tag_name, cut(preceded(ws, data_value))).parse(i)?;
    Ok((i, RawItem::Pair(at, tag, value)))
}

fn loop_item(i: &str) -> Res<'_, RawItem<'_>> {
    let at = i;
    let (i, _) = tag_no_case("loop_").parse(i)?;
    let (i, tags) = cut(many1(preceded(ws, tag_name))).parse(i)?;
    let (i, values) = many0(preceded(ws, data_value)).parse(i)?;
    Ok((i, RawItem::Loop(at, tags, values)))
}

/// `_category.column`, underscore and all.
fn tag_name(i: &str) -> Res<'_, &str> {
    recognize((char('_'), take_till1(char::is_whitespace))).parse(i)
}

fn data_value(i: &str) -> Res<'_, Value<'_>> {
    alt((
        map(text_field, Value::Text),
        map(quoted('\''), Value::Text),
        map(quoted('"'), Value::Text),
        map(unquoted, |text| match text {
            "?" => Value::Unknown,
            "." => Value::Inapplicable,
            text => Value::Text(text),
        }),
    ))
    .parse(i)
}

/// A text field: the lines between a `;` opening a line and the next `;`
/// opening a line. Begins with the line break before the opening `;`, which
/// [`ws`] leaves for it. A first line left empty after the `;` is dropped,
/// as is the line break before the closing `;`.
fn text_field(i: &str) -> Res<'_, &str> {
    let (i, _) = (line_ending, char(';')).parse(i)?;
    let (i, body) = cut(terminated(take_until("\n;"), tag("\n;"))).parse(i)?;
    let body = body.strip_suffix('\r').unwrap_or(body);
    let body = body
        .strip_prefix("\r\n")
        .or_else(|| body.strip_prefix('\n'))
        .unwrap_or(body);
    Ok((i, body))
}

/// A value in `quote`s. A quote closes it only when followed by whitespace
/// or the end of input, so `'O5'B'` is the text `O5'B`. Cannot span lines.
fn quoted(quote: char) -> impl Fn(&str) -> Res<'_, &str> {
    move |i| {
        let (body, _) = char(quote).parse(i)?;
        for (at, c) in body.char_indices() {
            if c == '\n' || c == '\r' {
                break;
            }
            let after = &body[at + c.len_utf8()..];
            if c == quote && after.chars().next().is_none_or(char::is_whitespace) {
                return Ok((after, &body[..at]));
            }
        }
        Err(nom::Err::Failure(nom::error::Error::new(
            i,
            NomErrorKind::Char,
        )))
    }
}

/// A value written bare. It cannot begin with a character that opens
/// something else, or be one of the reserved words.
fn unquoted(i: &str) -> Res<'_, &str> {
    verify(take_till1(char::is_whitespace), |text: &str| {
        !text.starts_with(['_', '#', '$', '\'', '"', '[', ']', ';']) && !is_reserved(text)
    })
    .parse(i)
}

fn is_reserved(text: &str) -> bool {
    let starts = |prefix: &str| {
        text.get(..prefix.len())
            .is_some_and(|p| p.eq_ignore_ascii_case(prefix))
    };
    starts("data_")
        || starts("save_")
        || ["loop_", "global_", "stop_"]
            .iter()
            .any(|word| text.eq_ignore_ascii_case(word))
}

/// Sorts a block's items into categories.
fn build_block<'a>(
    input: &'a str,
    name: &'a str,
    items: Vec<RawItem<'a>>,
) -> Result<Block<'a>, Error> {
    let mut categories: Vec<Category<'a>> = Vec::new();
    for item in items {
        match item {
            RawItem::Pair(at, tag, value) => {
                let (category, column) = split_tag(tag);
                match categories.iter_mut().find(|c| c.name == category) {
                    Some(c) if !c.looped && !c.columns.contains(&column) => {
                        c.columns.push(column);
                        c.values.push(value);
                    }
                    Some(_) => {
                        return Err(error_at(input, at, ErrorKind::Duplicate(tag.into())));
                    }
                    None => categories.push(Category {
                        name: category,
                        columns: vec![column],
                        values: vec![value],
                        looped: false,
                    }),
                }
            }
            RawItem::Loop(at, tags, values) => {
                let category = split_tag(tags[0]).0;
                let mut columns = Vec::with_capacity(tags.len());
                for tag in &tags {
                    let (other, column) = split_tag(tag);
                    if other != category {
                        let kind = ErrorKind::MixedLoop(category.into(), other.into());
                        return Err(error_at(input, at, kind));
                    }
                    if columns.contains(&column) {
                        return Err(error_at(input, at, ErrorKind::Duplicate((*tag).into())));
                    }
                    columns.push(column);
                }
                if categories.iter().any(|c| c.name == category) {
                    return Err(error_at(input, at, ErrorKind::Duplicate(category.into())));
                }
                if values.len() % columns.len() != 0 {
                    let kind = ErrorKind::RaggedLoop {
                        category: category.into(),
                        columns: columns.len(),
                        values: values.len(),
                    };
                    return Err(error_at(input, at, kind));
                }
                categories.push(Category {
                    name: category,
                    columns,
                    values,
                    looped: true,
                });
            }
        }
    }
    Ok(Block { name, categories })
}

/// `_chem_comp.id` to `("chem_comp", "id")`. A tag with no `.` is a category
/// of its own, with one column named `""`.
fn split_tag(tag: &str) -> (&str, &str) {
    let tag = &tag[1..];
    tag.split_once('.').unwrap_or((tag, ""))
}

/// An error found at `at`, a suffix of `input`.
fn error_at(input: &str, at: &str, kind: ErrorKind) -> Error {
    let offset = input.len() - at.len();
    let line = input[..offset].matches('\n').count() + 1;
    Error { line, kind }
}

/// The start of `text`, to show where an error is.
fn snippet(text: &str) -> String {
    let line = text.trim_start_matches(['\r', '\n']);
    let line = line.lines().next().unwrap_or("");
    line.chars().take(40).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn one_block(input: &str) -> Block<'_> {
        let mut blocks = parse(input).unwrap();
        assert_eq!(blocks.len(), 1);
        blocks.remove(0)
    }

    fn values<'a>(category: &Category<'a>, column: &str) -> Vec<Value<'a>> {
        category
            .rows()
            .map(|row| row.get(column).unwrap())
            .collect()
    }

    #[test]
    fn items_and_loops() {
        let block = one_block(
            "data_X\n\
             _thing.id X\n\
             _thing.name 'an x'\n\
             loop_\n\
             _part.a\n\
             _part.b\n\
             1 2\n\
             3 4\n",
        );
        assert_eq!(block.name, "X");

        let thing = block.category("thing").unwrap();
        assert_eq!(thing.columns(), ["id", "name"]);
        assert_eq!(thing.len(), 1);
        let row = thing.rows().next().unwrap();
        assert_eq!(row.get("name"), Some(Value::Text("an x")));
        assert_eq!(row.get("missing"), None);

        let part = block.category("part").unwrap();
        assert_eq!(part.len(), 2);
        assert_eq!(values(part, "b"), [Value::Text("2"), Value::Text("4")]);
    }

    #[test]
    fn special_values_and_quoting() {
        let block = one_block(
            "data_X\n\
             loop_\n\
             _v.x\n\
             ? . '?' \"a b\" 'O5'B' \"it's\" '' plain\n",
        );
        assert_eq!(
            values(block.category("v").unwrap(), "x"),
            [
                Value::Unknown,
                Value::Inapplicable,
                Value::Text("?"),
                Value::Text("a b"),
                Value::Text("O5'B"),
                Value::Text("it's"),
                Value::Text(""),
                Value::Text("plain"),
            ]
        );
    }

    #[test]
    fn text_fields() {
        let block = one_block(
            "data_X\n\
             _t.a\n\
             ;\n\
             line one\n\
             line two\n\
             ;\n\
             _t.b\n\
             ;same line\n\
             ;\n",
        );
        let row = block.category("t").unwrap().rows().next().unwrap();
        assert_eq!(row.get("a"), Some(Value::Text("line one\nline two")));
        assert_eq!(row.get("b"), Some(Value::Text("same line")));
    }

    #[test]
    fn crlf_line_endings() {
        let block = one_block("data_X\r\n_t.a 1\r\n_t.b\r\n;\r\ntext\r\n;\r\n");
        let row = block.category("t").unwrap().rows().next().unwrap();
        assert_eq!(row.get("a"), Some(Value::Text("1")));
        assert_eq!(row.get("b"), Some(Value::Text("text")));
    }

    #[test]
    fn comments_are_skipped() {
        let block = one_block("# header\ndata_X # trailing\n#\n_t.a 1 # note\n");
        let row = block.category("t").unwrap().rows().next().unwrap();
        assert_eq!(row.get("a"), Some(Value::Text("1")));
    }

    #[test]
    fn several_blocks() {
        let blocks = parse("data_A\n_t.a 1\ndata_B\n_t.a 2\n").unwrap();
        let names: Vec<_> = blocks.iter().map(|b| b.name).collect();
        assert_eq!(names, ["A", "B"]);
    }

    #[test]
    fn empty_input_has_no_blocks() {
        assert_eq!(parse("").unwrap(), []);
        assert_eq!(parse("  # nothing\n\n").unwrap(), []);
    }

    #[test]
    fn errors_name_the_line() {
        let err = parse("data_X\nloop_\n_t.a\n_t.b\n1 2 3\n").unwrap_err();
        assert_eq!(err.line, 2);
        assert!(matches!(
            err.kind,
            ErrorKind::RaggedLoop {
                columns: 2,
                values: 3,
                ..
            }
        ));

        let err = parse("data_X\n_t.a 1\n_t.a 2\n").unwrap_err();
        assert_eq!(
            err,
            Error {
                line: 3,
                kind: ErrorKind::Duplicate("_t.a".into())
            }
        );

        let err = parse("data_X\nloop_\n_t.a\n_u.b\n").unwrap_err();
        assert_eq!(err.kind, ErrorKind::MixedLoop("t".into(), "u".into()));
    }

    #[test]
    fn syntax_errors() {
        let err = parse("not_a_block\n").unwrap_err();
        assert_eq!(err.line, 1);
        assert!(matches!(err.kind, ErrorKind::ExpectedDataBlock(_)));

        // A tag with no value: the next tag is not one.
        let err = parse("data_X\n_t.a\n_t.b 1\n").unwrap_err();
        assert_eq!(err.line, 3);
        assert!(matches!(err.kind, ErrorKind::Syntax(_)));

        let err = parse("data_X\n_t.a 'unclosed\n").unwrap_err();
        assert_eq!(err.line, 2);

        // Found where the text field's body begins.
        let err = parse("data_X\n_t.a\n;never closed\n").unwrap_err();
        assert_eq!(err.line, 3);
    }

    #[test]
    fn reserved_words_are_not_values() {
        let err = parse("data_X\n_t.a loop_\n").unwrap_err();
        assert!(matches!(err.kind, ErrorKind::Syntax(_)));
    }
}

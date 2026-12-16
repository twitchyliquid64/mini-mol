//! The SDF reader and writer.

use mm_parse::molfile::{self, Header};
use mm_parse::{sdf, smiles};

const RDKIT: &str = include_str!("data/molfile_rdkit.sdf");

/// A record for `input`, with no coordinates, and its data fields.
fn record(input: &str, data: &[(&str, &str)]) -> String {
    let molecule = smiles::molecule(input).unwrap();
    let text = molfile::write(
        &molecule,
        Header {
            title: input,
            comment: "",
        },
    )
    .unwrap();
    let data: Vec<(String, String)> = data
        .iter()
        .map(|&(name, value)| (name.to_owned(), value.to_owned()))
        .collect();
    sdf::write([(text.as_str(), data.as_slice())])
}

#[test]
fn the_rdkit_file_reads_with_its_fields() {
    let records = sdf::parse(RDKIT).unwrap();
    assert!(records.len() > 500);
    for record in &records {
        let names: Vec<&str> = record.data.iter().map(|(name, _)| name.as_str()).collect();
        assert_eq!(names, ["kind", "smiles", "rdkit", "hydrogens"]);
        assert!(record.field("smiles").is_some_and(|s| !s.is_empty()));
    }
}

#[test]
fn a_broken_record_does_not_stop_the_reader() {
    let first = record("CCO", &[("name", "ethanol")]);
    let broken = record("CC", &[]).replace("  1  2  1  0", "  1  9  1  0");
    let third = record("c1ccccc1", &[("name", "benzene")]);
    let text = format!("{first}{broken}{third}");
    let read: Vec<_> = sdf::records(&text).collect();
    assert_eq!(read.len(), 3);
    let ethanol = read[0].as_ref().unwrap();
    assert_eq!(ethanol.field("name"), Some("ethanol"));
    assert!(
        ethanol
            .molfile
            .molecule()
            .is_same_molecule(&smiles::molecule("CCO").unwrap())
    );
    let error = read[1].as_ref().unwrap_err();
    assert_eq!(error.record, 2);
    // The bond line of the second record, counted in the whole file.
    let line = first.lines().count() + 7;
    assert_eq!(error.error.line, line);
    assert_eq!(text.lines().nth(line - 1), Some("  1  9  1  0"));
    assert_eq!(
        error.to_string(),
        format!("record 2: line {line}: there is no atom 9")
    );
    let benzene = read[2].as_ref().unwrap();
    assert_eq!(benzene.molfile.title(), "c1ccccc1");
    assert_eq!(benzene.field("name"), Some("benzene"));
}

#[test]
fn data_fields_keep_their_order_and_their_lines() {
    let text = record("O", &[("b", "2"), ("a", "first\nsecond"), ("c", "")]);
    let only = sdf::parse(&text).unwrap().remove(0);
    assert_eq!(
        only.data,
        [
            ("b".to_owned(), "2".to_owned()),
            ("a".to_owned(), "first\nsecond".to_owned()),
            ("c".to_owned(), String::new()),
        ]
    );
}

#[test]
fn field_headers_with_other_text_and_crlf() {
    let molecule = molfile::write(&smiles::molecule("N").unwrap(), Header::default()).unwrap();
    let text = format!("{molecule}>  <ID> (1)\r\n42\r\n\r\n$$$$\r\n").replace('\n', "\r\n");
    let text = text.replace("\r\r\n", "\r\n");
    let only = sdf::parse(&text).unwrap().remove(0);
    assert_eq!(only.field("ID"), Some("42"));
}

#[test]
fn empty_input_and_a_last_record_without_dollars() {
    assert!(sdf::parse("").unwrap().is_empty());
    assert!(sdf::parse("\n\n").unwrap().is_empty());
    let text = record("C", &[("x", "1")]);
    let without = text.trim_end().strip_suffix("$$$$").unwrap();
    assert_eq!(sdf::parse(without).unwrap().len(), 1);
    assert_eq!(sdf::parse(&format!("{text}\n")).unwrap().len(), 1);
}

#[test]
fn records_written_and_read_again() {
    for record in sdf::parse(RDKIT).unwrap().iter().take(60) {
        let written = record.write().unwrap();
        let again = sdf::parse(&written).unwrap().remove(0);
        assert_eq!(again.data, record.data);
        assert!(
            again
                .molfile
                .molecule()
                .is_same_molecule(record.molfile.molecule())
        );
    }
}

/// The SDF text of the Molfile of `N`, then `fields` as written, then
/// `$$$$`.
fn with_fields(fields: &str) -> String {
    let molecule = molfile::write(&smiles::molecule("N").unwrap(), Header::default()).unwrap();
    format!("{molecule}{fields}$$$$\n")
}

#[test]
fn field_headers_with_a_number_or_a_registry_number() {
    let text = with_fields("> 25  <MELTING.POINT>\n-77.7\n\n>  <ID>  (MD-123)\n7\n\n");
    let only = sdf::parse(&text).unwrap().remove(0);
    assert_eq!(only.field("MELTING.POINT"), Some("-77.7"));
    assert_eq!(only.field("ID"), Some("7"));
}

#[test]
fn a_field_header_without_a_name_gives_an_empty_name() {
    for header in [">", "> 25", "> <ID"] {
        let text = with_fields(&format!("{header}\nvalue\n\n"));
        let only = sdf::parse(&text).unwrap().remove(0);
        assert_eq!(only.data, [(String::new(), "value".to_owned())], "{header}");
    }
}

#[test]
fn lines_outside_a_field_are_ignored() {
    let text = with_fields("text\n\n> <a>\n1\n\nmore text\n> <b>\n>2\n");
    let only = sdf::parse(&text).unwrap().remove(0);
    assert_eq!(
        only.data,
        [
            ("a".to_owned(), "1".to_owned()),
            ("b".to_owned(), ">2".to_owned()),
        ]
    );
}

#[test]
fn whitespace_after_the_last_dollars_gives_no_record() {
    let text = record("C", &[("x", "1")]);
    assert_eq!(sdf::parse(&format!("{text} \n\t\n  ")).unwrap().len(), 1);
    let spaced = text.replace("$$$$\n", "$$$$  \n");
    assert_eq!(sdf::parse(&format!("{spaced}{spaced}")).unwrap().len(), 2);
}

#[test]
fn parse_returns_the_first_error() {
    let broken = record("CC", &[]).replace("  1  2  1  0", "  1  9  1  0");
    let first = record("CCO", &[]);
    let text = [first.as_str(), &broken, &broken].concat();
    let error = sdf::parse(&text).unwrap_err();
    assert_eq!(error.record, 2);
}

#[test]
fn the_writer_drops_the_empty_lines_of_a_value() {
    // An empty line ends a field, so the writer cannot write it in a value.
    let text = record("O", &[("notes", "first\n\n  \nsecond"), ("next", "1")]);
    let only = sdf::parse(&text).unwrap().remove(0);
    assert_eq!(only.field("notes"), Some("first\nsecond"));
    assert_eq!(only.field("next"), Some("1"));
}

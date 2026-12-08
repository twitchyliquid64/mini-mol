//! The SDF reader and writer.

use mm_core::Molecule;
use mm_parse::molfile::{self, Header};
use mm_parse::{sdf, smiles};

const RDKIT: &str = include_str!("data/molfile_rdkit.sdf");

fn smiles(text: &str) -> Molecule {
    smiles::parse(text).unwrap().into_molecule()
}

/// A record for `input`, with no coordinates, and its data fields.
fn record(input: &str, data: &[(&str, &str)]) -> String {
    let molecule = smiles(input);
    let text = molfile::write(
        &molecule,
        &Header {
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
    assert!(ethanol.molfile.molecule().is_same_molecule(&smiles("CCO")));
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
    let molecule = molfile::write(&smiles("N"), &Header::default()).unwrap();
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

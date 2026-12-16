//! The XYZ reader and writer.

use mm_core::Element;
use mm_parse::xyz::{self, ErrorKind, Mismatch};
use mm_parse::{ccd, smiles};
use mm_space::{Conformer, Point3};

const ALANINE: &str = include_str!("data/ALA.cif");

#[test]
fn a_conformer_written_and_read_again() {
    let component = ccd::parse(ALANINE).unwrap().remove(0);
    let conformer = component.conformer(ccd::CoordinateSet::Ideal).unwrap();
    let text = xyz::write(conformer, "alanine\nsecond line");
    let frames = xyz::parse(&text).unwrap();
    assert_eq!(frames.len(), 1);
    let frame = &frames[0];
    assert_eq!(frame.comment(), "alanine");
    let positions = frame.positions_for(component.molecule()).unwrap();
    for (atom, point) in positions.iter() {
        assert!(point.distance(conformer.positions().position(atom)) < 1e-6);
    }
    assert!(Conformer::new(component.molecule(), &positions).is_ok());
}

#[test]
fn frames_symbols_and_extra_columns() {
    let text = "3\nwater\nO 0 0 0\nh 0.96 0 0 extra text\n1 -0.24 0.93 0\n\
                1\n\nCL 1e0 2.5 -3\n\n\n";
    let frames = xyz::parse(text).unwrap();
    assert_eq!(frames.len(), 2);
    assert_eq!(
        frames[0].elements(),
        [Element::Oxygen, Element::Hydrogen, Element::Hydrogen]
    );
    assert_eq!(frames[0].points()[1], Point3::new(0.96, 0.0, 0.0));
    assert_eq!(frames[1].comment(), "");
    assert_eq!(frames[1].elements(), [Element::Chlorine]);
    assert_eq!(frames[1].points()[0], Point3::new(1.0, 2.5, -3.0));
    assert!(xyz::parse("").unwrap().is_empty());
}

#[test]
fn errors_give_the_line() {
    let error = |text: &str| {
        let e = xyz::parse(text).unwrap_err();
        (e.line, e.kind)
    };
    assert_eq!(
        error("two\n"),
        (1, ErrorKind::InvalidCount("two".to_owned()))
    );
    assert_eq!(error("1\n"), (2, ErrorKind::Truncated("comment line")));
    assert_eq!(
        error("2\n\nC 0 0 0\n"),
        (4, ErrorKind::Truncated("atom lines"))
    );
    assert_eq!(
        error("1\n\nXx 0 0 0\n"),
        (3, ErrorKind::UnknownElement("Xx".to_owned()))
    );
    assert_eq!(error("1\n\nC 0 0\n"), (3, ErrorKind::MissingCoordinate));
    assert_eq!(
        error("1\n\nC 0 0 nan\n"),
        (3, ErrorKind::InvalidCoordinate("nan".to_owned()))
    );
    assert_eq!(
        error("1\n\nC 0 0 0\n1\n\nC 0 x 0\n"),
        (6, ErrorKind::InvalidCoordinate("x".to_owned()))
    );
}

#[test]
fn positions_for_a_molecule_that_does_not_fit() {
    let frame = &xyz::parse("2\n\nC 0 0 0\nO 1.2 0 0\n").unwrap()[0];
    let water = smiles::parse("O").unwrap().into_molecule();
    assert_eq!(
        frame.positions_for(&water),
        Err(Mismatch::Count {
            frame: 2,
            molecule: 1
        })
    );
    let reversed = smiles::parse("OC").unwrap().into_molecule();
    assert!(matches!(
        frame.positions_for(&reversed),
        Err(Mismatch::Element {
            frame: Element::Carbon,
            molecule: mm_core::AtomKind::Element(Element::Oxygen),
            ..
        })
    ));
    let methanol = smiles::parse("CO").unwrap().into_molecule();
    assert!(frame.positions_for(&methanol).is_ok());
}

#[test]
fn crlf_line_ends() {
    let frames = xyz::parse("2\r\nwater \r\nO 0 0 0\r\nH 0.96 0 0\r\n\r\n").unwrap();
    assert_eq!(frames.len(), 1);
    assert_eq!(frames[0].comment(), "water");
    assert_eq!(frames[0].elements(), [Element::Oxygen, Element::Hydrogen]);
    assert_eq!(frames[0].points()[1], Point3::new(0.96, 0.0, 0.0));
    let error = xyz::parse("1\r\n\r\nC 0 0\r\n").unwrap_err();
    assert_eq!((error.line, error.kind), (3, ErrorKind::MissingCoordinate));
}

#[test]
fn a_file_with_no_line_break_at_the_end() {
    let frames = xyz::parse("1\nmethane\nC 0 0 0").unwrap();
    assert_eq!(frames[0].elements(), [Element::Carbon]);
    let error = |text: &str| {
        let e = xyz::parse(text).unwrap_err();
        (e.line, e.kind)
    };
    assert_eq!(error("1"), (2, ErrorKind::Truncated("comment line")));
    assert_eq!(
        error("2\n\nC 0 0 0"),
        (4, ErrorKind::Truncated("atom lines"))
    );
    assert_eq!(error("1\n\nC 0 0"), (3, ErrorKind::MissingCoordinate));
}

#[test]
fn line_errors_that_are_not_coordinates() {
    let error = |text: &str| {
        let e = xyz::parse(text).unwrap_err();
        (e.line, e.kind)
    };
    assert_eq!(error("1\n\n   \n"), (3, ErrorKind::MissingCoordinate));
    assert_eq!(
        error("1\n\n0 0 0 0\n"),
        (3, ErrorKind::UnknownElement("0".to_owned()))
    );
    assert_eq!(
        error("1\n\nC 0 0 0\n\n1\n\nC 0 0 0\n"),
        (4, ErrorKind::InvalidCount(String::new()))
    );
    assert_eq!(
        error("  3 atoms\n"),
        (1, ErrorKind::InvalidCount("3 atoms".to_owned()))
    );
}

#[test]
fn implicit_hydrogens_are_not_written() {
    let ethanol = smiles::parse("CCO").unwrap().into_molecule();
    let frame = &xyz::parse("3\n\nC 0 0 0\nC 1.5 0 0\nO 2 1.4 0\n").unwrap()[0];
    let positions = frame.positions_for(&ethanol).unwrap();
    let text = xyz::write(Conformer::new(&ethanol, &positions).unwrap(), "ethanol");
    let [written] = &xyz::parse(&text).unwrap()[..] else {
        panic!("one frame:\n{text}")
    };
    assert_eq!(
        written.elements(),
        [Element::Carbon, Element::Carbon, Element::Oxygen]
    );
}

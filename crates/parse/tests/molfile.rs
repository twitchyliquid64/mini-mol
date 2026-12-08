//! The Molfile reader on hand-written files: each refused feature, each
//! error, and the rules for charges, isotopes and hydrogens.

use mm_core::{BondOrder, Element, Molecule, StereoMatching};
use mm_parse::molfile::{self, Coordinates, ErrorKind};
use mm_parse::smiles;

/// One atom of a hand-written file: the symbol, the coordinates, and the
/// text of the columns after the symbol (mass difference, charge code and
/// the other fields).
struct A<'a>(&'a str, [f64; 3], &'a str);

/// Writes a Molfile with the atoms, the bond lines and the property lines.
fn file(atoms: &[A<'_>], bonds: &[&str], properties: &[&str]) -> String {
    let mut text = format!(
        "title\n  test\ncomment\n{:3}{:3}  0  0  0  0  0  0  0  0999 V2000\n",
        atoms.len(),
        bonds.len()
    );
    for A(symbol, [x, y, z], rest) in atoms {
        text += &format!("{x:10.4}{y:10.4}{z:10.4} {symbol:<3}{rest}\n");
    }
    for bond in bonds {
        text += &format!("{bond}\n");
    }
    for property in properties {
        text += &format!("{property}\n");
    }
    text + "M  END\n"
}

const ZERO: [f64; 3] = [0.0; 3];
const PLAIN: &str = " 0  0  0  0  0  0  0  0  0  0  0  0";

fn read(text: &str) -> Molecule {
    molfile::parse(text)
        .unwrap_or_else(|e| panic!("{e}\n{text}"))
        .into_molecule()
}

fn smiles(text: &str) -> Molecule {
    smiles::parse(text).unwrap().into_molecule()
}

fn error(text: &str) -> (usize, ErrorKind) {
    let e = molfile::parse(text).unwrap_err();
    (e.line, e.kind)
}

#[test]
fn ethanol_with_inferred_hydrogens() {
    let text = file(
        &[
            A("C", ZERO, PLAIN),
            A("C", [1.5, 0.0, 0.0], PLAIN),
            A("O", [2.25, 1.3, 0.0], PLAIN),
        ],
        &["  1  2  1  0", "  2  3  1  0"],
        &[],
    );
    let read = molfile::parse(&text).unwrap();
    assert_eq!(read.title(), "title");
    assert_eq!(read.comment(), "comment");
    assert!(read.molecule().is_same_molecule(&smiles("CCO")));
    assert!(matches!(read.coordinates(), Coordinates::Flat(_)));
    assert!(read.layout().is_some());
    assert!(read.conformer().is_none());
}

#[test]
fn the_counts_are_read_by_column() {
    // 10 atoms and 9 bonds in "10  9" would also split on whitespace, but
    // "100100" cannot. Write a chain of 100 carbons with 99 bonds and one
    // ring bond.
    let atoms: Vec<A<'_>> = (0..100)
        .map(|i| A("C", [f64::from(i), 0.0, 0.0], PLAIN))
        .collect();
    let mut bonds: Vec<String> = (1..100)
        .map(|i| format!("{i:3}{:3}  1  0", i + 1))
        .collect();
    bonds.push("  1100  1  0".to_owned());
    let bonds: Vec<&str> = bonds.iter().map(String::as_str).collect();
    let text = file(&atoms, &bonds, &[]);
    assert!(text.contains("\n100100  0"));
    let ring = read(&text);
    assert_eq!(ring.len(), 100);
    assert_eq!(ring.bonds().len(), 100);
    assert_eq!(ring.rings().len(), 1);
}

#[test]
fn crlf_charges_isotopes_and_a_skipped_sgroup() {
    // Ammonium acetate with a 13C methyl, written with CRLF line ends. The
    // atom block gives the nitrogen the charge code 3 (+1), but the
    // `M  CHG` line overrides every charge field: it gives +1 to the
    // nitrogen and -1 to the oxygen. The `M  ISO` line overrides the mass
    // difference of 1 on the carbonyl carbon.
    let text = file(
        &[
            A("C", ZERO, " 0  0  0  0  0  0  0  0  0  0  0  0"),
            A("C", [1.5, 0.0, 0.0], " 1  0  0  0  0  0  0  0  0  0  0  0"),
            A("O", [2.25, 1.3, 0.0], PLAIN),
            A("O", [2.25, -1.3, 0.0], PLAIN),
            A("N", [5.0, 0.0, 0.0], " 0  3  0  0  0  0  0  0  0  0  0  0"),
        ],
        &["  1  2  1  0", "  2  3  2  0", "  2  4  1  0"],
        &[
            "M  CHG  2   4  -1   5   1",
            "M  ISO  1   1  13",
            "M  STY  1   1 SUP",
            "M  SAL   1  2   1   2",
        ],
    )
    .replace('\n', "\r\n");
    let read = molfile::parse(&text).unwrap();
    assert!(
        read.molecule()
            .is_same_molecule(&smiles("[13CH3]C(=O)[O-].[NH4+]"))
    );
    assert_eq!(read.skipped(), ["STY", "SAL"]);
    assert_eq!(read.title(), "title");
}

#[test]
fn the_atom_block_gives_charges_and_isotopes_without_property_lines() {
    let text = file(
        &[
            A("C", ZERO, " 1  0  0  0  0  0  0  0  0  0  0  0"),
            A("O", [1.5, 0.0, 0.0], " 0  5  0  0  0  0  0  0  0  0  0  0"),
        ],
        &["  1  2  1  0"],
        &[],
    );
    assert!(read(&text).is_same_molecule(&smiles("[13CH3][O-]")));
}

#[test]
fn the_valence_field_gives_the_hydrogen_count() {
    // A carbon with valence 2 and no bonds is a carbene, CH2. A carbon with
    // valence 15 (zero) is a bare carbon atom. The oxygen has no valence
    // field, so it is water.
    let text = file(
        &[
            A("C", ZERO, " 0  0  0  0  0  2  0  0  0  0  0  0"),
            A("C", [2.0, 0.0, 0.0], " 0  0  0  0  0 15  0  0  0  0  0  0"),
            A("O", [4.0, 0.0, 0.0], PLAIN),
        ],
        &[],
        &[],
    );
    let molecule = read(&text);
    let counts: Vec<_> = molecule.atoms().map(|atom| atom.hydrogens).collect();
    assert_eq!(counts, [Some(2), Some(0), Some(2)]);
}

#[test]
fn charged_atoms_get_hydrogens_from_their_valences() {
    // Each line is one ion with no hydrogen atoms: the hydrogens come from
    // the valences of the charged atom.
    for (symbol, code, expected) in [
        ("N", "3", "[NH4+]"),
        ("O", "5", "[OH-]"),
        ("O", "3", "[OH3+]"),
        ("C", "3", "[CH3+]"),
        ("C", "5", "[CH3-]"),
        ("B", "5", "[BH4-]"),
        ("S", "5", "[SH-]"),
        ("Fe", "2", "[Fe+2]"),
        ("Na", "3", "[Na+]"),
    ] {
        let rest = format!(" 0  {code}  0  0  0  0  0  0  0  0  0  0");
        let text = file(&[A(symbol, ZERO, &rest)], &[], &[]);
        assert!(
            read(&text).is_same_molecule(&smiles(expected)),
            "{symbol} {code}: {expected}"
        );
    }
}

#[test]
fn aromatic_bonds_get_a_kekule_form() {
    let atoms: Vec<A<'_>> = (0..6)
        .map(|i| {
            let angle = f64::from(i) * std::f64::consts::FRAC_PI_3;
            A("C", [angle.cos(), angle.sin(), 0.0], PLAIN)
        })
        .collect();
    let bonds: Vec<String> = (1..=6)
        .map(|i| format!("{i:3}{:3}  4  0", i % 6 + 1))
        .collect();
    let bonds: Vec<&str> = bonds.iter().map(String::as_str).collect();
    let benzene = read(&file(&atoms, &bonds, &[]));
    assert!(benzene.is_same_molecule(&smiles("c1ccccc1")));
    assert_eq!(
        benzene
            .bonds()
            .filter(|bond| bond.order() == BondOrder::Double)
            .count(),
        3
    );
    assert!(benzene.bonds().all(|bond| bond.is_aromatic()));
}

#[test]
fn every_coordinate_zero_means_no_coordinates() {
    let text = file(
        &[A("C", ZERO, PLAIN), A("O", ZERO, PLAIN)],
        &["  1  2  1  0"],
        &[],
    );
    let read = molfile::parse(&text).unwrap();
    assert_eq!(read.coordinates(), &Coordinates::None);
    assert!(read.layout().is_none() && read.conformer().is_none());
}

#[test]
fn any_z_coordinate_means_3d() {
    let text = file(
        &[A("C", ZERO, PLAIN), A("O", [0.0, 0.0, 1.4], PLAIN)],
        &["  1  2  1  0"],
        &[],
    );
    let read = molfile::parse(&text).unwrap();
    assert!(matches!(read.coordinates(), Coordinates::Space(_)));
    assert!(read.conformer().is_some());
}

#[test]
fn deuterium_and_tritium_symbols() {
    let text = file(
        &[
            A("C", ZERO, PLAIN),
            A("D", [1.0, 0.0, 0.0], PLAIN),
            A("T", [-1.0, 0.0, 0.0], PLAIN),
        ],
        &["  1  2  1  0", "  1  3  1  0"],
        &[],
    );
    assert!(read(&text).is_same_molecule_with(
        &smiles("[2H]C[3H]"),
        mm_core::Matching {
            stereo: StereoMatching::Ignored
        }
    ));
}

#[test]
fn refused_features() {
    let one = |symbol: &str, rest: &str| file(&[A(symbol, ZERO, rest)], &[], &[]);
    let two = |bond: &str, properties: &[&str]| {
        file(
            &[A("C", ZERO, PLAIN), A("C", [1.5, 0.0, 0.0], PLAIN)],
            &[bond],
            properties,
        )
    };
    for symbol in ["A", "Q", "*", "L", "R#"] {
        assert_eq!(
            error(&one(symbol, PLAIN)),
            (5, ErrorKind::QueryAtom(symbol.to_owned()))
        );
    }
    assert_eq!(
        error(&one("C", " 0  4  0  0  0  0  0  0  0  0  0  0")),
        (5, ErrorKind::Radical)
    );
    assert_eq!(
        error(&two("  1  2  1  0", &["M  RAD  1   1   2"])),
        (8, ErrorKind::Radical)
    );
    for bond_type in 5..=8 {
        assert_eq!(
            error(&two(&format!("  1  2{bond_type:3}  0"), &[])),
            (7, ErrorKind::QueryBond(bond_type))
        );
    }
    assert_eq!(
        error(&two("  1  2  1  0", &["M  ALS   1  2 F C   N"])),
        (8, ErrorKind::AtomList)
    );
    let v3000 = "\n  test\n\n  0  0  0     0  0            999 V3000\nM  V30 BEGIN CTAB\n";
    assert_eq!(error(v3000), (4, ErrorKind::V3000));
    let lists = "\n\n\n  1  0  1  0  0  0  0  0  0  0999 V2000\n";
    assert_eq!(error(lists), (4, ErrorKind::AtomList));
}

#[test]
fn errors_give_the_line() {
    let two = |bond: &str| {
        file(
            &[A("C", ZERO, PLAIN), A("C", [1.5, 0.0, 0.0], PLAIN)],
            &[bond],
            &[],
        )
    };
    assert_eq!(error(""), (1, ErrorKind::Truncated("header")));
    assert_eq!(
        error("t\n\n\n  2  0  0  0  0  0  0  0  0  0999 V2000\n"),
        (5, ErrorKind::Truncated("atom block"))
    );
    assert_eq!(error(&two("  1  3  1  0")), (7, ErrorKind::NoSuchAtom(3)));
    assert_eq!(
        error(&two("  1  1  1  0")),
        (
            7,
            ErrorKind::Bond(mm_core::BondError::SelfBond(
                read(&file(&[A("C", ZERO, PLAIN)], &[], &[]))
                    .atoms()
                    .next()
                    .unwrap()
                    .id()
            ))
        )
    );
    assert_eq!(
        error(&two("  1  2  9  0")),
        (7, ErrorKind::UnknownBondType(9))
    );
    assert_eq!(
        error(&two("  1  2  2  1")),
        (
            7,
            ErrorKind::InvalidBondStereo {
                bond_type: 2,
                stereo: 1
            }
        )
    );
    assert_eq!(
        error(&file(&[A("Xx", ZERO, PLAIN)], &[], &[])),
        (5, ErrorKind::UnknownElement("Xx".to_owned()))
    );
    assert_eq!(
        error(&file(
            &[
                A("C", ZERO, " 0  0  0  0  0  1  0  0  0  0  0  0"),
                A("O", [1.5, 0.0, 0.0], PLAIN)
            ],
            &["  1  2  2  0"],
            &[]
        )),
        (
            5,
            ErrorKind::ValenceTooLow {
                valence: 1,
                bond_sum: 2
            }
        )
    );
    assert_eq!(
        error(&file(&[A("C", ZERO, PLAIN)], &[], &["M  CHG  2   1   1"])),
        (6, ErrorKind::ShortPropertyLine)
    );
    assert_eq!(
        error(&file(&[A("C", ZERO, PLAIN)], &[], &["M  CHG  1   2   1"])),
        (6, ErrorKind::NoSuchAtom(2))
    );
    let bad_x =
        "t\n\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n    x.0000    0.0000    0.0000 C   0  0\n";
    assert!(matches!(
        error(bad_x),
        (
            5,
            ErrorKind::InvalidNumber {
                field: "coordinate",
                ..
            }
        )
    ));
    let message = molfile::parse(&two("  1  3  1  0"))
        .unwrap_err()
        .to_string();
    assert_eq!(message, "line 7: there is no atom 3");
}

#[test]
fn a_kekule_failure_names_the_atom_line() {
    // Five carbons in a ring of aromatic bonds have no Kekulé form.
    let atoms: Vec<A<'_>> = (0..5)
        .map(|i| A("C", [f64::from(i), 0.0, 0.0], PLAIN))
        .collect();
    let bonds: Vec<String> = (1..=5)
        .map(|i| format!("{i:3}{:3}  4  0", i % 5 + 1))
        .collect();
    let bonds: Vec<&str> = bonds.iter().map(String::as_str).collect();
    let (line, kind) = error(&file(&atoms, &bonds, &[]));
    assert!(matches!(kind, ErrorKind::Kekule(_)));
    assert!((5..10).contains(&line));
}

#[test]
fn a_file_without_m_end_ends_at_the_input() {
    let text = file(&[A("O", ZERO, PLAIN)], &[], &[]).replace("M  END\n", "");
    assert_eq!(read(&text).atoms().next().unwrap().element, Element::Oxygen);
}

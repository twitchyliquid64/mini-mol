//! `guess_bonds` on the ideal coordinates of the CCD fixtures, and its
//! errors.

use mm_core::{Element, Molecule};
use mm_parse::ccd;
use mm_space::{GuessError, Point3, guess_bonds};

const CCD: &[&str] = &[
    include_str!("../../parse/tests/data/A.cif"),
    include_str!("../../parse/tests/data/ALA.cif"),
    include_str!("../../parse/tests/data/ARG.cif"),
    include_str!("../../parse/tests/data/ASN.cif"),
    include_str!("../../parse/tests/data/ASP.cif"),
    include_str!("../../parse/tests/data/BNZ.cif"),
    include_str!("../../parse/tests/data/C.cif"),
    include_str!("../../parse/tests/data/CL.cif"),
    include_str!("../../parse/tests/data/CYS.cif"),
    include_str!("../../parse/tests/data/DT.cif"),
    include_str!("../../parse/tests/data/G.cif"),
    include_str!("../../parse/tests/data/GLN.cif"),
    include_str!("../../parse/tests/data/GLU.cif"),
    include_str!("../../parse/tests/data/GLY.cif"),
    include_str!("../../parse/tests/data/HIS.cif"),
    include_str!("../../parse/tests/data/HOH.cif"),
    include_str!("../../parse/tests/data/ILE.cif"),
    include_str!("../../parse/tests/data/LEU.cif"),
    include_str!("../../parse/tests/data/LYS.cif"),
    include_str!("../../parse/tests/data/MET.cif"),
    include_str!("../../parse/tests/data/PHE.cif"),
    include_str!("../../parse/tests/data/PRO.cif"),
    include_str!("../../parse/tests/data/SER.cif"),
    include_str!("../../parse/tests/data/THR.cif"),
    include_str!("../../parse/tests/data/TRP.cif"),
    include_str!("../../parse/tests/data/TYR.cif"),
    include_str!("../../parse/tests/data/U.cif"),
    include_str!("../../parse/tests/data/VAL.cif"),
];

/// Returns the elements, points and total charge of `molecule` at the
/// points `at`.
fn input(
    molecule: &Molecule,
    at: impl Fn(mm_core::AtomId) -> Point3,
) -> (Vec<Element>, Vec<Point3>, i32) {
    let elements = molecule
        .atoms()
        .map(|atom| atom.element().unwrap())
        .collect();
    let points = molecule.atoms().map(|atom| at(atom.id())).collect();
    let charge = molecule.atoms().map(|atom| i32::from(atom.charge)).sum();
    (elements, points, charge)
}

#[test]
fn every_ccd_component_from_its_ideal_coordinates() {
    let mut checked = 0;
    for text in CCD {
        for component in ccd::parse(text).unwrap() {
            let Some(positions) = component.positions(ccd::CoordinateSet::Ideal) else {
                continue;
            };
            let molecule = component.molecule();
            let (elements, points, charge) = input(molecule, |atom| positions.position(atom));
            let guessed = guess_bonds(&elements, &points, charge)
                .unwrap_or_else(|e| panic!("{}: {e}", component.id()));
            assert!(
                guessed.molecule().is_same_molecule(molecule),
                "{}: guessed {:?}",
                component.id(),
                guessed.molecule()
            );
            assert!(guessed.conformer().positions().fits(molecule));
            checked += 1;
        }
    }
    assert!(checked >= 25);
}

#[test]
fn errors() {
    let carbon = [Element::Carbon];
    assert_eq!(
        guess_bonds(&carbon, &[], 0),
        Err(GuessError::Length {
            elements: 1,
            points: 0
        })
    );
    let nan = [Point3::new(f64::NAN, 0.0, 0.0)];
    assert!(matches!(
        guess_bonds(&carbon, &nan, 0),
        Err(GuessError::NotFinite(_))
    ));
    // Two lone hydrogen atoms far apart are two radicals.
    let far = [Point3::new(0.0, 0.0, 0.0), Point3::new(5.0, 0.0, 0.0)];
    assert!(matches!(
        guess_bonds(&[Element::Hydrogen, Element::Hydrogen], &far, 0),
        Err(GuessError::NoFit { .. })
    ));
    // A chloride ion with a total charge of 0 does not fit.
    let origin = [Point3::new(0.0, 0.0, 0.0)];
    assert!(guess_bonds(&[Element::Chlorine], &origin, -1).is_ok());
    assert!(matches!(
        guess_bonds(&[Element::Chlorine], &origin, 0),
        Err(GuessError::NoFit { .. })
    ));
}

#[test]
fn hydrogen_molecule_and_ions() {
    let close = [Point3::new(0.0, 0.0, 0.0), Point3::new(0.74, 0.0, 0.0)];
    let hydrogen = guess_bonds(&[Element::Hydrogen, Element::Hydrogen], &close, 0).unwrap();
    assert_eq!(hydrogen.molecule().bonds().len(), 1);
    let sodium = guess_bonds(&[Element::Sodium], &[Point3::new(0.0, 0.0, 0.0)], 1).unwrap();
    assert_eq!(sodium.molecule().atoms().next().unwrap().charge, 1);
}

#[test]
fn no_atoms_give_an_empty_molecule() {
    let empty = guess_bonds(&[], &[], 0).unwrap();
    assert!(empty.molecule().is_empty());
    assert!(matches!(
        guess_bonds(&[], &[], 1),
        Err(GuessError::NoFit { .. })
    ));
}

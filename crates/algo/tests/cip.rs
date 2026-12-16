//! Tests of the CIP labels on textbook molecules.

use mm_algo::{CentreLabel, DoubleBondLabel, cip_labels};
use mm_core::CheckedMolecule;
use mm_parse::smiles;

fn parse(input: &str) -> CheckedMolecule {
    smiles::molecule(input).unwrap()
}

/// Returns the label of the atom at `position` (from 0) in `input`.
fn centre(input: &str, position: usize) -> Option<CentreLabel> {
    let molecule = parse(input);
    let atom = molecule.atoms().nth(position).unwrap().id();
    cip_labels(&molecule).unwrap().centre(atom)
}

/// Returns the label of each stereo double bond of `input`.
fn double_bonds(input: &str) -> Vec<DoubleBondLabel> {
    let molecule = parse(input);
    cip_labels(&molecule)
        .unwrap()
        .bonds()
        .map(|(_, label)| label)
        .collect()
}

#[test]
fn l_alanine_is_s() {
    assert_eq!(centre("N[C@@H](C)C(=O)O", 1), Some(CentreLabel::S));
    assert_eq!(centre("N[C@H](C)C(=O)O", 1), Some(CentreLabel::R));
}

#[test]
fn the_label_does_not_depend_on_the_order_of_the_smiles() {
    assert_eq!(centre("C[C@H](CC)O", 1), Some(CentreLabel::R));
    assert_eq!(centre("O[C@@H](CC)C", 1), Some(CentreLabel::R));
    assert_eq!(centre("CC[C@@H](C)O", 2), Some(CentreLabel::R));
}

#[test]
fn a_centre_with_two_equal_substituents_has_no_label() {
    assert_eq!(centre("C[C@H](C)O", 1), None);
}

#[test]
fn an_isotope_ranks_above_the_lighter_isotope() {
    assert_eq!(centre("[2H][C@@H](C)O", 1), Some(CentreLabel::S));
}

#[test]
fn a_sulfoxide_has_a_label() {
    assert_eq!(centre("C[S@@](=O)CC", 1), Some(CentreLabel::R));
}

#[test]
fn a_pseudo_asymmetric_centre_has_a_lowercase_label() {
    let meso = "C[C@H](O)[C@H](O)[C@@H](C)O";
    assert_eq!(centre(meso, 3), Some(CentreLabel::PseudoS));
    assert_eq!(centre(meso, 1), Some(CentreLabel::S));
    assert_eq!(CentreLabel::PseudoS.to_string(), "s");
}

#[test]
fn but_2_ene_is_e_or_z() {
    assert_eq!(double_bonds("C/C=C/C"), [DoubleBondLabel::E]);
    assert_eq!(double_bonds("C/C=C\\C"), [DoubleBondLabel::Z]);
}

#[test]
fn the_double_bond_label_follows_priority_not_the_written_references() {
    // The references are F and Br, which are trans. Cl and I rank first
    // at their ends, and they are also trans.
    assert_eq!(double_bonds("F/C(Cl)=C(/Br)I"), [DoubleBondLabel::E]);
    // The carboxyl groups rank first at their ends, and they are cis.
    assert_eq!(double_bonds("OC(=O)/C=C\\C(=O)O"), [DoubleBondLabel::Z]);
}

#[test]
fn a_double_bond_with_two_equal_substituents_at_one_end_has_no_label() {
    assert!(double_bonds("CC(C)=CC").is_empty());
}

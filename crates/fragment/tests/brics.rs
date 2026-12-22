//! Tests of `brics`.

use mm_core::CheckedMolecule;
use mm_fragment::{BricsOptions, brics};
use mm_parse::smiles;

fn read(input: &str) -> CheckedMolecule {
    smiles::molecule(input).unwrap()
}

/// Returns the canonical SMILES of each of `fragments`, sorted.
fn all(fragments: &[&str]) -> Vec<String> {
    let mut written: Vec<String> = fragments
        .iter()
        .map(|smiles| smiles::write_canonical(&read(smiles)))
        .collect();
    written.sort();
    written
}

/// Returns the fragments for `input` with `options`, sorted.
fn fragments_with(input: &str, options: BricsOptions) -> Vec<String> {
    let mut written: Vec<String> = brics(&read(input), options)
        .iter()
        .map(smiles::write_canonical)
        .collect();
    written.sort();
    written
}

fn fragments(input: &str) -> Vec<String> {
    fragments_with(input, BricsOptions::default())
}

#[test]
fn the_label_of_a_wildcard_is_the_environment_of_its_atom() {
    // An amide: the carbonyl carbon is environment 1 and the nitrogen is
    // environment 5. The aromatic carbon is 16 and the ring carbon is 15.
    assert_eq!(
        fragments("c1ccccc1C(=O)NC1CCCCC1"),
        all(&[
            "[16*]c1ccccc1",
            "[1*]C([6*])=O",
            "[5*]N[5*]",
            "[15*]C1CCCCC1"
        ])
    );
}

#[test]
fn an_ether_gives_its_oxygen_as_a_fragment() {
    assert_eq!(
        fragments("CCCOCC"),
        all(&["[3*]O[3*]", "[4*]CCC", "[4*]CC"])
    );
}

#[test]
fn a_double_bond_between_two_chains_is_cut() {
    assert_eq!(fragments("CC=CC"), all(&["[7*]CC"]));
}

#[test]
fn a_bond_in_a_ring_is_not_cut() {
    assert_eq!(fragments("O=C1NCCC1"), all(&["O=C1NCCC1"]));
}

#[test]
fn a_molecule_that_no_rule_cuts_is_the_result() {
    assert_eq!(fragments("CC1(C)CCCCC1"), all(&["CC1(C)CCCCC1"]));
    assert_eq!(fragments("CCO"), all(&["CCO"]));
}

#[test]
fn a_cut_does_not_make_a_fragment_under_the_minimum_size() {
    let options = |min_atoms| BricsOptions { min_atoms };
    assert_eq!(
        fragments_with("CCCOCC", options(2)),
        all(&["[3*]OCC", "[3*]OCCC", "[4*]CC", "[4*]CCC"])
    );
    assert_eq!(
        fragments_with("CCCOCC", options(3)),
        all(&["[3*]OCC", "[4*]CCC"])
    );
    assert_eq!(fragments_with("CCCOCC", options(7)), all(&["CCCOCC"]));
}

#[test]
fn equal_fragments_are_given_one_time() {
    assert_eq!(
        fragments("c1ccccc1Oc1ccccc1"),
        all(&["[16*]c1ccccc1", "[3*]O[3*]"])
    );
}

#[test]
fn a_centre_beside_a_cut_keeps_its_chirality() {
    let found = fragments("C[C@H](Oc1ccccc1)C(=O)O");
    assert!(
        found.contains(&smiles::write_canonical(&read("[4*][C@@H](C)C(=O)O"))),
        "{found:?}"
    );
}

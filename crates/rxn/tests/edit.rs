//! The small edits: delete a substructure and replace a substructure.

use mm_parse::{smarts, smiles};
use mm_rxn::{EditError, delete_substructure, replace_substructure};

fn canonical(input: &str) -> String {
    smiles::write_canonical(&smiles::molecule(input).unwrap())
}

fn delete(input: &str, pattern: &str) -> String {
    let result = delete_substructure(
        &smiles::molecule(input).unwrap(),
        &smarts::parse(pattern).unwrap(),
    );
    smiles::write_canonical(result.as_checked().unwrap())
}

/// Replaces `pattern` in `input` with `with`, joined at its first atom.
fn replace(input: &str, pattern: &str, with: &str) -> Vec<String> {
    let replacement = smiles::molecule(with).unwrap();
    let first = replacement.atoms().next().unwrap().id();
    replace_substructure(
        &smiles::molecule(input).unwrap(),
        &smarts::parse(pattern).unwrap(),
        &replacement,
        first,
    )
    .unwrap()
    .iter()
    .map(|result| smiles::write_canonical(result.as_checked().unwrap()))
    .collect()
}

#[test]
fn every_match_is_deleted_and_the_cut_gets_hydrogens() {
    assert_eq!(delete("ClCCCl", "Cl"), canonical("CC"));
    assert_eq!(
        delete("CC(=O)Oc1ccccc1C(=O)O", "C(=O)[OH]"),
        canonical("CC(=O)Oc1ccccc1")
    );
}

#[test]
fn a_deletion_can_split_the_molecule() {
    assert_eq!(delete("CCOCC", "O"), canonical("CC.CC"));
}

#[test]
fn no_match_leaves_the_molecule_as_it_is() {
    assert_eq!(delete("CCO", "N"), canonical("CCO"));
}

#[test]
fn each_match_is_replaced_in_its_own_result() {
    assert_eq!(
        replace("CCOC(=O)c1ccccc1", "[OX2][CH2][CH3]", "NC"),
        [canonical("CNC(=O)c1ccccc1")]
    );
    assert_eq!(
        replace("OCC(C)O", "[OH]", "Br"),
        [canonical("BrCC(C)O"), canonical("OCC(C)Br")]
    );
}

#[test]
fn equal_results_are_returned_one_time() {
    assert_eq!(replace("OCCO", "[OH]", "Br"), [canonical("OCCBr")]);
}

#[test]
fn every_bond_to_the_match_goes_to_the_connection_atom() {
    // The oxygen of the ring becomes a nitrogen with two ring bonds.
    assert_eq!(replace("C1CCOCC1", "O", "N"), [canonical("C1CCNCC1")]);
    assert_eq!(replace("CC(=O)C", "O", "S"), [canonical("CC(=S)C")]);
}

#[test]
fn a_connection_centre_loses_its_chirality() {
    assert_eq!(
        replace("CCO", "[OH]", "[C@H](F)(Cl)Br"),
        [canonical("CCC(F)(Cl)Br")]
    );
}

#[test]
fn the_connection_atom_is_an_atom_of_the_replacement() {
    let ethanol = smiles::molecule("CCO").unwrap();
    let far = ethanol.atoms().last().unwrap().id();
    let result = replace_substructure(
        &ethanol,
        &smarts::parse("O").unwrap(),
        &smiles::molecule("N").unwrap(),
        far,
    );
    assert_eq!(result, Err(EditError::UnknownConnection(far)));
}

//! Tests of `replace_core` and `replace_side_chains`.

use mm_core::{AtomId, CheckedMolecule};
use mm_fragment::{replace_core, replace_side_chains};
use mm_parse::{smarts, smiles};
use mm_query::Target;

fn read(input: &str) -> CheckedMolecule {
    smiles::molecule(input).unwrap()
}

/// Returns the atoms of the first match of the SMARTS `core` in `molecule`.
fn matched(molecule: &CheckedMolecule, core: &str) -> Vec<AtomId> {
    let query = smarts::parse(core).unwrap();
    let found = query.first_match(&Target::new(molecule)).unwrap();
    found.atoms().to_vec()
}

fn side_chains(input: &str, core: &str) -> String {
    let molecule = read(input);
    smiles::write_canonical(&replace_core(&molecule, &matched(&molecule, core)))
}

fn core_only(input: &str, core: &str) -> String {
    let molecule = read(input);
    smiles::write_canonical(&replace_side_chains(&molecule, &matched(&molecule, core)))
}

fn canonical(input: &str) -> String {
    smiles::write_canonical(&read(input))
}

#[test]
fn each_side_chain_gets_a_wildcard_with_a_label() {
    assert_eq!(
        side_chains("BrCCc1cncnc1C(=O)O", "c1cncnc1"),
        canonical("[1*]CCBr.[2*]C(=O)O")
    );
}

#[test]
fn the_core_gets_a_wildcard_for_each_side_chain() {
    assert_eq!(
        core_only("BrCCc1cncnc1C(=O)O", "c1cncnc1"),
        canonical("[1*]c1cncnc1[2*]")
    );
}

#[test]
fn the_labels_are_in_the_order_of_the_core_atoms() {
    // The first query atom is the carbon that has the hydroxyl group, and
    // then the carbon that has the methyl group.
    assert_eq!(
        side_chains("Cc1ccccc1O", "[c;$(cO)]1ccccc1"),
        canonical("[1*]O.[2*]C")
    );
    assert_eq!(
        side_chains("Cc1ccccc1O", "[c;$(c[CH3])]1ccccc1"),
        canonical("[1*]C.[2*]O")
    );
}

#[test]
fn two_side_chains_on_one_core_atom_are_in_the_order_of_their_atoms() {
    assert_eq!(
        side_chains("CC1(O)CCCCC1", "C1CCCCC1"),
        canonical("[1*]C.[2*]O")
    );
    assert_eq!(
        side_chains("OC1(C)CCCCC1", "C1CCCCC1"),
        canonical("[1*]O.[2*]C")
    );
}

#[test]
fn a_side_chain_on_two_core_atoms_gets_two_wildcards() {
    assert_eq!(
        side_chains("C1CCc2ccccc2C1", "c1ccccc1"),
        canonical("[1*]CCCC[2*]")
    );
    assert_eq!(
        core_only("C1CC2CCC1C2", "C1CCCCC1"),
        canonical("[1*]C1CCC([2*])CC1")
    );
}

#[test]
fn a_molecule_that_is_the_core_has_no_side_chains() {
    let molecule = read("c1ccccc1");
    let atoms = matched(&molecule, "c1ccccc1");
    assert!(replace_core(&molecule, &atoms).is_empty());
    assert!(replace_side_chains(&molecule, &atoms).is_same_molecule(&molecule));
}

#[test]
fn a_side_chain_keeps_the_order_of_its_bond_to_the_core() {
    assert_eq!(side_chains("O=C1CCCCC1", "C1CCCCC1"), canonical("[1*]=O"));
    assert_eq!(side_chains("N#CC1CCCCC1", "C1CCCCC1"), canonical("[1*]C#N"));
}

#[test]
fn the_core_has_a_single_bond_to_each_wildcard() {
    assert_eq!(
        core_only("O=C1CCCCC1", "C1CCCCC1"),
        canonical("[1*]C1CCCCC1")
    );
    assert_eq!(
        core_only("O=S1(=O)CCCCC1", "S1CCCCC1"),
        canonical("[1*]S1([2*])CCCCC1")
    );
}

#[test]
fn a_centre_beside_the_core_keeps_its_chirality() {
    assert_eq!(
        side_chains("C[C@H](N)c1ccccc1", "c1ccccc1"),
        canonical("[1*][C@H](C)N")
    );
    assert_eq!(
        side_chains("C[C@@H](N)c1ccccc1", "c1ccccc1"),
        canonical("[1*][C@@H](C)N")
    );
}

#[test]
fn a_centre_in_the_core_keeps_its_chirality() {
    assert_eq!(
        core_only("C[C@H](N)c1ccccc1", "CN"),
        canonical("[1*][C@@H]([2*])N")
    );
}

#[test]
fn a_double_bond_beside_the_core_keeps_its_geometry() {
    assert_eq!(
        side_chains("F/C=C/c1ccccc1", "c1ccccc1"),
        canonical("[1*]/C=C/F")
    );
    assert_eq!(
        core_only("C/C(F)=C(/C)c1ccccc1", "C=C"),
        canonical("[1*]/C([2*])=C(/[3*])[4*]")
    );
}

#[test]
fn a_configuration_that_gives_no_stereoisomer_is_not_copied() {
    // The two ring neighbours of the stated centre are equal.
    assert_eq!(
        core_only("C[C@]1(O)CCCCC1", "[CX4;H0]"),
        canonical("[1*]C([2*])([3*])[4*]")
    );
}

#[test]
fn a_wildcard_of_the_molecule_keeps_its_label() {
    assert_eq!(
        side_chains("[7*]CCc1ccccc1", "c1ccccc1"),
        canonical("[1*]CC[7*]")
    );
}

#[test]
fn an_atom_that_is_in_the_core_twice_counts_once() {
    let molecule = read("CCO");
    let ids: Vec<AtomId> = molecule.atoms().map(|atom| atom.id()).collect();
    let once = replace_core(&molecule, &[ids[1]]);
    let twice = replace_core(&molecule, &[ids[1], ids[1]]);
    assert!(once.is_same_molecule(&twice));
    assert_eq!(smiles::write_canonical(&once), canonical("[1*]C.[2*]O"));
}

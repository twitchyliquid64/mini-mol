//! Tests of `decompose_r_groups`.

use mm_core::CheckedMolecule;
use mm_fragment::{RGroupError, RGroupOptions, RGroups, decompose_r_groups};
use mm_parse::smiles;

fn read(input: &str) -> CheckedMolecule {
    smiles::molecule(input).unwrap()
}

fn canonical(input: &str) -> String {
    smiles::write_canonical(&read(input))
}

fn decompose(core: &str, molecules: &[&str]) -> RGroups {
    let molecules: Vec<CheckedMolecule> = molecules.iter().map(|input| read(input)).collect();
    decompose_r_groups(&read(core), &molecules, RGroupOptions::default()).unwrap()
}

/// Returns each row as text: `label=SMILES` for each R group, or `-` for
/// a molecule that does not have the core.
fn rows(table: &RGroups) -> Vec<String> {
    table
        .rows()
        .iter()
        .map(|row| match row {
            None => "-".to_owned(),
            Some(row) => row
                .groups()
                .map(|(label, group)| format!("{label}={}", smiles::write_canonical(group)))
                .collect::<Vec<_>>()
                .join(" "),
        })
        .collect()
}

/// Returns the text of a row with these groups, in the form of [`rows`].
fn row(groups: &[(u16, &str)]) -> String {
    groups
        .iter()
        .map(|(label, group)| format!("{label}={}", canonical(group)))
        .collect::<Vec<_>>()
        .join(" ")
}

#[test]
fn each_r_group_has_the_label_of_its_attachment_point() {
    let table = decompose(
        "[1*]n1c([2*])c([3*])c2ccccc12",
        &["CCn1c(C)c(C=O)c2ccccc12", "OC(=O)Cc1c[nH]c2ccccc12"],
    );
    assert_eq!(table.labels(), [1, 2, 3]);
    assert_eq!(
        rows(&table),
        [
            row(&[(1, "[1*]CC"), (2, "[2*]C"), (3, "[3*]C=O")]),
            row(&[(1, "[1*H]"), (2, "[2*H]"), (3, "[3*]CC(=O)O")]),
        ]
    );
    assert_eq!(
        smiles::write_canonical(table.core()),
        canonical("[1*]n1c([2*])c([3*])c2ccccc12")
    );
}

#[test]
fn a_molecule_with_no_core_has_no_row() {
    let table = decompose("[1*]c1ccncc1", &["Cc1ccncc1", "c1ccccc1"]);
    assert_eq!(rows(&table), [row(&[(1, "[1*]C")]), "-".to_owned()]);
}

#[test]
fn a_substituent_on_an_atom_with_no_label_gets_a_new_label() {
    let table = decompose("[1*]c1ccncc1", &["Cc1ccncc1", "Cc1c(F)cncc1"]);
    assert_eq!(table.labels(), [1, 2]);
    assert_eq!(
        rows(&table),
        [
            row(&[(1, "[1*]C"), (2, "[2*H]")]),
            row(&[(1, "[1*]C"), (2, "[2*]F")]),
        ]
    );
    assert_eq!(
        smiles::write_canonical(table.core()),
        canonical("[1*]c1c([2*])cncc1")
    );
}

#[test]
fn only_at_labels_gives_no_row_for_another_substituent() {
    let molecules = [read("Cc1ccncc1"), read("Cc1c(F)cncc1")];
    let options = RGroupOptions {
        only_at_labels: true,
    };
    let table = decompose_r_groups(&read("[1*]c1ccncc1"), &molecules, options).unwrap();
    assert_eq!(table.labels(), [1]);
    assert_eq!(rows(&table), [row(&[(1, "[1*]C")]), "-".to_owned()]);
}

#[test]
fn a_core_with_no_labels_gets_a_label_for_each_substituted_atom() {
    let table = decompose("c1ccccc1", &["Cc1ccccc1", "Cc1ccc(O)cc1", "c1ccccc1"]);
    assert_eq!(table.labels(), [1, 2]);
    assert_eq!(
        rows(&table),
        [
            row(&[(1, "[1*]C"), (2, "[2*H]")]),
            row(&[(1, "[1*]C"), (2, "[2*]O")]),
            row(&[(1, "[1*H]"), (2, "[2*H]")]),
        ]
    );
}

#[test]
fn a_symmetric_core_keeps_a_group_at_its_label() {
    // The methyl group is first in one SMILES and last in the other.
    let table = decompose("c1ccccc1", &["Cc1ccc(O)cc1", "Oc1ccc(C)cc1"]);
    let found = rows(&table);
    assert_eq!(found[0], found[1]);
}

#[test]
fn the_result_does_not_depend_on_how_the_molecule_is_written() {
    let first = decompose("[1*]c1ccccc1[2*]", &["Cc1ccccc1O"]);
    let second = decompose("[1*]c1ccccc1[2*]", &["Oc1ccccc1C"]);
    assert_eq!(rows(&first), rows(&second));
}

#[test]
fn two_substituents_on_one_atom_are_one_group_with_two_parts() {
    let table = decompose("[1*]C1CCCCC1", &["CC1(O)CCCCC1"]);
    assert_eq!(rows(&table), [row(&[(1, "[1*]C.[1*]O")])]);
}

#[test]
fn a_ring_on_two_core_atoms_is_the_group_of_both_labels() {
    let table = decompose("[1*]c1ccccc1[2*]", &["C1CCc2ccccc2C1"]);
    assert_eq!(
        rows(&table),
        [row(&[(1, "[1*]CCCC[2*]"), (2, "[1*]CCCC[2*]")])]
    );
}

#[test]
fn a_group_keeps_the_order_of_its_bond_and_its_stereo() {
    let table = decompose(
        "[1*]C1CCCCC1",
        &["O=C1CCCCC1", "C[C@H](N)C1CCCCC1", "F/C=C/C1CCCCC1"],
    );
    assert_eq!(
        rows(&table),
        [
            row(&[(1, "[1*]=O")]),
            row(&[(1, "[1*][C@H](C)N")]),
            row(&[(1, "[1*]/C=C/F")]),
        ]
    );
}

#[test]
fn another_part_of_the_molecule_is_not_a_group() {
    let table = decompose("[1*]c1ccncc1", &["Cc1ccncc1.Cl"]);
    assert_eq!(rows(&table), [row(&[(1, "[1*]C")])]);
}

#[test]
fn a_core_of_attachment_points_only_is_an_error() {
    let found = decompose_r_groups(&read("[1*][2*]"), &[], RGroupOptions::default());
    assert_eq!(found, Err(RGroupError::EmptyCore));
}

#[test]
fn two_attachment_points_with_one_label_are_an_error() {
    let found = decompose_r_groups(&read("[1*]c1ccccc1[1*]"), &[], RGroupOptions::default());
    assert_eq!(found, Err(RGroupError::RepeatedLabel(1)));
}

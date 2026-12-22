//! Tests of `recap`.

use std::num::NonZeroUsize;

use mm_core::CheckedMolecule;
use mm_fragment::{RecapOptions, recap};
use mm_parse::smiles;

fn read(input: &str) -> CheckedMolecule {
    smiles::molecule(input).unwrap()
}

fn canonical(input: &str) -> String {
    smiles::write_canonical(&read(input))
}

fn sorted<'a>(molecules: impl Iterator<Item = &'a CheckedMolecule>) -> Vec<String> {
    let mut written: Vec<String> = molecules.map(smiles::write_canonical).collect();
    written.sort();
    written
}

/// Returns the leaves for `input`, sorted.
fn leaves(input: &str) -> Vec<String> {
    sorted(recap(&read(input), RecapOptions::default()).leaves())
}

/// Returns the canonical SMILES of each of `fragments`, sorted.
fn all(fragments: &[&str]) -> Vec<String> {
    let mut written: Vec<String> = fragments.iter().map(|smiles| canonical(smiles)).collect();
    written.sort();
    written
}

#[test]
fn an_amide_is_cut_between_the_carbonyl_and_the_nitrogen() {
    assert_eq!(
        leaves("c1ccccc1C(=O)NC1CCCCC1"),
        all(&["*C(=O)c1ccccc1", "*NC1CCCCC1"])
    );
}

#[test]
fn an_ether_loses_its_oxygen() {
    assert_eq!(
        leaves("c1ccccc1COC1CCCCC1"),
        all(&["*Cc1ccccc1", "*C1CCCCC1"])
    );
}

#[test]
fn a_bond_in_a_ring_is_not_cut() {
    assert!(leaves("O=C1CCCCN1").is_empty());
    assert!(leaves("C1CCOCC1").is_empty());
}

#[test]
fn no_cut_makes_a_methyl_an_ethyl_or_a_propyl_fragment() {
    // The ester rule cuts the bond from the carbonyl to the oxygen. The
    // ether rule does not then cut the alkyl group from the oxygen.
    assert_eq!(leaves("c1ccccc1C(=O)OC"), all(&["*C(=O)c1ccccc1", "*OC"]));
    assert_eq!(leaves("c1ccccc1C(=O)OCC"), all(&["*C(=O)c1ccccc1", "*OCC"]));
    assert_eq!(
        leaves("c1ccccc1C(=O)OCCC"),
        all(&["*C(=O)c1ccccc1", "*OCCC"])
    );
    assert!(leaves("CCCOCCC").is_empty());
}

#[test]
fn a_cut_can_make_a_butyl_or_an_isopropyl_fragment() {
    assert_eq!(
        leaves("c1ccccc1C(=O)OCCCC"),
        all(&["*C(=O)c1ccccc1", "*OCCCC", "*CCCC"])
    );
    assert_eq!(
        leaves("c1ccccc1C(=O)OC(C)C"),
        all(&["*C(=O)c1ccccc1", "*OC(C)C", "*C(C)C"])
    );
}

#[test]
fn a_minimum_size_replaces_the_rule_for_small_alkyl_fragments() {
    let ester = read("c1ccccc1C(=O)OCC");
    let two = RecapOptions {
        min_atoms: NonZeroUsize::new(2),
    };
    assert_eq!(
        sorted(recap(&ester, two).leaves()),
        all(&["*C(=O)c1ccccc1", "*OCC", "*CC"])
    );
    let four = RecapOptions {
        min_atoms: NonZeroUsize::new(4),
    };
    assert_eq!(recap(&ester, four).leaves().count(), 0);
}

#[test]
fn the_hierarchy_has_the_fragments_of_each_cut() {
    let found = recap(
        &read("C1CC1Oc1ccccc1-c1ncc(OC)cc1"),
        RecapOptions::default(),
    );
    assert_eq!(
        sorted(found.children()),
        all(&[
            "*C1CC1",
            "*c1ccc(OC)cn1",
            "*c1ccccc1-c1ccc(OC)cn1",
            "*c1ccccc1OC1CC1"
        ])
    );
    assert_eq!(found.fragments().count(), 5);
    assert_eq!(
        sorted(found.leaves()),
        all(&["*C1CC1", "*c1ccc(OC)cn1", "*c1ccccc1*"])
    );
}

#[test]
fn a_centre_beside_a_cut_keeps_its_chirality() {
    assert_eq!(
        leaves("CC[C@H](c1ccccc1)NCc1ccncc1"),
        all(&["*[C@H](CC)c1ccccc1", "*Cc1ccncc1"])
    );
}

#[test]
fn a_centre_with_two_equal_groups_loses_its_chirality() {
    // Each of the two CH2 groups of the centre ends in a wildcard atom.
    let found = leaves("c1ccccc1OC[C@@H](O)CNC1CCCCC1");
    assert!(found.contains(&canonical("*CC(O)C*")), "{found:?}");
}

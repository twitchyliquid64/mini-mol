//! `compound_class`, on molecules read from SMILES.

use mm_algo::{compound_class, functional_groups};
use mm_parse::smiles;

/// The compound class of `input`.
fn class(input: &str) -> Option<&'static str> {
    let mol = smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_molecule();
    compound_class(&mol, &functional_groups(&mol).unwrap())
}

#[test]
fn a_hydrocarbon_is_named_by_its_multiple_bonds() {
    for (input, expected) in [
        ("CCCC", "alkane"),
        ("C1CCCCC1", "alkane"),
        ("C=CC", "alkene"),
        ("CC#C", "alkyne"),
        // An arene takes precedence over an alkyne. An alkyne takes
        // precedence over an alkene.
        ("C=Cc1ccccc1", "aromatic hydrocarbon"),
        ("C=CC#C", "alkyne"),
    ] {
        assert_eq!(class(input), Some(expected), "{input}");
    }
}

#[test]
fn alcohols_are_named_by_their_number() {
    for (input, expected) in [
        ("CCO", "alcohol"),
        // A primary and a secondary alcohol are the same kind.
        ("CC(O)CO", "diol"),
        ("OCC(O)CO", "triol"),
        ("OCC(O)C(O)CO", "polyol"),
    ] {
        assert_eq!(class(input), Some(expected), "{input}");
    }
}

#[test]
fn one_kind_of_group_gives_its_name() {
    for (input, expected) in [
        ("CC(C)=O", "ketone"),
        ("CC(=O)O", "carboxylic acid"),
        ("CC(=O)OC", "ester"),
        ("C[N+](=O)[O-]", "nitro compound"),
        ("Oc1ccccc1", "phenol"),
        // A primary and a secondary amine are the same kind.
        ("NCCNC", "amine"),
        // A C=C does not count as a second group.
        ("C=CC(C)=O", "ketone"),
        ("CNC(=O)NC", "urea"),
        ("CC(=O)Cl", "acyl halide"),
        ("CS(C)=O", "sulfoxide"),
        ("C1CO1", "epoxide"),
        ("CC[Li]", "organometallic compound"),
    ] {
        assert_eq!(class(input), Some(expected), "{input}");
    }
}

#[test]
fn a_charge_is_removed_before_the_class_is_found() {
    assert_eq!(class("CC(=O)[O-]"), Some("carboxylic acid"));
    assert_eq!(class("CC[NH3+]"), Some("amine"));
}

#[test]
fn some_molecules_have_no_class() {
    for input in [
        // The molecule has two kinds of group.
        "NCCO",
        "CC(=O)CO",
        // A carbonate is not a known group.
        "COC(=O)OC",
        // There is no carbon.
        "O",
        "N",
    ] {
        assert_eq!(class(input), None, "{input}");
    }
}

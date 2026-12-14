//! `distinct`, on molecules read from SMILES. Atoms are given by their
//! place in the SMILES, from 0.

use mm_core::{AtomId, Element, Molecule};
use mm_parse::smiles;
use mm_react::{Reactant, distinct};

fn molecule(input: &str) -> Molecule {
    smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_molecule()
}

/// The carbons of `input` that `distinct` keeps, by place in the SMILES.
fn distinct_carbons(input: &str) -> Vec<usize> {
    let mol = molecule(input);
    let reactant = Reactant::new(&mol).unwrap();
    let carbons = mol
        .atoms()
        .filter(|atom| atom.element == Element::Carbon)
        .map(|atom| atom.id());
    distinct(&reactant, carbons, |&atom| atom)
        .map(AtomId::index)
        .collect()
}

#[test]
fn propane_has_two_classes_of_carbon() {
    assert_eq!(distinct_carbons("CCC"), [0, 1]);
}

#[test]
fn methylbutane_has_four_classes_of_carbon() {
    // 2-Methylbutane, CC(C)CC: atoms 0 and 2 are the two methyl groups on
    // C2. They are enantiotopic: a reaction at one or at the other gives
    // the two enantiomers of one product. An automorphism of the graph
    // exchanges them, so they are in one class.
    assert_eq!(distinct_carbons("CC(C)CC"), [0, 1, 3, 4]);
}

#[test]
fn enantiotopic_atoms_of_a_meso_compound_are_in_one_class() {
    // meso-2,3-Butanediol, C[C@@H](O)[C@H](C)O. The mirror plane exchanges
    // atoms 0 and 4, 1 and 3, and 2 and 5. The stated configurations do not
    // divide these classes.
    assert_eq!(distinct_carbons("C[C@@H](O)[C@H](C)O"), [0, 1]);
}

#[test]
fn a_configuration_on_an_atom_that_is_not_a_stereocentre_does_not_divide_a_class() {
    assert_eq!(distinct_carbons("C[C@H](C)O"), [0, 1]);
}

#[test]
fn the_first_item_of_each_class_is_kept_in_input_order() {
    let mol = molecule("CCC");
    let reactant = Reactant::new(&mol).unwrap();
    let ids: Vec<AtomId> = mol.atoms().map(|atom| atom.id()).collect();
    let items = [("c", ids[2]), ("b", ids[1]), ("a", ids[0]), ("d", ids[1])];
    let kept: Vec<&str> = distinct(&reactant, items, |&(_, atom)| atom)
        .map(|(name, _)| name)
        .collect();
    assert_eq!(kept, ["c", "b"]);
}

#[test]
fn the_carbons_of_toluene_are_in_five_classes() {
    // Toluene, Cc1ccccc1: the methyl carbon and the ipso, ortho, meta and
    // para carbons.
    assert_eq!(distinct_carbons("Cc1ccccc1"), [0, 1, 2, 3, 4]);
}

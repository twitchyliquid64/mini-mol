//! Tests of `murcko_scaffold` and `generic_framework`.

use mm_core::{CheckedMolecule, Element};
use mm_fragment::{FrameworkError, generic_framework, murcko_scaffold};
use mm_parse::smiles;

fn read(input: &str) -> CheckedMolecule {
    smiles::molecule(input).unwrap()
}

fn scaffold(input: &str) -> String {
    smiles::write_canonical(murcko_scaffold(&read(input)).molecule())
}

fn framework(input: &str) -> String {
    smiles::write_canonical(&generic_framework(&read(input)).unwrap())
}

#[test]
fn the_scaffold_has_the_rings_and_the_linkers() {
    assert_eq!(
        scaffold("CC(C)Cc1ccc(cc1)C(C)C(=O)NCC1CCCCC1"),
        scaffold("c1ccccc1CC(=O)NCC1CCCCC1")
    );
    assert_eq!(scaffold("Cc1ccccc1"), "c1ccccc1");
}

#[test]
fn an_atom_with_a_double_bond_to_the_scaffold_stays() {
    assert_eq!(scaffold("CC1CCCCC1=O"), "O=C1CCCCC1");
    assert_eq!(scaffold("CC(C)=C1CCCC1"), "C=C1CCCC1");
}

#[test]
fn a_molecule_with_no_ring_has_an_empty_scaffold() {
    let found = murcko_scaffold(&read("CC(=O)O"));
    assert!(found.molecule().is_empty());
    assert!(found.map().iter().all(|(_, copy)| copy.is_none()));
}

#[test]
fn the_map_gives_the_scaffold_atom_of_each_atom() {
    // Atom 0 is the methyl carbon and atom 1 is the nitrogen.
    let molecule = read("Cn1cccc1");
    let found = murcko_scaffold(&molecule);
    let ids: Vec<_> = molecule.atoms().map(|atom| atom.id()).collect();
    assert_eq!(found.map()[ids[0]], None);
    let nitrogen = found.molecule().atom(found.map()[ids[1]].unwrap());
    assert!(nitrogen.is(Element::Nitrogen));
    assert_eq!(nitrogen.hydrogens, Some(1));
}

#[test]
fn a_ring_atom_keeps_its_charge_and_gets_a_hydrogen() {
    assert_eq!(scaffold("C[N+]1(C)CCCC1"), "C1CC[NH2+]C1");
}

#[test]
fn a_centre_that_loses_a_side_chain_loses_its_chirality() {
    assert_eq!(scaffold("C[C@H]1CCCO1"), "C1CCOC1");
}

#[test]
fn a_centre_with_all_its_neighbours_keeps_its_chirality() {
    let decalin = scaffold("C[C@H]1CC[C@@H]2CCCC[C@H]2C1");
    assert_eq!(decalin, scaffold("C1CC[C@@H]2CCCC[C@H]2C1"));
    assert_ne!(decalin, scaffold("C1CC[C@H]2CCCC[C@H]2C1"));
}

#[test]
fn a_double_bond_in_a_linker_keeps_its_geometry() {
    assert_eq!(
        scaffold("C/C(=C\\c1ccccc1)c1ccccc1"),
        scaffold("c1ccccc1/C=C/c1ccccc1")
    );
    assert_eq!(
        scaffold("C/C(=C/c1ccccc1)c1ccccc1"),
        scaffold("c1ccccc1/C=C\\c1ccccc1")
    );
}

#[test]
fn a_wildcard_is_a_side_chain_or_a_scaffold_atom() {
    assert_eq!(scaffold("[1*]c1ccc([2*])cc1"), "c1ccccc1");
    assert_eq!(scaffold("CC1CCCC*1"), scaffold("*1CCCCC1"));
}

#[test]
fn each_atom_of_the_framework_is_a_neutral_carbon() {
    assert_eq!(
        framework("O=C(Nc1ccc[n+]([O-])c1)C1CC1"),
        "CC1CCCC(C1)CC(C)C1CC1"
    );
    assert_eq!(framework("*c1ccccc1"), "CC1CCCCC1");
    assert_eq!(framework("[13CH3][C@H](N)C(=O)O"), "CC(C)C(C)C");
}

#[test]
fn an_atom_with_five_neighbours_has_no_framework() {
    let molecule = read("FS(F)(F)(F)(F)F");
    let sulfur = molecule
        .atoms()
        .find(|atom| atom.is(Element::Sulfur))
        .unwrap()
        .id();
    assert_eq!(
        generic_framework(&molecule),
        Err(FrameworkError::TooManyNeighbours(sulfur))
    );
}

//! `Molecule::is_same_molecule`: one molecule written several ways is the
//! same molecule, and different molecules are not.

use mm_core::{
    Atom, BondOrder, Element, Hydrogens, Matching, Molecule, MoleculeBuilder, StereoMatching,
};
use mm_parse::{ccd, smiles};

mod common;

use common::groups::*;

fn read(input: &str) -> Molecule {
    smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_molecule()
}

fn component(input: &str) -> Molecule {
    ccd::parse(input).unwrap().remove(0).molecule().clone()
}

/// Checks that each molecule in `group` is the same molecule as every other
/// molecule, in both directions.
fn all_same(group: &[&str]) {
    for x in group {
        for y in group {
            assert!(read(x).is_same_molecule(&read(y)), "{x} and {y}");
        }
    }
}

/// Checks each group of `groups` with [`all_same`].
fn each_same(groups: &[&[&str]]) {
    groups.iter().for_each(|group| all_same(group));
}

/// Checks each group of `groups` with [`all_different`].
fn each_different(groups: &[&[&str]]) {
    groups.iter().for_each(|group| all_different(group));
}

/// Checks that no two molecules in `group` are the same molecule.
fn all_different(group: &[&str]) {
    for (i, x) in group.iter().enumerate() {
        for (j, y) in group.iter().enumerate() {
            assert_eq!(read(x).is_same_molecule(&read(y)), i == j, "{x} and {y}");
        }
    }
}

#[test]
fn the_order_of_the_atoms_does_not_matter() {
    each_same(ORDER_SAME);
}

#[test]
fn different_molecules_differ() {
    each_different(DIFFERENT);
}

#[test]
fn molecules_whose_atoms_have_the_same_elements_and_neighbours_can_differ() {
    each_different(ALIKE_DIFFERENT);
}

#[test]
fn kekule_forms_are_the_same_molecule() {
    each_same(KEKULE_SAME);
}

#[test]
fn double_bonds_that_cannot_move_are_compared() {
    each_same(FIXED_DOUBLES_SAME);
    each_different(FIXED_DOUBLES_DIFFERENT);
}

#[test]
fn hydrogens_as_atoms_or_as_counts() {
    each_same(HYDROGENS_SAME);
    each_different(HYDROGENS_DIFFERENT);

    let benzene = component(include_str!("data/BNZ.cif"));
    assert!(benzene.is_same_molecule(&read("c1ccccc1")));
    assert!(read("C1=CC=CC=C1").is_same_molecule(&benzene));
    assert!(!benzene.is_same_molecule(&read("C1CCCCC1")));
    assert!(!benzene.is_same_molecule(&read("c1ccncc1")));

    let glycine = component(include_str!("data/GLY.cif"));
    assert!(glycine.is_same_molecule(&read("NCC(=O)O")));
    assert!(glycine.is_same_molecule(&read("OC(=O)CN")));
    assert!(!glycine.is_same_molecule(&read("[NH3+]CC(=O)[O-]")));
    assert!(!glycine.is_same_molecule(&read("NCC(=O)OC")));

    assert!(component(include_str!("data/HOH.cif")).is_same_molecule(&read("O")));
    assert!(component(include_str!("data/CL.cif")).is_same_molecule(&read("[Cl-]")));
}

#[test]
fn an_unknown_hydrogen_count_is_the_same_only_as_an_unknown_count() {
    let methane = |hydrogens| {
        let mut b = MoleculeBuilder::new();
        b.add_atom(Atom {
            hydrogens,
            ..Atom::new(Element::Carbon)
        });
        b.build(Hydrogens::AsStated).unwrap()
    };
    assert!(methane(None).is_same_molecule(&methane(None)));
    assert!(!methane(None).is_same_molecule(&methane(Some(4))));
    assert!(!methane(None).is_same_molecule(&methane(Some(0))));
    assert!(methane(None).infer_hydrogens().is_same_molecule(&read("C")));
}

#[test]
fn tetrahedral_centres() {
    each_same(CENTRES_SAME);
    each_different(CENTRES_DIFFERENT);
}

#[test]
fn double_bond_geometry() {
    each_same(GEOMETRY_SAME);
    each_different(GEOMETRY_DIFFERENT);
}

#[test]
fn map_onto_maps_each_atom_to_its_match() {
    let ethanol = read("CCO");
    let other = read("OCC");
    let map = ethanol.map_onto(&other).unwrap();
    let elements: Vec<_> = map
        .values()
        .iter()
        .map(|to| other.atom(to.unwrap()).element().unwrap())
        .collect();
    assert_eq!(
        elements,
        [Element::Carbon, Element::Carbon, Element::Oxygen]
    );
    let methyl = ethanol.atoms().next().unwrap().id();
    assert_eq!(other.atom(map[methyl].unwrap()).hydrogens, Some(3));
    assert_eq!(ethanol.map_onto(&read("COC")), None);

    // Bonds map to bonds, and the map uses each atom once.
    let caffeine = read("Cn1cnc2c1c(=O)n(C)c(=O)n2C");
    let other = read("O=c1n(C)c(=O)c2n(C)cnc2n1C");
    let map = caffeine.map_onto(&other).unwrap();
    let mut used: Vec<_> = map.values().iter().map(|to| to.unwrap()).collect();
    used.sort();
    used.dedup();
    assert_eq!(used.len(), caffeine.len());
    for bond in caffeine.bonds() {
        let (x, y) = bond.atoms();
        let (x, y) = (map[x].unwrap(), map[y].unwrap());
        assert!(other.bond_between(x, y).is_some());
    }

    // A hydrogen atom maps to nothing if the other molecule has it as a
    // count.
    let mut b = MoleculeBuilder::new();
    let h = b.add_atom(Element::Hydrogen);
    let o = b.add_atom(Atom {
        hydrogens: Some(1),
        ..Atom::new(Element::Oxygen)
    });
    b.add_bond(h, o, BondOrder::Single).unwrap();
    let water = b.build(Hydrogens::AsStated).unwrap();
    let map = water.map_onto(&read("O")).unwrap();
    assert_eq!(map[h], None);
    assert!(map[o].is_some());
}

#[test]
fn large_symmetric_molecules_are_quick() {
    // Buckminsterfullerene, and a long chain compared with a chain that
    // is one carbon shorter and has a branch.
    let c60 = "c12c3c4c5c1c1c6c7c2c2c8c3c3c9c4c4c%10c5c5c1c1c6c6c%11c7c2c2c7c8c3c3c8c9c4c4c9c%10c5c5c1c1c6c6c%11c2c2c7c3c3c8c4c4c9c5c1c1c6c2c3c41";
    assert!(read(c60).is_same_molecule(&read(c60)));
    let chain = "C".repeat(400);
    let branched = format!("{}(C)C", "C".repeat(398));
    assert!(read(&chain).is_same_molecule(&read(&chain)));
    assert!(!read(&chain).is_same_molecule(&read(&branched)));
}

#[test]
fn stereo_can_be_compared_less_strictly() {
    let same = |x: &str, y: &str, stereo| {
        let matching = Matching { stereo };
        let forwards = read(x).is_same_molecule_with(&read(y), matching);
        assert_eq!(read(y).is_same_molecule_with(&read(x), matching), forwards);
        forwards
    };
    use StereoMatching::{Exact, Ignored, WhereStated};
    let (l, d, plain) = ("N[C@@H](C)C(=O)O", "N[C@H](C)C(=O)O", "NC(C)C(=O)O");
    assert!(!same(l, d, Exact) && !same(l, plain, Exact));
    assert!(!same(l, d, WhereStated) && same(l, plain, WhereStated));
    assert!(same(l, d, Ignored) && same(l, plain, Ignored));

    let (trans, cis, plain) = ("F/C=C/F", "F/C=C\\F", "FC=CF");
    assert!(!same(trans, cis, Exact) && !same(trans, plain, Exact));
    assert!(!same(trans, cis, WhereStated) && same(trans, plain, WhereStated));
    assert!(same(trans, cis, Ignored) && same(trans, plain, Ignored));

    // Each states a different centre, so they can agree.
    let half = ("C[C@@H](O)C(N)C(=O)O", "CC(O)[C@H](N)C(=O)O");
    assert!(!same(half.0, half.1, Exact));
    assert!(same(half.0, half.1, WhereStated));
    // Without stereo, they must still be the same molecule.
    assert!(!same(l, "N[C@@H](CC)C(=O)O", Ignored));
    assert!(!same(l, "N[C@@H](CC)C(=O)O", WhereStated));
    assert_eq!(Matching::default().stereo, Exact);
}

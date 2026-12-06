//! `Molecule::is_same_molecule`: one molecule written several ways is the
//! same molecule, and different molecules are not.

use mm_core::{
    Atom, BondOrder, Element, Hydrogens, Matching, Molecule, MoleculeBuilder, StereoMatching,
};
use mm_parse::{ccd, smiles};

fn read(input: &str) -> Molecule {
    smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_molecule()
}

fn component(input: &str) -> Molecule {
    ccd::parse(input).unwrap().remove(0).molecule().clone()
}

/// Every one of `group` is the same molecule as every other, both ways.
fn all_same(group: &[&str]) {
    for x in group {
        for y in group {
            assert!(read(x).is_same_molecule(&read(y)), "{x} and {y}");
        }
    }
}

/// No one of `group` is the same molecule as another.
fn all_different(group: &[&str]) {
    for (i, x) in group.iter().enumerate() {
        for (j, y) in group.iter().enumerate() {
            assert_eq!(read(x).is_same_molecule(&read(y)), i == j, "{x} and {y}");
        }
    }
}

#[test]
fn the_order_of_the_atoms_does_not_matter() {
    all_same(&["CCO", "OCC", "C(O)C", "C(C)O"]);
    all_same(&["CC(=O)O", "OC(C)=O", "O=C(O)C"]);
    all_same(&["CC(C)CC", "CCC(C)C", "C(C)(C)CC"]);
    all_same(&["C1CC2CCC1C2", "C1CC2CC1CC2", "C12CCC(C1)CC2"]);
    all_same(&["C12C3C4C1C5C2C3C45", "C12C3C4C5C3C1C5C24"]);
    all_same(&["[Na+].[Cl-]", "[Cl-].[Na+]"]);
    all_same(&["CCO.O.CC", "CC.OCC.O", "O.CC.C(C)O"]);
    all_same(&[
        "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
        "CN1C=NC2=C1C(=O)N(C)C(=O)N2C",
        "O=c1n(C)c(=O)c2n(C)cnc2n1C",
        "c1nc2n(C)c(=O)n(C)c(=O)c2n1C",
    ]);
    assert!(read("").is_same_molecule(&read("")));
}

#[test]
fn different_molecules_differ() {
    // Isomers: the same atoms with different bonds.
    all_different(&["CCCO", "CC(O)C", "COCC"]);
    all_different(&["CCCC", "CC(C)C", "C1CCC1", "CC=CC", "C=CCC"]);
    all_different(&["Cc1ccccc1C", "Cc1cccc(C)c1", "Cc1ccc(C)cc1"]);
    all_different(&["C1=CC=CCC1", "C1=CCC=CC1"]);
    all_different(&["C=CC=C", "CC#CC", "C=C=CC"]);
    // Different charge, isotope and hydrogens.
    all_different(&["N", "[NH4+]", "[NH2-]", "[NH2]", "[15NH3]"]);
    all_different(&["O", "[2H]O[2H]", "[2H]O"]);
    // A different number of the same component.
    all_different(&["O", "O.O", "O.O.O"]);
    all_different(&["", "C"]);
}

#[test]
fn atoms_alike_in_themselves_and_their_neighbours_are_still_told_apart() {
    // Each has 8 CH2, each next to a CH2 and to a CH2 or a CH. Each has
    // 2 CH, next to each other and to two CH2. Only the rings differ.
    all_different(&["C1CCC2CCCCC2C1", "C1CCC(C1)C1CCCC1"]);
    // Two six-membered rings, or a three- and a nine-membered ring. All
    // atoms are CH2.
    all_different(&["C1CCCCC1.C1CCCCC1", "C1CC1.C1CCCCCCCC1"]);
}

#[test]
fn kekule_forms_are_the_same_molecule() {
    all_same(&["c1ccccc1", "C1=CC=CC=C1", "C=1C=CC=CC=1"]);
    all_same(&["Cc1ccccc1", "c1ccccc1C", "CC1=CC=CC=C1", "CC=1C=CC=CC=1"]);
    // With and without the double bond between the methyls.
    all_same(&["CC1=C(C)C=CC=C1", "CC1=CC=CC=C1C", "Cc1ccccc1C"]);
    all_same(&[
        "c1ccc2ccccc2c1",
        "C1=CC=C2C=CC=CC2=C1",
        "C1=CC2=CC=CC=C2C=C1",
    ]);
    all_same(&["c1ccc2cccc2cc1", "C1=CC=C2C=CC=C2C=C1"]);
    all_same(&["Oc1ccccn1", "OC1=NC=CC=C1", "OC=1N=CC=CC=1"]);
    all_same(&["c1cc[nH]c1", "C1=CNC=C1", "N1C=CC=C1"]);
    // Charged rings.
    all_same(&["[cH-]1cccc1", "c1cc[cH-]c1", "[CH-]1C=CC=C1"]);
    all_same(&["c1cc[n+]([O-])cc1", "[O-][n+]1ccccc1", "[O-][N+]1=CC=CC=C1"]);
}

#[test]
fn double_bonds_that_cannot_move_are_compared() {
    // Double bonds that are not in rings of alternating bonds.
    all_different(&["C=CC=C", "CC=CC", "C=CCC"]);
    all_different(&["C=CC=CC", "CC=C=CC", "C=CCC=C"]);
    all_different(&["C1=CC=CC1", "C1=CCC=C1C", "CC1=CC=CC1"]);
    all_same(&["CC1=CC=CC1", "C1C(C)=CC=C1"]);
    // 2-pyridone and its tautomer 2-hydroxypyridine.
    all_different(&["O=c1cccc[nH]1", "Oc1ccccn1"]);
    // An exocyclic double bond fixes the double bonds of the ring.
    all_different(&["C=C1C=CCC=C1", "C=C1C=CC=CC1", "Cc1ccccc1"]);
    // A nitro group drawn with charges and without.
    all_different(&["C[N+](=O)[O-]", "CN(=O)=O"]);
}

#[test]
fn hydrogens_as_atoms_or_as_counts() {
    all_same(&["O", "[H]O[H]", "[OH2]", "[H]O", "O[H]"]);
    all_same(&["C", "[H]C([H])([H])[H]", "[CH4]", "[H][CH3]"]);
    all_same(&["CCO", "[H]OC([H])([H])C", "C(O[H])C"]);
    all_same(&["[NH4+]", "[H][N+]([H])([H])[H]"]);
    // These hydrogens stay as atoms.
    all_different(&["[H][H]", "[H]", "[H+]", "[2H][2H]", "[H-]"]);
    all_different(&["O", "[2H]O", "[OH-]", "[O]"]);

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
fn hydrogens_not_known_match_only_not_known() {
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
    // L-alanine, and its mirror image.
    let l = [
        "N[C@@H](C)C(=O)O",
        "C[C@H](N)C(=O)O",
        "[C@H](N)(C)C(=O)O",
        "OC(=O)[C@@H](N)C",
        "N[C@@]([H])(C)C(=O)O",
        "[H][C@](N)(C)C(=O)O",
    ];
    let d = ["N[C@H](C)C(=O)O", "C[C@@H](N)C(=O)O", "N[C@]([H])(C)C(=O)O"];
    all_same(&l);
    all_same(&d);
    all_different(&[l[0], d[0], "NC(C)C(=O)O"]);
    all_different(&[l[4], d[2], "NC([H])(C)C(=O)O"]);

    all_same(&["C[S@](=O)CC", "CC[S@@](=O)C", "O=[S@@](C)CC"]);
    all_different(&["C[S@](=O)CC", "C[S@@](=O)CC", "CS(=O)CC"]);
    all_same(&["C[C@H]1CCCCO1", "O1CCCC[C@@H]1C"]);

    // L-threonine has two centres, so there are four stereoisomers.
    all_same(&["C[C@@H](O)[C@H](N)C(=O)O", "OC(=O)[C@@H](N)[C@H](O)C"]);
    all_different(&[
        "C[C@@H](O)[C@H](N)C(=O)O",
        "C[C@H](O)[C@H](N)C(=O)O",
        "C[C@@H](O)[C@@H](N)C(=O)O",
        "C[C@H](O)[C@@H](N)C(=O)O",
        "C[C@@H](O)C(N)C(=O)O",
        "CC(O)C(N)C(=O)O",
    ]);

    // Tartaric acid: the meso form is its own mirror image. The other two
    // forms are enantiomers.
    all_same(&[
        "O[C@H](C(=O)O)[C@@H](O)C(=O)O",
        "O[C@@H](C(=O)O)[C@H](O)C(=O)O",
    ]);
    all_different(&[
        "O[C@H](C(=O)O)[C@H](O)C(=O)O",
        "O[C@@H](C(=O)O)[C@@H](O)C(=O)O",
        "O[C@H](C(=O)O)[C@@H](O)C(=O)O",
    ]);
}

#[test]
fn a_centre_with_nothing_to_tell_apart_matches_either_hand() {
    all_same(&["C[C@H](C)O", "C[C@@H](C)O", "O[C@H](C)C"]);
    // A stated centre is still different from an unstated one.
    all_different(&["C[C@H](C)O", "CC(C)O"]);
    // Two hydrogens, one of them an atom. The stereo is not stated.
    all_same(&["N[C@H]([H])C", "N[C@@H]([H])C", "NCC"]);
}

#[test]
fn double_bond_geometry() {
    let trans = ["F/C=C/F", "F\\C=C\\F", "C(\\F)=C/F", "F/C=C/1.F1"];
    let cis = ["F/C=C\\F", "F\\C=C/F", "C(/F)=C/F"];
    all_same(&trans);
    all_same(&cis);
    all_different(&[trans[0], cis[0], "FC=CF"]);

    // Either neighbour at an end can give the geometry.
    all_same(&["Cl/C(Br)=C/F", "Br\\C(Cl)=C/F", "F/C=C(Br)/Cl"]);
    all_different(&["Cl/C(Br)=C/F", "Cl/C(Br)=C\\F"]);
    // A hydrogen atom can give the geometry.
    all_same(&["F/C=C/F", "[H]\\C(F)=C/F", "[H]/C(F)=C(/[H])F"]);
    all_same(&["F/C=C\\F", "[H]/C(F)=C/F"]);
    // If one end has only hydrogens, the geometry is not stated.
    all_same(&["[H]/C([H])=C/F", "C=CF"]);

    all_same(&["F/C=C/C=C\\Cl", "Cl\\C=C/C=C/F"]);
    all_different(&[
        "F/C=C/C=C/Cl",
        "F/C=C/C=C\\Cl",
        "F/C=C\\C=C\\Cl",
        "F/C=C\\C=C/Cl",
        "F/C=C/C=CCl",
    ]);
    all_same(&["c1ccccc1/C=C/c1ccccc1", "C(=C/C1=CC=CC=C1)\\c1ccccc1"]);
    all_different(&["c1ccccc1/C=C/c1ccccc1", "c1ccccc1/C=C\\c1ccccc1"]);
    all_same(&["C/C=C/[C@@H](O)Cl", "Cl[C@H](O)/C=C/C"]);
    all_different(&[
        "C/C=C/[C@@H](O)Cl",
        "C/C=C\\[C@@H](O)Cl",
        "C/C=C/[C@H](O)Cl",
    ]);
}

#[test]
fn map_onto_says_which_atom_is_which() {
    let ethanol = read("CCO");
    let other = read("OCC");
    let map = ethanol.map_onto(&other).unwrap();
    let elements: Vec<_> = map
        .values()
        .iter()
        .map(|to| other.atom(to.unwrap()).element)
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

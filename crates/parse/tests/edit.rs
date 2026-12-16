//! Tests of `MoleculeBuilder::append_with`: a copy of a molecule with bonds
//! changed or removed, and the stereo that the copy keeps.
//!
//! The tests are in this crate because they read molecules from SMILES. The
//! atoms of each molecule have the order of the SMILES string.

use mm_core::{
    AromaticOrder, Atom, AtomId, BondEdit, BondOrder, BondRef, Hydrogens, Molecule, MoleculeBuilder,
};
use mm_parse::smiles;

/// Returns the indices of the two atoms of `bond`, lowest first.
fn ends(bond: BondRef<'_>) -> (usize, usize) {
    let (a, b) = bond.atoms();
    (a.index().min(b.index()), a.index().max(b.index()))
}

/// Returns a copy of `mol` with the atoms that `atom` returns and the bond
/// edits that `bond` returns.
fn edited(
    mol: &Molecule,
    atom: impl Fn(usize, Atom) -> Option<Atom>,
    bond: impl Fn((usize, usize), BondRef<'_>) -> BondEdit,
) -> Molecule {
    let mut b = MoleculeBuilder::new();
    b.append_with(
        mol,
        |old| atom(old.id().index(), *old),
        |old| bond(ends(old), old),
    );
    b.build(Hydrogens::AsStated).unwrap()
}

/// Returns `atom` with the given charge and implicit hydrogen count.
fn with(atom: Atom, charge: i8, hydrogens: u8) -> Option<Atom> {
    Some(Atom {
        charge,
        hydrogens: Some(hydrogens),
        ..atom
    })
}

#[track_caller]
fn assert_same(got: &Molecule, expected: &str) {
    assert!(
        got.is_same_molecule(&smiles::molecule(expected).unwrap()),
        "got {}, expected {expected}",
        smiles::write(got)
    );
}

#[test]
fn keep_copies_each_bond_as_append_does() {
    let mol = smiles::molecule("C[C@H](F)C/C=C/c1ccccc1").unwrap();
    let copy = edited(&mol, |_, atom| Some(atom), |_, _| BondEdit::Keep);
    assert_eq!(&copy, mol.as_molecule());
}

#[test]
fn a_removed_bond_is_not_in_the_copy() {
    let mol = smiles::molecule("CCO").unwrap();
    let copy = edited(
        &mol,
        |_, atom| Some(atom),
        |ends, _| match ends {
            (1, 2) => BondEdit::Remove,
            _ => BondEdit::Keep,
        },
    );
    let ids: Vec<AtomId> = copy.atoms().map(|atom| atom.id()).collect();
    assert!(copy.bond_between(ids[0], ids[1]).is_some());
    assert!(copy.bond_between(ids[1], ids[2]).is_none());
}

#[test]
fn a_changed_order_is_not_marked_as_aromatic() {
    let mol = smiles::molecule("c1ccccc1").unwrap();
    let copy = edited(
        &mol,
        |_, atom| Some(atom),
        |_, bond| BondEdit::Order(bond.order()),
    );
    assert!(copy.bonds().all(|bond| !bond.is_stated_aromatic()));
    assert_same(&copy, "C1=CC=CC=C1");
}

#[test]
fn open_bonds_get_their_orders_from_the_build() {
    // 2-Hydroxypyridine to 2-pyridone. The hydrogen moves from the oxygen
    // to the nitrogen, and the C-O bond becomes double. The ring bonds are
    // open, so the build finds the Kekulé form of the pyridone.
    let mol = smiles::molecule("Oc1ccccn1").unwrap();
    let copy = edited(
        &mol,
        |i, atom| match i {
            0 => with(atom, 0, 0),
            6 => with(atom, 0, 1),
            _ => Some(atom),
        },
        |ends, _| match ends {
            (0, 1) => BondEdit::Order(BondOrder::Double),
            _ => BondEdit::Aromatic(AromaticOrder::Open),
        },
    );
    assert_same(&copy, "O=C1C=CC=CN1");
}

#[test]
fn a_double_bond_that_becomes_single_loses_its_configuration() {
    let mol = smiles::molecule("F/C=C/F").unwrap();
    let copy = edited(
        &mol,
        |_, atom| Some(atom),
        |ends, _| match ends {
            (1, 2) => BondEdit::Order(BondOrder::Single),
            _ => BondEdit::Keep,
        },
    );
    assert!(copy.bonds().all(|bond| bond.stereo().is_none()));
    assert_same(&copy, "F[CH][CH]F");
}

#[test]
fn a_double_bond_keeps_its_configuration_when_other_bonds_change() {
    // The acid becomes the carboxylate drawn with two single bonds.
    let mol = smiles::molecule("C/C=C/C(=O)O").unwrap();
    let copy = edited(
        &mol,
        |i, atom| match i {
            3 => with(atom, 1, 0),
            4 | 5 => with(atom, -1, 0),
            _ => Some(atom),
        },
        |ends, _| match ends {
            (3, 4) => BondEdit::Order(BondOrder::Single),
            _ => BondEdit::Keep,
        },
    );
    assert_same(&copy, "C/C=C/[C+]([O-])[O-]");
}

#[test]
fn a_double_bond_loses_its_configuration_when_an_end_gets_a_second_double_bond() {
    let mol = smiles::molecule("F/C=C/CC").unwrap();
    let copy = edited(
        &mol,
        |i, atom| match i {
            2 => with(atom, 0, 0),
            3 => with(atom, 0, 1),
            _ => Some(atom),
        },
        |ends, _| match ends {
            (2, 3) => BondEdit::Order(BondOrder::Double),
            _ => BondEdit::Keep,
        },
    );
    assert_same(&copy, "FC=C=CC");
}

#[test]
fn a_double_bond_loses_its_configuration_when_a_reference_bond_is_removed() {
    let mol = smiles::molecule("F/C=C/F").unwrap();
    let copy = edited(
        &mol,
        |_, atom| Some(atom),
        |ends, _| match ends {
            (0, 1) => BondEdit::Remove,
            _ => BondEdit::Keep,
        },
    );
    assert!(copy.bonds().all(|bond| bond.stereo().is_none()));
}

#[test]
fn a_centre_that_gets_a_double_bond_loses_its_chirality() {
    // The charge-separated sulfoxide becomes the form with a double bond.
    let mol = smiles::molecule("C[S@+]([O-])CC").unwrap();
    assert_eq!(mol.stereocentres().len(), 1);
    let copy = edited(
        &mol,
        |i, atom| match i {
            1 | 2 => with(atom, 0, 0),
            _ => Some(atom),
        },
        |ends, _| match ends {
            (1, 2) => BondEdit::Order(BondOrder::Double),
            _ => BondEdit::Keep,
        },
    );
    assert_same(&copy, "CS(=O)CC");
}

#[test]
fn a_centre_whose_double_bond_becomes_single_keeps_its_chirality() {
    let mol = smiles::molecule("C[S@](=O)CC").unwrap();
    let copy = edited(
        &mol,
        |i, atom| match i {
            1 => with(atom, 1, 0),
            2 => with(atom, -1, 0),
            _ => Some(atom),
        },
        |ends, _| match ends {
            (1, 2) => BondEdit::Order(BondOrder::Single),
            _ => BondEdit::Keep,
        },
    );
    assert_same(&copy, "C[S@+]([O-])CC");
    assert!(!copy.is_same_molecule(&smiles::molecule("C[S@@+]([O-])CC").unwrap()));
}

#[test]
fn a_centre_keeps_its_chirality_when_another_atom_changes() {
    let mol = smiles::molecule("C[C@H](N)C(=O)O").unwrap();
    let copy = edited(
        &mol,
        |i, atom| match i {
            2 => with(atom, 1, 3),
            5 => with(atom, -1, 0),
            _ => Some(atom),
        },
        |_, _| BondEdit::Keep,
    );
    assert_same(&copy, "C[C@H]([NH3+])C(=O)[O-]");
}

#[test]
fn a_centre_that_loses_a_bond_loses_its_chirality() {
    let mol = smiles::molecule("C[C@](F)(Cl)[Na]").unwrap();
    let copy = edited(
        &mol,
        |i, atom| match i {
            1 => with(atom, -1, 0),
            4 => with(atom, 1, 0),
            _ => Some(atom),
        },
        |ends, _| match ends {
            (1, 4) => BondEdit::Remove,
            _ => BondEdit::Keep,
        },
    );
    assert!(copy.stereocentres().is_empty());
    assert_same(&copy, "C[C-](F)Cl.[Na+]");
}

#[test]
fn a_hydrogen_atom_whose_bond_is_removed_can_go_into_the_count_of_a_centre() {
    let mol = smiles::molecule("[H][C@](F)(Cl)Br").unwrap();
    let copy = edited(
        &mol,
        |i, atom| match i {
            1 => with(atom, 0, 1),
            _ => Some(atom),
        },
        |ends, _| match ends {
            (0, 1) => BondEdit::Remove,
            _ => BondEdit::Keep,
        },
    );
    assert_same(&copy, "[H].[C@H](F)(Cl)Br");
    assert_eq!(copy.stereocentres().len(), 1);
}

#[test]
fn an_open_bond_at_a_centre_with_no_spare_valence_keeps_the_chirality() {
    // Every bond between two atoms with a double bond is open. The sulfur
    // has a bond order sum of 4, so the build cannot give it a second
    // double bond.
    let mol = smiles::molecule("C[S@](=O)c1ccccc1").unwrap();
    let copy = edited(
        &mol,
        |_, atom| Some(atom),
        |ends, _| match ends {
            (0, 1) | (1, 2) => BondEdit::Keep,
            _ => BondEdit::Aromatic(AromaticOrder::Open),
        },
    );
    assert_same(&copy, "C[S@](=O)c1ccccc1");
}

#[test]
fn an_open_bond_at_a_centre_with_spare_valence_removes_the_chirality() {
    // The copy of the sulfur is neutral, with a bond order sum of 3. Its
    // next valence is 4, so the open bond can become a double bond.
    let mol = smiles::molecule("C[S@+]([O-])c1ccccc1").unwrap();
    let copy = edited(
        &mol,
        |i, atom| match i {
            1 | 2 => with(atom, 0, 0),
            _ => Some(atom),
        },
        |ends, _| match ends {
            (1, 2) => BondEdit::Aromatic(AromaticOrder::Open),
            _ => BondEdit::Keep,
        },
    );
    assert!(copy.stereocentres().is_empty());
}

#[test]
fn without_stereo_removes_only_the_selected_configurations() {
    let mol = smiles::molecule("C[C@H](F)C/C=C/[C@H](Cl)Br").unwrap();
    let centre = mol.stereocentres()[0].centre();
    let double = mol.bonds().find(|bond| bond.stereo().is_some()).unwrap();

    assert_same(
        &mol.without_stereo(|atom| atom == centre, |_| false),
        "CC(F)C/C=C/[C@H](Cl)Br",
    );
    assert_same(
        &mol.without_stereo(|_| false, |bond| bond == double.id()),
        "C[C@H](F)CC=C[C@H](Cl)Br",
    );
    assert_same(&mol.without_stereo(|_| true, |_| true), "CC(F)CC=CC(Cl)Br");
    assert_same(
        &mol.without_stereo(|_| false, |_| false),
        "C[C@H](F)C/C=C/[C@H](Cl)Br",
    );
}

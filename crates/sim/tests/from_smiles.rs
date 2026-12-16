//! Tests that minimise molecules from SMILES, starting from the 3D guess
//! of their layout.

use mm_core::{CheckedMolecule, Molecule};
use mm_sim::{Limits, Uff, minimise};
use mm_space::{Conformer, Positions, add_hydrogens};

fn mol(smiles: &str) -> CheckedMolecule {
    mm_parse::smiles::molecule(smiles).unwrap()
}

/// Returns the minimised positions of `molecule` with all its hydrogens,
/// from the 3D guess of its layout.
fn relaxed(molecule: &Molecule) -> (Molecule, Positions) {
    let guess = mm_layout::layout(molecule).to_3d_guess().unwrap();
    let with_hydrogens = add_hydrogens(Conformer::new(molecule, &guess).unwrap()).unwrap();
    let mut uff = Uff::assign(with_hydrogens.all_atom()).unwrap();
    let found = minimise(&mut uff, with_hydrogens.positions(), Limits::default()).unwrap();
    assert!(found.converged);
    (with_hydrogens.into_parts().0, found.positions)
}

#[test]
fn cyclohexane_from_its_layout_becomes_a_chair() {
    let (molecule, positions) = relaxed(&mol("C1CCCCC1"));
    let settled = Conformer::new(&molecule, &positions).unwrap();
    let ring: Vec<_> = molecule.atoms().take(6).map(|atom| atom.id()).collect();
    let turns: Vec<f64> = (0..6)
        .map(|i| {
            let [a, b, c, d] = [0, 1, 2, 3].map(|k| ring[(i + k) % 6]);
            settled.dihedral(a, b, c, d).unwrap().degrees()
        })
        .collect();
    // In a chair, each ring dihedral is about 55° and the signs alternate.
    for (turn, next) in turns.iter().zip(turns.iter().cycle().skip(1)) {
        assert!((turn.abs() - 55.0).abs() < 5.0, "{turns:?}");
        assert!(turn * next < 0.0, "{turns:?}");
    }
}

#[test]
fn a_centre_from_its_layout_keeps_its_configuration_when_minimised() {
    for smiles in [
        "C[C@H](N)C(=O)O",
        "C[C@@H](N)C(=O)O",
        "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O",
    ] {
        let (molecule, positions) = relaxed(&mol(smiles));
        assert!(Conformer::new(&molecule, &positions).is_ok(), "{smiles}");
    }
}

#[test]
fn a_kekule_form_minimises_to_the_same_ring_as_the_aromatic_form() {
    for (kekule, aromatic) in [
        ("C1=CC=CC=C1", "c1ccccc1"),
        ("C1=CC=NC=C1", "c1ccncc1"),
        ("C1=CNC=C1", "c1c[nH]cc1"),
    ] {
        let lengths = |smiles: &str| -> Vec<f64> {
            let (molecule, positions) = relaxed(&mol(smiles));
            let settled = Conformer::new(&molecule, &positions).unwrap();
            let ring = &molecule.rings()[0];
            let bonds = ring.bonds().iter().map(|&id| molecule.bond(id).atoms());
            bonds.map(|(a, b)| settled.distance(a, b)).collect()
        };
        let (written_kekule, written_aromatic) = (lengths(kekule), lengths(aromatic));
        for (one, other) in written_kekule.iter().zip(&written_aromatic) {
            assert!((one - other).abs() < 1e-3, "{kekule}: {written_kekule:?}");
        }
    }
}

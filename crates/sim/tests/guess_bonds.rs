//! `mm_space::guess_bonds` on minimised molecules: the guess from the
//! elements and positions alone gives the molecule back.

use mm_core::{CheckedMolecule, Molecule};
use mm_sim::{Limits, Uff, minimise};
use mm_space::{Conformer, Positions, add_hydrogens, guess_bonds};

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
    (with_hydrogens.into_parts().0, found.positions)
}

const MOLECULES: &[&str] = &[
    "CCO",
    "CC(=O)O",
    "CC(=O)[O-]",
    "C[NH3+]",
    "C[N+](C)(C)C",
    "CC#N",
    "C#C",
    "CS(C)(=O)=O",
    "CS(C)=O",
    "C[N+](=O)[O-]",
    "[O-][N+](=O)c1ccccc1",
    "c1ccccc1",
    "Cc1ccccc1",
    "c1ccncc1",
    "c1cc[nH]c1",
    "c1ccoc1",
    "c1ccsc1",
    "c1cnc[nH]1",
    "c1ccc2ccccc2c1",
    "c1ccc2[nH]ccc2c1",
    "CC(=O)Oc1ccccc1C(=O)O",
    "CC(=O)Nc1ccc(O)cc1",
    "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
    "N#Cc1ccccc1",
    "O=P(O)(O)O",
    "NC(=[NH2+])N",
    "N[C@@H](C)C(=O)O",
    "[NH3+][C@@H](C)C(=O)[O-]",
    "C/C=C/C",
    "C/C=C\\C(=O)O",
    "O=C1CCCCC1",
    "CC(C)=O",
    "C=CC=C",
    "O=C=O",
];

#[test]
fn minimised_molecules_from_their_positions() {
    for &smiles in MOLECULES {
        let (molecule, positions) = relaxed(&mol(smiles));
        let elements: Vec<_> = molecule.atoms().map(|atom| atom.element).collect();
        let points: Vec<_> = positions.iter().map(|(_, point)| point).collect();
        let charge = molecule.atoms().map(|atom| i32::from(atom.charge)).sum();
        let guessed =
            guess_bonds(&elements, &points, charge).unwrap_or_else(|e| panic!("{smiles}: {e}"));
        assert!(
            guessed.molecule().is_same_molecule(&molecule),
            "{smiles}: guessed {}",
            mm_parse::smiles::write(guessed.molecule())
        );
    }
}

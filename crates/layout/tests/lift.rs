//! Checks on the 3D guess that a layout makes: it keeps the
//! stereochemistry, and it is not flat.

use mm_core::Molecule;
use mm_layout::layout;
use mm_space::Conformer;

const BENCHMARK: &str = include_str!("data/benchmark.smi");

fn mol(smiles: &str) -> Molecule {
    mm_parse::smiles::parse(smiles).unwrap().into_molecule()
}

#[test]
fn every_benchmark_molecule_gets_a_guess_with_its_stereochemistry() {
    let failed: Vec<String> = BENCHMARK
        .lines()
        .map(str::trim)
        .filter(|line| !line.is_empty() && !line.starts_with('#'))
        .filter_map(|line| {
            let (smiles, name) = line.split_once(' ').expect("a SMILES and a name");
            let molecule = mol(smiles);
            let guess = layout(&molecule).to_3d_guess();
            let error = match guess {
                Ok(positions) => Conformer::new(&molecule, &positions).err()?.to_string(),
                Err(mismatch) => mismatch.to_string(),
            };
            Some(format!("{}: {error}", name.trim()))
        })
        .collect();
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

#[test]
fn a_guess_keeps_the_configuration_of_each_enantiomer() {
    for smiles in ["C[C@H](N)C(=O)O", "C[C@@H](N)C(=O)O", "F[C@](Cl)(Br)I"] {
        let molecule = mol(smiles);
        let positions = layout(&molecule).to_3d_guess().unwrap();
        assert!(Conformer::new(&molecule, &positions).is_ok(), "{smiles}");
    }
}

#[test]
fn a_guess_has_bonds_of_about_one_and_a_half_angstroms() {
    let molecule = mol("CCCCO");
    let positions = layout(&molecule).to_3d_guess().unwrap();
    for bond in molecule.bonds() {
        let (a, b) = bond.atoms();
        let length = positions.position(a).distance(positions.position(b));
        assert!((1.4..1.6).contains(&length), "{length}");
    }
}

#[test]
fn a_guess_of_a_ring_is_not_flat() {
    let molecule = mol("C1CCCCC1");
    let positions = layout(&molecule).to_3d_guess().unwrap();
    let (low, high) = positions.bounds().unwrap();
    assert!(high.z - low.z > 0.05);
}

#[test]
fn a_guess_is_the_same_every_time() {
    let molecule = mol("OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O");
    let first = layout(&molecule).to_3d_guess().unwrap();
    let second = layout(&molecule).to_3d_guess().unwrap();
    assert_eq!(first, second);
}

#[test]
fn a_centre_drawn_flat_gives_no_guess() {
    // All atoms are on one line, so every guess keeps them in one plane.
    // No guess can show the chirality of the centre.
    let molecule = mol("F[C@](Cl)(Br)I");
    let flat = mm_layout::Layout::new(&molecule, |atom| {
        mm_layout::Point::new(atom.id().index() as f64, 0.0)
    });
    let mismatch = flat.to_3d_guess().unwrap_err();
    let carbon = molecule.atoms().nth(1).unwrap().id();
    assert_eq!(
        mismatch.centres,
        [(carbon, mm_space::Disagreement::NotShown)]
    );
    assert!(mismatch.bonds.is_empty());
}

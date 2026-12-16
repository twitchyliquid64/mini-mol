//! Checks on the 3D guess that a layout makes: it keeps the
//! stereochemistry, it is not flat, its chain bonds have their typical
//! lengths, it has no atoms close together, and a cage has its 3D shape.

use mm_core::{AtomId, Molecule, Neighbour};
use mm_layout::layout;
use mm_space::{Conformer, bond_length, chirality_volume, dihedral};

const BENCHMARK: &str = include_str!("data/benchmark.smi");

#[test]
fn every_benchmark_molecule_gets_a_guess_with_its_stereochemistry() {
    let failed: Vec<String> = BENCHMARK
        .lines()
        .map(str::trim)
        .filter(|line| !line.is_empty() && !line.starts_with('#'))
        .filter_map(|line| {
            let (smiles, name) = line.split_once(' ').expect("a SMILES and a name");
            let molecule = mm_parse::smiles::molecule(smiles).unwrap();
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
        let molecule = mm_parse::smiles::molecule(smiles).unwrap();
        let positions = layout(&molecule).to_3d_guess().unwrap();
        assert!(Conformer::new(&molecule, &positions).is_ok(), "{smiles}");
    }
}

#[test]
fn a_bond_on_a_chain_gets_its_typical_length() {
    let molecule = mm_parse::smiles::molecule("CCCCO").unwrap();
    let positions = layout(&molecule).to_3d_guess().unwrap();
    for bond in molecule.bonds() {
        let (a, b) = bond.atoms();
        let length = positions.position(a).distance(positions.position(b));
        assert!((length - bond_length(bond)).abs() < 1e-9, "{length}");
    }
}

#[test]
fn a_ring_gets_the_mean_typical_length_of_its_bonds() {
    for (smiles, typical) in [("c1ccccc1", 1.39), ("C1CCCCC1", 1.53)] {
        let molecule = mm_parse::smiles::molecule(smiles).unwrap();
        let positions = layout(&molecule).to_3d_guess().unwrap();
        let lengths: Vec<f64> = molecule
            .bonds()
            .map(|bond| {
                let (a, b) = bond.atoms();
                positions.position(a).distance(positions.position(b))
            })
            .collect();
        let mean = lengths.iter().sum::<f64>() / lengths.len() as f64;
        assert!((mean - typical).abs() < 0.02, "{smiles}: {lengths:?}");
    }
}

#[test]
fn atoms_that_a_cage_drawing_puts_close_together_are_apart_in_the_guess() {
    let molecule = mm_parse::smiles::molecule("C1C2CC3CC1CC(C2)C3").unwrap();
    let positions = layout(&molecule).to_3d_guess().unwrap();
    let apart = |a: AtomId, b: AtomId| {
        let first = molecule.atom(a);
        a != b
            && !first
                .neighbours()
                .any(|n| n.id() == b || n.neighbours().any(|m| m.id() == b))
    };
    for a in molecule.atoms() {
        for b in molecule.atoms().filter(|b| apart(a.id(), b.id())) {
            let distance = positions
                .position(a.id())
                .distance(positions.position(b.id()));
            assert!(distance > 2.1, "{:?} {:?}: {distance}", a.id(), b.id());
        }
    }
}

/// Returns the distances between all pairs of atoms of `molecule` in
/// its guess, shortest first.
fn sorted_distances(molecule: &Molecule) -> Vec<f64> {
    let positions = layout(molecule).to_3d_guess().unwrap();
    let ids: Vec<AtomId> = molecule.atoms().map(|atom| atom.id()).collect();
    let mut distances: Vec<f64> = ids
        .iter()
        .enumerate()
        .flat_map(|(i, &a)| ids[i + 1..].iter().map(move |&b| (a, b)))
        .map(|(a, b)| positions.position(a).distance(positions.position(b)))
        .collect();
    distances.sort_by(f64::total_cmp);
    distances
}

#[test]
fn a_cubane_guess_is_a_cube() {
    let distances = sorted_distances(&mm_parse::smiles::molecule("C12C3C4C1C5C2C3C45").unwrap());
    let edge = 1.53;
    let expected = [
        (12, edge),
        (12, edge * 2f64.sqrt()),
        (4, edge * 3f64.sqrt()),
    ];
    let expected = expected
        .iter()
        .flat_map(|&(count, length)| std::iter::repeat_n(length, count));
    for (distance, expected) in distances.iter().zip(expected) {
        assert!((distance - expected).abs() < 0.01, "{distance} {expected}");
    }
}

#[test]
fn a_bicyclooctane_guess_has_its_bridgeheads_apart() {
    // In bicyclo[2.2.2]octane, the two bridgeheads are 2.6 Å apart. A flat
    // drawing puts the atoms of the back bridge between them.
    let molecule = mm_parse::smiles::molecule("C1CC2CCC1CC2").unwrap();
    let positions = layout(&molecule).to_3d_guess().unwrap();
    let bridgeheads: Vec<AtomId> = molecule
        .atoms()
        .filter(|atom| atom.degree() == 3)
        .map(|atom| atom.id())
        .collect();
    let distance = positions
        .position(bridgeheads[0])
        .distance(positions.position(bridgeheads[1]));
    assert!((2.4..2.8).contains(&distance), "{distance}");
    // The nine shortest distances are the bonds. All other atoms are at
    // least the distance across a bond angle apart.
    let distances = sorted_distances(&molecule);
    assert!(distances[9] > 2.3, "{}", distances[9]);
}

#[test]
fn a_bicyclopentane_guess_has_its_bridgeheads_across_the_cage() {
    // In bicyclo[1.1.1]pentane, the two bridgeheads are about 1.85 Å
    // apart, but they are not bonded.
    let molecule = mm_parse::smiles::molecule("C1C2CC1C2").unwrap();
    let positions = layout(&molecule).to_3d_guess().unwrap();
    let bridgeheads: Vec<AtomId> = molecule
        .atoms()
        .filter(|atom| atom.degree() == 3)
        .map(|atom| atom.id())
        .collect();
    let distance = positions
        .position(bridgeheads[0])
        .distance(positions.position(bridgeheads[1]));
    assert!((1.7..2.0).contains(&distance), "{distance}");
}

#[test]
fn a_cyclohexane_guess_is_a_chair() {
    // The torsion angles of a chair are near 55°, with alternate signs.
    let molecule = mm_parse::smiles::molecule("C1CCCCC1").unwrap();
    let positions = layout(&molecule).to_3d_guess().unwrap();
    let ring: Vec<_> = molecule
        .atoms()
        .map(|atom| positions.position(atom.id()))
        .collect();
    let torsions: Vec<f64> = (0..6)
        .map(|i| {
            let [a, b, c, d] = [0, 1, 2, 3].map(|k| ring[(i + k) % 6]);
            dihedral(a, b, c, d).unwrap().degrees()
        })
        .collect();
    for pair in torsions.windows(2) {
        assert!(pair[0] * pair[1] < 0.0, "{torsions:?}");
    }
    for torsion in &torsions {
        assert!((45.0..65.0).contains(&torsion.abs()), "{torsions:?}");
    }
}

#[test]
fn a_substituent_of_a_cage_points_away_from_the_cage() {
    // Amantadine: the nitrogen is on a bridgehead of adamantane.
    let molecule = mm_parse::smiles::molecule("NC12CC3CC(CC(C3)C1)C2").unwrap();
    let positions = layout(&molecule).to_3d_guess().unwrap();
    let nitrogen = molecule.atoms().next().unwrap();
    let bridgehead = nitrogen.neighbours().next().unwrap();
    for carbon in molecule
        .atoms()
        .skip(1)
        .filter(|c| c.id() != bridgehead.id())
    {
        let distance = positions
            .position(nitrogen.id())
            .distance(positions.position(carbon.id()));
        assert!(distance > 2.4, "{:?}: {distance}", carbon.id());
    }
}

#[test]
fn a_spiro_atom_is_not_flat_in_the_guess() {
    let molecule = mm_parse::smiles::molecule("C1CCC2(C1)CCCC2").unwrap();
    let positions = layout(&molecule).to_3d_guess().unwrap();
    let spiro = molecule.atoms().find(|atom| atom.degree() == 4).unwrap();
    let neighbours: Vec<Neighbour> = spiro
        .neighbours()
        .map(|n| Neighbour::Atom(n.id()))
        .collect();
    let volume = chirality_volume(&positions, spiro.id(), neighbours.try_into().unwrap()).unwrap();
    assert!(volume.abs() > 1.0, "{volume}");
}

#[test]
fn a_stereocentre_in_a_guess_is_far_from_flat() {
    let molecule = mm_parse::smiles::molecule("OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O").unwrap();
    let positions = layout(&molecule).to_3d_guess().unwrap();
    for centre in molecule.stereocentres() {
        let volume = chirality_volume(&positions, centre.centre(), centre.neighbours()).unwrap();
        assert!(volume.abs() >= 1.6, "{:?}: {volume}", centre.centre());
    }
}

#[test]
fn a_guess_of_a_ring_is_not_flat() {
    let molecule = mm_parse::smiles::molecule("C1CCCCC1").unwrap();
    let positions = layout(&molecule).to_3d_guess().unwrap();
    let (low, high) = positions.bounds().unwrap();
    assert!(high.z - low.z > 0.05);
}

#[test]
fn a_guess_is_the_same_every_time() {
    let molecule = mm_parse::smiles::molecule("OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O").unwrap();
    let first = layout(&molecule).to_3d_guess().unwrap();
    let second = layout(&molecule).to_3d_guess().unwrap();
    assert_eq!(first, second);
}

#[test]
fn a_centre_drawn_flat_gives_no_guess() {
    // All atoms are on one line, so every guess keeps them in one plane.
    // No guess can show the chirality of the centre.
    let molecule = mm_parse::smiles::molecule("F[C@](Cl)(Br)I").unwrap();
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

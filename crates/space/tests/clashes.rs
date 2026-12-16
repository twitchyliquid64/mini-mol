//! Tests for steric clashes, and for close contacts that are not clashes.

use mm_core::{AtomId, Element, Molecule};
use mm_parse::ccd::{self, CoordinateSet};
use mm_space::{CLASH_TOLERANCE, Clash, Conformer, Point3, Positions, clashes};

fn found(molecule: &Molecule, places: &[[f64; 3]], tolerance: f64) -> Vec<Clash> {
    let positions = Positions::from_points(places.iter().copied().map(Point3::from)).unwrap();
    clashes(Conformer::new(molecule, &positions).unwrap(), tolerance)
}

fn ids(molecule: &Molecule) -> Vec<AtomId> {
    molecule.atoms().map(|atom| atom.id()).collect()
}

#[test]
fn real_components_barely_clash_with_themselves() {
    // Every hydrogen is an explicit atom, and the geometries are good: the
    // twenty amino acids and five nucleotides, each with ideal and model
    // coordinates, about 1,100 atoms. A few pairs four or five bonds apart
    // are just over the usual tolerance. Most of them are two hydrogens
    // 1.79 Å apart in the ideal coordinates. No overlap exceeds the
    // tolerance by 0.2 Å.
    let files = [
        include_str!("../../parse/tests/data/ALA.cif"),
        include_str!("../../parse/tests/data/ARG.cif"),
        include_str!("../../parse/tests/data/ASN.cif"),
        include_str!("../../parse/tests/data/ASP.cif"),
        include_str!("../../parse/tests/data/CYS.cif"),
        include_str!("../../parse/tests/data/GLN.cif"),
        include_str!("../../parse/tests/data/GLU.cif"),
        include_str!("../../parse/tests/data/GLY.cif"),
        include_str!("../../parse/tests/data/HIS.cif"),
        include_str!("../../parse/tests/data/ILE.cif"),
        include_str!("../../parse/tests/data/LEU.cif"),
        include_str!("../../parse/tests/data/LYS.cif"),
        include_str!("../../parse/tests/data/MET.cif"),
        include_str!("../../parse/tests/data/PHE.cif"),
        include_str!("../../parse/tests/data/PRO.cif"),
        include_str!("../../parse/tests/data/SER.cif"),
        include_str!("../../parse/tests/data/THR.cif"),
        include_str!("../../parse/tests/data/TRP.cif"),
        include_str!("../../parse/tests/data/TYR.cif"),
        include_str!("../../parse/tests/data/VAL.cif"),
        include_str!("../../parse/tests/data/A.cif"),
        include_str!("../../parse/tests/data/C.cif"),
        include_str!("../../parse/tests/data/G.cif"),
        include_str!("../../parse/tests/data/U.cif"),
        include_str!("../../parse/tests/data/DT.cif"),
    ];
    let mut all = Vec::new();
    for file in files {
        let component = ccd::parse(file).unwrap().remove(0);
        for coordinates in [CoordinateSet::Ideal, CoordinateSet::Model] {
            let conformer = component.conformer(coordinates).unwrap();
            let found = clashes(conformer, CLASH_TOLERANCE);
            let names: Vec<_> = found
                .iter()
                .map(|clash| {
                    let (a, b) = clash.atoms;
                    (
                        component.atom_name(a),
                        component.atom_name(b),
                        clash.overlap,
                    )
                })
                .collect();
            assert!(clashes(conformer, 0.6).is_empty(), "{}", component.id());
            for (a, b, overlap) in names {
                all.push(format!(
                    "{} {coordinates:?} {a} {b} {overlap:.2}",
                    component.id()
                ));
            }
        }
    }
    assert_eq!(
        all,
        [
            "ARG Model HB2 HE 0.43",
            "ASP Model C OD2 0.54",
            "GLN Ideal H2 HG3 0.41",
            "ILE Ideal H2 HG12 0.41",
            "LEU Ideal H2 HG 0.41",
            "LYS Model CG HZ3 0.57",
            "MET Ideal H2 HG2 0.41",
            "PHE Ideal CD1 H2 0.44",
            "THR Ideal H2 HG23 0.41",
            "TYR Ideal CD1 H2 0.44",
            "VAL Ideal H2 HG13 0.41",
            "C Ideal O2 H2' 0.43",
            "C Ideal C2' O2 0.42",
        ]
    );
}

#[test]
fn atoms_nearer_than_their_radii_clash() {
    // The test measures between the carbons of two methanes. The sum of
    // their radii is 3.4 Å.
    let methanes = mm_parse::smiles::molecule("C.C").unwrap();
    let [a, b] = *ids(&methanes) else { panic!() };
    let apart = |distance: f64| {
        found(
            &methanes,
            &[[0.0; 3], [distance, 0.0, 0.0]],
            CLASH_TOLERANCE,
        )
    };

    assert!(apart(3.4).is_empty());
    // The overlap is within the tolerance.
    assert!(apart(3.1).is_empty());
    let clash = apart(2.5);
    assert_eq!(clash.len(), 1);
    assert_eq!((clash[0].atoms, clash[0].distance), ((a, b), 2.5));
    assert!((clash[0].overlap - 0.9).abs() < 1e-12);

    // The caller sets the tolerance.
    let near = [[0.0; 3], [3.1, 0.0, 0.0]];
    assert_eq!(found(&methanes, &near, 0.0).len(), 1);
    assert_eq!(
        found(&methanes, &[[0.0; 3], [3.6, 0.0, 0.0]], -0.5).len(),
        1
    );
    assert!(found(&methanes, &near, f64::NAN).is_empty());
    assert!(
        found(
            &mm_parse::smiles::molecule("").unwrap(),
            &[],
            CLASH_TOLERANCE
        )
        .is_empty()
    );
}

#[test]
fn the_worst_clash_comes_first() {
    let argons = mm_parse::smiles::molecule("[Ar].[Ar].[Ar]").unwrap();
    let [a, b, c] = *ids(&argons) else { panic!() };
    let clashes = found(
        &argons,
        &[[0.0; 3], [3.0, 0.0, 0.0], [5.0, 0.0, 0.0]],
        CLASH_TOLERANCE,
    );
    let pairs: Vec<_> = clashes.iter().map(|clash| clash.atoms).collect();
    assert_eq!(pairs, [(b, c), (a, b)]);
    assert!(clashes[0].overlap > clashes[1].overlap);
}

#[test]
fn atoms_up_to_three_bonds_apart_do_not_clash() {
    // Butane with its ends folded to 2.6 Å apart. Three bonds separate
    // them, so they do not clash. Unbonded carbons there would clash.
    let butane = mm_parse::smiles::molecule("CCCC").unwrap();
    let folded = [
        [0.0, 0.0, 0.0],
        [1.5, 0.0, 0.0],
        [2.0, 1.4, 0.0],
        [0.6, 2.5, 0.0],
    ];
    assert!(found(&butane, &folded, CLASH_TOLERANCE).is_empty());
    // A methane at the position of the last carbon clashes with all three.
    assert_eq!(
        found(
            &mm_parse::smiles::molecule("CCC.C").unwrap(),
            &folded,
            CLASH_TOLERANCE
        )
        .len(),
        3
    );

    // The ends of pentane are four bonds apart, so they can clash.
    let pentane = mm_parse::smiles::molecule("CCCCC").unwrap();
    let [first, .., last] = *ids(&pentane) else {
        panic!()
    };
    let folded = [
        [0.0, 0.0, 0.0],
        [1.5, 0.0, 0.0],
        [2.0, 1.4, 0.0],
        [1.0, 2.5, 0.0],
        [-0.3, 1.9, 0.0],
    ];
    let clash = found(&pentane, &folded, CLASH_TOLERANCE);
    assert_eq!(clash.len(), 1);
    assert_eq!(clash[0].atoms, (first, last));
}

/// Returns two waters with explicit hydrogens. The second oxygen is
/// `distance` from the first hydrogen, along its O-H bond.
fn waters(distance: f64) -> (Molecule, Vec<[f64; 3]>) {
    let molecule = mm_parse::smiles::molecule("[H]O[H].[H]O[H]").unwrap();
    let places = vec![
        [0.96, 0.0, 0.0],
        [0.0, 0.0, 0.0],
        [-0.24, 0.93, 0.0],
        [1.5 + distance, 0.0, 0.93],
        [0.96 + distance, 0.0, 0.0],
        [1.5 + distance, 0.0, -0.93],
    ];
    (molecule.into_molecule(), places)
}

#[test]
fn a_hydrogen_bond_is_not_a_clash() {
    // The hydrogen is 1.9 Å from the oxygen. The sum of their radii is 2.62 Å.
    let (molecule, places) = waters(1.9);
    assert!(found(&molecule, &places, CLASH_TOLERANCE).is_empty());

    // The same contact between a hydrogen on carbon and an oxygen clashes.
    let methane_water = mm_parse::smiles::molecule("[H]C.O").unwrap();
    let near = [[0.96, 0.0, 0.0], [0.0, 0.0, 0.0], [2.86, 0.0, 0.0]];
    let clash = found(&methane_water, &near, CLASH_TOLERANCE);
    assert_eq!(clash.len(), 1);
    assert!((clash[0].distance - 1.9).abs() < 1e-12);

    // A hydrogen bond that is much too short also clashes.
    let (molecule, places) = waters(1.2);
    let clash = found(&molecule, &places, CLASH_TOLERANCE);
    let bond = clash
        .iter()
        .find(|clash| (clash.distance - 1.2).abs() < 1e-12)
        .unwrap();
    assert!((bond.overlap - (1.10 + 1.52 - 0.6 - 1.2)).abs() < 1e-12);
}

#[test]
fn a_hydrogen_bond_without_its_hydrogen() {
    // Two waters with implicit hydrogens, with the oxygens 2.6 Å apart.
    // This is 0.44 Å less than the sum of the radii, but a hydrogen bond.
    let places = [[0.0; 3], [2.6, 0.0, 0.0]];
    assert!(
        found(
            &mm_parse::smiles::molecule("O.O").unwrap(),
            &places,
            CLASH_TOLERANCE
        )
        .is_empty()
    );
    // Two ether oxygens have no hydrogen between them, so they clash.
    let ethers = mm_parse::smiles::molecule("COC.COC").unwrap();
    let places = [
        [-1.2, 0.8, 0.0],
        [0.0, 0.0, 0.0],
        [-1.2, -0.8, 0.0],
        [3.8, 0.8, 0.0],
        [2.6, 0.0, 0.0],
        [3.8, -0.8, 0.0],
    ];
    let clash = found(&ethers, &places, CLASH_TOLERANCE);
    assert_eq!(clash.len(), 1);
    let oxygens = |molecule: &Molecule, (a, b): (AtomId, AtomId)| {
        [a, b].map(|id| molecule.atom(id).element().unwrap()) == [Element::Oxygen; 2]
    };
    assert!(oxygens(&ethers, clash[0].atoms));
}

#[test]
fn atoms_coordinated_to_a_metal_do_not_clash() {
    // A water is 2.1 Å from a zinc, at a coordination distance.
    let zinc_water = mm_parse::smiles::molecule("[Zn+2].O").unwrap();
    let places = [[0.0; 3], [2.1, 0.0, 0.0]];
    assert!(found(&zinc_water, &places, CLASH_TOLERANCE).is_empty());
    // Argon at the same position clashes.
    assert_eq!(
        found(
            &mm_parse::smiles::molecule("[Ar].O").unwrap(),
            &places,
            CLASH_TOLERANCE
        )
        .len(),
        1
    );
}

#[test]
fn clashes_between_two_parts() {
    // Put a methane 2.4 Å from a carbon of ethane. A filter for pairs with
    // one atom in each part keeps that clash.
    let molecule = mm_parse::smiles::molecule("CC.C").unwrap();
    let [_, near, methane] = *ids(&molecule) else {
        panic!()
    };
    let places = [[0.0; 3], [1.5, 0.0, 0.0], [3.9, 0.0, 0.0]];
    let all = found(&molecule, &places, CLASH_TOLERANCE);
    let between: Vec<_> = all
        .iter()
        .filter(|clash| (clash.atoms.0 == methane) != (clash.atoms.1 == methane))
        .collect();
    assert_eq!(between.len(), 1);
    assert_eq!(between[0].atoms, (near, methane));
}

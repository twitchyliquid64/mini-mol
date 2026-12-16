//! Tests for adding hydrogens with positions.

use mm_core::{Element, Matching, StereoMatching};
use mm_parse::ccd::{self, CoordinateSet};
use mm_parse::smiles;
use mm_space::{AllAtom, CLASH_TOLERANCE, Conformer, Point3, Positions, add_hydrogens, clashes};

/// Components from the CCD. Every hydrogen is an explicit atom.
const FIXTURES: &[&str] = &[
    include_str!("../../parse/tests/data/ALA.cif"),
    include_str!("../../parse/tests/data/ARG.cif"),
    include_str!("../../parse/tests/data/ASN.cif"),
    include_str!("../../parse/tests/data/GLY.cif"),
    include_str!("../../parse/tests/data/HIS.cif"),
    include_str!("../../parse/tests/data/ILE.cif"),
    include_str!("../../parse/tests/data/PHE.cif"),
    include_str!("../../parse/tests/data/PRO.cif"),
    include_str!("../../parse/tests/data/THR.cif"),
    include_str!("../../parse/tests/data/TRP.cif"),
    include_str!("../../parse/tests/data/A.cif"),
    include_str!("../../parse/tests/data/HOH.cif"),
];

fn degrees(conformer: Conformer<'_>, a: usize, vertex: usize, b: usize) -> f64 {
    let ids: Vec<_> = conformer.molecule().atoms().map(|atom| atom.id()).collect();
    conformer
        .angle(ids[a], ids[vertex], ids[b])
        .unwrap()
        .degrees()
}

#[test]
fn a_conformer_that_counts_hydrogens_is_not_all_atom() {
    let methane = smiles::parse("C").unwrap().into_molecule();
    let positions = Positions::new(&methane, |_| Point3::ORIGIN).unwrap();
    let conformer = Conformer::new(&methane, &positions).unwrap();
    let carbon = methane.atoms().next().unwrap().id();
    assert_eq!(AllAtom::new(conformer).unwrap_err().atoms, [carbon]);

    let added = add_hydrogens(conformer).unwrap();
    let all = added.all_atom();
    assert_eq!(all.molecule().formula().to_string(), "CH4");
    assert_eq!(all.molecule().len(), 5);
    // Each C–H bond is 1.09 Å long. Each pair of bonds has the tetrahedral
    // angle.
    for h in 1..5 {
        let ids: Vec<_> = all.molecule().atoms().map(|atom| atom.id()).collect();
        assert!((all.distance(ids[0], ids[h]) - 1.09).abs() < 1e-9);
        for other in h + 1..5 {
            assert!((degrees(all.conformer(), h, 0, other) - 109.47).abs() < 0.01);
        }
    }
}

#[test]
fn add_hydrogens_refuses_an_unknown_hydrogen_count() {
    let mut builder = mm_core::MoleculeBuilder::new();
    builder.add_atom(Element::Carbon);
    let carbon = builder.build(mm_core::Hydrogens::AsStated).unwrap();
    let positions = Positions::new(&carbon, |_| Point3::ORIGIN).unwrap();
    let conformer = Conformer::new(&carbon, &positions).unwrap();
    assert!(add_hydrogens(conformer).is_err());
}

#[test]
fn hydrogens_put_back_on_a_component_are_near_where_it_had_them() {
    for input in FIXTURES {
        let component = ccd::parse(input).unwrap().remove(0);
        let ideal = component.conformer(CoordinateSet::Ideal).unwrap();
        let full = component.molecule();

        // Make a copy of the component with implicit hydrogens in place of
        // hydrogen atoms.
        let mut builder = mm_core::MoleculeBuilder::new();
        let kept = builder.append(full, |atom| {
            let hydrogens = atom
                .neighbours()
                .filter(|n| n.is(Element::Hydrogen))
                .count() as u8;
            (!atom.is(Element::Hydrogen)).then_some(mm_core::Atom {
                hydrogens: Some(hydrogens),
                ..*atom
            })
        });
        let heavy = builder.build(mm_core::Hydrogens::AsStated).unwrap();
        let heavy_at: Vec<Point3> = full
            .atoms()
            .filter(|atom| kept[atom.id()].is_some())
            .map(|atom| ideal.position(atom.id()))
            .collect();
        let positions = Positions::from_points(heavy_at).unwrap();
        let conformer = Conformer::new(&heavy, &positions)
            .unwrap_or_else(|e| panic!("{}: {e}", component.id()));

        let added = add_hydrogens(conformer).unwrap();
        let all = added.all_atom();
        // The result is the same molecule, with the same stereochemistry.
        let exact = Matching {
            stereo: StereoMatching::Exact,
        };
        assert!(
            all.molecule().is_same_molecule_with(full, exact),
            "{}",
            component.id()
        );
        // The original atoms keep their positions and their ids.
        for atom in heavy.atoms() {
            assert_eq!(all.position(atom.id()), conformer.position(atom.id()));
            assert_eq!(
                all.molecule().atom(atom.id()).element().unwrap(),
                atom.element().unwrap()
            );
        }
        // If the bonds of its parent fix the position of a hydrogen, the
        // hydrogen is within 0.2 Å of a component hydrogen on that atom.
        for hydrogen in all.molecule().atoms().skip(heavy.len()) {
            let parent = hydrogen.neighbours().next().unwrap();
            let before = heavy.atom(parent.id());
            // With one bond, the torsion about it is free. With two bonds
            // and a lone pair, as on the nitrogen of proline, either side
            // is possible, and the component can have the other side.
            let either_side = before.degree() == 2
                && before.hydrogens == Some(1)
                && before.lone_pairs() == Some(1);
            if before.degree() < 2 || either_side {
                continue;
            }
            let old_parent = full
                .atoms()
                .find(|atom| kept[atom.id()] == Some(parent.id()))
                .unwrap();
            let nearest = old_parent
                .neighbours()
                .filter(|n| n.is(Element::Hydrogen))
                .map(|n| ideal.position(n.id()).distance(all.position(hydrogen.id())))
                .fold(f64::INFINITY, f64::min);
            let name = component.atom_name(old_parent.id());
            assert!(nearest < 0.2, "{} {name}: {nearest:.2} Å", component.id());
        }
        // No clash has an overlap of 0.8 Å or more.
        let worst = clashes(all.conformer(), CLASH_TOLERANCE)
            .first()
            .map_or(0.0, |clash| clash.overlap);
        assert!(worst < 0.8, "{}: {worst:.2} Å", component.id());
    }
}

#[test]
fn a_flat_atom_gets_its_hydrogens_in_its_plane() {
    // Formamide is planar. The test gives positions for its heavy atoms.
    let formamide = smiles::parse("NC=O").unwrap().into_molecule();
    let points = [[-1.16, -0.63, 0.0], [0.0, 0.0, 0.0], [1.08, -0.56, 0.0]];
    let positions = Positions::from_points(points.map(Point3::from)).unwrap();
    let conformer = Conformer::new(&formamide, &positions).unwrap();
    let added = add_hydrogens(conformer).unwrap();
    assert_eq!(added.molecule().len(), 6);
    for (_, at) in added.positions().iter() {
        assert!(at.z.abs() < 1e-9);
    }
    let all = added.all_atom();
    // The two hydrogens of N come first, then the hydrogen of C.
    assert!((degrees(all.conformer(), 3, 0, 4) - 120.0).abs() < 1e-6);
    assert!((degrees(all.conformer(), 0, 1, 5) - 120.0).abs() < 3.0);
}

#[test]
fn a_hydroxyl_hydrogen_is_staggered_against_the_adjacent_bonds() {
    // The heavy atoms of ethanol are in a zigzag.
    let ethanol = smiles::parse("CCO").unwrap().into_molecule();
    let points = [[-1.27, 0.25, 0.0], [0.0, -0.57, 0.0], [1.14, 0.29, 0.0]];
    let positions = Positions::from_points(points.map(Point3::from)).unwrap();
    let conformer = Conformer::new(&ethanol, &positions).unwrap();
    let added = add_hydrogens(conformer).unwrap();
    let all = added.all_atom();
    let ids: Vec<_> = all.molecule().atoms().map(|atom| atom.id()).collect();
    assert_eq!(all.molecule().formula().to_string(), "C2H6O");
    // The last hydrogen is on the oxygen, anti to the methyl group.
    let turn = all.dihedral(ids[0], ids[1], ids[2], ids[8]).unwrap();
    assert!((turn.degrees().abs() - 180.0).abs() < 1e-6);
    assert!((all.distance(ids[2], ids[8]) - 0.96).abs() < 1e-9);
    assert!((degrees(all.conformer(), 1, 2, 8) - 109.47).abs() < 0.01);
    assert!(clashes(all.conformer(), CLASH_TOLERANCE).is_empty());
}

#[test]
fn a_hydroxyl_hydrogen_turns_away_from_an_atom_in_its_staggered_position() {
    // Ethanol as in the test above, and a chloride ion 1.5 Å beyond the
    // staggered position of the hydroxyl hydrogen. The ion is the last
    // heavy atom, so the hydroxyl hydrogen is atom 9.
    let ethanol = smiles::parse("CCO").unwrap().into_molecule();
    let points = [[-1.27, 0.25, 0.0], [0.0, -0.57, 0.0], [1.14, 0.29, 0.0]];
    let positions = Positions::from_points(points.map(Point3::from)).unwrap();
    let alone = add_hydrogens(Conformer::new(&ethanol, &positions).unwrap()).unwrap();
    let oxygen = alone.positions().as_slice()[2];
    let staggered = alone.positions().as_slice()[8];
    let ion = staggered + (staggered - oxygen) / 0.96 * 1.5;

    let salt = smiles::parse("CCO.[Cl-]").unwrap().into_molecule();
    let with_ion = points.map(Point3::from).into_iter().chain([ion]);
    let positions = Positions::from_points(with_ion).unwrap();
    let added = add_hydrogens(Conformer::new(&salt, &positions).unwrap()).unwrap();
    let hydrogen = added.positions().as_slice()[9];
    assert!(hydrogen.distance(ion) > 2.4, "{}", hydrogen.distance(ion));
    // The hydrogen stays on the oxygen, at the tetrahedral angle.
    let all = added.all_atom();
    let ids: Vec<_> = all.molecule().atoms().map(|atom| atom.id()).collect();
    assert!((all.distance(ids[2], ids[9]) - 0.96).abs() < 1e-9);
    assert!((degrees(all.conformer(), 1, 2, 9) - 109.47).abs() < 0.01);
}

#[test]
fn a_linear_atom_gets_its_hydrogen_on_its_axis() {
    // The two carbons of acetylene are on the x axis.
    let acetylene = smiles::parse("C#C").unwrap().into_molecule();
    let points = [[0.0, 0.0, 0.0], [1.2, 0.0, 0.0]];
    let positions = Positions::from_points(points.map(Point3::from)).unwrap();
    let conformer = Conformer::new(&acetylene, &positions).unwrap();
    let added = add_hydrogens(conformer).unwrap();
    let all = added.all_atom();
    let ids: Vec<_> = all.molecule().atoms().map(|atom| atom.id()).collect();
    assert_eq!(all.molecule().formula().to_string(), "C2H2");
    // The hydrogen of each carbon is opposite the other carbon.
    assert!((degrees(all.conformer(), 2, 0, 1) - 180.0).abs() < 1e-6);
    assert!((degrees(all.conformer(), 3, 1, 0) - 180.0).abs() < 1e-6);
    assert!((all.distance(ids[0], ids[2]) - 1.09).abs() < 1e-9);
}

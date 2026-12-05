//! Hydrogens given places.

use mm_core::{Element, Matching, StereoMatching};
use mm_parse::ccd::{self, Coordinates};
use mm_parse::smiles;
use mm_space::{AllAtom, CLASH_TOLERANCE, Conformer, Point3, Positions, add_hydrogens, clashes};

/// The amino acids, as the CCD has them: every hydrogen an atom.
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
    // Four bonds of 1.09 Å, at the tetrahedral angle to each other.
    for h in 1..5 {
        let ids: Vec<_> = all.molecule().atoms().map(|atom| atom.id()).collect();
        assert!((all.distance(ids[0], ids[h]) - 1.09).abs() < 1e-9);
        for other in h + 1..5 {
            assert!((degrees(all.conformer(), h, 0, other) - 109.47).abs() < 0.01);
        }
    }
}

#[test]
fn hydrogens_not_known_cannot_be_added() {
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
        let ideal = component.conformer(Coordinates::Ideal).unwrap();
        let full = component.molecule();

        // The component with its hydrogens counted and not atoms.
        let mut builder = mm_core::MoleculeBuilder::new();
        let kept = builder.append(full, |atom| {
            let hydrogens = atom
                .neighbours()
                .filter(|n| n.element == Element::Hydrogen)
                .count() as u8;
            (atom.element != Element::Hydrogen).then_some(mm_core::Atom {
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
        // The same molecule, hand and all.
        let exact = Matching {
            stereo: StereoMatching::Exact,
        };
        assert!(
            all.molecule().is_same_molecule_with(full, exact),
            "{}",
            component.id()
        );
        // The old atoms are where they were, under the ids they had.
        for atom in heavy.atoms() {
            assert_eq!(all.position(atom.id()), conformer.position(atom.id()));
            assert_eq!(all.molecule().atom(atom.id()).element, atom.element);
        }
        // Each hydrogen whose place its neighbours fix is within 0.2 Å of
        // one of the component's own on that atom.
        for hydrogen in all.molecule().atoms().skip(heavy.len()) {
            let parent = hydrogen.neighbours().next().unwrap();
            let before = heavy.atom(parent.id());
            // One bond leaves the turn about it free. Two bonds and a
            // lone pair, as on proline's nitrogen, leave two sides to
            // choose from, and the component may have the other.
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
                .filter(|n| n.element == Element::Hydrogen)
                .map(|n| ideal.position(n.id()).distance(all.position(hydrogen.id())))
                .fold(f64::INFINITY, f64::min);
            let name = component.atom_name(old_parent.id());
            assert!(nearest < 0.2, "{} {name}: {nearest:.2} Å", component.id());
        }
        // And nothing is badly in anything's way.
        let worst = clashes(all.conformer(), CLASH_TOLERANCE)
            .first()
            .map_or(0.0, |clash| clash.overlap);
        assert!(worst < 0.8, "{}: {worst:.2} Å", component.id());
    }
}

#[test]
fn a_flat_atom_gets_its_hydrogens_in_its_plane() {
    // Formamide, flat, with its heavy atoms placed by hand.
    let formamide = smiles::parse("NC=O").unwrap().into_molecule();
    let points = [[-1.16, -0.63, 0.0], [0.0, 0.0, 0.0], [1.08, -0.56, 0.0]];
    let positions = Positions::from_points(points.map(Point3::from)).unwrap();
    let conformer = Conformer::new(&formamide, &positions).unwrap();
    let added = add_hydrogens(conformer).unwrap();
    assert_eq!(added.molecule.len(), 6);
    for (_, at) in added.positions.iter() {
        assert!(at.z.abs() < 1e-9);
    }
    let all = added.all_atom();
    // N's two hydrogens come first, then the carbon's.
    assert!((degrees(all.conformer(), 3, 0, 4) - 120.0).abs() < 1e-6);
    assert!((degrees(all.conformer(), 0, 1, 5) - 120.0).abs() < 3.0);
}

#[test]
fn a_hydroxyl_is_staggered_against_the_bonds_next_door() {
    // Ethanol's heavy atoms in a zigzag.
    let ethanol = smiles::parse("CCO").unwrap().into_molecule();
    let points = [[-1.27, 0.25, 0.0], [0.0, -0.57, 0.0], [1.14, 0.29, 0.0]];
    let positions = Positions::from_points(points.map(Point3::from)).unwrap();
    let conformer = Conformer::new(&ethanol, &positions).unwrap();
    let added = add_hydrogens(conformer).unwrap();
    let all = added.all_atom();
    let ids: Vec<_> = all.molecule().atoms().map(|atom| atom.id()).collect();
    assert_eq!(all.molecule().formula().to_string(), "C2H6O");
    // The last hydrogen is the oxygen's, anti to the methyl.
    let turn = all.dihedral(ids[0], ids[1], ids[2], ids[8]).unwrap();
    assert!((turn.degrees().abs() - 180.0).abs() < 1e-6);
    assert!((all.distance(ids[2], ids[8]) - 0.96).abs() < 1e-9);
    assert!((degrees(all.conformer(), 1, 2, 8) - 109.47).abs() < 0.01);
    assert!(clashes(all.conformer(), CLASH_TOLERANCE).is_empty());
}

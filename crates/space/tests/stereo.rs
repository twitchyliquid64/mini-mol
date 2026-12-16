//! Tests for stereochemistry and coordinates. A conformer is rejected if
//! its coordinates disagree with the stereochemistry of its molecule.
//! Stereochemistry read from coordinates agrees with the coordinates.

use mm_core::{AtomId, BondOrder, Element, Molecule};
use mm_space::{
    Angle, Conformer, ConformerError, Direction, Disagreement, Point3, Positions, Rigid, Vec3,
    perceive_stereo,
};

/// Returns positions with each atom of `molecule` at the position given
/// for its element. Atoms of other elements, such as carbon, are at the
/// origin.
fn by_element(molecule: &Molecule, places: &[(Element, [f64; 3])]) -> Positions {
    Positions::new(molecule, |atom| {
        places
            .iter()
            .find(|(element, _)| *element == atom.element)
            .map_or(Point3::ORIGIN, |&(_, place)| place.into())
    })
    .unwrap()
}

/// Four corners of a cube centred on the origin. They are the vertices of
/// a regular tetrahedron. In a view from the fluorine, the chlorine,
/// bromine and iodine run anticlockwise: `F[C@](Cl)(Br)I`.
const HALOGENS: [(Element, [f64; 3]); 4] = [
    (Element::Fluorine, [1.0, 1.0, 1.0]),
    (Element::Chlorine, [1.0, -1.0, -1.0]),
    (Element::Bromine, [-1.0, 1.0, -1.0]),
    (Element::Iodine, [-1.0, -1.0, 1.0]),
];

fn mirrored(positions: &Positions) -> Positions {
    Positions::from_points(
        positions
            .as_slice()
            .iter()
            .map(|p| Point3::new(-p.x, p.y, p.z)),
    )
    .unwrap()
}

fn centres(molecule: &Molecule) -> Vec<AtomId> {
    molecule
        .atoms()
        .filter(|atom| atom.element == Element::Carbon)
        .map(|atom| atom.id())
        .collect()
}

fn stereo_error(molecule: &Molecule, positions: &Positions) -> mm_space::StereoMismatch {
    match Conformer::new(molecule, positions) {
        Err(ConformerError::Stereo(mismatch)) => mismatch,
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_conformer_has_the_chirality_its_molecule_specifies() {
    let left = mm_parse::smiles::molecule("F[C@](Cl)(Br)I").unwrap();
    let right = mm_parse::smiles::molecule("F[C@@](Cl)(Br)I").unwrap();
    let unstated = mm_parse::smiles::molecule("FC(Cl)(Br)I").unwrap();
    let positions = by_element(&left, &HALOGENS);
    let carbon = centres(&left)[0];

    assert!(Conformer::new(&left, &positions).is_ok());
    assert!(Conformer::new(&unstated, &positions).is_ok());
    let mismatch = stereo_error(&right, &positions);
    assert_eq!(mismatch.centres, [(carbon, Disagreement::Opposite)]);
    assert!(mismatch.bonds.is_empty());
    assert_eq!(
        mismatch.to_string(),
        "the coordinates do not show the stereo stated at 1 tetrahedral centre and 0 double bonds"
    );

    // The mirror image agrees with the other enantiomer.
    let mirror = mirrored(&positions);
    assert!(Conformer::new(&right, &mirror).is_ok());
    assert!(Conformer::new(&left, &mirror).is_err());
}

#[test]
fn the_same_centre_however_it_is_written() {
    // One molecule written with its neighbours in different orders. Each
    // gives the same configuration, and the same coordinates agree.
    let positions_of = |molecule: &Molecule| by_element(molecule, &HALOGENS);
    for same in ["Cl[C@@](F)(Br)I", "I[C@](F)(Br)Cl", "[C@](F)(Cl)(Br)I"] {
        let molecule = mm_parse::smiles::molecule(same).unwrap();
        assert!(
            molecule.is_same_molecule(&mm_parse::smiles::molecule("F[C@](Cl)(Br)I").unwrap()),
            "{same}"
        );
        assert!(
            Conformer::new(&molecule, &positions_of(&molecule)).is_ok(),
            "{same}"
        );
    }
}

#[test]
fn moving_a_conformer_keeps_its_chirality() {
    let molecule = mm_parse::smiles::molecule("F[C@](Cl)(Br)I").unwrap();
    let positions = by_element(&molecule, &HALOGENS);
    let axis = Vec3::new(0.3, -1.0, 2.0).direction().unwrap();
    let motion = Rigid::rotation(axis, Angle::from_degrees(123.0))
        .then(Rigid::translation(Vec3::new(10.0, -4.0, 0.5)))
        .then(Rigid::rotation(Direction::X, Angle::from_degrees(-71.0)));
    let moved = positions.moved(&motion).unwrap();
    let conformer = Conformer::new(&molecule, &moved).unwrap();

    let [f, c, cl, br, _] = *conformer
        .molecule()
        .atoms()
        .map(|a| a.id())
        .collect::<Vec<_>>()
    else {
        panic!()
    };
    assert!((conformer.distance(c, f) - 3f64.sqrt()).abs() < 1e-12);
    assert!((conformer.angle(f, c, cl).unwrap().degrees() - 109.4712).abs() < 1e-4);
    let before = Conformer::new(&molecule, &positions).unwrap();
    let turn = |conformer: Conformer| conformer.dihedral(f, c, cl, br).unwrap().degrees();
    assert!((turn(before) - turn(conformer)).abs() < 1e-9);
}

#[test]
fn stereo_is_read_from_coordinates() {
    let unstated = mm_parse::smiles::molecule("FC(Cl)(Br)I").unwrap();
    let positions = by_element(&unstated, &HALOGENS);
    let read_from = |positions: &Positions| {
        let perceived = perceive_stereo(&unstated, positions, centres(&unstated), []).unwrap();
        assert!(perceived.unclear_centres.is_empty());
        // The result has the same atoms and bonds, with the same ids.
        assert_eq!(perceived.molecule.len(), unstated.len());
        for (new, old) in perceived.molecule.bonds().zip(unstated.bonds()) {
            assert_eq!((new.atoms(), new.order()), (old.atoms(), old.order()));
        }
        assert!(Conformer::new(&perceived.molecule, positions).is_ok());
        perceived.molecule
    };
    assert!(
        read_from(&positions)
            .is_same_molecule(&mm_parse::smiles::molecule("F[C@](Cl)(Br)I").unwrap())
    );
    assert!(
        read_from(&mirrored(&positions))
            .is_same_molecule(&mm_parse::smiles::molecule("F[C@@](Cl)(Br)I").unwrap())
    );

    // With no requested centres, no stereochemistry is recorded.
    let asked_nothing = perceive_stereo(&unstated, &positions, [], []).unwrap();
    assert_eq!(&asked_nothing.molecule, unstated.as_molecule());
}

#[test]
fn an_implicit_hydrogen_is_taken_to_be_opposite_the_other_neighbours() {
    // Use the same positions without the iodine. An implicit hydrogen is at
    // the corner of the iodine.
    let stated = mm_parse::smiles::molecule("F[C@H](Cl)Br").unwrap();
    let unstated = mm_parse::smiles::molecule("FC(Cl)Br").unwrap();
    let positions = by_element(&unstated, &HALOGENS);
    assert!(Conformer::new(&stated, &positions).is_ok());
    assert!(
        Conformer::new(
            &mm_parse::smiles::molecule("F[C@@H](Cl)Br").unwrap(),
            &positions
        )
        .is_err()
    );

    let perceived = perceive_stereo(&unstated, &positions, centres(&unstated), []).unwrap();
    assert!(perceived.molecule.is_same_molecule(&stated));

    // A lone pair is also opposite, as on the sulfur of a sulfoxide.
    let sulfoxide = mm_parse::smiles::molecule("C[S@](=O)CC").unwrap();
    let unstated = mm_parse::smiles::molecule("CS(=O)CC").unwrap();
    let sulfur = unstated
        .atoms()
        .find(|a| a.element == Element::Sulfur)
        .unwrap()
        .id();
    let places = [
        [1.0, 1.0, 1.0],
        [0.0; 3],
        [1.0, -1.0, -1.0],
        [-1.0, 1.0, -1.0],
        [-2.0, 2.0, -2.0],
    ];
    let positions = Positions::from_points(places.map(Point3::from)).unwrap();
    let perceived = perceive_stereo(&unstated, &positions, [sulfur], []).unwrap();
    assert_eq!(perceived.molecule.stereocentres().len(), 1);
    let mirror = perceive_stereo(&unstated, &mirrored(&positions), [sulfur], []).unwrap();
    assert!(!perceived.molecule.is_same_molecule(&mirror.molecule));
    assert!(
        perceived.molecule.is_same_molecule(&sulfoxide)
            != mirror.molecule.is_same_molecule(&sulfoxide)
    );
}

#[test]
fn a_flat_centre_has_no_chirality() {
    let flat = [
        (Element::Fluorine, [1.0, 0.0, 0.0]),
        (Element::Chlorine, [0.0, 1.0, 0.0]),
        (Element::Bromine, [-1.0, 0.0, 0.0]),
        (Element::Iodine, [0.0, -1.0, 0.02]),
    ];
    let stated = mm_parse::smiles::molecule("F[C@](Cl)(Br)I").unwrap();
    let positions = by_element(&stated, &flat);
    let carbon = centres(&stated)[0];
    assert_eq!(
        stereo_error(&stated, &positions).centres,
        [(carbon, Disagreement::NotShown)]
    );

    // Perception keeps the stated configuration and lists the centre.
    let perceived = perceive_stereo(&stated, &positions, [carbon], []).unwrap();
    assert_eq!(perceived.unclear_centres, [carbon]);
    assert_eq!(&perceived.molecule, stated.as_molecule());

    // If three atoms are coplanar with the centre, no position is left.
    let unstated = mm_parse::smiles::molecule("FC(Cl)Br").unwrap();
    let trigonal = [
        (Element::Fluorine, [1.0, 0.0, 0.0]),
        (Element::Chlorine, [-0.5, 0.866, 0.0]),
        (Element::Bromine, [-0.5, -0.866, 0.0]),
    ];
    let positions = by_element(&unstated, &trigonal);
    let carbon = centres(&unstated)[0];
    let perceived = perceive_stereo(&unstated, &positions, [carbon], []).unwrap();
    assert_eq!(perceived.unclear_centres, [carbon]);
    assert!(perceived.molecule.stereocentres().is_empty());
}

#[test]
fn atoms_that_cannot_be_stereocentres_get_no_configuration() {
    // A methyl carbon has three implicit hydrogens, and an alkene carbon
    // has too few neighbours. Neither gets a configuration.
    let propene = mm_parse::smiles::molecule("CC=C").unwrap();
    let positions = Positions::from_points(
        [[0.0, 0.0, 0.0], [1.5, 0.0, 0.0], [2.2, 1.1, 0.0]].map(Point3::from),
    )
    .unwrap();
    let all: Vec<AtomId> = propene.atoms().map(|a| a.id()).collect();
    let perceived = perceive_stereo(&propene, &positions, all.clone(), []).unwrap();
    assert_eq!(perceived.unclear_centres, all);
    assert_eq!(&perceived.molecule, propene.as_molecule());
}

/// Returns positions for planar but-2-ene. If `trans` is true, the last
/// carbon is on the opposite side of the double bond from the first.
/// Otherwise it is on the same side.
fn butene(trans: bool) -> Positions {
    let side = if trans { -1.0 } else { 1.0 };
    Positions::from_points(
        [
            [-0.7, 1.2, 0.0],
            [0.0, 0.0, 0.0],
            [1.3, 0.0, 0.0],
            [2.0, 1.2 * side, 0.0],
        ]
        .map(Point3::from),
    )
    .unwrap()
}

#[test]
fn a_conformer_has_the_double_bonds_its_molecule_states() {
    let trans = mm_parse::smiles::molecule("C/C=C/C").unwrap();
    let cis = mm_parse::smiles::molecule(r"C/C=C\C").unwrap();
    let double = trans
        .bonds()
        .find(|b| b.order() == BondOrder::Double)
        .unwrap()
        .id();

    assert!(Conformer::new(&trans, &butene(true)).is_ok());
    assert!(Conformer::new(&cis, &butene(false)).is_ok());
    let mismatch = stereo_error(&cis, &butene(true));
    assert_eq!(mismatch.bonds, [(double, Disagreement::Opposite)]);
    assert!(mismatch.centres.is_empty());

    let unstated = mm_parse::smiles::molecule("CC=CC").unwrap();
    for (positions, stated) in [(butene(true), &trans), (butene(false), &cis)] {
        let perceived = perceive_stereo(&unstated, &positions, [], [double]).unwrap();
        assert!(perceived.unclear_bonds.is_empty());
        assert!(perceived.molecule.is_same_molecule(stated));
        assert!(Conformer::new(&perceived.molecule, &positions).is_ok());
    }
}

#[test]
fn a_twisted_double_bond_is_neither_cis_nor_trans() {
    let trans = mm_parse::smiles::molecule("C/C=C/C").unwrap();
    let twisted = Positions::from_points(
        [
            [-0.7, 1.2, 0.0],
            [0.0, 0.0, 0.0],
            [1.3, 0.0, 0.0],
            [2.0, 0.0, 1.2],
        ]
        .map(Point3::from),
    )
    .unwrap();
    let mismatch = stereo_error(&trans, &twisted);
    assert_eq!(mismatch.bonds.len(), 1);
    assert_eq!(mismatch.bonds[0].1, Disagreement::NotShown);

    let unstated = mm_parse::smiles::molecule("CC=CC").unwrap();
    let bonds: Vec<_> = unstated.bonds().map(|b| b.id()).collect();
    let perceived = perceive_stereo(&unstated, &twisted, [], bonds.clone()).unwrap();
    // The double bond is twisted, and the others are single.
    assert_eq!(perceived.unclear_bonds, bonds);
    assert_eq!(&perceived.molecule, unstated.as_molecule());
}

#[test]
fn positions_must_be_for_the_molecule() {
    let ethane = mm_parse::smiles::molecule("CC").unwrap();
    let one = Positions::from_points([Point3::ORIGIN]).unwrap();
    let err = Conformer::new(&ethane, &one).unwrap_err();
    assert_eq!(
        err.to_string(),
        "positions for 1 atoms do not fit a molecule of 2 atoms"
    );
    assert!(perceive_stereo(&ethane, &one, [], []).is_err());
}

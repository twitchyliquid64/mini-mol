//! The coordinates of real components, and the stereo read from them.

use mm_core::{AtomId, Molecule};
use mm_parse::ccd::{self, Component, CoordinateSet, NoConformer};
use mm_parse::{cif, smiles};
use mm_space::Disagreement;

/// Every fixture: the twenty amino acids, five nucleotides, benzene, water
/// and the chloride ion.
const FIXTURES: &[&str] = &[
    include_str!("data/ALA.cif"),
    include_str!("data/ARG.cif"),
    include_str!("data/ASN.cif"),
    include_str!("data/ASP.cif"),
    include_str!("data/CYS.cif"),
    include_str!("data/GLN.cif"),
    include_str!("data/GLU.cif"),
    include_str!("data/GLY.cif"),
    include_str!("data/HIS.cif"),
    include_str!("data/ILE.cif"),
    include_str!("data/LEU.cif"),
    include_str!("data/LYS.cif"),
    include_str!("data/MET.cif"),
    include_str!("data/PHE.cif"),
    include_str!("data/PRO.cif"),
    include_str!("data/SER.cif"),
    include_str!("data/THR.cif"),
    include_str!("data/TRP.cif"),
    include_str!("data/TYR.cif"),
    include_str!("data/VAL.cif"),
    include_str!("data/A.cif"),
    include_str!("data/C.cif"),
    include_str!("data/G.cif"),
    include_str!("data/U.cif"),
    include_str!("data/DT.cif"),
    include_str!("data/BNZ.cif"),
    include_str!("data/HOH.cif"),
    include_str!("data/CL.cif"),
];

fn component(input: &str) -> Component {
    ccd::parse(input).unwrap().remove(0)
}

/// The canonical SMILES strings the component's file gives for it, which
/// state its stereo.
fn stated_smiles(input: &str) -> Vec<String> {
    let block = cif::parse(input).unwrap().remove(0);
    let Some(descriptors) = block.category("pdbx_chem_comp_descriptor") else {
        return Vec::new();
    };
    descriptors
        .rows()
        .filter(|row| row.get("type").and_then(cif::Value::as_text) == Some("SMILES_CANONICAL"))
        .map(|row| row.get("descriptor").unwrap().as_text().unwrap().to_owned())
        .collect()
}

/// How many atoms the file marks `R` or `S`.
fn marked_centres(input: &str) -> usize {
    let block = cif::parse(input).unwrap().remove(0);
    let atoms = block.category("chem_comp_atom").unwrap();
    atoms
        .rows()
        .filter(|row| {
            let config = row.get("pdbx_stereo_config").and_then(cif::Value::as_text);
            matches!(config, Some("R" | "S"))
        })
        .count()
}

#[test]
fn every_fixture_has_both_sets_of_coordinates() {
    for input in FIXTURES {
        let component = component(input);
        let id = component.id();
        for coordinates in [CoordinateSet::Ideal, CoordinateSet::Model] {
            let positions = component.positions(coordinates).expect(id);
            assert_eq!(positions.len(), component.molecule().len(), "{id}");
            assert!(component.conformer(coordinates).is_ok(), "{id}");
        }
        assert_eq!(component.stereo_from(), Some(CoordinateSet::Ideal), "{id}");
    }
}

#[test]
fn bonded_atoms_are_a_bond_length_apart() {
    // This fails if a coordinate goes to the wrong atom or axis.
    for input in FIXTURES {
        let component = component(input);
        for coordinates in [CoordinateSet::Ideal, CoordinateSet::Model] {
            let conformer = component.conformer(coordinates).unwrap();
            for bond in component.molecule().bonds() {
                let (a, b) = bond.atoms();
                let length = conformer.distance(a, b);
                assert!(
                    (0.7..2.0).contains(&length),
                    "{} {}-{}: {length}",
                    component.id(),
                    component.atom_name(a),
                    component.atom_name(b)
                );
            }
        }
    }
}

#[test]
fn glycine_as_the_file_has_it() {
    let glycine = component(include_str!("data/GLY.cif"));
    let ideal = glycine.conformer(CoordinateSet::Ideal).unwrap();
    let [n, ca, c, o] = ["N", "CA", "C", "O"].map(|name| glycine.atom(name).unwrap());
    let block = cif::parse(include_str!("data/GLY.cif")).unwrap().remove(0);
    let row = block.category("chem_comp_atom").unwrap().rows().nth(1);
    let stated = |column| -> f64 {
        let value = row.as_ref().unwrap().get(column).unwrap();
        value.as_text().unwrap().parse().unwrap()
    };
    let at = ideal.position(ca);
    assert_eq!(
        (at.x, at.y, at.z),
        (
            stated("pdbx_model_Cartn_x_ideal"),
            stated("pdbx_model_Cartn_y_ideal"),
            stated("pdbx_model_Cartn_z_ideal")
        )
    );
    let model = glycine
        .positions(CoordinateSet::Model)
        .unwrap()
        .position(ca);
    assert_eq!(model.x, stated("model_Cartn_x"));

    assert!((ideal.distance(ca, c) - 1.5).abs() < 0.05);
    assert!((ideal.angle(n, ca, c).unwrap().degrees() - 109.5).abs() < 5.0);
    // The carboxyl group is planar at its carbon.
    assert!((ideal.angle(ca, c, o).unwrap().degrees() - 120.0).abs() < 5.0);
}

#[test]
fn stereo_is_stated_where_the_file_marks_it() {
    for input in FIXTURES {
        let component = component(input);
        assert_eq!(
            component.molecule().stereocentres().len(),
            marked_centres(input),
            "{}",
            component.id()
        );
        assert!(component.unclear_centres().is_empty(), "{}", component.id());
        assert!(component.unclear_bonds().is_empty(), "{}", component.id());
    }
    let centres = |input| component(input).molecule().stereocentres().len();
    assert_eq!(centres(include_str!("data/GLY.cif")), 0);
    assert_eq!(centres(include_str!("data/ALA.cif")), 1);
    assert_eq!(centres(include_str!("data/ILE.cif")), 2);
    assert_eq!(centres(include_str!("data/THR.cif")), 2);
    assert_eq!(centres(include_str!("data/A.cif")), 4);
}

#[test]
fn the_stereo_read_is_the_stereo_the_files_smiles_state() {
    // The chirality of each centre comes only from the coordinates. The
    // SMILES in the file give the expected chirality independently.
    let mut compared = 0;
    for input in FIXTURES {
        let component = component(input);
        for stated in stated_smiles(input) {
            let Ok(read) = smiles::parse(&stated) else {
                panic!("{}: cannot read {stated}", component.id());
            };
            assert!(
                component.molecule().is_same_molecule(read.molecule()),
                "{}: {stated}",
                component.id()
            );
            compared += 1;
        }
    }
    assert!(compared >= 2 * 25, "{compared}");
}

#[test]
fn alanine_is_l_alanine() {
    let read = |s| smiles::parse(s).unwrap().into_molecule();
    let alanine: Molecule = component(include_str!("data/ALA.cif")).into_molecule();
    assert!(alanine.is_same_molecule(&read("C[C@H](N)C(=O)O")));
    assert!(!alanine.is_same_molecule(&read("C[C@@H](N)C(=O)O")));
    assert!(!alanine.is_same_molecule(&read("CC(N)C(=O)O")));
}

/// A component of one carbon with four halogens about it, marked a
/// stereocentre, with the coordinates given.
fn halomethane(columns: &str, rows: [&str; 5]) -> String {
    let mut text = format!(
        "data_X\n_chem_comp.id X\nloop_\n_chem_comp_atom.atom_id\n\
         _chem_comp_atom.type_symbol\n_chem_comp_atom.charge\n\
         _chem_comp_atom.pdbx_stereo_config\n{columns}"
    );
    let atoms = [
        "C1 C 0 S",
        "F1 F 0 N",
        "CL1 CL 0 N",
        "BR1 BR 0 N",
        "I1 I 0 N",
    ];
    for (atom, coordinates) in atoms.iter().zip(rows) {
        text += &format!("{atom} {coordinates}\n");
    }
    text += "loop_\n_chem_comp_bond.atom_id_1\n_chem_comp_bond.atom_id_2\n\
             _chem_comp_bond.value_order\nC1 F1 SING\nC1 CL1 SING\nC1 BR1 SING\nC1 I1 SING\n";
    text
}

const IDEAL: &str = "_chem_comp_atom.pdbx_model_Cartn_x_ideal\n\
                     _chem_comp_atom.pdbx_model_Cartn_y_ideal\n\
                     _chem_comp_atom.pdbx_model_Cartn_z_ideal\n";
const MODEL: &str = "_chem_comp_atom.model_Cartn_x\n_chem_comp_atom.model_Cartn_y\n\
                     _chem_comp_atom.model_Cartn_z\n";

/// `F[C@](Cl)(Br)I`.
const ONE_HAND: [&str; 5] = ["0 0 0", "1 1 1", "1 -1 -1", "-1 1 -1", "-1 -1 1"];
/// Its mirror image.
const OTHER_HAND: [&str; 5] = ["0 0 0", "-1 1 1", "-1 -1 -1", "1 1 -1", "1 -1 1"];

fn read(text: &str) -> Component {
    Component::from_block(&cif::parse(text).unwrap().remove(0)).unwrap()
}

fn carbon(component: &Component) -> AtomId {
    component.atom("C1").unwrap()
}

#[test]
fn stereo_comes_from_whichever_coordinates_there_are() {
    let smiles = |s| smiles::parse(s).unwrap().into_molecule();
    let one = smiles("F[C@](Cl)(Br)I");
    let other = smiles("F[C@@](Cl)(Br)I");

    let ideal = read(&halomethane(IDEAL, ONE_HAND));
    assert_eq!(ideal.stereo_from(), Some(CoordinateSet::Ideal));
    assert!(ideal.molecule().is_same_molecule(&one));
    assert!(ideal.conformer(CoordinateSet::Ideal).is_ok());
    assert_eq!(
        ideal.conformer(CoordinateSet::Model).unwrap_err(),
        NoConformer::NotGiven
    );
    assert!(ideal.positions(CoordinateSet::Model).is_none());

    let model = read(&halomethane(MODEL, OTHER_HAND));
    assert_eq!(model.stereo_from(), Some(CoordinateSet::Model));
    assert!(model.molecule().is_same_molecule(&other));
    assert!(model.conformer(CoordinateSet::Model).is_ok());

    // With no coordinates, the molecule has no stereo. The component
    // reports the centres that it did not read.
    let neither = read(&halomethane("", [""; 5]));
    assert_eq!(neither.stereo_from(), None);
    assert!(neither.molecule().stereocentres().is_empty());
    assert_eq!(neither.unclear_centres(), [carbon(&neither)]);
}

#[test]
fn coordinates_missing_for_one_atom_are_not_given() {
    let mut rows = ONE_HAND;
    rows[3] = "? ? ?";
    let partial = read(&halomethane(IDEAL, rows));
    assert!(partial.positions(CoordinateSet::Ideal).is_none());
    assert_eq!(partial.stereo_from(), None);
    assert_eq!(partial.unclear_centres(), [carbon(&partial)]);
}

#[test]
fn coordinates_with_the_opposite_chirality_give_a_stereo_mismatch() {
    let rows: Vec<String> = ONE_HAND
        .iter()
        .zip(OTHER_HAND)
        .map(|(ideal, model)| format!("{ideal} {model}"))
        .collect();
    let rows: [&str; 5] = std::array::from_fn(|i| rows[i].as_str());
    let both = read(&halomethane(&format!("{IDEAL}{MODEL}"), rows));

    // The reader uses the ideal coordinates. The model coordinates show
    // the opposite chirality.
    assert_eq!(both.stereo_from(), Some(CoordinateSet::Ideal));
    assert!(both.conformer(CoordinateSet::Ideal).is_ok());
    let Err(NoConformer::Stereo(mismatch)) = both.conformer(CoordinateSet::Model) else {
        panic!()
    };
    assert_eq!(mismatch.centres, [(carbon(&both), Disagreement::Opposite)]);
}

#[test]
fn a_centre_the_coordinates_do_not_show_is_left_unstated() {
    let flat = ["0 0 0", "1 0 0", "0 1 0", "-1 0 0", "0 -1 0"];
    let component = read(&halomethane(IDEAL, flat));
    assert_eq!(component.stereo_from(), Some(CoordinateSet::Ideal));
    assert!(component.molecule().stereocentres().is_empty());
    assert_eq!(component.unclear_centres(), [carbon(&component)]);
    assert!(component.conformer(CoordinateSet::Ideal).is_ok());
}

#[test]
fn a_coordinate_that_is_not_a_number_is_an_error() {
    for bad in ["x", "nan", "inf"] {
        let mut rows = ONE_HAND;
        let row = format!("1 {bad} 1");
        rows[1] = &row;
        let text = halomethane(IDEAL, rows);
        let err = Component::from_block(&cif::parse(&text).unwrap().remove(0)).unwrap_err();
        assert_eq!(
            err.kind,
            ccd::ComponentErrorKind::InvalidCoordinate {
                atom: "F1".into(),
                value: bad.into()
            }
        );
    }
}

#[test]
fn ideal_coordinates_superpose_onto_model_coordinates() {
    // Benzene is rigid. Its ideal shape and its shape in a structure are
    // the same shape at two different positions.
    let benzene = component(include_str!("data/BNZ.cif"));
    let ideal = benzene.positions(CoordinateSet::Ideal).unwrap();
    let model = benzene.positions(CoordinateSet::Model).unwrap();
    assert!(ideal.rmsd(model).unwrap() > 5.0);
    let fit = ideal.superposition_onto(model).unwrap();
    assert!(fit.rmsd < 0.1, "{}", fit.rmsd);

    // Alanine can rotate about its bonds, so its two shapes differ. After
    // superposition they are close, and the moved shape is still alanine.
    let alanine = component(include_str!("data/ALA.cif"));
    let ideal = alanine.positions(CoordinateSet::Ideal).unwrap();
    let model = alanine.positions(CoordinateSet::Model).unwrap();
    let fit = ideal.superposition_onto(model).unwrap();
    assert!(fit.rmsd > 0.1 && fit.rmsd < 1.5, "{}", fit.rmsd);
    let moved = ideal.moved(&fit.motion).unwrap();
    assert!((moved.rmsd(model).unwrap() - fit.rmsd).abs() < 1e-9);
    assert!(mm_space::Conformer::new(alanine.molecule(), &moved).is_ok());
}

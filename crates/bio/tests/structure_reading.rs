//! Tests that read small mmCIF files made from components. Each test
//! checks one behaviour of the reader.

mod common;

use common::{ATOM_SITE, alone, library, row};
use mm_bio::structure::{Alternates, Error, Library, Structure};
use mm_core::{Geometry, Matching, StereoMatching};
use mm_parse::ccd::{Component, CoordinateSet};
use mm_parse::mmcif;
use mm_space::{Disagreement, Point3};

fn mirrored(at: Point3) -> Point3 {
    Point3::new(-at.x, at.y, at.z)
}

fn is_hydrogen(component: &Component, name: &str) -> bool {
    let atom = component.atom(name).unwrap();
    component
        .molecule()
        .atom(atom)
        .is(mm_core::Element::Hydrogen)
}

/// The components of the fixtures that have ideal coordinates and more
/// than one atom.
fn components(library: &Library) -> Vec<&Component> {
    let ids = [
        "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS", "MET",
        "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL", "A", "C", "G", "U", "DT", "BNZ", "NAG",
        "EOH", "FUM", "HOH",
    ];
    ids.iter().map(|id| library.get(id).unwrap()).collect()
}

#[test]
fn a_structure_of_one_complete_component_reads_as_that_component() {
    let library = library();
    for component in components(&library) {
        let text = alone(component, |_| true, |at| at);
        let structure = Structure::parse(&text, &library).unwrap();
        let exact = Matching {
            stereo: StereoMatching::Exact,
        };
        assert!(
            structure
                .molecule()
                .is_same_molecule_with(component.molecule(), exact),
            "{}",
            component.id()
        );
        assert!(structure.departures().centres.is_empty());
        assert!(structure.departures().bonds.is_empty());
        assert!(structure.missing_atoms().is_empty());
        assert!(structure.unread().is_empty());
    }
}

#[test]
fn a_component_without_its_hydrogens_has_the_same_atoms_and_stereo() {
    let library = library();
    for component in components(&library) {
        let text = alone(component, |name| !is_hydrogen(component, name), |at| at);
        let structure = Structure::parse(&text, &library).unwrap();
        let molecule = structure.molecule();
        // The hydrogens are kept as counts. They are not lost.
        assert_eq!(molecule.formula(), component.molecule().formula());
        assert!(molecule.atoms().all(|atom| atom.hydrogens.is_some()));
        assert!(structure.missing_atoms().is_empty(), "{}", component.id());
        // A centre keeps its chirality when one of its hydrogens is implicit.
        let centres = component
            .molecule()
            .stereocentres()
            .iter()
            .filter(|centre| {
                let hydrogens = component
                    .molecule()
                    .atom(centre.centre())
                    .neighbours()
                    .filter(|n| n.is(mm_core::Element::Hydrogen))
                    .count();
                hydrogens <= 1
            })
            .count();
        assert_eq!(
            molecule.stereocentres().len(),
            centres,
            "{}",
            component.id()
        );
        assert!(structure.departures().centres.is_empty());
        assert!(structure.departures().bonds.is_empty());
    }
}

#[test]
fn a_mirrored_component_is_read_as_its_mirror_image() {
    let library = library();
    for component in components(&library) {
        for keep_hydrogens in [true, false] {
            let text = alone(
                component,
                |name| keep_hydrogens || !is_hydrogen(component, name),
                mirrored,
            );
            let structure = Structure::parse(&text, &library).unwrap();
            let molecule = structure.molecule();
            let centres = &structure.departures().centres;
            assert_eq!(centres.len(), molecule.stereocentres().len());
            assert!(
                centres
                    .iter()
                    .all(|&(_, how)| how == Disagreement::Opposite)
            );
            // A mirror image does not change the geometry of a double bond.
            assert!(structure.departures().bonds.is_empty());
            structure.conformer();
        }
    }
}

#[test]
fn a_double_bond_is_read_as_the_model_shows_it() {
    let library = library();
    let fumarate = library.get("FUM").unwrap();
    let double = |structure: &Structure| {
        let molecule = structure.molecule();
        let [c4, c5, c, c6] =
            ["C4", "C5", "C", "C6"].map(|name| structure.atom(structure.residues()[0].id(), name));
        let bond = molecule.bond_between(c4.unwrap(), c5.unwrap()).unwrap();
        (bond.id(), bond.geometry(c.unwrap(), c6.unwrap()))
    };

    let text = alone(fumarate, |_| true, |at| at);
    let trans = Structure::parse(&text, &library).unwrap();
    assert_eq!(double(&trans).1, Some(Geometry::Trans));
    assert!(trans.departures().bonds.is_empty());

    // Rotate one end of the molecule 180° about the double bond. The model
    // is then maleate, but the file still calls it FUM.
    let ideal = fumarate.positions(CoordinateSet::Ideal).unwrap();
    let [c4, c5] = ["C4", "C5"].map(|name| ideal.position(fumarate.atom(name).unwrap()));
    let axis = (c5 - c4).direction().unwrap();
    let turn = mm_space::Rigid::rotation_about(c4, axis, mm_space::Angle::STRAIGHT);
    let far_side = ["C5", "C6", "O7", "O8", "H5", "HO8"];
    let mut text = format!("data_ONE\n{ATOM_SITE}");
    for (atom, at) in ideal.iter() {
        let name = fumarate.atom_name(atom);
        let at = match far_side.contains(&name) {
            true => at,
            // C4 is on the axis, so the rotation does not move it.
            false => turn.apply(at),
        };
        text.push_str(&row(name, "FUM", at, 1));
    }
    let cis = Structure::parse(&text, &library).unwrap();
    let (bond, geometry) = double(&cis);
    assert_eq!(geometry, Some(Geometry::Cis));
    assert_eq!(cis.departures().bonds, [(bond, Disagreement::Opposite)]);
    cis.conformer();
}

/// Returns an mmCIF file of alanine with one model for each of `shapes`.
/// Each shape transforms the ideal coordinates.
fn models(alanine: &Component, shapes: &[&dyn Fn(Point3) -> Point3]) -> String {
    let ideal = alanine.positions(CoordinateSet::Ideal).unwrap();
    let mut text = format!("data_MODELS\n{ATOM_SITE}");
    for (model, shape) in shapes.iter().enumerate() {
        for (atom, at) in ideal.iter() {
            text.push_str(&row(
                alanine.atom_name(atom),
                "ALA",
                shape(at),
                model as u32 + 1,
            ));
        }
    }
    text
}

#[test]
fn every_model_places_the_same_atoms() {
    let library = library();
    let alanine = library.get("ALA").unwrap();
    let shifted = |at: Point3| Point3::new(at.x + 1.0, at.y, at.z);
    let text = models(alanine, &[&|at| at, &shifted, &mirrored]);
    let structure = Structure::parse(&text, &library).unwrap();

    assert_eq!(structure.molecule().len(), 13);
    let frames = structure.models().frames();
    assert_eq!(frames.len(), 3);
    let alpha = structure.atom(structure.residues()[0].id(), "CA").unwrap();
    assert_eq!(
        frames[1].position(alpha) - frames[0].position(alpha),
        mm_space::Vec3::new(1.0, 0.0, 0.0)
    );
    assert_eq!(structure.conformer_of(0).unwrap(), structure.conformer());
    assert!(structure.conformer_of(1).is_ok());
    // The third model has the opposite chirality, so it is not this molecule.
    let mismatch = structure.conformer_of(2).unwrap_err();
    assert_eq!(mismatch.centres, [(alpha, Disagreement::Opposite)]);
}

#[test]
fn a_model_with_a_missing_atom_is_an_error() {
    let library = library();
    let alanine = library.get("ALA").unwrap();
    let text = models(alanine, &[&|at| at, &|at| at]);
    // Remove the last row, which is HXT of the second model.
    let text = text.trim_end().rsplit_once('\n').unwrap().0.to_owned() + "\n";
    let error = Structure::parse(&text, &library).unwrap_err();
    assert_eq!(
        error,
        Error::ModelsDiffer {
            model: 2,
            residue: "chain A, residue 1 (the authors' 1)".into(),
            atom: "HXT".into()
        }
    );
    assert_eq!(
        error.to_string(),
        "chain A, residue 1 (the authors' 1): model 2 has no atom HXT, which the first model has"
    );
}

#[test]
fn invalid_files_give_errors() {
    let library = library();
    let at = Point3::ORIGIN;
    let read = |rows: &[String]| {
        Structure::parse(&format!("data_X\n{ATOM_SITE}{}", rows.concat()), &library).unwrap_err()
    };
    let residue = || "chain A, residue 1 (the authors' 1)".to_owned();

    assert_eq!(
        read(&[row("C1", "XYZ", at, 1)]),
        Error::UnknownComponent {
            component: "XYZ".into(),
            residue: residue()
        }
    );
    assert_eq!(
        read(&[row("CA", "ALA", at, 1), row("CA", "ALA", at, 1)]),
        Error::DuplicateAtom {
            residue: residue(),
            atom: "CA".into()
        }
    );
    assert_eq!(
        read(&[row("CA", "ALA", at, 1), row("CA", "GLY", at, 1)]),
        Error::MixedComponents {
            residue: residue(),
            first: "ALA".into(),
            second: "GLY".into()
        }
    );
    assert_eq!(
        read(&[row("CA", "ALA", at, 1).replace(" 1.0 ", " 1.5 ")]),
        Error::InvalidOccupancy {
            residue: residue(),
            atom: "CA".into(),
            occupancy: 1.5
        }
    );
    assert!(matches!(
        Structure::parse("data_X\n_cell.length_a 1\n", &library),
        Err(Error::File(_))
    ));
    let empty = format!("data_X\n{ATOM_SITE}");
    assert!(Structure::parse(&empty, &library).is_err());
}

#[test]
fn an_atom_the_component_does_not_have_is_left_out_and_listed() {
    let library = library();
    let water = library.get("HOH").unwrap();
    let mut text = alone(water, |_| true, |at| at);
    text.push_str(&row("H3", "HOH", Point3::new(9.0, 9.0, 9.0), 1));
    let structure = Structure::parse(&text, &library).unwrap();
    assert_eq!(structure.molecule().len(), 3);
    let [unread] = structure.unread() else {
        panic!("one atom")
    };
    assert_eq!((unread.residue.index(), unread.name.as_str()), (0, "H3"));
}

#[test]
fn a_flat_centre_is_listed_and_has_no_configuration() {
    let library = library();
    let alanine = library.get("ALA").unwrap();
    let ideal = alanine.positions(CoordinateSet::Ideal).unwrap();
    let [n, c, cb] = ["N", "C", "CB"].map(|name| ideal.position(alanine.atom(name).unwrap()));
    // Leave out HA, and put CA at the centre of N, C and CB. The
    // implicit hydrogen of CA is then in the plane of the three atoms, and
    // the model shows no configuration at CA.
    let flat = Point3::new(
        (n.x + c.x + cb.x) / 3.0,
        (n.y + c.y + cb.y) / 3.0,
        (n.z + c.z + cb.z) / 3.0,
    );
    let mut text = format!("data_ONE\n{ATOM_SITE}");
    for (atom, at) in ideal.iter() {
        let name = alanine.atom_name(atom);
        match name {
            "HA" => continue,
            "CA" => text.push_str(&row(name, "ALA", flat, 1)),
            _ => text.push_str(&row(name, "ALA", at, 1)),
        }
    }
    let structure = Structure::parse(&text, &library).unwrap();

    let alpha = structure.atom(structure.residues()[0].id(), "CA").unwrap();
    assert_eq!(
        structure.departures().centres,
        [(alpha, Disagreement::NotShown)]
    );
    assert!(structure.molecule().atom(alpha).stereo().is_none());
    structure.conformer();
}

#[test]
fn a_later_model_can_list_its_atoms_in_another_order() {
    let library = library();
    let alanine = library.get("ALA").unwrap();
    let ideal = alanine.positions(CoordinateSet::Ideal).unwrap();
    let shifted = |at: Point3| Point3::new(at.x + 1.0, at.y, at.z);
    let mut text = format!("data_MODELS\n{ATOM_SITE}");
    for (atom, at) in ideal.iter() {
        text.push_str(&row(alanine.atom_name(atom), "ALA", at, 1));
    }
    // The second model lists the atoms in reverse order.
    for (atom, at) in ideal.iter().collect::<Vec<_>>().into_iter().rev() {
        text.push_str(&row(alanine.atom_name(atom), "ALA", shifted(at), 2));
    }
    let structure = Structure::parse(&text, &library).unwrap();

    let frames = structure.models().frames();
    assert_eq!(frames.len(), 2);
    let residue = structure.residues()[0].id();
    for (atom, at) in ideal.iter() {
        let id = structure.atom(residue, alanine.atom_name(atom)).unwrap();
        assert_eq!(frames[0].position(id), at);
        assert_eq!(frames[1].position(id), shifted(at));
    }
}

#[test]
fn a_model_with_a_duplicate_atom_is_an_error() {
    let library = library();
    let alanine = library.get("ALA").unwrap();
    let mut text = models(alanine, &[&|at| at, &|at| at]);
    text.push_str(&row("CA", "ALA", Point3::ORIGIN, 2));
    assert_eq!(
        Structure::parse(&text, &library).unwrap_err(),
        Error::DuplicateInModel {
            model: 2,
            residue: "chain A, residue 1 (the authors' 1)".into(),
            atom: "CA".into()
        }
    );
}

#[test]
fn a_file_with_no_atoms_is_an_error() {
    let library = library();
    let text = format!("data_X\n{ATOM_SITE}{}", row("CA", "ALA", Point3::ORIGIN, 1));
    let mut file = mmcif::parse(&text).unwrap();
    file.sites.clear();
    assert_eq!(
        Structure::read(&file, &library, &Alternates::MostOccupied).unwrap_err(),
        Error::NoAtoms
    );
}

/// The header of an `_atom_site` loop with an insertion code column.
const WITH_INSERTION: &str = "loop_\n_atom_site.label_atom_id\n_atom_site.label_comp_id\n\
    _atom_site.label_asym_id\n_atom_site.label_seq_id\n_atom_site.pdbx_PDB_ins_code\n\
    _atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n_atom_site.auth_seq_id\n";

/// Returns the rows of a glycine at sequence position `number`, with the
/// author number 52 and the insertion code `insertion`. Each atom is
/// moved `shift` Å along x from its ideal position.
fn glycine_52(glycine: &Component, number: u32, insertion: &str, shift: f64) -> String {
    let ideal = glycine.positions(CoordinateSet::Ideal).unwrap();
    ideal
        .iter()
        .map(|(atom, at)| {
            let name = glycine.atom_name(atom);
            let x = at.x + shift;
            format!(
                "{name} GLY A {number} {insertion} {x} {} {} 52\n",
                at.y, at.z
            )
        })
        .collect()
}

#[test]
fn residues_with_one_author_number_differ_by_insertion_code() {
    let library = library();
    let glycine = library.get("GLY").unwrap();
    let text = format!(
        "data_X\n{WITH_INSERTION}{}{}",
        glycine_52(glycine, 1, ".", 0.0),
        glycine_52(glycine, 2, "A", 4.0)
    );
    let structure = Structure::parse(&text, &library).unwrap();
    let found: Vec<(Option<i32>, Option<&str>)> = structure
        .residues()
        .iter()
        .map(|residue| (residue.author_number(), residue.insertion()))
        .collect();
    assert_eq!(found, [(Some(52), None), (Some(52), Some("A"))]);

    // An error names a residue by its author number and insertion code.
    let twice = format!("{text}CA GLY A 2 A 0 0 0 52\n");
    assert_eq!(
        Structure::parse(&twice, &library).unwrap_err(),
        Error::DuplicateAtom {
            residue: "chain A, residue 2 (the authors' 52A)".into(),
            atom: "CA".into()
        }
    );
}

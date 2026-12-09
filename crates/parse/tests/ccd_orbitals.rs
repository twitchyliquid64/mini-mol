//! Runs the checks that `orbitals.rs` and `consistency.rs` make on
//! molecules from SMILES, on every component in `data/`. The CCD gives each
//! hydrogen as an explicit atom and puts each charge on its atom.

mod common;

use std::path::PathBuf;

use common::{
    check_aromatic_atoms_are_sp2, check_aromatic_rings_pass_alone_or_fused, check_atom,
    check_ion_shells, check_ring_pi_counts,
};
use mm_core::{Element, Matching, Molecule, Occupant, StereoMatching, ValenceOrbitals};
use mm_parse::{ccd, cif, smiles};

/// A component and the text of the file it was read from.
struct Fixture {
    component: ccd::Component,
    text: String,
}

/// Every `.cif` file in `data/`, each one component, in file name order.
fn fixtures() -> Vec<Fixture> {
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let mut paths: Vec<_> = std::fs::read_dir(&dir)
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .filter(|path| path.extension().is_some_and(|e| e == "cif"))
        .collect();
    paths.sort();
    let fixtures: Vec<_> = paths
        .into_iter()
        .map(|path| {
            let text = std::fs::read_to_string(&path).unwrap();
            let mut components = ccd::parse(&text).unwrap_or_else(|e| panic!("{path:?}: {e}"));
            assert_eq!(components.len(), 1, "{path:?}");
            Fixture {
                component: components.remove(0),
                text,
            }
        })
        .collect();
    assert_eq!(fixtures.len(), 28, "the fixtures in {dir:?}");
    fixtures
}

/// The reason that the phosphorus of a phosphate has no orbitals. The CCD
/// gives it a P=O bond. Its four σ bonds use all four sp³ hybrids, so no p
/// orbital is free for the π bond. The S=O bond of a sulfone has the same
/// problem: the double bond exceeds the octet (see
/// `an_expanded_octet_has_no_orbital_assignment` in `orbitals.rs`). With the
/// form `[P+]-[O-]`, the atom has orbitals.
const PHOSPHATE: &str = "a phosphate drawn with P=O";

/// Every atom of the fixtures with no valence orbitals, by component and
/// atom name, and why. Each one has a hybridisation (sp³, from its four σ
/// bonds), so it is only the orbitals that are missing.
const NO_ORBITALS: &[(&str, &str, &str)] = &[
    ("A", "P", PHOSPHATE),
    ("C", "P", PHOSPHATE),
    ("DT", "P", PHOSPHATE),
    ("G", "P", PHOSPHATE),
    ("U", "P", PHOSPHATE),
];

#[test]
fn every_atom_passes_the_orbital_checks() {
    let mut checked = 0;
    let mut no_orbitals = Vec::new();
    let mut no_hybridisation = Vec::new();
    for fixture in fixtures() {
        let component = &fixture.component;
        let mol = component.molecule();
        for atom in mol.atoms() {
            let name = component.atom_name(atom.id());
            let label = format!("{} {name}", component.id());
            // The CCD gives every hydrogen as an atom, so no atom has a
            // hydrogen count. Each hydrogen is a σ bond to a hydrogen atom.
            assert_eq!(atom.hydrogens, Some(0), "{label}");
            if check_atom(mol, atom) {
                let orbitals = atom.valence_orbitals().unwrap();
                assert_eq!(orbitals.count(Occupant::Hydrogen), 0, "{label}");
                if atom.element == Element::Hydrogen {
                    assert_eq!(orbitals.to_string(), "s (σ)", "{label}");
                }
                checked += 1;
            } else {
                no_orbitals.push((component.id().to_owned(), name.to_owned()));
            }
            if atom.hybridisation().is_none() {
                no_hybridisation.push(label);
            }
        }
    }
    let expected: Vec<_> = NO_ORBITALS
        .iter()
        .map(|&(id, name, _)| (id.to_owned(), name.to_owned()))
        .collect();
    assert_eq!(no_orbitals, expected, "atoms with no orbitals");
    assert_eq!(no_hybridisation, Vec::<String>::new());
    assert!(checked > 550, "only {checked} atoms checked");
}

#[test]
fn rings_agree_with_their_atoms_orbitals() {
    let (mut sp2, mut counts, mut shells) = (0, 0, 0);
    for fixture in fixtures() {
        let (mol, id) = (fixture.component.molecule(), fixture.component.id());
        sp2 += check_aromatic_atoms_are_sp2(mol, id);
        counts += check_ring_pi_counts(mol, id);
        check_aromatic_rings_pass_alone_or_fused(mol, id);
        shells += check_ion_shells(mol, id);
    }
    // These include benzene, the aromatic side chains and the bases.
    assert!(sp2 > 70, "only {sp2} aromatic ring atoms checked");
    assert!(counts > 20, "only {counts} π counts checked");
    assert!(shells > 550, "only {shells} atoms checked");
}

/// Returns the kind of an occupant. A σ bond to a hydrogen atom and an
/// implicit hydrogen give the same kind. This lets a test compare a
/// molecule with explicit hydrogens to a molecule with implicit hydrogens.
fn kind(occupant: &Occupant) -> &'static str {
    match occupant {
        Occupant::Sigma(_) | Occupant::Hydrogen => "σ",
        Occupant::Dative(_) => "dative",
        Occupant::Pi(_) => "π",
        Occupant::LonePair => "lone pair",
        Occupant::Radical => "radical",
        Occupant::Empty => "empty",
    }
}

/// Returns `orbitals` as text, with the occupant kinds of each set sorted.
/// Two atoms whose bonds are in a different order give the same text.
fn kinds(orbitals: Option<ValenceOrbitals>) -> String {
    orbitals.map_or("none".to_owned(), |o| {
        let sorted = |occupants: &[Occupant]| {
            let mut kinds: Vec<_> = occupants.iter().map(kind).collect();
            kinds.sort_unstable();
            kinds.join(", ")
        };
        format!(
            "{} ({}) p ({})",
            o.hybridisation(),
            sorted(o.hybrids()),
            sorted(o.p())
        )
    })
}

/// The component's OpenEye SMILES, read with hydrogens as counts.
fn stated_smiles(fixture: &Fixture) -> (String, Molecule) {
    let block = cif::parse(&fixture.text).unwrap().remove(0);
    let descriptors = block.category("pdbx_chem_comp_descriptor").unwrap();
    let input = descriptors
        .rows()
        .find(|row| {
            row.get("type").and_then(|v| v.as_text()) == Some("SMILES")
                && row.get("program").and_then(|v| v.as_text()) == Some("OpenEye OEToolkits")
        })
        .and_then(|row| row.get("descriptor")?.as_text())
        .unwrap_or_else(|| panic!("{}: no OpenEye SMILES", fixture.component.id()))
        .to_owned();
    let mol = smiles::parse(&input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_molecule();
    (input, mol)
}

#[test]
fn each_atom_has_the_orbitals_it_has_read_from_the_components_smiles() {
    // The CCD gives hydrogens as atoms and SMILES gives them as counts. The
    // two also use different Kekulé forms. An atom read from each source
    // has the same kinds of occupant.
    let ignore_stereo = Matching {
        stereo: StereoMatching::Ignored,
    };
    let mut compared = 0;
    for fixture in fixtures() {
        let component = &fixture.component;
        let mol = component.molecule();
        let (input, read) = stated_smiles(&fixture);
        let image = mol
            .map_onto_with(&read, ignore_stereo)
            .unwrap_or_else(|| panic!("{}: not the same molecule as {input}", component.id()));
        for atom in mol.atoms() {
            let Some(other) = image[atom.id()] else {
                continue;
            };
            let other = read.atom(other);
            assert_eq!(
                (atom.lone_pairs(), kinds(atom.valence_orbitals())),
                (other.lone_pairs(), kinds(other.valence_orbitals())),
                "{} {} against {input}",
                component.id(),
                component.atom_name(atom.id())
            );
            compared += 1;
        }
    }
    assert!(compared > 300, "only {compared} atoms compared");
}

//! Tests that relate the residues of a structure file (`mm-structure`) to
//! the residues that this crate recognises in its molecule.

use std::path::Path;

use mm_bio::sequence::AminoSequence;
use mm_bio::{AminoAcid, RecogniseError, peptides};
use mm_parse::ccd;
use mm_structure::{Library, Structure};

/// Returns crambin (PDB entry 1CRN), read with the components that the
/// tests of `mm-parse` and `mm-structure` use.
fn crambin() -> Structure {
    crambin_from(|_| true)
}

/// Returns crambin read from the lines of its file for which `keep`
/// returns true.
fn crambin_from(keep: impl Fn(&str) -> bool) -> Structure {
    let crates = Path::new(env!("CARGO_MANIFEST_DIR")).join("..");
    let directories = ["parse/tests/data", "structure/tests/data/components"];
    let library: Library = directories
        .iter()
        .flat_map(|directory| std::fs::read_dir(crates.join(directory)).unwrap())
        .map(|entry| entry.unwrap().path())
        .filter(|path| path.extension().is_some_and(|extension| extension == "cif"))
        .flat_map(|path| ccd::parse(&std::fs::read_to_string(path).unwrap()).unwrap())
        .collect();
    let file = std::fs::read_to_string(crates.join("structure/tests/data/1CRN.cif")).unwrap();
    let kept: Vec<&str> = file.lines().filter(|line| keep(line)).collect();
    Structure::parse(&kept.join("\n"), &library).unwrap()
}

#[test]
fn the_components_of_a_chain_give_the_sequence_that_the_molecule_has() {
    let crambin = crambin();
    let [chain] = crambin.chains() else {
        panic!("crambin has one chain");
    };
    let from_components: AminoSequence = chain
        .residues()
        .iter()
        .map(|&id| AminoAcid::from_code(crambin.residue(id).component()))
        .collect();
    assert_eq!(
        from_components,
        "TTCCPSIVARSNFNVCRLPGTPEAICATYTGCIIIPGATCPGDYAN"
    );

    let [peptide] = &peptides(crambin.molecule()).unwrap()[..] else {
        panic!("crambin is one peptide");
    };
    assert_eq!(peptide.sequence(), from_components);
}

#[test]
fn a_truncated_side_chain_stops_recognition_but_not_the_component_codes() {
    // Arginine 10 with no atom after its β carbon.
    let side = ["CG", "CD", "NE", "CZ", "NH1", "NH2"];
    let truncated = crambin_from(|line| {
        let fields: Vec<&str> = line.split_whitespace().collect();
        !(fields.first() == Some(&"ATOM") && fields[8] == "10" && side.contains(&fields[3]))
    });
    let [chain] = truncated.chains() else {
        panic!("crambin has one chain");
    };
    let arginine = truncated.residue(chain.residues()[9]);
    let beta = truncated.atom(arginine.id(), "CB").unwrap();

    // The β carbon has lost a neighbour, so its hydrogen count is unknown.
    let RecogniseError::UnknownHydrogens(unknown) = peptides(truncated.molecule()).unwrap_err()
    else {
        panic!("the only fault of the molecule is the unknown hydrogen count");
    };
    assert_eq!(unknown.atoms(), [beta]);

    // The file still names the component of the residue.
    assert_eq!(
        AminoAcid::from_code(arginine.component()),
        Some(AminoAcid::Arg)
    );
}

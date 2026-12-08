//! Code shared by the tests: the table of RDKit results and the operation
//! for each name in it.

// Each test binary that includes this uses only some of it.
#![allow(dead_code)]

use mm_core::{Molecule, UnknownHydrogens};
use mm_parse::smiles;
use mm_standardise::{
    FragmentChoice, StandardiseOptions, canonical_tautomer, charge_parent, cleanup,
    disconnect_metals, fragment_parent, largest_fragment, normalise, reionise, remove_fragments,
    super_parent, tautomer_parent, uncharge,
};

/// The results of RDKit. `data/standardise_rdkit.py` makes the file.
pub const TABLE: &str = include_str!("../data/standardise_rdkit.tsv");

/// The name of the rows that have the list of all tautomers of the input.
const TAUTOMERS: &str = "tautomers";

/// Returns the rows of [`TABLE`] for the operations that give one
/// molecule: the operation, the input SMILES and the SMILES of the result
/// of RDKit.
pub fn rows() -> impl Iterator<Item = (&'static str, &'static str, &'static str)> {
    all_rows().filter(|&(operation, _, _)| operation != TAUTOMERS)
}

/// Returns the rows of [`TABLE`] for the tautomers: the input SMILES and
/// the SMILES of each tautomer that RDKit finds.
pub fn tautomer_rows() -> impl Iterator<Item = (&'static str, Vec<&'static str>)> {
    all_rows()
        .filter(|&(operation, _, _)| operation == TAUTOMERS)
        .map(|(_, input, expected)| (input, expected.split(' ').collect()))
}

/// Returns every row of [`TABLE`]: the operation, the input SMILES and the
/// result of RDKit.
fn all_rows() -> impl Iterator<Item = (&'static str, &'static str, &'static str)> {
    TABLE
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            let [operation, input, expected] = fields[..] else {
                panic!("a row does not have three fields: {line}");
            };
            (operation, input, expected)
        })
}

/// Applies the operation with the name `operation` to `molecule`.
pub fn apply(operation: &str, molecule: &Molecule) -> Result<Molecule, UnknownHydrogens> {
    let options = StandardiseOptions::default();
    match operation {
        "remove_fragments" => remove_fragments(molecule),
        "largest_fragment" => largest_fragment(molecule, options),
        "largest_fragment_organic" => largest_fragment(
            molecule,
            StandardiseOptions {
                fragment_choice: FragmentChoice::PreferOrganic,
                ..options
            },
        ),
        "normalise" => normalise(molecule, options),
        "uncharge" => uncharge(molecule),
        "reionise" => reionise(molecule),
        "disconnect_metals" => disconnect_metals(molecule),
        "cleanup" => cleanup(molecule, options),
        "fragment_parent" => fragment_parent(molecule, options),
        "charge_parent" => charge_parent(molecule, options),
        "canonical_tautomer" => canonical_tautomer(molecule, options),
        "tautomer_parent" => tautomer_parent(molecule, options),
        "super_parent" => super_parent(molecule, options),
        other => panic!("the table has an operation that the test does not know: {other}"),
    }
}

pub fn parse(input: &str) -> Molecule {
    smiles::parse(input)
        .unwrap_or_else(|error| panic!("{input}: {error}"))
        .into_molecule()
}

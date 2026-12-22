//! Compares `murcko_scaffold` and `generic_framework` with RDKit
//! (`tests/data/murcko_rdkit.tsv`, made by `tests/data/murcko_rdkit.py`).

use mm_core::CheckedMolecule;
use mm_fragment::{generic_framework, murcko_scaffold};
use mm_parse::smiles;

const DATA: &str = include_str!("data/murcko_rdkit.tsv");

/// The cases where mm-fragment and RDKit give different results: the name
/// of the molecule, the column, the value of mm-fragment, and the reason.
const DIFFERENCES: &[(&str, &str, &str, &str)] = &[
    (
        "quinine",
        "scaffold",
        "c1ccc2c(ccnc2c1)C[C@@H]1C[C@@H]2CCN1CC2",
        BRIDGEHEAD,
    ),
    (
        "enterobactin",
        "framework",
        "CC1CCC(CC(C)C2CCCCC2)C(C)CCC(CCC(C)C2CCCCC2)C(C)CCC(CC1C)CC(C)C1CCCCC1",
        RADICAL,
    ),
    (
        "enterobactin",
        "molecule_framework",
        "CC1CCC(CC(C)C2CCCC(C)C2C)C(C)CCC(CCC(C)C2CCCC(C)C2C)C(C)CCC(CC1C)CC(C)C1CCCC(C)C1C",
        RADICAL,
    ),
    ("nitric oxide", "molecule_framework", "CC", RADICAL),
    (
        "stilbene with a methyl",
        "scaffold",
        "c1ccc(cc1)/C=C/c1ccccc1",
        GEOMETRY,
    ),
    (
        "cis-stilbene with a methyl",
        "scaffold",
        "c1ccc(cc1)/C=C\\c1ccccc1",
        GEOMETRY,
    ),
];

/// Without its vinyl group, the quinuclidine of quinine has two equal
/// branches at the bridgehead carbon. RDKit removes the chirality of the
/// bridgehead. `effective_stereo` of mm-core keeps it, because the stated
/// centre beside the nitrogen is behind both branches.
const BRIDGEHEAD: &str = "mm-core keeps the chirality of a bridgehead with two equal branches";

/// RDKit keeps the radical electrons of an atom when it changes the atom
/// to carbon. mini-mol has no record of radical electrons: the hydrogen
/// count of each carbon atom of the framework is inferred.
const RADICAL: &str = "RDKit keeps the radical electrons of an atom";

/// The scaffold has a neighbour at each end of the double bond, so
/// mm-fragment keeps the geometry. RDKit removes the geometry when the
/// neighbour that its record of the geometry names is a side chain, and
/// keeps it for the other neighbour (as for rifampicin).
const GEOMETRY: &str = "RDKit removes a geometry that names a removed neighbour";

fn read(input: &str) -> CheckedMolecule {
    smiles::molecule(input).unwrap_or_else(|e| panic!("{input}: {e}"))
}

/// Returns the canonical SMILES of `molecule`, or `-` for an empty
/// molecule, as in the file.
fn written(molecule: &CheckedMolecule) -> String {
    match smiles::write_canonical(molecule) {
        empty if empty.is_empty() => "-".to_owned(),
        text => text,
    }
}

/// Returns `true` if `mine` is the result that RDKit wrote in `field`: a
/// SMILES, `-` for an empty molecule, or `error`.
fn agrees(mine: Option<&CheckedMolecule>, field: &str) -> bool {
    match (mine, field) {
        (None, field) => field == "error",
        (Some(_), "error") => false,
        (Some(mine), "-") => mine.is_empty(),
        (Some(mine), smiles) => mine.is_same_molecule(&read(smiles)),
    }
}

#[test]
fn scaffolds_and_frameworks_agree_with_rdkit() {
    let mut found: Vec<(&str, &str, String, &str)> = Vec::new();
    let mut rows = 0;
    for line in DATA.lines().filter(|line| !line.starts_with('#')) {
        let fields: Vec<&str> = line.split('\t').collect();
        let [name, input, rdkit_scaffold, rdkit_framework, rdkit_whole] = fields[..] else {
            panic!("five fields: {line}");
        };
        rows += 1;
        let molecule = read(input);
        let scaffold = murcko_scaffold(&molecule);
        let columns = [
            (
                "scaffold",
                Some(scaffold.molecule().clone()),
                rdkit_scaffold,
            ),
            (
                "framework",
                generic_framework(scaffold.molecule()).ok(),
                rdkit_framework,
            ),
            (
                "molecule_framework",
                generic_framework(&molecule).ok(),
                rdkit_whole,
            ),
        ];
        for (column, mine, rdkit) in columns {
            if !agrees(mine.as_ref(), rdkit) {
                let mine = mine.as_ref().map_or_else(|| "error".to_owned(), written);
                found.push((name, column, mine, rdkit));
            }
        }
    }
    assert_eq!(rows, 787);

    let unexpected: Vec<String> = found
        .iter()
        .filter(|(name, column, mine, _)| {
            !DIFFERENCES
                .iter()
                .any(|&(n, c, m, _)| (n, c, m) == (*name, *column, mine.as_str()))
        })
        .map(|(name, column, mine, rdkit)| {
            format!("{name}\t{column}\tmm-fragment {mine}\tRDKit {rdkit}")
        })
        .collect();
    let stale: Vec<_> = DIFFERENCES
        .iter()
        .filter(|&&(n, c, m, _)| {
            !found
                .iter()
                .any(|(name, column, mine, _)| (n, c, m) == (*name, *column, mine.as_str()))
        })
        .collect();
    assert!(
        unexpected.is_empty() && stale.is_empty(),
        "{} unexpected differences:\n{}\nstale entries: {stale:?}",
        unexpected.len(),
        unexpected.join("\n")
    );
}

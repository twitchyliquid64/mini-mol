//! Compares `brics` with RDKit (`tests/data/brics_rdkit.tsv`, made by
//! `tests/data/brics_rdkit.py`).

use std::collections::BTreeSet;

use mm_core::CheckedMolecule;
use mm_fragment::{BricsOptions, brics};
use mm_parse::smiles;

const DATA: &str = include_str!("data/brics_rdkit.tsv");

/// The cases where mm-fragment and RDKit give different results: the name
/// of the molecule, the column, the value of mm-fragment, and the reason.
const DIFFERENCES: &[(&str, &str, &str, &str)] = &[
    ("heme b", "fragments", HEME_FRAGMENTS, PORPHYRIN),
    ("heme b", "fragments_min_3", HEME_FRAGMENTS, PORPHYRIN),
    ("perchlorate", "fragments", "[O-]Cl(=O)(=O)=O", READER),
    ("perchlorate", "fragments_min_3", "[O-]Cl(=O)(=O)=O", READER),
    ("nitro pentavalent", "fragments", "CN(=O)=O", READER),
    ("nitro pentavalent", "fragments_min_3", "CN(=O)=O", READER),
];

const HEME_FRAGMENTS: &str =
    "[16*]c1c(C)c2cc3nc(cc4[n-]c(cc5nc(cc1[n-]2)c([16*])c5C)c(C)c4C=C)c(C)c3C=C [8*]CCC(=O)O";

/// In mini-mol, each of the four pyrrole rings of a porphyrin is aromatic.
/// In RDKit, two of them are. The two propanoic acid chains of heme b are
/// on two different pyrrole rings. mm-fragment cuts both chains from an
/// aromatic carbon (environment 16), and RDKit cuts one.
const PORPHYRIN: &str = "RDKit makes only two pyrrole rings of a porphyrin aromatic";

/// No rule cuts the molecule, so the result is the molecule. The reader of
/// RDKit changes the charges of the molecule, and the reader of mini-mol
/// does not.
const READER: &str = "the reader of RDKit changes the charges of the molecule";

/// The molecules where a double bond with a geometry is beside a cut.
/// mm-fragment keeps the geometry, with the wildcard atom in the place of
/// the removed atom. RDKit removes the geometry.
///
/// For these molecules, the test removes the geometry of each double bond
/// that has a wildcard atom on one of its ends, and then compares. The
/// SMILES of some of these fragments are too long for [`DIFFERENCES`].
const GEOMETRY_BESIDE_A_CUT: &[&str] = &[];

/// Returns `molecule` without the geometry of each double bond that has a
/// wildcard atom on one of its ends.
fn without_geometry_beside_a_cut(molecule: &CheckedMolecule) -> CheckedMolecule {
    molecule.without_stereo(
        |_| false,
        |bond| {
            let (a, b) = molecule.bond(bond).atoms();
            [a, b]
                .iter()
                .any(|&end| molecule.atom(end).neighbours().any(|n| n.is_wildcard()))
        },
    )
}

fn read(input: &str) -> CheckedMolecule {
    smiles::molecule(input).unwrap_or_else(|e| panic!("{input}: {e}"))
}

/// Returns the canonical SMILES of each molecule, sorted, with no SMILES
/// given two times.
fn written<'a>(molecules: impl Iterator<Item = &'a CheckedMolecule>) -> BTreeSet<String> {
    molecules.map(smiles::write_canonical).collect()
}

/// Returns the fragments of a field of the file, in the form of
/// [`written`].
fn expected(field: &str) -> BTreeSet<String> {
    field
        .split(' ')
        .filter(|&smiles| smiles != "-")
        .map(|smiles| smiles::write_canonical(&read(smiles)))
        .collect()
}

#[test]
fn brics_fragments_agree_with_rdkit() {
    let min_3 = BricsOptions { min_atoms: 3 };
    let mut found: Vec<(&str, &str, String, &str)> = Vec::new();
    let mut rows = 0;
    for line in DATA.lines().filter(|line| !line.starts_with('#')) {
        let fields: Vec<&str> = line.split('\t').collect();
        let [name, input, rdkit_fragments, rdkit_min_3] = fields[..] else {
            panic!("four fields: {line}");
        };
        rows += 1;
        let molecule = read(input);
        let columns = [
            (
                "fragments",
                brics(&molecule, BricsOptions::default()),
                rdkit_fragments,
            ),
            ("fragments_min_3", brics(&molecule, min_3), rdkit_min_3),
        ];
        for (column, mine, rdkit) in columns {
            let agrees = written(mine.iter()) == expected(rdkit);
            if GEOMETRY_BESIDE_A_CUT.contains(&name) {
                let relaxed: Vec<CheckedMolecule> =
                    mine.iter().map(without_geometry_beside_a_cut).collect();
                assert!(!agrees, "{name} {column}: the entry is stale");
                assert_eq!(written(relaxed.iter()), expected(rdkit), "{name} {column}");
            } else if !agrees {
                let mine = written(mine.iter())
                    .into_iter()
                    .collect::<Vec<_>>()
                    .join(" ");
                found.push((name, column, mine, rdkit));
            }
        }
    }
    assert_eq!(rows, 824);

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

//! Compares `recap` with RDKit (`tests/data/recap_rdkit.tsv`, made by
//! `tests/data/recap_rdkit.py`).

use std::collections::BTreeSet;
use std::num::NonZeroUsize;

use mm_core::CheckedMolecule;
use mm_fragment::{RecapOptions, recap};
use mm_parse::smiles;

const DATA: &str = include_str!("data/recap_rdkit.tsv");

/// The cases where mm-fragment and RDKit give different results: the name
/// of the molecule, the column, the value of mm-fragment, and the reason.
const DIFFERENCES: &[(&str, &str, &str, &str)] = &[];

/// The molecules where a double bond with a geometry is beside a cut: a
/// hydrazone `N-N=C` that loses the first nitrogen. mm-fragment keeps the
/// geometry, with the wildcard atom in the place of the removed atom.
/// RDKit removes the geometry.
///
/// For these molecules, the test removes the geometry of each double bond
/// that has a wildcard atom on one of its ends, and then compares. The
/// SMILES of these fragments are too long for [`DIFFERENCES`].
const GEOMETRY_BESIDE_A_CUT: &[&str] = &["nitrofurantoin", "rifampicin"];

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
fn recap_fragments_agree_with_rdkit() {
    let min_5 = RecapOptions {
        min_atoms: NonZeroUsize::new(5),
    };
    let mut found: Vec<(&str, &str, String, &str)> = Vec::new();
    let mut rows = 0;
    for line in DATA.lines().filter(|line| !line.starts_with('#')) {
        let fields: Vec<&str> = line.split('\t').collect();
        let [name, input, rdkit_leaves, rdkit_fragments, rdkit_min_5] = fields[..] else {
            panic!("five fields: {line}");
        };
        rows += 1;
        let molecule = read(input);
        let tree = recap(&molecule, RecapOptions::default());
        let large = recap(&molecule, min_5);
        let columns = [
            ("leaves", tree.leaves().collect(), rdkit_leaves),
            ("fragments", tree.fragments().collect(), rdkit_fragments),
            ("leaves_min_5", large.leaves().collect(), rdkit_min_5),
        ];
        for (column, mine, rdkit) in columns {
            let mine: Vec<&CheckedMolecule> = mine;
            let agrees = written(mine.iter().copied()) == expected(rdkit);
            if GEOMETRY_BESIDE_A_CUT.contains(&name) {
                let relaxed: Vec<CheckedMolecule> = mine
                    .iter()
                    .map(|fragment| without_geometry_beside_a_cut(fragment))
                    .collect();
                assert!(!agrees, "{name} {column}: the entry is stale");
                assert_eq!(written(relaxed.iter()), expected(rdkit), "{name} {column}");
            } else if !agrees {
                let mine = written(mine.iter().copied())
                    .into_iter()
                    .collect::<Vec<_>>()
                    .join(" ");
                found.push((name, column, mine, rdkit));
            }
        }
    }
    assert_eq!(rows, 806);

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

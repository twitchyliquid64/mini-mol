//! Compares the RDKit path fingerprints with those that RDKit gives, from
//! `data/paths_rdkit.tsv`. `data/paths_rdkit.py` makes the file.

use std::collections::{BTreeMap, BTreeSet};

use mm_fingerprint::{CountFingerprint, PathOptions, Paths, Prepared};

const TABLE: &str = include_str!("data/paths_rdkit.tsv");

/// The cases where mm-fingerprint and RDKit give different results because
/// their models are different: the name of the molecule, the columns that
/// differ, and the reason.
const DIFFERENCES: &[(&str, &[&str], &str)] = &[
    (
        "azulene",
        AROMATIC_BONDS,
        "Hückel's rule here makes the bond between the rings aromatic. RDKit does \
         not, so the bond hash of that bond differs.",
    ),
    (
        "azulene kekule",
        AROMATIC_BONDS,
        "The reason is the same as for azulene.",
    ),
    (
        "guaiazulene",
        AROMATIC_BONDS,
        "The reason is the same as for azulene.",
    ),
    (
        "riboflavin",
        AROMATIC_BONDS,
        "Hückel's rule here makes one more bond of the isoalloxazine aromatic than \
         RDKit does.",
    ),
    (
        "porphine",
        AROMATIC_ATOMS,
        "Hückel's rule here makes the 16-atom macrocycle aromatic. RDKit does not \
         make 6 of its bonds and 4 of its carbons aromatic. The atom invariant has \
         the aromaticity of the atom, so the columns without bond order differ too.",
    ),
    (
        "chlorophyll fragment porphine",
        AROMATIC_ATOMS,
        "The reason is the same as for porphine.",
    ),
    (
        "heme b",
        AROMATIC_ATOMS,
        "The reason is the same as for porphine.",
    ),
    (
        "borazine",
        AROMATIC_ATOMS,
        "Hückel's rule here makes the ring of borazine aromatic. RDKit does not.",
    ),
    (
        "arsole",
        AROMATIC_ATOMS,
        "Hückel's rule here makes the ring of arsole aromatic. RDKit does not.",
    ),
    (
        "perchlorate",
        AROMATIC_BONDS,
        "RDKit's sanitisation writes the perchlorate ion as [Cl+3]([O-])([O-])([O-])[O-], \
         with single bonds only. The column without bond order agrees.",
    ),
    (
        "nitro pentavalent",
        AROMATIC_BONDS,
        "RDKit's sanitisation writes N(=O)=O as the charge-separated nitro group \
         [N+](=O)[O-], with one single bond more. The column without bond order \
         agrees.",
    ),
];

/// The columns that differ when the bond hash of some bonds differs: every
/// column with bond order.
const AROMATIC_BONDS: &[&str] = &["sparse", "bits", "linear"];

/// The columns that differ when the aromaticity of some atoms differs: every
/// column.
const AROMATIC_ATOMS: &[&str] = &["sparse", "bits", "linear", "order"];

/// The columns of the table after the name and the SMILES.
const COLUMNS: [&str; 4] = ["sparse", "bits", "linear", "order"];

fn counts_text(fp: &CountFingerprint) -> String {
    fp.iter()
        .map(|(code, count)| format!("{code}:{count}"))
        .collect::<Vec<_>>()
        .join(" ")
}

fn generator(options: PathOptions) -> Paths {
    Paths::new(options).unwrap()
}

/// Returns the value of each column that mm-fingerprint calculates for
/// `smiles`.
fn calculate(smiles: &str) -> [String; 4] {
    let molecule = mm_parse::smiles::parse(smiles).unwrap().into_molecule();
    let prepared = Prepared::new(&molecule).unwrap();
    let sparse = generator(PathOptions {
        bits_per_feature: 1,
        ..PathOptions::default()
    });
    let linear = generator(PathOptions {
        branched: false,
        ..PathOptions::default()
    });
    let order = generator(PathOptions {
        bond_order: false,
        ..PathOptions::default()
    });
    [
        counts_text(&sparse.sparse_counts(&prepared)),
        generator(PathOptions::default())
            .bits(&prepared)
            .to_fps_hex(),
        linear.bits(&prepared).to_fps_hex(),
        order.bits(&prepared).to_fps_hex(),
    ]
}

#[test]
fn path_fingerprints_agree_with_rdkit() {
    let mut listed: BTreeMap<&str, BTreeSet<&str>> = DIFFERENCES
        .iter()
        .map(|&(name, columns, _)| (name, columns.iter().copied().collect()))
        .collect();
    let mut unexpected = Vec::new();
    let mut rows = 0;
    for line in TABLE.lines().filter(|line| !line.starts_with('#')) {
        let fields: Vec<&str> = line.split('\t').collect();
        let (name, smiles) = (fields[0], fields[1]);
        let found: BTreeSet<&str> = calculate(smiles)
            .iter()
            .zip(&fields[2..])
            .zip(COLUMNS)
            .filter(|((value, expected), _)| value != *expected)
            .map(|(_, column)| column)
            .collect();
        let expected = listed.remove(name).unwrap_or_default();
        if found != expected {
            unexpected.push(format!(
                "{name} ({smiles}): differs in {found:?}, listed {expected:?}"
            ));
        }
        rows += 1;
    }
    assert_eq!(rows, 726);
    assert!(listed.is_empty(), "listed but not in the table: {listed:?}");
    assert!(
        unexpected.is_empty(),
        "{} molecules:\n{}",
        unexpected.len(),
        unexpected.join("\n")
    );
}

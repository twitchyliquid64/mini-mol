//! Compares `relation` and `is_meso` with the relations and meso forms that
//! RDKit's canonical isomeric SMILES give (`tests/data/isomers_rdkit.tsv`,
//! made by `tests/data/isomers_rdkit.py`).

use mm_algo::{Relation, is_meso, relation};
use mm_core::Molecule;
use mm_parse::smiles;

const DATA: &str = include_str!("data/isomers_rdkit.tsv");

/// Each line where mini-mol intentionally differs from RDKit: the first
/// SMILES, the second SMILES of a pair or "" for a meso line, the result of
/// mini-mol, and the reason.
const DIFFERENCES: &[(&str, &str, &str, &str)] = &[];

fn read(input: &str) -> Molecule {
    smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_molecule()
}

/// Returns the name of `relation` in the format of the data file.
fn name(relation: Relation) -> &'static str {
    match relation {
        Relation::Identical => "Identical",
        Relation::Enantiomers => "Enantiomers",
        Relation::Diastereomers => "Diastereomers",
        Relation::ConstitutionalIsomers => "ConstitutionalIsomers",
        Relation::Unrelated => "Unrelated",
    }
}

/// One line of the data file and the result of mini-mol for it.
struct Line {
    family: &'static str,
    a: &'static str,
    /// The second SMILES of a pair, or "" for a meso line.
    b: &'static str,
    rdkit: &'static str,
    mine: String,
}

/// Returns each line of the data file with the result of mini-mol.
fn lines() -> impl Iterator<Item = Line> {
    DATA.lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            match fields[..] {
                ["pair", family, a, b, rdkit] => Line {
                    family,
                    a,
                    b,
                    rdkit,
                    mine: name(relation(&read(a), &read(b)).unwrap()).to_string(),
                },
                ["meso", family, a, rdkit] => Line {
                    family,
                    a,
                    b: "",
                    rdkit,
                    mine: is_meso(&read(a)).unwrap().to_string(),
                },
                _ => panic!("not a pair or a meso line: {line}"),
            }
        })
}

#[test]
fn relations_and_meso_forms_agree_with_rdkit() {
    let found: Vec<Line> = lines().filter(|line| line.mine != line.rdkit).collect();
    let unexpected: Vec<String> = found
        .iter()
        .filter(|line| {
            !DIFFERENCES
                .iter()
                .any(|&(a, b, m, _)| (a, b, m) == (line.a, line.b, line.mine.as_str()))
        })
        .map(|line| {
            format!(
                "{}\t{}\t{}\tmm-algo {}\tRDKit {}",
                line.family, line.a, line.b, line.mine, line.rdkit
            )
        })
        .collect();
    let stale: Vec<_> = DIFFERENCES
        .iter()
        .filter(|&&(a, b, m, _)| {
            !found
                .iter()
                .any(|line| (a, b, m) == (line.a, line.b, line.mine.as_str()))
        })
        .collect();
    assert!(
        unexpected.is_empty() && stale.is_empty(),
        "{} unexpected differences:\n{}\nstale entries: {stale:?}",
        unexpected.len(),
        unexpected.join("\n")
    );
}

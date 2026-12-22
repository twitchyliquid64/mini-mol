//! Compares `decompose_r_groups` with RDKit
//! (`tests/data/rgroup_rdkit.tsv`, made by `tests/data/rgroup_rdkit.py`).

use std::collections::{BTreeMap, BTreeSet};

use mm_algo::components;
use mm_core::{Atom, CheckedMolecule, Element};
use mm_fragment::{RGroupOptions, decompose_r_groups};
use mm_parse::smiles;

const DATA: &str = include_str!("data/rgroup_rdkit.tsv");

/// The series where the test compares each label with RDKit.
///
/// In each other series, the core or a molecule has a symmetry, or a core
/// atom has two substituents. RDKit and mm-fragment then give the same R
/// groups with different labels (see the documentation of
/// `decompose_r_groups`). For those series, the test compares the R
/// groups of each molecule with no regard to the labels.
const SAME_LABELS: &[&str] = &[
    "one label on pyridine",
    "indole with three labels",
    "stereo in a group",
    "salt",
];

/// One series of the file: its name, its core, and each molecule with
/// the R groups of RDKit.
struct Series<'a> {
    name: &'a str,
    core: &'a str,
    rows: Vec<(&'a str, &'a str)>,
}

fn read(input: &str) -> CheckedMolecule {
    smiles::molecule(input).unwrap_or_else(|e| panic!("{input}: {e}"))
}

/// Returns the R groups of a field of the file: `label=SMILES` items with
/// spaces between them, or `-`.
fn expected(field: &str) -> BTreeMap<u16, CheckedMolecule> {
    field
        .split(' ')
        .filter(|&item| item != "-")
        .map(|item| {
            let (label, group) = item.split_once('=').unwrap();
            (label.parse().unwrap(), read(group))
        })
        .collect()
}

/// Returns the R groups as text, for a message: the canonical SMILES of
/// each group after its label.
fn written(groups: &BTreeMap<u16, CheckedMolecule>) -> String {
    groups
        .iter()
        .map(|(label, group)| format!("{label}={}", smiles::write_canonical(group)))
        .collect::<Vec<_>>()
        .join(" ")
}

/// Returns the connected parts of the R groups, with no labels on the
/// wildcard atoms, as sorted canonical SMILES.
///
/// - An R group with two labels is in the table two times. It counts one
///   time.
/// - A hydrogen group is left out: RDKit gives one for each label, and
///   mm-fragment gives one only if the core atom has a hydrogen.
fn parts(groups: &BTreeMap<u16, CheckedMolecule>) -> Vec<String> {
    let distinct: BTreeSet<String> = groups.values().map(smiles::write_canonical).collect();
    let mut parts: Vec<String> = distinct
        .iter()
        .map(|group| read(group))
        .flat_map(|group| {
            components(&group)
                .into_iter()
                .map(|atoms| group.fragment(&atoms))
                .collect::<Vec<_>>()
        })
        .filter(|part| {
            !part
                .atoms()
                .all(|atom| atom.is_wildcard() || atom.is(Element::Hydrogen))
        })
        .map(|part| {
            part.with_atoms(|atom| {
                Some(Atom {
                    isotope: atom.isotope.filter(|_| !atom.is_wildcard()),
                    ..*atom
                })
            })
        })
        .map(|part| smiles::write_canonical(&part.checked().unwrap()))
        .collect();
    parts.sort();
    parts
}

#[test]
fn r_groups_agree_with_rdkit() {
    // The rows of each series, in the order of the file.
    let mut series: Vec<Series<'_>> = Vec::new();
    for line in DATA.lines().filter(|line| !line.starts_with('#')) {
        let fields: Vec<&str> = line.split('\t').collect();
        let [name, core, molecule, _, groups] = fields[..] else {
            panic!("five fields: {line}");
        };
        match series.last_mut() {
            Some(last) if last.name == name => last.rows.push((molecule, groups)),
            _ => series.push(Series {
                name,
                core,
                rows: vec![(molecule, groups)],
            }),
        }
    }
    assert_eq!(series.len(), 13);
    let rows: usize = series.iter().map(|series| series.rows.len()).sum();
    assert_eq!(rows, 51);

    let mut differences: Vec<String> = Vec::new();
    for Series { name, core, rows } in &series {
        let molecules: Vec<CheckedMolecule> = rows.iter().map(|(input, _)| read(input)).collect();
        let table = decompose_r_groups(&read(core), &molecules, RGroupOptions::default()).unwrap();
        for ((input, rdkit), mine) in rows.iter().zip(table.rows()) {
            let mine: Option<BTreeMap<u16, CheckedMolecule>> = mine
                .as_ref()
                .map(|row| row.groups().map(|(l, g)| (l, g.clone())).collect());
            let rdkit = (*rdkit != "-").then(|| expected(rdkit));
            let agrees = match (&mine, &rdkit) {
                (None, None) => true,
                (Some(mine), Some(rdkit)) if SAME_LABELS.contains(name) => {
                    written(mine) == written(rdkit)
                }
                (Some(mine), Some(rdkit)) => parts(mine) == parts(rdkit),
                _ => false,
            };
            if !agrees {
                differences.push(format!(
                    "{name}\t{input}\tmm-fragment {}\tRDKit {}",
                    mine.as_ref().map_or("-".to_owned(), written),
                    rdkit.as_ref().map_or("-".to_owned(), written),
                ));
            }
        }
    }
    assert!(
        differences.is_empty(),
        "{} differences:\n{}",
        differences.len(),
        differences.join("\n")
    );
}

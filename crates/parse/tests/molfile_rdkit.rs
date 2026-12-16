//! The Molfile reader against RDKit: each record of
//! `data/molfile_rdkit.sdf` (made by `data/molfile_rdkit.py`) must give
//! the molecule and the hydrogen counts that RDKit reads from it.
//!
//! - A record with 2D or 3D coordinates must be the same molecule as the
//!   SMILES that RDKit writes after it reads the record, stereo included.
//!   It must also agree with the source SMILES where both state stereo.
//! - A record with no coordinates must be the same molecule as the source
//!   SMILES, with stereo ignored.
//! - Each atom must have the hydrogen count that RDKit gives it.

use std::collections::BTreeSet;

use mm_core::{Matching, Molecule, StereoMatching};
use mm_parse::{molfile, smiles};

const SDF: &str = include_str!("data/molfile_rdkit.sdf");

/// The records where mini-mol intentionally differs from RDKit: the kind
/// of record, the source SMILES, and the reason.
const DIFFERENCES: &[(&str, &str, &str)] = &[
    (
        "3d",
        "C12C3C4C1C5C2C3C45",
        "RDKit gives each carbon of cubane a configuration. Each carbon has \
         three ring neighbours in one symmetry class, so effective_stereo \
         removes it, as RDKit does for quinuclidine.",
    ),
    (
        "3d",
        "C[C@H]1CN1C",
        "RDKit does not read the configuration of the aziridine nitrogen \
         from 3D coordinates. possible_stereo gives it, as RDKit's \
         FindPotentialStereo does, so mini-mol reads it.",
    ),
    (
        "3d",
        "CC1CCC(=CC(=O)O)CC1",
        "The double bond is marked as unknown (stereo 3), so the \
         configuration of the ring carbon gives no stereoisomer. RDKit \
         keeps the configuration of the ring carbon.",
    ),
];

/// The isomers of 2,3,4-trihydroxyglutaric acid in which C2 and C4 have
/// the same configuration. C3 is then not a stereocentre: RDKit's SMILES
/// reader removes its configuration, but its Molfile reader keeps it.
const SAME_ENDS: &[&str] = &[
    "O=C(O)[C@@H](O)[C@@H](O)[C@H](O)C(=O)O",
    "O=C(O)[C@@H](O)[C@H](O)[C@H](O)C(=O)O",
    "O=C(O)[C@H](O)[C@@H](O)[C@@H](O)C(=O)O",
    "O=C(O)[C@H](O)[C@H](O)[C@@H](O)C(=O)O",
];

/// Returns whether a difference in the record is listed.
fn listed(kind: &str, smiles: &str) -> bool {
    DIFFERENCES
        .iter()
        .any(|&(k, s, _)| (k, s) == (kind, smiles))
        || (kind != "none" && SAME_ENDS.contains(&smiles))
}

/// One record of the file.
struct Record<'a> {
    molfile: &'a str,
    kind: &'a str,
    smiles: &'a str,
    rdkit: &'a str,
    hydrogens: Vec<u8>,
}

fn records() -> Vec<Record<'static>> {
    SDF.split("$$$$\n")
        .filter(|text| !text.trim().is_empty())
        .map(|text| {
            let end = text.find("M  END").expect("each record has M  END");
            let field = |name: &str| {
                let start = text
                    .find(&format!("> <{name}>\n"))
                    .unwrap_or_else(|| panic!("no field {name}"))
                    + name.len()
                    + 5;
                text[start..].lines().next().unwrap()
            };
            Record {
                molfile: &text[..end + 6],
                kind: field("kind"),
                smiles: field("smiles"),
                rdkit: field("rdkit"),
                hydrogens: field("hydrogens")
                    .split(',')
                    .map(|count| count.parse().unwrap())
                    .collect(),
            }
        })
        .collect()
}

fn from_smiles(text: &str) -> Molecule {
    smiles::parse(text)
        .unwrap_or_else(|e| panic!("{text}: {e}"))
        .into_molecule()
}

fn same(a: &Molecule, b: &Molecule, stereo: StereoMatching) -> bool {
    a.is_same_molecule_with(b, Matching { stereo })
}

/// Returns a description of each way in which the record disagrees with
/// RDKit, or an empty list.
fn check(record: &Record<'_>) -> Vec<String> {
    let read = match molfile::parse(record.molfile) {
        Ok(read) => read,
        Err(e) => return vec![format!("not read: {e}")],
    };
    let molecule = read.molecule();
    let mut problems = Vec::new();
    let counts: Vec<u8> = molecule
        .atoms()
        .map(|atom| atom.hydrogens.expect("every count is known"))
        .collect();
    if counts != record.hydrogens {
        problems.push(format!(
            "hydrogens {counts:?}, RDKit {:?}",
            record.hydrogens
        ));
    }
    let source = from_smiles(record.smiles);
    match record.kind {
        "none" => {
            if !same(molecule, &source, StereoMatching::Ignored) {
                problems.push("not the source molecule".to_owned());
            }
        }
        "2d" | "3d" => {
            let rdkit = from_smiles(record.rdkit);
            if !same(molecule, &rdkit, StereoMatching::Exact) {
                let written = molecule
                    .as_checked()
                    .map_or_else(|e| e.to_string(), smiles::write_canonical);
                problems.push(format!("read as {written}, RDKit {}", record.rdkit));
            }
            if !same(molecule, &source, StereoMatching::WhereStated) {
                problems.push("disagrees with the stereo of the source".to_owned());
            }
            let unclear = read.unclear_centres().len() + read.unclear_bonds().len();
            if unclear > 0 {
                problems.push(format!("{unclear} unclear centres or bonds"));
            }
        }
        other => panic!("unknown kind {other}"),
    }
    problems
}

#[test]
fn every_record_is_read_as_rdkit_reads_it() {
    let records = records();
    assert!(records.len() > 500, "{} records", records.len());
    let mut found = BTreeSet::new();
    let mut report = String::new();
    for record in &records {
        let problems = check(record);
        if problems.is_empty() {
            continue;
        }
        found.insert((record.kind, record.smiles));
        if !listed(record.kind, record.smiles) {
            report += &format!(
                "{} {}: {}\n",
                record.kind,
                record.smiles,
                problems.join("; ")
            );
        }
    }
    let same_ends = SAME_ENDS
        .iter()
        .flat_map(|&smiles| [("2d", smiles), ("3d", smiles)]);
    let stale: Vec<_> = DIFFERENCES
        .iter()
        .map(|&(kind, smiles, _)| (kind, smiles))
        .chain(same_ends)
        .filter(|key| !found.contains(key))
        .collect();
    assert!(
        report.is_empty() && stale.is_empty(),
        "unexplained differences:\n{report}\nlisted differences that no longer occur: {stale:?}"
    );
}

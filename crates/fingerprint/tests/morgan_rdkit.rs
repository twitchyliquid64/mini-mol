//! Compares the Morgan fingerprints with those that RDKit gives, from
//! `data/morgan_rdkit.tsv`. `data/morgan_rdkit.py` makes the file.

use std::collections::{BTreeMap, BTreeSet};

use mm_fingerprint::{CountBounds, Environment, Morgan, MorganOptions, Prepared};

const TABLE: &str = include_str!("data/morgan_rdkit.tsv");

/// The cases where mm-fingerprint and RDKit give different results because
/// their models are different: the name of the molecule, the columns that
/// differ, and the reason.
const DIFFERENCES: &[(&str, &[&str], &str)] = &[
    (
        "azulene",
        &[
            "r1",
            "r2",
            "r3",
            "ecfp4_2048",
            "ecfp4_1024",
            "ecfp4_simulated",
            "info",
            "fcfp4",
        ],
        "Hückel's rule here makes both rings of azulene aromatic, and so also the \
         bond between them. RDKit makes only the ten-atom perimeter aromatic. The \
         bond between the rings has a different bond invariant.",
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
        "porphine",
        AROMATIC_ATOMS,
        "Hückel's rule here makes the 16-atom macrocycle of porphine aromatic. RDKit \
         makes 6 bonds of the macrocycle not aromatic, and with them the four outer \
         carbons of two pyrrole rings, so the feature `[a]` does not match them.",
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
        "Hückel's rule here makes the ring of borazine aromatic. RDKit does not, \
         because it has no aromatic boron with three bonds in a ring.",
    ),
    (
        "arsole",
        AROMATIC_ATOMS,
        "Hückel's rule here makes the ring of arsole aromatic. RDKit does not.",
    ),
    (
        "riboflavin",
        &[
            "r1",
            "r2",
            "r3",
            "ecfp4_2048",
            "ecfp4_1024",
            "ecfp4_simulated",
            "chiral",
            "fcfp4",
        ],
        "Hückel's rule here makes one more bond of the isoalloxazine aromatic than \
         RDKit does.",
    ),
    (
        "perchlorate",
        EVERY_RADIUS,
        "RDKit's sanitisation writes the perchlorate ion as [Cl+3]([O-])([O-])([O-])[O-]. \
         The atoms have other charges, so the invariants of radius 0 differ.",
    ),
    (
        "nitro pentavalent",
        &[
            "r0",
            "r1",
            "r2",
            "r3",
            "ecfp4_2048",
            "ecfp4_1024",
            "ecfp4_simulated",
            "features",
            "fcfp4",
        ],
        "RDKit's sanitisation writes N(=O)=O as the charge-separated nitro group \
         [N+](=O)[O-]. mini-mol keeps the five bonds of nitrogen. The charged \
         nitrogen then matches the basic feature `[#7;+]` in RDKit only.",
    ),
    ("simvastatin", CHIRAL, LEGACY_LABELS),
    ("pravastatin", CHIRAL, LEGACY_LABELS),
    ("ethinylestradiol", CHIRAL, LEGACY_LABELS),
    ("finasteride", CHIRAL, LEGACY_LABELS),
    ("rifampicin", CHIRAL, LEGACY_LABELS),
    ("alpha-pinene", CHIRAL, LEGACY_LABELS),
    ("vitamin d3", CHIRAL, LEGACY_LABELS),
    ("saxitoxin fragment", CHIRAL, LEGACY_LABELS),
];

/// The columns that differ when the aromaticity of some bonds differs:
/// every radius from 1, the bits and FCFP4.
const AROMATIC_BONDS: &[&str] = &[
    "r1",
    "r2",
    "r3",
    "ecfp4_2048",
    "ecfp4_1024",
    "ecfp4_simulated",
    "fcfp4",
];

/// The columns that differ when the aromaticity of some atoms differs: the
/// columns of [`AROMATIC_BONDS`] and the feature invariants, which test
/// `[a]`.
const AROMATIC_ATOMS: &[&str] = &[
    "r1",
    "r2",
    "r3",
    "ecfp4_2048",
    "ecfp4_1024",
    "ecfp4_simulated",
    "features",
    "fcfp4",
];

/// The columns that differ when the invariants of radius 0 differ.
const EVERY_RADIUS: &[&str] = &[
    "r0",
    "r1",
    "r2",
    "r3",
    "ecfp4_2048",
    "ecfp4_1024",
    "ecfp4_simulated",
    "fcfp4",
];

/// The column of the sparse counts with chirality.
const CHIRAL: &[&str] = &["chiral"];

/// The reason of each difference of the chirality column.
const LEGACY_LABELS: &str = "RDKit 2026.09.3 takes the R or S label from its legacy stereo \
     perception, which gives the wrong label to at least one centre of this molecule. \
     mm_algo::cip_labels gives the labels of RDKit's new CIP labeler \
     (rdCIPLabeler.AssignCIPLabels) for each centre.";

struct Row {
    name: &'static str,
    smiles: &'static str,
    environments: Vec<(u64, u32, u32)>,
    ecfp4_2048: &'static str,
    ecfp4_1024: &'static str,
    ecfp4_simulated: &'static str,
    chiral: Option<&'static str>,
    info: Option<&'static str>,
    features: &'static str,
    fcfp4: &'static str,
}

fn rows() -> impl Iterator<Item = Row> {
    TABLE
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            let [
                name,
                smiles,
                environments,
                ecfp4_2048,
                ecfp4_1024,
                ecfp4_simulated,
                chiral,
                info,
                features,
                fcfp4,
            ] = fields[..]
            else {
                panic!("ten fields: {line}");
            };
            Row {
                name,
                smiles,
                environments: environments
                    .split_whitespace()
                    .map(|item| {
                        let mut parts = item.split(':').map(|part| part.parse::<u64>().unwrap());
                        let mut next = || parts.next().unwrap();
                        (next(), next() as u32, next() as u32)
                    })
                    .collect(),
                ecfp4_2048,
                ecfp4_1024,
                ecfp4_simulated,
                chiral: (chiral != "-").then_some(chiral),
                info: (info != "-").then_some(info),
                features,
                fcfp4,
            }
        })
}

/// Returns the sparse counts of `row` up to `radius`, as "code:count"
/// items.
fn expected_counts(row: &Row, radius: u32) -> String {
    let mut counts: BTreeMap<u64, u32> = BTreeMap::new();
    row.environments
        .iter()
        .filter(|&&(_, r, _)| r <= radius)
        .for_each(|&(code, _, count)| *counts.entry(code).or_default() += count);
    counts
        .iter()
        .map(|(code, count)| format!("{code}:{count}"))
        .collect::<Vec<_>>()
        .join(" ")
}

fn counts_text(fp: &mm_fingerprint::CountFingerprint) -> String {
    fp.iter()
        .map(|(code, count)| format!("{code}:{count}"))
        .collect::<Vec<_>>()
        .join(" ")
}

fn generator(options: MorganOptions) -> Morgan {
    Morgan::new(options).unwrap()
}

/// Returns the bit information, with the environments of each bit as a
/// set of "atom/radius" items.
///
/// The order of the environments of one bit is not compared. RDKit sorts
/// the environments of one radius by their bonds, and it numbers the ring
/// closure bonds of a SMILES string after the other bonds. mm-parse
/// numbers each bond where the string closes it.
fn info_sets(info: &mm_fingerprint::BitInfo) -> BTreeMap<u32, BTreeSet<String>> {
    info.iter()
        .map(|(bit, environments)| {
            let entries = environments
                .iter()
                .map(|environment| match environment {
                    Environment::Morgan { centre, radius, .. } => format!("{centre}/{radius}"),
                    other => panic!("not a Morgan environment: {other:?}"),
                })
                .collect();
            (bit, entries)
        })
        .collect()
}

/// Reads the bit information of the table.
fn expected_info(text: &str) -> BTreeMap<u32, BTreeSet<String>> {
    text.split_whitespace()
        .map(|item| {
            let (bit, entries) = item.split_once(':').unwrap();
            (
                bit.parse().unwrap(),
                entries.split(',').map(str::to_owned).collect(),
            )
        })
        .collect()
}

/// Returns the columns where mm-fingerprint differs from RDKit for `row`.
fn differences(row: &Row) -> BTreeSet<&'static str> {
    let molecule = mm_parse::smiles::parse(row.smiles)
        .unwrap_or_else(|e| panic!("{}: {e}", row.name))
        .into_molecule();
    let prepared = Prepared::new(&molecule).unwrap();
    let mut found = BTreeSet::new();
    for (radius, column) in [(0, "r0"), (1, "r1"), (2, "r2"), (3, "r3")] {
        let morgan = generator(MorganOptions {
            radius,
            ..MorganOptions::default()
        });
        if counts_text(&morgan.sparse_counts(&prepared)) != expected_counts(row, radius) {
            found.insert(column);
        }
    }
    let ecfp4 = generator(MorganOptions::ecfp4());
    if ecfp4.bits(&prepared).to_bit_list() != row.ecfp4_2048 {
        found.insert("ecfp4_2048");
    }
    let small = generator(MorganOptions {
        size: 1024,
        ..MorganOptions::ecfp4()
    });
    if small.bits(&prepared).to_bit_list() != row.ecfp4_1024 {
        found.insert("ecfp4_1024");
    }
    let simulated = generator(MorganOptions {
        count_simulation: Some(CountBounds::default()),
        ..MorganOptions::ecfp4()
    });
    if simulated.bits(&prepared).to_bit_list() != row.ecfp4_simulated {
        found.insert("ecfp4_simulated");
    }
    if let Some(chiral) = row.chiral {
        let morgan = generator(MorganOptions {
            chirality: true,
            ..MorganOptions::ecfp4()
        });
        if counts_text(&morgan.sparse_counts(&prepared)) != chiral {
            found.insert("chiral");
        }
    }
    if let Some(info) = row.info
        && info_sets(&ecfp4.explain(&prepared).1) != expected_info(info)
    {
        found.insert("info");
    }
    let fcfp4 = generator(MorganOptions::fcfp4());
    let invariants = fcfp4
        .atom_invariants(&prepared)
        .iter()
        .map(u32::to_string)
        .collect::<Vec<_>>()
        .join(",");
    if invariants != row.features {
        found.insert("features");
    }
    if counts_text(&fcfp4.sparse_counts(&prepared)) != row.fcfp4 {
        found.insert("fcfp4");
    }
    found
}

#[test]
fn morgan_fingerprints_agree_with_rdkit() {
    let mut unexpected = Vec::new();
    let mut listed: BTreeMap<&str, BTreeSet<&str>> = DIFFERENCES
        .iter()
        .map(|&(name, columns, _)| (name, columns.iter().copied().collect()))
        .collect();
    let mut rows_checked = 0;
    for row in rows() {
        let found = differences(&row);
        let expected = listed.remove(row.name).unwrap_or_default();
        if found != expected {
            unexpected.push(format!(
                "{} ({}): differs in {found:?}, listed {expected:?}",
                row.name, row.smiles
            ));
        }
        rows_checked += 1;
    }
    assert_eq!(rows_checked, 726);
    assert!(listed.is_empty(), "listed but not in the table: {listed:?}");
    assert!(
        unexpected.is_empty(),
        "{} molecules:\n{}",
        unexpected.len(),
        unexpected.join("\n")
    );
}

//! Compares substructure search with the counts that RDKit gives, from
//! `data/smarts_rdkit.tsv`. `data/smarts_rdkit.py` makes the file.

use std::collections::HashMap;

use mm_core::Molecule;
use mm_query::{MatchOptions, Stereo, Target};

mod common;
use common::renumbered;

const TABLE: &str = include_str!("data/smarts_rdkit.tsv");

/// The cases where mm-query and RDKit give different counts because their
/// models are different: SMARTS, SMILES, the count of mm-query, and the
/// reason.
const DIFFERENCES: &[(&str, &str, usize, &str)] = &[
    (
        "c:c",
        "c1ccc2cccc2cc1",
        11,
        "Hückel's rule here makes both rings of azulene aromatic, and so also \
         the bond between them. RDKit makes only the ten-atom perimeter \
         aromatic, and the bond between the rings is single.",
    ),
    (
        "c-c",
        "c1ccc2cccc2cc1",
        0,
        "The bond between the rings of azulene is aromatic here and single in \
         RDKit. See above.",
    ),
];

struct Case<'a> {
    smarts: &'a str,
    smiles: &'a str,
    expected: usize,
    stereo: bool,
}

fn cases() -> impl Iterator<Item = Case<'static>> {
    TABLE
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            let [smarts, smiles, expected, stereo] = fields[..] else {
                panic!("four fields: {line}");
            };
            Case {
                smarts,
                smiles,
                expected: expected.parse().unwrap(),
                stereo: stereo == "stereo",
            }
        })
}

#[test]
fn counts_agree_with_rdkit() {
    let mut molecules: HashMap<&str, Molecule> = HashMap::new();
    let mut found = Vec::new();
    for case in cases() {
        let query = mm_parse::smarts::parse(case.smarts)
            .unwrap_or_else(|e| panic!("{}: {}", case.smarts, e.pointed(case.smarts)));
        let molecule = molecules.entry(case.smiles).or_insert_with(|| {
            mm_parse::smiles::parse(case.smiles)
                .unwrap()
                .into_molecule()
        });
        let target = Target::new(molecule).unwrap();
        let options = MatchOptions {
            stereo: if case.stereo {
                Stereo::Checked
            } else {
                Stereo::Ignored
            },
            ..MatchOptions::default()
        };
        let count = query.matches(&target, options).count();
        if count != case.expected {
            found.push((case.smarts, case.smiles, count, case.expected));
        }
    }
    let unexpected: Vec<String> = found
        .iter()
        .filter(|&&(smarts, smiles, count, _)| {
            !DIFFERENCES
                .iter()
                .any(|&(s, m, c, _)| (s, m, c) == (smarts, smiles, count))
        })
        .map(|(smarts, smiles, count, rdkit)| {
            format!("{smarts}\t{smiles}\tmm-query {count}\tRDKit {rdkit}")
        })
        .collect();
    let stale: Vec<_> = DIFFERENCES
        .iter()
        .filter(|&&(s, m, c, _)| {
            !found
                .iter()
                .any(|&(fs, fm, fc, _)| (s, m, c) == (fs, fm, fc))
        })
        .collect();
    assert!(
        unexpected.is_empty() && stale.is_empty(),
        "{} unexpected differences:\n{}\nstale entries: {stale:?}",
        unexpected.len(),
        unexpected.join("\n")
    );
}

#[test]
fn counts_do_not_depend_on_the_order_of_the_target_atoms() {
    let mut patterns: Vec<&str> = cases().map(|case| case.smarts).collect();
    patterns.sort_unstable();
    patterns.dedup();
    let queries: Vec<_> = patterns
        .iter()
        .map(|p| mm_parse::smarts::parse(p).unwrap())
        .collect();
    let mut molecules: Vec<&str> = cases().map(|case| case.smiles).collect();
    molecules.sort_unstable();
    molecules.dedup();
    for smiles in molecules {
        let molecule = mm_parse::smiles::parse(smiles).unwrap().into_molecule();
        let n = molecule.len();
        let reversed = renumbered(&molecule, |i| n - 1 - i);
        let rotated = renumbered(&molecule, |i| (i + n / 2) % n);
        let targets = [&molecule, &reversed, &rotated].map(|m| Target::new(m).unwrap());
        for (pattern, query) in patterns.iter().zip(&queries) {
            for stereo in [Stereo::Ignored, Stereo::Checked] {
                let options = MatchOptions {
                    stereo,
                    ..MatchOptions::default()
                };
                let counts = targets
                    .each_ref()
                    .map(|t| query.matches(t, options).count());
                assert!(
                    counts.iter().all(|&c| c == counts[0]),
                    "{pattern} in {smiles} ({stereo:?}): {counts:?}"
                );
            }
        }
    }
}

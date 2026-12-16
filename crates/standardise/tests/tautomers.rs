//! Compares the tautomers of each input with the tautomers that RDKit
//! finds, from `data/standardise_rdkit.tsv`.

mod common;

use std::collections::BTreeSet;

use common::{parse, tautomer_rows};
use mm_parse::smiles;
use mm_standardise::{StandardiseOptions, TautomerSearch, canonical_tautomer, tautomers};

/// Returns the canonical SMILES of each tautomer of `input`.
fn found(input: &str) -> BTreeSet<String> {
    let result = tautomers(&parse(input), StandardiseOptions::default()).unwrap();
    assert_eq!(result.search(), TautomerSearch::Complete, "{input}");
    result
        .molecules()
        .iter()
        .map(|tautomer| smiles::write_canonical(tautomer.as_checked().unwrap()))
        .collect()
}

/// The inputs for which mm-standardise finds tautomers that RDKit does not
/// find: the input SMILES and the canonical SMILES of those tautomers.
///
/// The reason is the same for each input. RDKit tests the patterns on one
/// Kekulé form of an aromatic ring. A transform whose pattern has the
/// double bonds of the other Kekulé form does not apply. mm-standardise
/// accepts each Kekulé form. If RDKit starts from the additional tautomer,
/// it finds the input, so the additional tautomer is a tautomer of the
/// input for RDKit also.
const DIFFERENCES: &[(&str, &[&str])] = &[
    ("Oc1cccnc1", &["O=C1C=CC=NC1"]),
    ("Oc1ccc2ccccc2c1", &["O=C1C=c2ccccc2=CC1"]),
    ("CSC1=NC(=O)C=CN1", &["CSC=1N=CCC(=O)N1"]),
    (
        "CC(C)(C)NCC(O)c1ccc(O)c(CO)c1.OS(=O)(=O)O",
        &["CC(C)(C)NCC(O)C1=CCC(=O)C(=C1)CO.O=S(=O)(O)O"],
    ),
    (
        "[O-][N+](=O)c1cc(ccc1O)[N+](=O)[O-]",
        &["[O-][N+](=O)C1=CCC(=O)C(=C1)[N+]([O-])=O"],
    ),
    (
        "Nc1cc(nc(N)[n+]1[O-])N1CCCCC1",
        &["N=c1cc([nH]c(N)[n+]1[O-])N1CCCCC1"],
    ),
];

#[test]
fn the_tautomers_agree_with_rdkit() {
    let mut failures = Vec::new();
    let mut count = 0;
    for (input, expected) in tautomer_rows() {
        count += 1;
        let got = found(input);
        let additional: BTreeSet<String> = DIFFERENCES
            .iter()
            .filter(|&&(from, _)| from == input)
            .flat_map(|&(_, tautomers)| tautomers)
            .map(|&tautomer| tautomer.to_owned())
            .collect();
        let rdkit: BTreeSet<String> = expected
            .iter()
            .map(|tautomer| smiles::write_canonical(&smiles::molecule(tautomer).unwrap()))
            .collect();
        if let Some(agrees) = additional.iter().find(|&tautomer| rdkit.contains(tautomer)) {
            failures.push(format!(
                "{input}: {agrees} is in DIFFERENCES but RDKit finds it"
            ));
        }
        let expected: BTreeSet<String> = rdkit.union(&additional).cloned().collect();
        if got != expected {
            let only_here: Vec<&String> = got.difference(&expected).collect();
            let not_here: Vec<&String> = expected.difference(&got).collect();
            failures.push(format!(
                "{input}: {} and {}; only here {only_here:?}; not here {not_here:?}",
                got.len(),
                expected.len()
            ));
        }
    }
    failures.extend(
        DIFFERENCES
            .iter()
            .filter(|&&(from, _)| tautomer_rows().all(|(input, _)| input != from))
            .map(|&(from, _)| format!("{from}: is in DIFFERENCES but not in the table")),
    );
    assert!(count > 0, "the table has no tautomers");
    assert!(
        failures.is_empty(),
        "{} of {count} inputs:\n{}",
        failures.len(),
        failures.join("\n")
    );
}

#[test]
fn every_tautomer_has_the_same_canonical_tautomer() {
    let options = StandardiseOptions::default();
    let mut failures = Vec::new();
    for (input, _) in tautomer_rows() {
        let all = tautomers(&parse(input), options).unwrap();
        let expected = smiles::write_canonical(all.canonical().as_checked().unwrap());
        for tautomer in all.molecules() {
            let got = canonical_tautomer(tautomer, options).unwrap();
            let got = smiles::write_canonical(got.as_checked().unwrap());
            if got != expected {
                failures.push(format!(
                    "{input}: {expected}, but {got} from {}",
                    smiles::write_canonical(tautomer.as_checked().unwrap())
                ));
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

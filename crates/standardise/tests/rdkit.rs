//! Compares each operation with the result that RDKit gives, from
//! `data/standardise_rdkit.tsv`. `data/standardise_rdkit.py` makes the
//! file.

mod common;

use common::{apply, parse, rows};
use mm_parse::smiles;

/// The cases where mm-standardise and RDKit give different molecules on
/// purpose: the operation, the input SMILES, the canonical SMILES of the
/// result of mm-standardise, and the reason.
const DIFFERENCES: &[(&str, &str, &str, &str)] = &[
    (
        "normalise",
        "CN(=O)=S",
        "C[N+](=O)[S-]",
        "RDKit's SMILES reader changes this input before the rule is tested: \
         it gives the charges to the nitrogen and the oxygen \
         (`MolOps::cleanUp`). Here the nitro rule matches in two ways, and the \
         negative charge goes to the oxygen or to the sulfur. The result whose \
         canonical SMILES sorts first is used, as RDKit does for CP(=O)=S.",
    ),
    (
        "uncharge",
        "C[B-](C)(C)CC([NH3+])C[NH3+]",
        "C[B-](C)(C)CC([NH3+])CN",
        "The borate keeps its charge, so one of the two ammonium groups keeps \
         its charge too. RDKit takes the positive atoms in the order of the \
         input, and its result depends on that order. mini-mol takes them in \
         canonical order.",
    ),
    (
        "uncharge",
        "F[B-](F)(F)F.[NH3+]CC=C[NH3+]",
        "NC=CC[NH3+].F[B-](F)(F)F",
        "As the borate above: one of the two ammonium groups keeps its \
         charge, and mini-mol selects it in canonical order.",
    ),
];

#[test]
fn every_operation_agrees_with_rdkit() {
    let mut failures = Vec::new();
    let mut seen = vec![false; DIFFERENCES.len()];
    let mut count = 0;
    for (operation, input, expected) in rows() {
        count += 1;
        let got = apply(operation, &parse(input)).unwrap();
        let name = smiles::write_canonical(&got).unwrap();
        let known = DIFFERENCES
            .iter()
            .position(|&(op, from, _, _)| (op, from) == (operation, input));
        if let Some(at) = known {
            seen[at] = true;
        }
        match (got.is_same_molecule(&parse(expected)), known) {
            (true, None) => {}
            (true, Some(_)) => failures.push(format!(
                "{operation} {input}: is in DIFFERENCES but agrees with RDKit"
            )),
            (false, None) => {
                failures.push(format!("{operation} {input}: got {name}, RDKit {expected}"));
            }
            (false, Some(at)) if name != DIFFERENCES[at].2 => failures.push(format!(
                "{operation} {input}: got {name}, DIFFERENCES has {}",
                DIFFERENCES[at].2
            )),
            (false, Some(_)) => {}
        }
    }
    failures.extend(
        DIFFERENCES
            .iter()
            .zip(&seen)
            .filter(|&(_, &seen)| !seen)
            .map(|(&(operation, input, _, _), _)| {
                format!("{operation} {input}: is in DIFFERENCES but not in the table")
            }),
    );
    assert!(count > 0, "the table is empty");
    assert!(
        failures.is_empty(),
        "{} of {count} rows:\n{}",
        failures.len(),
        failures.join("\n")
    );
}

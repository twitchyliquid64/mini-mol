//! Compares the oxidation states of `oxidation_states` with those of
//! RDKit's `CalcOxidationNumbers` (`tests/data/oxidation_rdkit.tsv`, made
//! by `tests/data/oxidation_rdkit.py`).

use mm_algo::oxidation_states;
use mm_parse::smiles;

const DATA: &str = include_str!("data/oxidation_rdkit.tsv");

/// The reason for a difference at the atoms of an aromatic ring.
const KEKULE: &str = "The value of an aromatic atom next to an atom of a different element \
     depends on the Kekule form. mini-mol and RDKit use different Kekule \
     forms. A one-off check enumerated the Kekule forms in RDKit. The \
     values of mini-mol are the RDKit values for one of those forms.";

/// The reason for a difference in a molecule with a hydrogen atom in the
/// SMILES.
const EXPLICIT_HYDROGEN: &str = "RDKit gives the hydrogen atom +1, but adds nothing for the bond to \
     the hydrogen atom at the heavy atom. The sum of the RDKit values is \
     therefore not the total charge. mini-mol counts the bond, so that an \
     explicit hydrogen atom and an implicit hydrogen give the same value.";

/// Each molecule where mini-mol intentionally differs from RDKit: its name,
/// the oxidation states of mini-mol, and the reason.
const DIFFERENCES: &[(&str, &str, &str)] = &[
    ("deuterated methane", "1 -4 1 1 1", EXPLICIT_HYDROGEN),
    (
        "methanol with hydrogens",
        "1 -2 1 1 -2 1",
        EXPLICIT_HYDROGEN,
    ),
    ("adenine", "-3 3 -3 2 -3 2 -3 2 -3 1", KEKULE),
    (
        "lamotrigine",
        "-3 4 -2 -2 2 3 -3 -3 0 -1 -1 -1 1 -1 1 -1",
        KEKULE,
    ),
    (
        "pioglitazone",
        "-3 -2 0 -1 -1 1 -2 -1 -2 1 -1 -1 0 -2 0 -2 4 -2 -3 3 -2 -1 -1 -3 1",
        KEKULE,
    ),
    (
        "omeprazole",
        "-2 -2 1 -1 -1 1 -3 4 -3 1 -1 0 -2 -1 2 -3 0 0 -3 1 -2 -2 0 -3",
        KEKULE,
    ),
    (
        "esomeprazole",
        "-2 -2 1 -1 -1 1 -3 4 -3 1 -1 0 -2 -1 2 -3 0 0 -3 1 -2 -2 0 -3",
        KEKULE,
    ),
    (
        "pantoprazole",
        "-2 -2 1 -1 1 -3 1 -1 0 -2 4 -3 1 -1 1 -2 2 -1 -1 -1 -1 1 -3 1 -2 -2",
        KEKULE,
    ),
    (
        "lapatinib",
        "-2 2 -2 -2 -1 -1 -3 -1 1 -1 -1 1 -2 0 -1 -1 1 -3 2 -3 3 -3 1 -1 -1 1 -2 -1 0 -1 -1 -1 1 -1 -1 1 -1 -1 0 -1",
        KEKULE,
    ),
    (
        "sorafenib",
        "-2 -3 3 -2 1 -1 1 -2 1 -1 -1 1 -3 4 -2 -3 1 -1 -1 1 -1 0 -1 3 -1 -1 -1 -1 -1 -1 1 -3",
        KEKULE,
    ),
    (
        "ibrutinib",
        "-3 3 -3 2 -3 2 -2 -2 2 0 -1 -1 1 -2 1 -1 -1 -1 -1 -1 -1 -1 0 0 -2 -2 -1 -3 -1 3 -2 -1 -2",
        KEKULE,
    ),
    (
        "methotrexate",
        "-2 -3 -1 1 0 -3 3 -3 4 -3 -3 3 -3 2 -3 1 -1 -1 0 -1 -1 3 -2 -3 0 -2 -2 3 -2 -2 3 -2 -2",
        KEKULE,
    ),
    (
        "trimethoprim",
        "-2 -2 1 -1 0 -2 0 0 -3 4 -3 -3 3 -3 -1 1 -2 -2 1 -2 -2",
        KEKULE,
    ),
    ("isoniazid", "-2 -2 3 -2 0 -1 1 -3 0 -1", KEKULE),
    (
        "chloroquine",
        "-3 -1 -3 -1 -3 -1 -2 -2 0 -3 -3 1 -1 1 -3 1 -1 1 -1 -1 -1 0",
        KEKULE,
    ),
    (
        "hydroxychloroquine",
        "-3 -1 -3 -1 -1 -2 -1 -2 -2 0 -3 -3 1 -1 1 -3 1 -1 1 -1 -1 -1 0",
        KEKULE,
    ),
    ("ethionamide", "-3 -2 1 -1 0 -1 1 -3 3 -3 -2", KEKULE),
    (
        "atp",
        "-3 3 -3 2 -3 2 -3 2 -3 1 1 -2 0 -1 -2 5 -2 -2 -2 5 -2 -2 -2 5 -2 -2 -2 0 -2 0 -2",
        KEKULE,
    ),
    (
        "bortezomib",
        "-3 -1 -3 -2 -1 -3 3 -2 0 -2 0 -1 -1 -1 -1 -1 -3 3 -2 1 0 -3 1 1 -3 3 -2 -2",
        KEKULE,
    ),
    (
        "quinine",
        "-2 -2 1 -1 -1 1 -3 1 -1 0 0 -2 0 -2 -1 -2 -1 -3 -1 -1 -1 -2 0 -1",
        KEKULE,
    ),
    (
        "thiamine",
        "-3 3 -3 0 0 -1 -3 2 -2 1 -2 -1 -2 1 -3 3 -3 -3",
        KEKULE,
    ),
    (
        "pyridoxal phosphate",
        "-3 2 -3 0 0 -1 -2 5 -2 -2 -2 0 1 -2 1 -2",
        KEKULE,
    ),
    (
        "folic acid",
        "-3 4 -3 3 -2 2 -3 1 -1 -3 1 -1 -1 0 -1 -1 3 -2 -3 0 -2 -2 3 -2 -2 3 -2 -2 0 -3 3 -3",
        KEKULE,
    ),
    (
        "nad+ fragment",
        "-3 3 -2 0 -1 -1 0 -3 1 1 -2 0 -1 -2 0 -2 0 -2",
        KEKULE,
    ),
    (
        "heme b",
        "-3 0 0 -2 -2 3 -2 -2 1 -1 1 -3 1 -1 1 -3 2 -1 1 -3 1 -1 2 -3 0 -3 0 -1 -2 0 -3 0 -1 -2 0 -3 0 -2 -2 3 -2 -2 2",
        KEKULE,
    ),
    (
        "cyclic amp",
        "-3 3 -3 2 -3 2 -3 2 -3 1 1 -2 0 -1 -2 5 -2 -2 -2 0 0 -2",
        KEKULE,
    ),
    ("deuterium oxide", "1 -2 1", EXPLICIT_HYDROGEN),
    ("chloroform-d", "1 2 -1 -1 -1", EXPLICIT_HYDROGEN),
    ("dmso-d6", "1 -2 1 1 0 -2 -2 1 1 1", EXPLICIT_HYDROGEN),
    ("tritiated water", "1 -2", EXPLICIT_HYDROGEN),
    (
        "deuterated toluene",
        "1 -1 -1 1 -1 1 0 -3 1 1 1 -1 1 -1 1",
        EXPLICIT_HYDROGEN,
    ),
    (
        "methanol with explicit h",
        "1 -2 -2 1 1 1",
        EXPLICIT_HYDROGEN,
    ),
    (
        "benzene with explicit h",
        "1 -1 -1 1 -1 1 -1 1 -1 1 -1 1",
        EXPLICIT_HYDROGEN,
    ),
    (
        "alanine with explicit h on centre",
        "-3 0 1 -3 3 -2 -2",
        EXPLICIT_HYDROGEN,
    ),
];

/// Returns the oxidation state of each atom of `input`, in the format of the
/// data file.
fn states(input: &str) -> String {
    let molecule = smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_molecule();
    oxidation_states(&molecule)
        .unwrap()
        .iter()
        .map(|(_, state)| state.to_string())
        .collect::<Vec<_>>()
        .join(" ")
}

/// Returns each molecule of the data file: its name, its SMILES and the
/// oxidation states of RDKit.
fn cases() -> impl Iterator<Item = (&'static str, &'static str, &'static str)> {
    DATA.lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| {
            let mut fields = line.split('\t');
            let mut next = || fields.next().expect("three fields on each line");
            (next(), next(), next())
        })
}

#[test]
fn oxidation_states_agree_with_rdkit() {
    let found: Vec<(&str, &str, String, &str)> = cases()
        .map(|(name, input, rdkit)| (name, input, states(input), rdkit))
        .filter(|(_, _, mine, rdkit)| mine != rdkit)
        .collect();
    let unexpected: Vec<String> = found
        .iter()
        .filter(|(name, _, mine, _)| {
            !DIFFERENCES
                .iter()
                .any(|&(n, m, _)| (n, m) == (*name, mine.as_str()))
        })
        .map(|(name, input, mine, rdkit)| {
            format!("{name}\t{input}\tmm-algo [{mine}]\tRDKit [{rdkit}]")
        })
        .collect();
    let stale: Vec<_> = DIFFERENCES
        .iter()
        .filter(|&&(n, m, _)| {
            !found
                .iter()
                .any(|(fname, _, fmine, _)| (n, m) == (*fname, fmine.as_str()))
        })
        .collect();
    assert!(
        unexpected.is_empty() && stale.is_empty(),
        "{} unexpected differences:\n{}\nstale entries: {stale:?}",
        unexpected.len(),
        unexpected.join("\n")
    );
}

//! Compares the CIP labels of `cip_labels` with those of RDKit's CIP
//! labeler (`tests/data/cip_rdkit.tsv`, made by `tests/data/cip_rdkit.py`).

use mm_algo::cip_labels;
use mm_core::CheckedMolecule;
use mm_parse::smiles;

const DATA: &str = include_str!("data/cip_rdkit.tsv");

/// Each molecule where mini-mol intentionally differs from RDKit: its name,
/// the labels of mini-mol, and the reason.
const DIFFERENCES: &[(&str, &str, &str)] = &[
    (
        "enterobactin",
        "4R 9S 14S",
        "The ring closure 2 crosses the dot, so atom 44 is a carbon with two \
         neighbours and one hydrogen: a radical. A molecule cannot hold a \
         configuration on such an atom. RDKit keeps it and labels it with a \
         phantom fourth neighbour.",
    ),
    (
        "aziridine nitrogen",
        "2S",
        "The SMILES readers differ, not the CIP rules. On a centre with three \
         neighbours and a lone pair, mini-mol puts the lone pair where an \
         implicit hydrogen goes, as OpenSMILES specifies. With a ring-closure \
         digit on the centre, RDKit reads the opposite chirality. Written as \
         C1(C)[N@](C)C1, with no digit on the nitrogen, both give R.",
    ),
    (
        "Troger's base",
        "9S",
        "The same difference in reading as for the aziridine nitrogen.",
    ),
    (
        "wildcard is the centre",
        "2S",
        "The SMILES readers differ, not the CIP rules. RDKit removes the \
         chirality of a wildcard atom when it reads the SMILES, so it has no \
         centre to label. mini-mol keeps the chirality that the SMILES states.",
    ),
];

/// Returns the labels of `molecule` in the format of the data file: the
/// position of each atom from 1 and its descriptor, sorted. A double bond
/// gives a label for each of its atoms.
fn labels(molecule: &CheckedMolecule) -> String {
    let found = cip_labels(molecule);
    let centres = found
        .centres()
        .map(|(atom, label)| (atom.index() + 1, label.to_string()));
    let bonds = found.bonds().flat_map(|(bond, label)| {
        let (a, b) = molecule.bond(bond).atoms();
        [a, b].map(|atom| (atom.index() + 1, label.to_string()))
    });
    let mut all: Vec<(usize, String)> = centres.chain(bonds).collect();
    all.sort();
    all.iter()
        .map(|(at, label)| format!("{at}{label}"))
        .collect::<Vec<_>>()
        .join(" ")
}

/// Returns each molecule of the data file: its name, its SMILES and the
/// labels of RDKit.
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
fn labels_agree_with_rdkit() {
    let found: Vec<(&str, &str, String, &str)> = cases()
        .map(|(name, input, rdkit)| {
            let molecule = smiles::parse(input).unwrap().into_checked();
            (name, input, labels(&molecule), rdkit)
        })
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

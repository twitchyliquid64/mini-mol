//! Compares the atom codes, the atom pair fingerprints and the topological
//! torsion fingerprints with those that RDKit gives, from
//! `data/pairs_rdkit.tsv`. `data/pairs_rdkit.py` makes the file.

use std::collections::{BTreeMap, BTreeSet};

use mm_fingerprint::{
    AtomPairOptions, AtomPairs, CountFingerprint, Prepared, TorsionOptions, Torsions, atom_codes,
};

const TABLE: &str = include_str!("data/pairs_rdkit.tsv");

/// The cases where mm-fingerprint and RDKit give different results because
/// their models are different: the name of the molecule, the columns that
/// differ, and the reason.
const DIFFERENCES: &[(&str, &[&str], &str)] = &[
    (
        "perchlorate",
        PAIRS,
        "RDKit's sanitisation writes the perchlorate ion as [Cl+3]([O-])([O-])([O-])[O-]. \
         Its atoms then have other π electron counts. The ion has no torsions.",
    ),
    (
        "nitro pentavalent",
        PAIRS,
        "RDKit's sanitisation writes N(=O)=O as the charge-separated nitro group \
         [N+](=O)[O-]. The nitrogen and one oxygen then have other π electron \
         counts. The molecule has no torsions.",
    ),
    (
        "borazine",
        CODES,
        "Hückel's rule here makes the ring of borazine aromatic, so each atom has \
         1 π electron. RDKit does not make it aromatic, and the atoms have none.",
    ),
    (
        "arsole",
        CODES,
        "Hückel's rule here makes the ring of arsole aromatic, so the arsenic has 1 \
         π electron. RDKit does not make it aromatic, and the arsenic has none.",
    ),
    ("simvastatin", CHIRAL, LEGACY_LABELS),
    ("pravastatin", CHIRAL, LEGACY_LABELS),
    ("esomeprazole", CHIRAL, LEGACY_LABELS),
    ("tiotropium", CHIRAL, LEGACY_LABELS),
    ("ethinylestradiol", CHIRAL, LEGACY_LABELS),
    ("finasteride", CHIRAL, LEGACY_LABELS),
    ("rifampicin", CHIRAL, LEGACY_LABELS),
    ("atropine", CHIRAL, LEGACY_LABELS),
    ("scopolamine", CHIRAL, LEGACY_LABELS),
    ("sulfoxide chiral", CHIRAL, LEGACY_LABELS),
    ("alpha-pinene", CHIRAL, LEGACY_LABELS),
    ("inositol myo", CHIRAL, LEGACY_LABELS),
    ("vitamin d3", CHIRAL, LEGACY_LABELS),
    ("saxitoxin fragment", CHIRAL, LEGACY_LABELS),
];

/// The columns that differ when the atom codes differ in a molecule with no
/// torsion.
const PAIRS: &[&str] = &["codes", "pairs", "pairs_folded", "pairs_bits"];

/// The columns that differ when the atom codes differ.
const CODES: &[&str] = &[
    "codes",
    "pairs",
    "pairs_folded",
    "pairs_bits",
    "torsions",
    "torsions_folded",
    "torsions_bits",
];

/// The columns with chirality.
const CHIRAL: &[&str] = &["pairs_chiral", "torsions_chiral"];

/// The reason of each difference of the chirality columns.
const LEGACY_LABELS: &str = "RDKit 2026.09.3 takes the R or S label of an atom code from its \
     legacy stereo perception. In this molecule, the legacy perception gives the wrong label \
     to a centre, gives R or S to a pseudo-asymmetric centre (r or s), or gives no label. \
     mm_algo::cip_labels gives the labels of RDKit's new CIP labeler \
     (rdCIPLabeler.AssignCIPLabels) for each centre, and a pseudo-asymmetric centre has no \
     chirality bits.";

/// The columns of the table after the name and the SMILES.
const COLUMNS: [&str; 9] = [
    "codes",
    "pairs",
    "pairs_folded",
    "pairs_bits",
    "torsions",
    "torsions_folded",
    "torsions_bits",
    "pairs_chiral",
    "torsions_chiral",
];

fn counts_text(fp: &CountFingerprint) -> String {
    fp.iter()
        .map(|(code, count)| format!("{code}:{count}"))
        .collect::<Vec<_>>()
        .join(" ")
}

/// Returns the value of each column that mm-fingerprint calculates for
/// `smiles`.
fn calculate(smiles: &str) -> [String; 9] {
    let molecule = mm_parse::smiles::parse(smiles).unwrap().into_molecule();
    let prepared = Prepared::new(&molecule).unwrap();
    let pairs = AtomPairs::new(AtomPairOptions::default()).unwrap();
    let torsions = Torsions::new(TorsionOptions::default()).unwrap();
    let pairs_chiral = AtomPairs::new(AtomPairOptions {
        chirality: true,
        ..AtomPairOptions::default()
    })
    .unwrap();
    let torsions_chiral = Torsions::new(TorsionOptions {
        chirality: true,
        ..TorsionOptions::default()
    })
    .unwrap();
    [
        atom_codes(&prepared, false)
            .iter()
            .map(u32::to_string)
            .collect::<Vec<_>>()
            .join(","),
        counts_text(&pairs.sparse_counts(&prepared)),
        counts_text(&pairs.counts(&prepared)),
        pairs.bits(&prepared).to_bit_list(),
        counts_text(&torsions.sparse_counts(&prepared)),
        counts_text(&torsions.counts(&prepared)),
        torsions.bits(&prepared).to_bit_list(),
        counts_text(&pairs_chiral.sparse_counts(&prepared)),
        counts_text(&torsions_chiral.sparse_counts(&prepared)),
    ]
}

#[test]
fn pairs_and_torsions_agree_with_rdkit() {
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
            .filter(|((value, expected), _)| **expected != "-" && value != *expected)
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

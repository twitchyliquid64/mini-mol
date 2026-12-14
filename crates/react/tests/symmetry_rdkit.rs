//! Compares the symmetry classes of `distinct` with the classes of RDKit's
//! canonical ranking (`tests/data/symmetry_rdkit.tsv`, made by
//! `tests/data/symmetry_rdkit.py`).

use std::collections::BTreeMap;

use mm_parse::smiles;
use mm_react::{Reactant, distinct};

const DATA: &str = include_str!("data/symmetry_rdkit.tsv");

/// Each molecule where the classes differ from those of RDKit: its name,
/// the classes of mini-mol, and the reason.
const DIFFERENCES: &[(&str, &str, &str)] = &[
    (
        "perchlorate",
        "0 1 2,3,4",
        "RDKit is right for the ion, and mini-mol is right for the graph as \
         written. RDKit's SMILES reader changes Cl(=O)(=O)(=O)[O-] to [Cl+3] \
         with four [O-], so the four oxygens are in one class. mini-mol keeps \
         one O- and three =O. The ranking does not use resonance, so the O- \
         is in a class of its own.",
    ),
    (
        "nitro pentavalent",
        "0 1 2,3",
        "mini-mol is right. RDKit's SMILES reader changes N(=O)=O to \
         [N+](=O)[O-], and the two oxygens then differ in charge. mini-mol \
         keeps the two =O, which are equivalent.",
    ),
    (
        "pentalene",
        "0,4 1,3,5,7 2,6",
        "mini-mol is right for its model of a molecule. The canonical ranking \
         of mini-mol uses the normalised form of is_same_molecule, in which \
         the two Kekulé forms of a ring of alternating bonds are one molecule. \
         The skeleton of pentalene then has four classes, with the carbons \
         next to the ring fusion in one class. RDKit does not make pentalene \
         aromatic and ranks the one Kekulé form of the SMILES. That form has \
         a lower symmetry, which separates 1 and 5 from 3 and 7.",
    ),
    (
        "two cyclobutanes and cyclooctane",
        "0,1,2,3,4,5,6,7 8,9,10,11,12,13,14,15",
        "mini-mol is right. Each carbon is a CH2 with two CH2 neighbours, so \
         the refinement of atom invariants that RDKit uses cannot separate \
         them. No automorphism maps a carbon of a cyclobutane to a carbon of \
         the cyclooctane. The search of mini-mol is exact.",
    ),
    (
        "two cyclopropanes and cyclohexane",
        "0,1,2,3,4,5 6,7,8,9,10,11",
        "The reason is the same as for the cyclobutanes and the cyclooctane.",
    ),
];

/// Returns each molecule of the data file: its name, its SMILES and the
/// classes of RDKit.
fn cases() -> impl Iterator<Item = (&'static str, &'static str, &'static str)> {
    DATA.lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| {
            let mut fields = line.split('\t');
            let mut next = || fields.next().expect("three fields on each line");
            (next(), next(), next())
        })
}

/// Returns the symmetry classes of `input` in the format of the data file:
/// each class as the positions of its atoms, separated by commas, and the
/// classes in order of their first atom.
///
/// The function also checks that `distinct` keeps one atom of each class.
fn classes(input: &str) -> String {
    let mol = smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_molecule();
    let reactant = Reactant::new(&mol).unwrap_or_else(|e| panic!("{input}: {e}"));
    let symmetry = reactant.symmetry();
    let mut by_class: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
    mol.atoms().for_each(|atom| {
        by_class
            .entry(symmetry.class(atom.id()))
            .or_default()
            .push(atom.id().index());
    });
    let kept = distinct(&reactant, mol.atoms().map(|atom| atom.id()), |&atom| atom).count();
    assert_eq!(
        kept,
        by_class.len(),
        "{input}: distinct keeps one atom of each class"
    );
    let mut groups: Vec<Vec<usize>> = by_class.into_values().collect();
    groups.sort();
    groups
        .iter()
        .map(|group| {
            group
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
                .join(",")
        })
        .collect::<Vec<_>>()
        .join(" ")
}

#[test]
fn symmetry_classes_agree_with_rdkit() {
    let found: Vec<(&str, &str, String, &str)> = cases()
        .map(|(name, input, rdkit)| (name, input, classes(input), rdkit))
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
            format!("{name}\t{input}\tmm-react [{mine}]\tRDKit [{rdkit}]")
        })
        .collect();
    let stale: Vec<_> = DIFFERENCES
        .iter()
        .filter(|&&(n, m, _)| {
            !found
                .iter()
                .any(|(name, _, mine, _)| (n, m) == (*name, mine.as_str()))
        })
        .collect();
    assert!(
        unexpected.is_empty() && stale.is_empty(),
        "{} unexpected differences:\n{}\nstale entries: {stale:?}",
        unexpected.len(),
        unexpected.join("\n")
    );
}

//! Compares `alkenes`, the β carbons of `leaving_groups` and `dienes` with
//! an independent classification made from the RDKit graph
//! (`tests/data/alkenes_rdkit.tsv`, made by `tests/data/alkenes_rdkit.py`).

use std::collections::BTreeSet;

use mm_core::Molecule;
use mm_parse::smiles;
use mm_react::{AlkeneSubstitution, Reactant, SCis, alkenes, dienes, leaving_groups};

const DATA: &str = include_str!("data/alkenes_rdkit.tsv");

/// Each molecule where the substitution of a C=C differs from the RDKit
/// classification: its name, the C=C bonds of mini-mol, and the reason.
///
/// The differences in the aromaticity model are those of
/// `tests/carbons_rdkit.rs`: a C=C of a ring that is aromatic in mini-mol
/// and not in RDKit is not an alkene in mini-mol.
const ALKENE_DIFFERENCES: &[(&str, &str, &str)] = &[
    (
        "piroxicam",
        "",
        "Hückel's rule in mini-mol makes the benzothiazine ring aromatic, \
         because it gives the sulfone sulfur no π electrons. RDKit does not.",
    ),
    ("meloxicam", "", "The reason is the same as for piroxicam."),
    (
        "heme b",
        "27-28:M 32-33:M",
        "Hückel's rule in mini-mol makes each of the four pyrrole rings of a \
         porphyrin aromatic. RDKit makes the β carbons of two of them not \
         aromatic, so the C=C bonds 1-2 and 29-31 are alkenes in RDKit.",
    ),
    (
        "chlorophyll fragment porphine",
        "",
        "The reason is the same as for heme b.",
    ),
    ("porphine", "", "The reason is the same as for heme b."),
    (
        "arsole",
        "",
        "Hückel's rule in mini-mol counts the lone pair of the arsenic, as for \
         the nitrogen of pyrrole. RDKit does not make the ring aromatic.",
    ),
    (
        "(E)-cycloheptene written trans",
        "3-4:T",
        "mini-mol uses the stated geometry before the rule for small rings. \
         RDKit drops the geometry of a double bond in a ring of fewer than 8 \
         atoms, and the rule then gives cis. trans-Cycloheptene is a known, \
         short-lived compound, so mini-mol keeps the geometry as written.",
    ),
];

/// Each molecule where the β carbons of a leaving group differ: its name,
/// the β carbons of mini-mol, and the reason.
const BETA_DIFFERENCES: &[(&str, &str, &str)] = &[];

/// Each molecule where the dienes differ: its name, the dienes of
/// mini-mol, and the reason.
///
/// The differences in the aromaticity model are those of
/// `tests/carbons_rdkit.rs`: a C=C of a ring that is aromatic in mini-mol
/// and not in RDKit is not an alkene in mini-mol.
const DIENE_DIFFERENCES: &[(&str, &str, &str)] = &[
    (
        "heme b",
        "",
        "The C=C bond 29-31 is in a pyrrole ring that is aromatic in mini-mol \
         and not in RDKit. See ALKENE_DIFFERENCES.",
    ),
    (
        "arsole",
        "",
        "The ring is aromatic in mini-mol and not in RDKit. See \
         ALKENE_DIFFERENCES.",
    ),
];

/// One molecule of the data file.
struct Case {
    name: &'static str,
    smiles: &'static str,
    alkenes: &'static str,
    eliminations: &'static str,
    dienes: &'static str,
}

fn cases() -> impl Iterator<Item = Case> {
    DATA.lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| {
            let mut fields = line.split('\t');
            let mut next = || fields.next().expect("five fields on each line");
            Case {
                name: next(),
                smiles: next(),
                alkenes: next(),
                eliminations: next(),
                dienes: next(),
            }
        })
}

fn molecule(input: &str) -> Molecule {
    smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_molecule()
}

/// Returns the code of `substitution` in the format of the data file.
fn code(substitution: AlkeneSubstitution) -> char {
    match substitution {
        AlkeneSubstitution::Unsubstituted => 'U',
        AlkeneSubstitution::Mono => 'M',
        AlkeneSubstitution::Geminal => 'G',
        AlkeneSubstitution::Cis => 'C',
        AlkeneSubstitution::Trans => 'T',
        AlkeneSubstitution::Vicinal => 'V',
        AlkeneSubstitution::Tri => '3',
        AlkeneSubstitution::Tetra => '4',
    }
}

/// Returns `items` sorted as strings and separated by spaces, as in the
/// data file.
fn joined(items: impl IntoIterator<Item = String>) -> String {
    let mut items: Vec<String> = items.into_iter().collect();
    items.sort();
    items.join(" ")
}

/// Checks the differences in `found` against `listed`. Each item of `found`
/// is a name, a SMILES, the value of mini-mol and the value of RDKit. Fails
/// if a difference is not listed, or if a listed difference no longer
/// occurs.
fn check(listed: &[(&str, &str, &str)], found: &[(&str, &str, String, String)]) {
    let unexpected: Vec<String> = found
        .iter()
        .filter(|(name, _, mine, _)| {
            !listed
                .iter()
                .any(|&(n, m, _)| (n, m) == (*name, mine.as_str()))
        })
        .map(|(name, input, mine, rdkit)| {
            format!("{name}\t{input}\tmm-react [{mine}]\tRDKit [{rdkit}]")
        })
        .collect();
    let stale: Vec<_> = listed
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

/// Checks the differences against `listed`. For each molecule, `mine`
/// returns the value of mini-mol and the value of RDKit.
fn compare(listed: &[(&str, &str, &str)], mine: impl Fn(&Case, &Molecule) -> (String, String)) {
    let found: Vec<(&str, &str, String, String)> = cases()
        .filter_map(|case| {
            let mol = molecule(case.smiles);
            let (ours, theirs) = mine(&case, &mol);
            (ours != theirs).then_some((case.name, case.smiles, ours, theirs))
        })
        .collect();
    check(listed, &found);
}

#[test]
fn alkene_substitution_agrees_with_rdkit() {
    compare(ALKENE_DIFFERENCES, |case, mol| {
        let found = alkenes(&Reactant::new(mol).unwrap());
        let ours = joined(found.iter().map(|alkene| {
            let (a, b) = mol.bond(alkene.bond).atoms();
            let (a, b) = (a.index().min(b.index()), a.index().max(b.index()));
            format!("{a}-{b}:{}", code(alkene.substitution))
        }));
        (ours, case.alkenes.to_string())
    });
}

#[test]
fn beta_carbons_agree_with_rdkit() {
    compare(BETA_DIFFERENCES, |case, mol| {
        let found = leaving_groups(&Reactant::new(mol).unwrap());
        let ours = joined(found.iter().flat_map(|group| {
            let (carbon, atom) = (group.carbon.index(), group.atom.index());
            group.beta.iter().map(move |beta| {
                format!(
                    "{carbon}-{atom}-{}:{}",
                    beta.atom.index(),
                    code(beta.alkene)
                )
            })
        }));
        // RDKit lists each pair of a carbon and a heteroatom on it. Keep the
        // pairs that are leaving groups of mini-mol.
        let groups: BTreeSet<String> = found
            .iter()
            .map(|group| format!("{}-{}-", group.carbon.index(), group.atom.index()))
            .collect();
        let theirs = joined(
            case.eliminations
                .split_whitespace()
                .filter(|item| {
                    groups
                        .iter()
                        .any(|prefix| item.starts_with(prefix.as_str()))
                })
                .map(ToString::to_string),
        );
        (ours, theirs)
    });
}

#[test]
fn dienes_agree_with_rdkit() {
    compare(DIENE_DIFFERENCES, |case, mol| {
        let found = dienes(&Reactant::new(mol).unwrap());
        let ours = joined(found.iter().map(|diene| {
            let [a, b, c, d] = diene.atoms.map(|atom| atom.index());
            let [a, b, c, d] = if b < c { [a, b, c, d] } else { [d, c, b, a] };
            let s_cis = match diene.s_cis {
                SCis::Locked => 'L',
                SCis::Reachable => 'R',
                SCis::Impossible => 'I',
            };
            format!("{a}-{b}-{c}-{d}:{s_cis}")
        }));
        (ours, case.dienes.to_string())
    });
}

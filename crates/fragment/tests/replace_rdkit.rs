//! Compares `replace_core` and `replace_side_chains` with RDKit
//! (`tests/data/replace_rdkit.tsv`, made by `tests/data/replace_rdkit.py`).

use std::collections::HashSet;

use mm_core::{Atom, AtomId, CheckedMolecule};
use mm_fragment::{replace_core, replace_side_chains};
use mm_parse::smiles;

const DATA: &str = include_str!("data/replace_rdkit.tsv");

/// The cases where mm-fragment and RDKit give different results: the name
/// of the molecule, the core, the column, the value of mm-fragment, and
/// the reason.
const DIFFERENCES: &[(&str, &str, &str, &str, &str)] = &[
    (
        "methylcyclopropane",
        "*~*~*",
        "core_only",
        "[1*]C(C)C[2*]",
        ONE_WILDCARD,
    ),
    (
        "norbornane",
        "C1CCCCC1",
        "core_only",
        "[1*]C1CCC([2*])CC1",
        ONE_WILDCARD,
    ),
    (
        "fosfomycin",
        "*~*~*",
        "core_only",
        "[1*][C@H](C)O[2*]",
        ONE_WILDCARD,
    ),
    (
        "thiotepa",
        "[CX4][NX3]",
        "core_only",
        "[1*]CN([2*])[3*]",
        ONE_WILDCARD,
    ),
    (
        "silver nitrate",
        "*~*~*",
        "core_only",
        "[1*][NH+]([O-])[O-]",
        BRACKET,
    ),
    (
        "camphor",
        "C1CCCCC1",
        "core_only",
        "[1*][C@@H]1CC[C@@]([2*])([3*])C([4*])C1",
        ONE_WILDCARD,
    ),
    ("azide anion", "[#7,#8]", "core_only", "[1*][NH-]", BRACKET),
    ("phenyl azide", "[#7,#8]", "core_only", "[1*][NH-]", BRACKET),
    (
        "diazomethane",
        "[#7,#8]",
        "core_only",
        "[1*][NH2+][2*]",
        BRACKET,
    ),
    (
        "nitrone",
        "[CX4][NX3]",
        "core_only",
        "[1*][NH+]([2*])C",
        BRACKET,
    ),
    (
        "nitrone",
        "[#7,#8]",
        "core_only",
        "[1*][NH+]([2*])[3*]",
        BRACKET,
    ),
    ("nitrone", "*~*~*", "core_only", "[1*][NH+](C)[O-]", BRACKET),
    (
        "nitromethane",
        "[CX4][NX3]",
        "core_only",
        "[1*][NH+]([2*])C",
        BRACKET,
    ),
    (
        "nitromethane",
        "[#7,#8]",
        "core_only",
        "[1*][NH+]([2*])[3*]",
        BRACKET,
    ),
    (
        "nitromethane",
        "*~*~*",
        "core_only",
        "[1*][NH+](C)[O-]",
        BRACKET,
    ),
    (
        "nitrate",
        "*~*~*",
        "core_only",
        "[1*][NH+]([O-])[O-]",
        BRACKET,
    ),
    (
        "isocyanide",
        "[#7,#8]",
        "core_only",
        "[1*][NH2+][2*]",
        BRACKET,
    ),
    (
        "iminium",
        "[CX4][NX3]",
        "core_only",
        "[1*][NH+]([2*])C",
        BRACKET,
    ),
    (
        "iminium",
        "[#7,#8]",
        "core_only",
        "[1*][NH+]([2*])[3*]",
        BRACKET,
    ),
    ("iminium", "*~*~*", "core_only", "[1*][NH+](C)C", BRACKET),
    (
        "nitrile oxide",
        "[#7,#8]",
        "core_only",
        "[1*][NH2+][2*]",
        BRACKET,
    ),
    (
        "cubane",
        "C1CCCCC1",
        "core_only",
        "[1*]C1C([2*])C2C([3*])C([4*])C12",
        ONE_WILDCARD,
    ),
    (
        "cubane",
        "*~*~*",
        "core_only",
        "[1*]C([2*])C([3*])C([4*])[5*]",
        ONE_WILDCARD,
    ),
    (
        "prismane",
        "[#6]1~[#6]~[#6]~[#6]~[#6]~1",
        "core_only",
        "[1*]C1C2C([2*])C([3*])C12",
        ONE_WILDCARD,
    ),
    (
        "tetrahedrane",
        "*~*~*",
        "core_only",
        "[1*]C1C([2*])C1[3*]",
        ONE_WILDCARD,
    ),
    (
        "propellane",
        "[#6]1~[#6]~[#6]~[#6]~[#6]~1",
        "core_only",
        "[1*]C12CC([2*])C2C1",
        ONE_WILDCARD,
    ),
    (
        "propellane",
        "*~*~*",
        "core_only",
        "[1*]C([2*])([3*])CC([4*])[5*]",
        ONE_WILDCARD,
    ),
    (
        "aziridine n-methyl",
        "*~*~*",
        "core_only",
        "[1*]N(C)C[2*]",
        ONE_WILDCARD,
    ),
    (
        "carbon monoxide",
        "[#7,#8]",
        "core_only",
        "[1*][OH2+]",
        BRACKET,
    ),
    ("nitric oxide", "[#7,#8]", "core_only", "[1*]N", BRACKET),
    (
        "aziridine",
        "[CX4][NX3]",
        "core_only",
        "[1*]CN[2*]",
        ONE_WILDCARD,
    ),
    ("oxetane", "*~*~*", "core_only", "[1*]CCO[2*]", ONE_WILDCARD),
    (
        "tnt",
        "[#7,#8]",
        "core_only",
        "[1*][NH+]([2*])[3*]",
        BRACKET,
    ),
    (
        "bridge of one atom",
        "C1CCCCC1",
        "core_only",
        "[1*]C1CCC([2*])CC1",
        ONE_WILDCARD,
    ),
];

/// One side chain atom has bonds to two core atoms. RDKit changes that
/// atom to one wildcard atom with two bonds and one label. mm-fragment
/// makes a wildcard atom for each bond.
const ONE_WILDCARD: &str = "RDKit makes one wildcard atom for two bonds to the core";

/// A core atom loses a double bond or a triple bond, and mm-fragment
/// infers its hydrogen count again. RDKit also does this for an atom that
/// the SMILES writes with no brackets. RDKit keeps the count of an atom
/// that the SMILES writes in brackets, such as `[N+]`.
const BRACKET: &str = "RDKit keeps the hydrogen count of an atom written in brackets";

fn read(input: &str) -> CheckedMolecule {
    smiles::molecule(input).unwrap_or_else(|e| panic!("{input}: {e}"))
}

/// Returns, for each label, the smallest label of a cut at the same core
/// atom. The value at index `i` is for the label `i + 1`.
///
/// RDKit sorts the wildcard atoms by core atom and then by the address of
/// the atom in memory. The labels of two side chains on one core atom are
/// therefore in no fixed order in RDKit, and the test does not compare
/// that order.
fn first_labels(molecule: &CheckedMolecule, core: &[AtomId]) -> Vec<u16> {
    let in_core: HashSet<AtomId> = core.iter().copied().collect();
    let mut seen = HashSet::new();
    core.iter()
        .filter(|&&id| seen.insert(id))
        .map(|&id| {
            molecule
                .atom(id)
                .neighbours()
                .filter(|neighbour| !in_core.contains(&neighbour.id()))
                .count()
        })
        .scan(1u16, |next, cuts| {
            let first = *next;
            *next += u16::try_from(cuts).unwrap();
            Some(std::iter::repeat_n(first, cuts))
        })
        .flatten()
        .collect()
}

/// Returns `molecule` with each wildcard atom changed for the comparison:
///
/// - Its label becomes the label of [`first_labels`].
/// - Its charge becomes 0. `ReplaceSidechains` changes a side chain atom
///   to a wildcard atom and keeps the charge of that atom: the result for
///   nitrobenzene and its ring is `[1*+]c1ccccc1`. mm-fragment makes a new
///   wildcard atom with no charge.
fn relaxed(molecule: &CheckedMolecule, first_labels: &[u16]) -> CheckedMolecule {
    molecule
        .with_atoms(|atom| {
            let first = |label: u16| {
                let index = usize::from(label).checked_sub(1)?;
                first_labels.get(index).copied()
            };
            Some(match atom.is_wildcard() {
                true => Atom {
                    charge: 0,
                    isotope: atom.isotope.map(|label| first(label).unwrap_or(label)),
                    ..*atom
                },
                false => *atom,
            })
        })
        .checked()
        .unwrap()
}

/// Returns `true` if `mine` is the molecule that RDKit wrote in `field`: a
/// SMILES, or `-` for an empty molecule. See [`relaxed`].
fn agrees(mine: &CheckedMolecule, field: &str, first_labels: &[u16]) -> bool {
    match field {
        "-" => mine.is_empty(),
        smiles => {
            relaxed(mine, first_labels).is_same_molecule(&relaxed(&read(smiles), first_labels))
        }
    }
}

#[test]
fn side_chains_and_cores_agree_with_rdkit() {
    let mut found: Vec<(&str, &str, &str, String, &str)> = Vec::new();
    let mut rows = 0;
    for line in DATA.lines().filter(|line| !line.starts_with('#')) {
        let fields: Vec<&str> = line.split('\t').collect();
        let [name, input, core, matched, rdkit_side_chains, rdkit_core] = fields[..] else {
            panic!("six fields: {line}");
        };
        rows += 1;
        let molecule = read(input);
        let ids: Vec<AtomId> = molecule.atoms().map(|atom| atom.id()).collect();
        let atoms: Vec<AtomId> = matched
            .split(',')
            .map(|index| ids[index.parse::<usize>().unwrap()])
            .collect();
        let columns = [
            (
                "side_chains",
                replace_core(&molecule, &atoms),
                rdkit_side_chains,
            ),
            (
                "core_only",
                replace_side_chains(&molecule, &atoms),
                rdkit_core,
            ),
        ];
        let first_labels = first_labels(&molecule, &atoms);
        for (column, mine, rdkit) in columns {
            if !agrees(&mine, rdkit, &first_labels) {
                found.push((name, core, column, smiles::write_canonical(&mine), rdkit));
            }
        }
    }
    assert_eq!(rows, 2707);

    let unexpected: Vec<String> = found
        .iter()
        .filter(|(name, core, column, mine, _)| {
            !DIFFERENCES
                .iter()
                .any(|&(n, c, k, m, _)| (n, c, k, m) == (*name, *core, *column, mine.as_str()))
        })
        .map(|(name, core, column, mine, rdkit)| {
            format!("{name}\t{core}\t{column}\tmm-fragment {mine}\tRDKit {rdkit}")
        })
        .collect();
    let stale: Vec<_> = DIFFERENCES
        .iter()
        .filter(|&&(n, c, k, m, _)| {
            !found.iter().any(|(name, core, column, mine, _)| {
                (n, c, k, m) == (*name, *core, *column, mine.as_str())
            })
        })
        .collect();
    assert!(
        unexpected.is_empty() && stale.is_empty(),
        "{} unexpected differences:\n{}\nstale entries: {stale:?}",
        unexpected.len(),
        unexpected.join("\n")
    );
}

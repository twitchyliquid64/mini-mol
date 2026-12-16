//! Compares the products of `Transform::run` with the products of RDKit's
//! `RunReactants`, from `data/transform_rdkit.tsv`.
//! `data/transform_rdkit.py` makes the file.

use mm_core::CheckedMolecule;
use mm_parse::smiles;
use mm_rxn::Transform;

const TABLE: &str = include_str!("data/transform_rdkit.tsv");

/// The cases where mm-rxn intentionally differs from RDKit: the reaction
/// SMARTS, the reactants, the outcomes of mm-rxn in the format of the
/// table, and the reason.
const DIFFERENCES: &[(&str, &str, &str, &str)] = &[
    (
        "[N+:1]>>[N+0:1]",
        "C[NH3+]",
        "CN",
        "mm-rxn infers the hydrogen count of an atom again when its charge changes. \
         RDKit keeps the three hydrogens of the bracket atom, and the neutral \
         nitrogen then has too many bonds.",
    ),
    (
        "[N+:1](=[O:2])[O-:3]>>[N+0:1](=[O:2])=[O-0:3]",
        "C[N+](=O)[O-]",
        "CN(=O)=O",
        "mm-rxn returns the molecule that the product template states. The \
         sanitisation of RDKit changes the nitro group back to the charged form.",
    ),
    (
        "[C:1](=[O:2])([C:3])[F:4]>>[C@:1]([OH:2])([C:3])([F:4])",
        "CC(=O)F",
        "C[C@H](O)F",
        "The centre is the first atom of the template and has three neighbours. \
         mm-parse puts the neighbour that is not written first, as SMILES does \
         for [C@H](O)(C)F. RDKit puts it last. The two agree for [C@H:1], for a \
         centre with four neighbours and for a centre that is not written first.",
    ),
    (
        "[C:1](=[O:2])([C:3])[F:4]>>[C@@:1]([OH:2])([C:3])([F:4])",
        "CC(=O)F",
        "C[C@@H](O)F",
        "As for the row above.",
    ),
    (
        "[C:1][Cl]>>[C:1]",
        "C[C@](F)(Cl)CC",
        "CC[C@@H](C)F",
        "The new hydrogen takes the position of the chlorine, so the centre keeps \
         its geometry. RDKit keeps its chirality mark and puts the implicit \
         hydrogen last in the order of the neighbours, which inverts the centre.",
    ),
    (
        "[C:1]=[C:2][Cl]>>[C:1]=[C:2]Br",
        "C/C=C/Cl",
        "C/C=C/Br",
        "The bromine takes the position of the chlorine, so the double bond \
         keeps its geometry. RDKit removes the geometry.",
    ),
];

/// Returns the canonical SMILES of mini-mol for `input`, which can have
/// more than one molecule.
fn canonical(input: &str) -> String {
    let molecule = smiles::parse(input).unwrap_or_else(|e| panic!("{input}: {e}"));
    smiles::write_canonical(molecule.molecule())
}

/// Returns the outcomes of mm-rxn in the format of the table, with each
/// outcome in the canonical SMILES of mini-mol.
fn run(smarts: &str, reactants: &str) -> String {
    let transform = Transform::parse(smarts).unwrap_or_else(|e| panic!("{smarts}: {e}"));
    let molecules: Vec<CheckedMolecule> = reactants
        .split(' ')
        .map(|r| smiles::molecule(r).unwrap())
        .collect();
    let refs: Vec<&CheckedMolecule> = molecules.iter().collect();
    let mut outcomes: Vec<String> = transform
        .run(&refs)
        .unwrap()
        .map(|outcome| {
            // The atom maps are not compared.
            let products: Vec<String> = outcome
                .reaction()
                .products()
                .iter()
                .map(|p| smiles::write(p.molecule()))
                .collect();
            canonical(&products.join("."))
        })
        .collect();
    outcomes.sort_unstable();
    outcomes.dedup();
    format(&outcomes)
}

fn format(outcomes: &[String]) -> String {
    if outcomes.is_empty() {
        "-".to_owned()
    } else {
        outcomes.join(" ")
    }
}

/// Returns the outcomes of RDKit with each outcome in the canonical SMILES
/// of mini-mol.
fn expected(outcomes: &str) -> String {
    let mut outcomes: Vec<String> = outcomes
        .split(' ')
        .filter(|&outcome| outcome != "-")
        .map(canonical)
        .collect();
    outcomes.sort_unstable();
    outcomes.dedup();
    format(&outcomes)
}

#[test]
fn products_agree_with_rdkit() {
    let differences: Vec<(&str, &str, String)> = TABLE
        .lines()
        .filter(|line| !line.starts_with('#'))
        .filter_map(|line| {
            let columns: Vec<&str> = line.split('\t').collect();
            let [smarts, reactants, outcomes] = columns[..] else {
                panic!("a row has three columns: {line}");
            };
            let found = run(smarts, reactants);
            (found != expected(outcomes)).then_some((smarts, reactants, found))
        })
        .collect();
    let listed: Vec<(&str, &str, String)> = DIFFERENCES
        .iter()
        .map(|&(smarts, reactants, found, _)| (smarts, reactants, found.to_owned()))
        .collect();
    if differences != listed {
        for (smarts, reactants, found) in &differences {
            let row = TABLE
                .lines()
                .find(|line| line.starts_with(&format!("{smarts}\t{reactants}\t")))
                .unwrap();
            let rdkit = expected(row.rsplit('\t').next().unwrap());
            eprintln!("{smarts}\t{reactants}\n  mm-rxn: {found}\n  RDKit:  {rdkit}");
        }
    }
    assert_eq!(differences, listed);
}

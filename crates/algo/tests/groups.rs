//! `functional_groups`, on molecules read from SMILES.

use mm_algo::{Degree, GroupKind, functional_groups};
use mm_core::Molecule;
use mm_parse::smiles;

use Degree::*;
use GroupKind::*;

fn read(input: &str) -> Molecule {
    smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_molecule()
}

/// The kinds of the groups of `input`, sorted.
fn kinds(input: &str) -> Vec<GroupKind> {
    let mut kinds: Vec<GroupKind> = functional_groups(&read(input))
        .unwrap()
        .iter()
        .map(|group| group.kind)
        .collect();
    kinds.sort();
    kinds
}

#[test]
fn one_group_each() {
    for (input, kind) in [
        ("CO", Alcohol(Primary)),
        ("CCO", Alcohol(Primary)),
        ("CC(C)O", Alcohol(Secondary)),
        ("CC(C)(C)O", Alcohol(Tertiary)),
        ("COC", Ether),
        ("C1CO1", Ether),
        ("CC=O", Aldehyde),
        ("C=O", Aldehyde),
        ("CC(C)=O", Ketone),
        ("CC(=O)O", CarboxylicAcid),
        ("OC=O", CarboxylicAcid),
        ("CC(=O)OC", Ester),
        ("CC(N)=O", Amide),
        ("CC(=O)N(C)C", Amide),
        ("CN", Amine(Primary)),
        ("CNC", Amine(Secondary)),
        ("CN(C)C", Amine(Tertiary)),
        ("CC#N", Nitrile),
        ("C[N+](=O)[O-]", Nitro),
        ("CN(=O)=O", Nitro),
        ("CS", Thiol),
        ("CSC", Sulfide),
        ("CSSC", Disulfide),
        ("CF", Halide),
        ("CCBr", Halide),
        ("OP(=O)(O)O", Phosphate),
        ("COP(=O)(O)OC", Phosphate),
        ("CC(O)OC", Hemiacetal),
        ("CC(OC)OC", Acetal),
        ("C=C", Alkene),
        ("CC#CC", Alkyne),
    ] {
        assert_eq!(kinds(input), [kind], "{input}");
    }
}

#[test]
fn several_groups() {
    for (input, expected) in [
        ("CCCC", vec![]),
        (
            "OCC(O)CO",
            vec![Alcohol(Primary), Alcohol(Primary), Alcohol(Secondary)],
        ),
        ("Oc1ccccc1", vec![Arene, Phenol]),
        // A Kekulé form. Hückel's rule finds the arene.
        ("OC1=CC=CC=C1", vec![Arene, Phenol]),
        ("C=CO", vec![Alkene, Enol]),
        ("Nc1ccccc1", vec![Arene, Amine(Primary)]),
        ("c1ccc2ccccc2c1", vec![Arene, Arene]),
        ("C=CC=C", vec![Alkene, Alkene]),
        ("NCC(=O)O", vec![CarboxylicAcid, Amine(Primary)]),
        // Aspirin.
        ("CC(=O)Oc1ccccc1C(=O)O", vec![Arene, CarboxylicAcid, Ester]),
        // Cyclic glucose. The ring oxygen is part of the hemiacetal.
        (
            "OCC1OC(O)C(O)C(O)C1O",
            vec![
                Alcohol(Primary),
                Alcohol(Secondary),
                Alcohol(Secondary),
                Alcohol(Secondary),
                Hemiacetal,
            ],
        ),
        // The OH of an acid is not an alcohol. The nitrogen of an amide is
        // not an amine.
        ("OCC(=O)O", vec![Alcohol(Primary), CarboxylicAcid]),
        ("NCC(N)=O", vec![Amide, Amine(Primary)]),
    ] {
        assert_eq!(kinds(input), expected, "{input}");
    }
}

#[test]
fn a_ring_written_aromatic_that_fails_huckels_rule_is_not_an_arene() {
    // Cyclooctatetraene has 8 π electrons. Its Kekulé form has four C=C.
    assert_eq!(kinds("c1ccccccc1"), [Alkene; 4]);
}

#[test]
fn charges_are_taken_off_first() {
    assert_eq!(kinds("CC(=O)[O-]"), [CarboxylicAcid]);
    assert_eq!(kinds("C[NH3+]"), [Amine(Primary)]);
    assert_eq!(kinds("[O-]c1ccccc1"), [Arene, Phenol]);
}

#[test]
fn structures_with_no_known_group_give_no_groups() {
    for input in [
        "O",
        "NC(N)=O",
        "COC(N)=O",
        "CC(=O)OC(C)=O",
        "CC(=O)Cl",
        "CS(=O)(=O)O",
        "C[N+](C)(C)C",
        "CC(C)=S",
        "COO",
    ] {
        assert_eq!(kinds(input), [], "{input}");
    }
    // The ring is a group, but the nitrogen in it is not.
    let pyridine = read("c1ccncc1");
    let groups = functional_groups(&pyridine).unwrap();
    assert_eq!(groups.len(), 1);
    assert_eq!(groups[0].kind, Arene);
}

#[test]
fn atoms_are_the_carbons_then_the_rest() {
    let index = |input: &str| -> Vec<Vec<usize>> {
        functional_groups(&read(input))
            .unwrap()
            .iter()
            .map(|group| group.atoms.iter().map(|id| id.index()).collect())
            .collect()
    };
    assert_eq!(index("CCO"), [[1, 2]]);
    assert_eq!(index("OCC"), [[1, 0]]);
    assert_eq!(index("CC(=O)OC"), [[1, 2, 3]]);
    assert_eq!(index("COC"), [[0, 2, 1]]);
    assert_eq!(index("CSSC"), [[0, 3, 1, 2]]);
    // Groups are in order of their first atom.
    assert_eq!(index("OCCN"), [[1, 0], [2, 3]]);
}

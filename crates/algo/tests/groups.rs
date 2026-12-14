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
        ("C1CCO1", Ether),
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
fn acyl_groups() {
    for (input, kind) in [
        ("CC(=O)Cl", AcylHalide),
        ("O=C(F)c1ccccc1", AcylHalide),
        ("CC(=O)OC(C)=O", Anhydride),
        // Succinic anhydride: a cyclic anhydride.
        ("O=C1CCC(=O)O1", Anhydride),
        ("CC(=O)SC", Thioester),
        ("COC(N)=O", Carbamate),
        ("CNC(=O)OC(C)(C)C", Carbamate),
        // A carbamic acid.
        ("NC(=O)O", Carbamate),
        ("NC(N)=O", Urea),
        ("CNC(=O)N(C)C", Urea),
    ] {
        let mut found = kinds(input);
        found.retain(|kind| *kind != Arene);
        assert_eq!(found, [kind], "{input}");
    }
}

#[test]
fn an_anhydride_is_not_also_an_ester() {
    let groups = functional_groups(&read("CC(=O)OC(C)=O")).unwrap();
    assert_eq!(groups.len(), 1);
    // The two C=O carbons, their oxygens, then the oxygen between them.
    let atoms: Vec<usize> = groups[0].atoms.iter().map(|id| id.index()).collect();
    assert_eq!(atoms, [1, 4, 2, 6, 3]);
}

#[test]
fn carbon_nitrogen_double_bonds() {
    for (input, kind) in [
        ("CC=NC", Imine),
        ("CC(C)=N", Imine),
        // A ring that is not aromatic.
        ("C1CC=NC1", Imine),
        ("CC=NO", Oxime),
        ("CC(C)=NOC", Oxime),
        ("CC=NN", Hydrazone),
        ("CC(C)=NN(C)C", Hydrazone),
        ("CN=C=O", Isocyanate),
    ] {
        assert_eq!(kinds(input), [kind], "{input}");
    }
    // The C=N of pyridine is in an aromatic ring. An amidine has a second
    // nitrogen on the carbon.
    assert_eq!(kinds("c1ccncc1"), [Arene]);
    assert_eq!(kinds("CC(N)=N"), []);
}

#[test]
fn a_semicarbazone_is_a_hydrazone_and_a_urea() {
    assert_eq!(kinds("CC(C)=NNC(N)=O"), [Urea, Hydrazone]);
}

#[test]
fn an_enamine_is_not_also_an_amine() {
    assert_eq!(kinds("C=CN(C)C"), [Alkene, Enamine]);
    // 1-Pyrrolidinocyclohexene.
    assert_eq!(kinds("C1CCC(=CC1)N1CCCC1"), [Alkene, Enamine]);
    // The C=C of aniline is in an aromatic ring.
    assert_eq!(kinds("CNc1ccccc1"), [Arene, Amine(Secondary)]);
    let groups = functional_groups(&read("C=CN(C)C")).unwrap();
    let enamine = groups.iter().find(|group| group.kind == Enamine).unwrap();
    let atoms: Vec<usize> = enamine.atoms.iter().map(|id| id.index()).collect();
    assert_eq!(atoms, [1, 0, 2]);
}

#[test]
fn an_epoxide_is_not_also_an_ether() {
    assert_eq!(kinds("C1CO1"), [Epoxide]);
    assert_eq!(kinds("CC1OC1C"), [Epoxide]);
    // Oxetane has a ring of four atoms.
    assert_eq!(kinds("C1COC1"), [Ether]);
}

#[test]
fn sulfur_oxygen_groups() {
    for (input, kind) in [
        ("CS(C)=O", Sulfoxide),
        // The same sulfoxide with charges.
        ("C[S+](C)[O-]", Sulfoxide),
        ("CS(C)(=O)=O", Sulfone),
        ("CS(=O)(=O)OC", SulfonateEster),
        // Methyl tosylate.
        ("Cc1ccc(cc1)S(=O)(=O)OC", SulfonateEster),
        ("CS(N)(=O)=O", Sulfonamide),
        ("CS(=O)(=O)N(C)C", Sulfonamide),
    ] {
        let mut found = kinds(input);
        found.retain(|kind| *kind != Arene);
        assert_eq!(found, [kind], "{input}");
    }
}

#[test]
fn sulfonate_ester_atoms() {
    let groups = functional_groups(&read("CS(=O)(=O)OC")).unwrap();
    let atoms: Vec<usize> = groups[0].atoms.iter().map(|id| id.index()).collect();
    // The carbon on the sulfur, the carbon on the oxygen, the sulfur, the
    // two S=O oxygens, then the oxygen between the sulfur and the carbon.
    assert_eq!(atoms, [0, 5, 1, 2, 3, 4]);
}

#[test]
fn nitrogen_chains_and_other_elements() {
    for (input, kind) in [
        ("CN=[N+]=[N-]", Azide),
        ("[N-]=[N+]=Nc1ccccc1", Azide),
        ("CB(O)O", BoronicAcid),
        ("OB(O)c1ccccc1", BoronicAcid),
        ("COOC", Peroxide),
        // A hydroperoxide.
        ("CC(C)(C)OO", Peroxide),
        ("OO", Peroxide),
        ("C[Li]", Organometallic),
        ("CC[Mg]Br", Organometallic),
    ] {
        let mut found = kinds(input);
        found.retain(|kind| *kind != Arene);
        assert_eq!(found, [kind], "{input}");
    }
}

#[test]
fn a_peracid_is_a_peroxide_and_not_an_acid() {
    assert_eq!(kinds("CC(=O)OO"), [Peroxide]);
    // Benzoyl peroxide.
    assert_eq!(
        kinds("O=C(OOC(=O)c1ccccc1)c1ccccc1"),
        [Arene, Arene, Peroxide]
    );
}

#[test]
fn each_carbon_metal_bond_is_one_group() {
    assert_eq!(kinds("C[Zn]C"), [Organometallic, Organometallic]);
}

#[test]
fn structures_with_no_known_group_give_no_groups() {
    for input in [
        "O",
        // A carbonate, a sulfonic acid, a sulfonyl chloride and a boronic
        // ester.
        "COC(=O)OC",
        "CS(=O)(=O)O",
        "CS(=O)(=O)Cl",
        "CB1OC(C)(C)C(C)(C)O1",
        "C[N+](C)(C)C",
        "CC(C)=S",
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

#[test]
fn a_group_on_an_aromatic_ring_does_not_depend_on_the_kekule_form() {
    // Each pair is one molecule, written so that the carbon next to the ring
    // nitrogen has a double bond to the nitrogen in one Kekulé form only.
    for (a, b, kind) in [
        ("Clc1ccccn1", "Clc1ncccc1", Halide),
        ("COc1ccccn1", "COc1ncccc1", Ether),
        ("Nc1ccccn1", "Nc1ncccc1", Amine(Primary)),
        ("CSc1ccccn1", "CSc1ncccc1", Sulfide),
        ("CC(=O)Oc1ccccn1", "CC(=O)Oc1ncccc1", Ester),
    ] {
        assert_eq!(kinds(a), kinds(b), "{a} and {b}");
        assert!(kinds(a).contains(&kind), "{a}");
    }
}

#[test]
fn the_ring_oxygen_of_a_pyrylium_ion_is_not_a_carbonyl() {
    assert_eq!(kinds("c1cc[o+]cc1"), [Arene]);
}

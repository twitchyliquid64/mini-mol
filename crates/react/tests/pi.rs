//! `alkenes` and `dienes`, on molecules read from SMILES. Atoms are given
//! by their place in the SMILES, from 0.

use mm_parse::smiles;
use mm_react::{Alkene, AlkeneSubstitution, Diene, Polarity, Reactant, SCis, alkenes, dienes};

fn alkenes_of(input: &str) -> Vec<Alkene> {
    let mol = smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_molecule();
    alkenes(&Reactant::new(&mol).unwrap())
}

fn dienes_of(input: &str) -> Vec<Diene> {
    let mol = smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_molecule();
    dienes(&Reactant::new(&mol).unwrap())
}

/// The one alkene of `input`.
fn alkene(input: &str) -> Alkene {
    match alkenes_of(input).as_slice() {
        [alkene] => *alkene,
        other => panic!("{input}: {} alkenes", other.len()),
    }
}

/// The one diene of `input`.
fn diene(input: &str) -> Diene {
    match dienes_of(input).as_slice() {
        [diene] => *diene,
        other => panic!("{input}: {} dienes", other.len()),
    }
}

#[test]
fn substitution_counts_the_neighbours_that_are_not_hydrogen() {
    use AlkeneSubstitution::*;
    for (input, expected) in [
        ("C=C", Unsubstituted),
        ("[H]C([H])=C([H])[H]", Unsubstituted),
        ("CC=C", Mono),
        ("CC(C)=C", Geminal),
        ("C/C=C\\C", Cis),
        ("C/C=C/C", Trans),
        ("CC=CC", Vicinal),
        ("CC(C)=CC", Tri),
        ("CC(C)=C(C)C", Tetra),
        // In a small ring, the two ring atoms are always cis.
        ("C1=CCCCC1", Cis),
        // Trans-cyclooctene can exist, so a ring of 8 gives no geometry.
        ("C1=CCCCCCC1", Vicinal),
    ] {
        assert_eq!(alkene(input).substitution, expected, "{input}");
    }
}

#[test]
fn the_count_orders_alkenes_by_substitution() {
    assert_eq!(AlkeneSubstitution::Vicinal.count(), 2);
    assert!(AlkeneSubstitution::Tri.count() > AlkeneSubstitution::Trans.count());
}

#[test]
fn aromatic_bonds_and_other_double_bonds_are_not_alkenes() {
    assert!(alkenes_of("c1ccccc1").is_empty());
    assert!(alkenes_of("C1=CC=CC=C1").is_empty());
    assert!(alkenes_of("CC=O").is_empty());
    assert!(alkenes_of("CC=NC").is_empty());
    // Styrene has one alkene, outside the ring.
    assert_eq!(alkenes_of("C=Cc1ccccc1").len(), 1);
    // Each double bond of an allene is an alkene.
    assert_eq!(alkenes_of("C=C=C").len(), 2);
}

#[test]
fn donors_make_an_alkene_electron_rich() {
    for input in ["C=COC", "C=CN(C)C", "C=CO[Si](C)(C)C", "OC1=CCCCC1"] {
        assert_eq!(alkene(input).polarity, Polarity::ElectronRich, "{input}");
    }
}

#[test]
fn acceptors_make_an_alkene_electron_poor() {
    for input in [
        "C=CC=O",
        "C=CC(C)=O",
        "C=CC(=O)OC",
        "C=CC#N",
        "C=C[N+](=O)[O-]",
        "C=CS(=O)(=O)C",
        "N#CC(C#N)=C(C#N)C#N",
        // Methacrylonitrile: the methyl group makes the bond less poor.
        "C=C(C)C#N",
    ] {
        assert_eq!(alkene(input).polarity, Polarity::ElectronPoor, "{input}");
    }
}

#[test]
fn hydrocarbons_are_neutral() {
    for input in [
        "C=C",
        "CC=C",
        "C1=CCCCC1",
        "C=Cc1ccccc1",
        "C=CCl",
        // Alkyl groups are not π donors: isobutylene, tetramethylethylene.
        "C=C(C)C",
        "CC(C)=C(C)C",
    ] {
        let found = alkenes_of(input);
        assert!(
            found
                .iter()
                .all(|alkene| alkene.polarity == Polarity::Neutral),
            "{input}"
        );
    }
    assert!(
        alkenes_of("C=CC=C")
            .iter()
            .all(|alkene| alkene.polarity == Polarity::Neutral)
    );
}

#[test]
fn polarity_is_in_order_of_electron_density() {
    assert!(Polarity::ElectronPoor < Polarity::Neutral);
    assert!(Polarity::Neutral < Polarity::ElectronRich);
}

#[test]
fn a_diene_names_its_four_carbons_in_order() {
    let found = diene("C=CC=C");
    let atoms = found.atoms.map(|atom| atom.index());
    assert_eq!(atoms, [0, 1, 2, 3]);
    assert_eq!(found.s_cis, SCis::Reachable);
}

#[test]
fn isolated_and_aromatic_double_bonds_are_not_dienes() {
    assert!(dienes_of("C=CCC=C").is_empty());
    assert!(dienes_of("c1ccccc1").is_empty());
    assert!(dienes_of("C=CC=O").is_empty());
    // Styrene: the ring is aromatic.
    assert!(dienes_of("C=Cc1ccccc1").is_empty());
    // Hexa-1,3,5-triene has two dienes.
    assert_eq!(dienes_of("C=CC=CC=C").len(), 2);
}

#[test]
fn a_diene_in_one_ring_is_locked_s_cis() {
    assert_eq!(diene("C1=CCC=C1").s_cis, SCis::Locked);
    assert_eq!(diene("C1=CCCC=C1").s_cis, SCis::Locked);
    // 1,2-Dimethylenecyclohexane: both double bonds are outside the ring.
    assert_eq!(diene("C=C1CCCCC1=C").s_cis, SCis::Locked);
}

#[test]
fn a_ring_can_hold_a_diene_s_trans() {
    // 3-Methylenecyclohexene.
    assert_eq!(diene("C=C1CCCC=C1").s_cis, SCis::Impossible);
    // A heteroannular diene: one double bond in each ring of a decalin.
    assert_eq!(diene("C1CC=C2CCCC=C2C1").s_cis, SCis::Impossible);
}

#[test]
fn a_diene_in_a_ring_of_more_than_nine_atoms_can_reach_s_cis() {
    // (E,E)-1,3-Cyclododecadiene: both double bonds are in the ring.
    assert_eq!(diene("C1CCCCCC/C=C/C=C/C1").s_cis, SCis::Reachable);
    // (Z)-3-Methylenecyclododecene: one double bond is in the ring.
    assert_eq!(diene("C=C1CCCCCCCCC/C=C\\1").s_cis, SCis::Reachable);
    // A ring of 9 atoms still holds the diene: (Z,Z)-1,3-cyclononadiene.
    assert_eq!(diene("C1CCC/C=C\\C=C/C1").s_cis, SCis::Locked);
}

#[test]
fn an_open_chain_diene_can_reach_s_cis() {
    assert_eq!(diene("CC(=C)C=C").s_cis, SCis::Reachable);
    // 1,1'-Bi(cyclohexenyl): the single bond is not in a ring.
    assert_eq!(diene("C1CCC(=CC1)C1=CCCCC1").s_cis, SCis::Reachable);
}

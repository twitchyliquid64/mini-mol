//! `carbons`, on molecules read from SMILES. Atoms are given by their
//! place in the SMILES, from 0.

use mm_parse::smiles;
use mm_react::{Adjacent, Carbon, Reactant, Saturated, Substitution, carbons};

/// The environment of each atom of `input`.
fn environments(input: &str) -> Vec<Option<Carbon>> {
    let mol = smiles::molecule(input).unwrap_or_else(|e| panic!("{input}: {e}"));
    carbons(&Reactant::new(&mol)).into_values()
}

/// The environment of the saturated carbon `atom` of `input`.
fn saturated(input: &str, atom: usize) -> Saturated {
    environments(input)[atom]
        .and_then(Carbon::saturated)
        .unwrap_or_else(|| panic!("{input}: atom {atom} is not a saturated carbon"))
}

fn substitution(input: &str, atom: usize) -> Substitution {
    saturated(input, atom).substitution
}

fn adjacent(input: &str, atom: usize) -> Adjacent {
    saturated(input, atom).adjacent
}

fn bridgeheads(input: &str) -> usize {
    environments(input)
        .into_iter()
        .filter_map(|carbon| carbon.and_then(Carbon::saturated))
        .filter(|saturated| saturated.bridgehead)
        .count()
}

#[test]
fn an_atom_that_is_not_carbon_has_no_environment() {
    let found = environments("CO");
    assert!(found[0].is_some());
    assert_eq!(found[1], None);
}

#[test]
fn the_class_follows_the_bonds_of_the_carbon() {
    assert_eq!(environments("C=C")[0], Some(Carbon::Vinylic));
    assert_eq!(environments("c1ccccc1")[0], Some(Carbon::Aryl));
    // Benzene in a Kekulé form is aromatic too.
    assert_eq!(environments("C1=CC=CC=C1")[0], Some(Carbon::Aryl));
    assert_eq!(environments("C#C")[0], Some(Carbon::Alkynyl));
    assert_eq!(environments("CC#N")[1], Some(Carbon::Alkynyl));
    assert_eq!(environments("CC=O")[1], Some(Carbon::Heteroatom));
    assert_eq!(environments("C=C=O")[1], Some(Carbon::Heteroatom));
    assert!(matches!(environments("CC")[0], Some(Carbon::Saturated(_))));
}

#[test]
fn methyl() {
    assert_eq!(substitution("C", 0), Substitution::Methyl);
    assert_eq!(substitution("CO", 0), Substitution::Methyl);
}

#[test]
fn primary() {
    assert_eq!(substitution("CCBr", 1), Substitution::Primary);
}

#[test]
fn secondary() {
    assert_eq!(substitution("CC(C)Br", 1), Substitution::Secondary);
}

#[test]
fn tertiary() {
    assert_eq!(substitution("CC(C)(C)Br", 1), Substitution::Tertiary);
}

#[test]
fn quaternary() {
    assert_eq!(substitution("CC(C)(C)C", 1), Substitution::Quaternary);
}

#[test]
fn substitution_is_in_order_of_carbon_neighbours() {
    assert!(Substitution::Methyl < Substitution::Primary);
    assert!(Substitution::Tertiary < Substitution::Quaternary);
}

#[test]
fn allylic() {
    let found = adjacent("C=CCBr", 2);
    assert!(found.contains(Adjacent::ALLYLIC));
    assert!(!found.contains(Adjacent::BENZYLIC));
}

#[test]
fn benzylic() {
    let found = adjacent("c1ccccc1CCl", 6);
    assert!(found.contains(Adjacent::BENZYLIC));
    assert!(!found.contains(Adjacent::ALLYLIC));
}

#[test]
fn propargylic() {
    assert!(adjacent("C#CCBr", 2).contains(Adjacent::PROPARGYLIC));
    // The carbon of a nitrile is not a C≡C.
    assert!(!adjacent("N#CCBr", 2).contains(Adjacent::PROPARGYLIC));
}

#[test]
fn alpha_to_a_carbonyl() {
    assert!(adjacent("CC(C)=O", 0).contains(Adjacent::CARBONYL));
    assert!(adjacent("CC(=O)OC", 0).contains(Adjacent::CARBONYL));
    // The methyl of a methyl ester is bonded to the oxygen, not to the C=O.
    assert!(!adjacent("CC(=O)OC", 4).contains(Adjacent::CARBONYL));
}

#[test]
fn alpha_to_a_heteroatom() {
    assert!(adjacent("COC", 0).contains(Adjacent::HETEROATOM));
    assert!(adjacent("CCN", 1).contains(Adjacent::HETEROATOM));
    assert!(adjacent("CCBr", 1).contains(Adjacent::HETEROATOM));
    // The nitrogen of a tetraalkylammonium ion has no lone pair.
    assert!(!adjacent("C[N+](C)(C)C", 0).contains(Adjacent::HETEROATOM));
    assert!(adjacent("CCCC", 1).is_empty());
}

#[test]
fn a_carbon_can_have_several_adjacent_groups() {
    // Allylbenzene. The CH₂ is allylic and benzylic.
    let found = adjacent("C=CCc1ccccc1", 2);
    assert!(found.contains(Adjacent::ALLYLIC | Adjacent::BENZYLIC));
    assert!(!found.contains(Adjacent::ALLYLIC | Adjacent::CARBONYL));
    assert_eq!(found.names().collect::<Vec<_>>(), ["allylic", "benzylic"]);
}

#[test]
fn norbornane_has_two_bridgeheads() {
    let found = environments("C1CC2CCC1C2");
    let bridgeheads: Vec<usize> = found
        .iter()
        .enumerate()
        .filter(|(_, carbon)| {
            carbon
                .and_then(|c| c.saturated())
                .is_some_and(|s| s.bridgehead)
        })
        .map(|(atom, _)| atom)
        .collect();
    assert_eq!(bridgeheads, [2, 5]);
}

#[test]
fn spiro_and_fused_ring_systems_have_no_bridgeheads() {
    // Spiro[4.4]nonane.
    assert_eq!(bridgeheads("C1CCC2(C1)CCCC2"), 0);
    // Decalin. Two fused rings share one bond.
    assert_eq!(bridgeheads("C1CCC2CCCCC2C1"), 0);
    assert_eq!(bridgeheads("C1CCCCC1"), 0);
}

#[test]
fn other_bridged_ring_systems_have_bridgeheads() {
    // Bicyclo[2.2.2]octane and adamantane.
    assert_eq!(bridgeheads("C1CC2CCC1CC2"), 2);
    assert_eq!(bridgeheads("C1C2CC3CC1CC(C2)C3"), 4);
}

#[test]
fn beta_branches_count_the_heavy_atoms_on_the_beta_carbon() {
    // The CH₂Br carbon is atom 1 in each.
    let branches = |input: &str| saturated(input, 1).beta_branches;
    assert_eq!(branches("BrCC"), 0, "ethyl");
    assert_eq!(branches("BrCCC"), 1, "propyl");
    assert_eq!(branches("BrCC(C)C"), 2, "isobutyl");
    assert_eq!(branches("BrCC(C)(C)C"), 3, "neopentyl");
}

#[test]
fn beta_branches_count_only_saturated_neighbours() {
    // Benzyl bromide: the ring carbon is not saturated.
    assert_eq!(saturated("BrCc1ccccc1", 1).beta_branches, 0);
}

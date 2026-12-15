//! Reading reaction SMILES, and writing SMILES with atom classes.

use mm_core::AtomMap;
use mm_parse::smiles::{self, ErrorKind, parse_reaction, write_with_classes};

fn classes(part: &smiles::Smiles) -> Vec<Option<u32>> {
    part.molecule()
        .atoms()
        .map(|atom| part.atom_class(atom.id()))
        .collect()
}

fn error(input: &str) -> (usize, ErrorKind) {
    let e = parse_reaction(input).expect_err(input);
    (e.offset, e.kind)
}

#[test]
fn the_three_parts_are_read() {
    let reaction = parse_reaction("[CH3:1][OH:2].Br>O>[CH3:1]Br.[OH2:2]").unwrap();
    assert_eq!(reaction.reactants().molecule().len(), 3);
    assert_eq!(reaction.agents().molecule().len(), 1);
    assert_eq!(reaction.products().molecule().len(), 3);
    assert_eq!(classes(reaction.reactants()), [Some(1), Some(2), None]);
    assert_eq!(classes(reaction.products()), [Some(1), None, Some(2)]);
}

#[test]
fn a_part_can_be_empty() {
    let reaction = parse_reaction("CCO>>").unwrap();
    assert_eq!(reaction.reactants().molecule().len(), 3);
    assert!(reaction.agents().molecule().is_empty());
    assert!(reaction.products().molecule().is_empty());
}

#[test]
fn the_title_follows_the_reaction() {
    let reaction = parse_reaction("CO>>CBr bromination of methanol").unwrap();
    assert_eq!(reaction.name(), Some("bromination of methanol"));
    assert_eq!(parse_reaction("CO>>CBr").unwrap().name(), None);
}

#[test]
fn a_ring_closure_can_cross_a_dot() {
    let reaction = parse_reaction("C1.C1>>CC").unwrap();
    assert_eq!(reaction.reactants().molecule().bonds().len(), 1);
}

#[test]
fn a_reaction_needs_two_arrows() {
    assert_eq!(error("CCO"), (3, ErrorKind::ReactionParts));
    assert_eq!(error("CCO>CC"), (6, ErrorKind::ReactionParts));
    assert_eq!(error("C>>C>C"), (4, ErrorKind::ReactionParts));
}

#[test]
fn an_error_has_its_offset_in_the_whole_input() {
    assert_eq!(error("CC>>C(C"), (5, ErrorKind::UnclosedBranch));
    assert_eq!(error("CC>X>C"), (3, ErrorKind::Syntax));
}

#[test]
fn an_atom_with_a_class_is_written_in_brackets() {
    let input = "[CH3:1][CH2:7]O";
    let parsed = smiles::parse(input).unwrap();
    let classes: AtomMap<Option<u32>> = classes(&parsed).into_iter().collect();
    assert_eq!(write_with_classes(parsed.molecule(), &classes), input);
}

#[test]
fn the_classes_are_read_back() {
    for input in [
        "[cH:1]1[cH:2][cH:3][cH:4][cH:5][c:6]1[C:7](=[O:8])[OH:9]",
        "[NH3+:1][C@@H:2]([CH3:3])[C:4](=[O:5])[O-:6]",
        "F/[CH:1]=[CH:2]/F",
        "[nH:1]1cccc1",
    ] {
        let parsed = smiles::parse(input).unwrap();
        let written =
            write_with_classes(parsed.molecule(), &classes(&parsed).into_iter().collect());
        let again = smiles::parse(&written).unwrap();
        assert!(
            parsed.molecule().is_same_molecule(again.molecule()),
            "{input} was written as {written}"
        );
        assert_eq!(classes(&parsed), classes(&again), "{written}");
    }
}

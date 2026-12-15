//! Reactions: reading, the checks on the atom maps, writing, and the
//! reaction centre.

use mm_rxn::{BondChange, BondType, MapNumber, ParseError, Reaction, ReactionError, Role};

fn reaction(input: &str) -> Reaction {
    Reaction::parse(input).unwrap_or_else(|e| panic!("{input}: {e}"))
}

fn map(number: u32) -> MapNumber {
    MapNumber::new(number).unwrap()
}

fn error(input: &str) -> ReactionError {
    match Reaction::parse(input) {
        Err(ParseError::Reaction(error)) => error,
        other => panic!("{input}: {other:?}"),
    }
}

#[test]
fn each_connected_component_is_one_species() {
    let r = reaction("CC(=O)O.OCC>OS(=O)(=O)O>CC(=O)OCC.O");
    assert_eq!(r.reactants().len(), 2);
    assert_eq!(r.agents().len(), 1);
    assert_eq!(r.products().len(), 2);
    assert_eq!(r.reactants()[1].molecule().len(), 3);
}

#[test]
fn a_ring_closure_across_a_dot_joins_one_species() {
    assert_eq!(reaction("C1.C1>>CC").reactants().len(), 1);
}

#[test]
fn the_class_zero_is_not_an_atom_map() {
    let r = reaction("[CH4:0]>>[CH4:0]");
    assert_eq!(r.reactants()[0].map_numbers().count(), 0);
}

#[test]
fn a_map_number_occurs_one_time_on_each_side() {
    assert_eq!(
        error("[CH4:1].[CH4:1]>>CC"),
        ReactionError::DuplicateMap(Role::Reactant, map(1))
    );
    assert_eq!(
        error("[CH3:1][CH3:1]>>CC"),
        ReactionError::DuplicateMap(Role::Reactant, map(1))
    );
    assert_eq!(
        error("CC>>[CH3:2][CH3:2]"),
        ReactionError::DuplicateMap(Role::Product, map(2))
    );
}

#[test]
fn an_agent_atom_has_no_atom_map() {
    assert_eq!(error("C>[OH2:3]>C"), ReactionError::MappedAgent(map(3)));
}

#[test]
fn a_reaction_does_not_have_to_be_balanced() {
    let r = reaction("[CH3:1][OH:2]>>[CH3:1]Br");
    let pairs = r.correspondence();
    assert_eq!(pairs.len(), 1);
    assert_eq!(pairs[0].map, map(1));
    assert_eq!(r.product_atom(map(2)), None);
}

#[test]
fn the_correspondence_joins_atoms_of_different_species() {
    let r = reaction("[CH3:2]Br.[OH-:1]>>[CH3:2][OH:1].[Br-]");
    let pairs = r.correspondence();
    assert_eq!(
        pairs.iter().map(|p| p.map).collect::<Vec<_>>(),
        [map(1), map(2)]
    );
    assert_eq!(pairs[0].reactant.species, 1);
    assert_eq!(pairs[0].product.species, 0);
}

#[test]
fn the_smiles_is_read_back_as_the_same_reaction() {
    let r = reaction("[CH3:1][OH:2].Br>O>[CH3:1]Br.[OH2:2]");
    assert_eq!(r.to_smiles(), "[CH3:1][OH:2].Br>O>[CH3:1]Br.[OH2:2]");
    assert_eq!(reaction(&r.to_smiles()), r);
    assert_eq!(r.to_string(), r.to_smiles());
}

#[test]
fn the_key_does_not_depend_on_the_order_or_the_maps() {
    let a = reaction("[CH3:1][OH:2].Br>>[CH3:1]Br.[OH2:2]");
    let b = reaction("Br.OC>>O.BrC");
    assert_eq!(a.key(), "Br.CO>>CBr.O");
    assert_eq!(a.key(), b.key());
    assert_ne!(a.key(), reaction("Br.OC>O>O.BrC").key());
}

#[test]
fn the_canonical_smiles_keeps_the_maps_on_their_atoms() {
    let a = reaction("[CH3:1][OH:2].Br>>[CH3:1]Br.[OH2:2]");
    let b = reaction("Br.[OH:2][CH3:1]>>[OH2:2].Br[CH3:1]");
    assert_eq!(a.to_canonical_smiles(), b.to_canonical_smiles());
    assert_eq!(
        a.to_canonical_smiles(),
        "Br.[CH3:1][OH:2]>>[CH3:1]Br.[OH2:2]"
    );
    assert_eq!(reaction(&a.to_canonical_smiles()).key(), a.key());
}

#[test]
fn the_reversed_reaction_exchanges_the_two_sides() {
    let r = reaction("[CH3:1]O>O>[CH3:1]Br").reversed();
    assert_eq!(r.to_smiles(), "[CH3:1]Br>O>[CH3:1]O");
}

#[test]
fn the_centre_of_a_substitution_is_the_carbon() {
    let centre = reaction("[CH3:1][CH2:2]O.Br>>[CH3:1][CH2:2]Br.O").centre();
    assert_eq!(centre.atoms(), [map(2)]);
    assert!(centre.bonds().is_empty());
}

#[test]
fn the_centre_has_the_bonds_made_broken_and_changed() {
    // An ester from an acid chloride and an alcohol.
    let centre = reaction(
        "[CH3:1][C:2](=[O:3])[Cl:4].[OH:5][CH3:6]>>[CH3:1][C:2](=[O:3])[O:5][CH3:6].[ClH:4]",
    )
    .centre();
    assert_eq!(centre.atoms(), [map(2), map(4), map(5)]);
    assert_eq!(
        centre.bonds(),
        [
            ((map(2), map(4)), BondChange::Broken(BondType::Single)),
            ((map(2), map(5)), BondChange::Made(BondType::Single)),
        ]
    );

    // The hydrogenation of an alkene.
    let centre = reaction("[CH2:1]=[CH2:2]>>[CH3:1][CH3:2]").centre();
    assert_eq!(
        centre.bonds(),
        [(
            (map(1), map(2)),
            BondChange::Changed {
                from: BondType::Double,
                to: BondType::Single
            }
        )]
    );
}

#[test]
fn the_kekule_form_of_an_aromatic_ring_is_not_a_change() {
    let centre = reaction(
        "[CH:1]1=[CH:2][CH:3]=[CH:4][CH:5]=[C:6]1[CH3:7]>>[CH:1]=1[CH:2]=[CH:3][CH:4]=[CH:5][C:6]=1[CH2:7]Br",
    )
    .centre();
    assert_eq!(centre.atoms(), [map(7)]);
    assert!(centre.bonds().is_empty());
}

#[test]
fn a_reaction_with_no_maps_has_an_empty_centre() {
    assert!(reaction("CO.Br>>CBr.O").centre().is_empty());
}

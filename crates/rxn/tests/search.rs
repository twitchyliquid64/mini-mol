//! Search in reactions: the rules of a reaction match, and the library.

use mm_parse::smiles;
use mm_rxn::{
    MapNumber, QueryParseError, Reaction, ReactionLibrary, ReactionQuery, ReactionQueryError,
    ReactionTarget, Role,
};

fn reaction(input: &str) -> Reaction {
    Reaction::parse(input).unwrap_or_else(|e| panic!("{input}: {e}"))
}

fn query(input: &str) -> ReactionQuery {
    ReactionQuery::parse(input).unwrap_or_else(|e| panic!("{input}: {e}"))
}

fn count(query_smarts: &str, reaction_smiles: &str) -> usize {
    let reaction = reaction(reaction_smiles);
    query(query_smarts)
        .matches(&ReactionTarget::new(&reaction))
        .count()
}

fn has_match(query_smarts: &str, reaction_smiles: &str) -> bool {
    count(query_smarts, reaction_smiles) > 0
}

const BROMINATION: &str = "[CH3:1][CH2:2][OH:3].Br>>[CH3:1][CH2:2]Br.[OH2:3]";

#[test]
fn a_template_matches_in_a_species_of_its_role() {
    assert!(has_match("CO>>", BROMINATION));
    assert!(has_match(">>CBr", BROMINATION));
    assert!(!has_match("CBr>>", BROMINATION));
    assert!(!has_match(">>CO", BROMINATION));
}

#[test]
fn an_agent_template_matches_only_an_agent() {
    assert!(has_match(">O>", "CC=O>O>CCO"));
    assert!(!has_match(">O>", "CC=O.O>>CCO"));
    assert!(!has_match("O>>", "CC>O>CC"));
}

#[test]
fn a_class_on_both_sides_follows_the_atom_maps() {
    // The alcohol carbon becomes the bromide carbon.
    assert!(has_match("[C:1][OH]>>[C:1]Br", BROMINATION));
    // The methyl carbon does not get the bromine.
    assert!(!has_match("[CH3:1]>>[C:1]Br", BROMINATION));
    // The oxygen of the alcohol becomes water.
    assert!(has_match("C[O:7]>>[OH2:7]", BROMINATION));
}

#[test]
fn an_atom_with_no_atom_map_does_not_satisfy_a_shared_class() {
    assert!(!has_match("[C:1]O>>[C:1]Br", "CCO.Br>>CCBr.O"));
    assert!(has_match("CO>>CBr", "CCO.Br>>CCBr.O"));
}

#[test]
fn a_class_on_one_side_constrains_nothing() {
    assert!(has_match("[C:1]O>>CBr", "CCO.Br>>CCBr.O"));
    assert!(has_match("[C:1]O>>[C:2]Br", BROMINATION));
}

#[test]
fn two_templates_do_not_share_an_atom() {
    assert!(!has_match("CO.CO>>", "CO>>C"));
    assert!(has_match("CO.CO>>", "CO.CO>>COC.O"));
    // Two templates can match in one species.
    assert!(has_match("CO.CO>>", "OCCO>>C"));
}

#[test]
fn a_component_group_matches_in_one_species() {
    assert!(has_match("(CO.CO)>>", "OCCO>>C"));
    assert!(!has_match("(Br.CO)>>", BROMINATION));
    assert!(has_match("Br.CO>>", BROMINATION));
}

#[test]
fn each_map_of_a_symmetric_template_is_a_match() {
    assert_eq!(count("CC>>", "CC>>"), 2);
    assert_eq!(
        count("[C:1][C:2]>>[C:1][C:2]", "[CH3:1][CH3:2]>>[CH3:1][CH3:2]"),
        2
    );
    assert_eq!(count("[C:1]C>>[C:1]C", "[CH3:1][CH3:2]>>[CH3:1][CH3:2]"), 2);
}

#[test]
fn a_query_with_no_templates_matches_one_time() {
    assert_eq!(count(">>", BROMINATION), 1);
}

#[test]
fn a_match_names_the_species_and_the_atoms() {
    let reaction = reaction(BROMINATION);
    let query = query("[Br:1]>>[C:2][Br:3]");
    let found: Vec<_> = query.matches(&ReactionTarget::new(&reaction)).collect();
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].reactants()[0].species, 1);
    let product = &found[0].products()[0];
    assert_eq!(product.species, 0);
    let carbon = product.found.atoms()[0];
    assert_eq!(reaction.products()[0].map(carbon), MapNumber::new(2));
}

#[test]
fn a_class_occurs_one_time_on_each_side_of_a_query() {
    assert_eq!(
        ReactionQuery::parse("[C:1][C:1]>>C"),
        Err(QueryParseError::Query(ReactionQueryError::DuplicateClass(
            Role::Reactant,
            MapNumber::new(1).unwrap()
        )))
    );
    assert!(ReactionQuery::parse("C>[C:1][C:1]>C").is_ok());
}

fn library() -> ReactionLibrary {
    [
        BROMINATION,
        "CC(=O)O.OCC>>CC(=O)OCC.O",
        "[CH3:1][CH:2]=O>>[CH3:1][CH2:2]O",
        "CC=C.O>>CCCO",
    ]
    .into_iter()
    .map(reaction)
    .collect()
}

#[test]
fn the_library_finds_the_reactions_that_make_a_molecule() {
    let library = library();
    let water = smiles::parse("O").unwrap().into_molecule();
    let positions: Vec<usize> = library.making(&water).unwrap().map(|(p, _)| p).collect();
    assert_eq!(positions, [0, 1]);
    let ethanol = smiles::parse("OCC").unwrap().into_molecule();
    let positions: Vec<usize> = library.making(&ethanol).unwrap().map(|(p, _)| p).collect();
    assert_eq!(positions, [2]);
}

#[test]
fn the_library_finds_the_reactions_that_a_query_matches() {
    let library = library();
    let alcohols = query(">>[CX4][OH]");
    let positions: Vec<usize> = library.search(&alcohols).map(|(p, _)| p).collect();
    assert_eq!(positions, [2, 3]);
    let reductions = query("[C:1]=O>>[C:1][OH]");
    let positions: Vec<usize> = library.search(&reductions).map(|(p, _)| p).collect();
    assert_eq!(positions, [2]);
}

#[test]
fn the_library_finds_the_same_reaction_without_its_maps() {
    let library = library();
    let same = reaction("Br.OCC>>O.BrCC");
    let positions: Vec<usize> = library.same_as(&same).map(|(p, _)| p).collect();
    assert_eq!(positions, [0]);
    assert_eq!(library.same_as(&reaction("CC>>C")).count(), 0);
}

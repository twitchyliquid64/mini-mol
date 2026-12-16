//! The search for a synthesis route, with a library of known reactions
//! and with transforms.

use mm_core::CheckedMolecule;
use mm_parse::smiles;
use mm_rxn::{
    Reaction, ReactionLibrary, Route, RouteOptions, Stock, Transform, TransformSet,
    TransformSetError, routes,
};

fn stock(molecules: &[&str]) -> Stock {
    let molecules: Vec<CheckedMolecule> = molecules
        .iter()
        .map(|m| smiles::molecule(m).unwrap())
        .collect();
    Stock::from_molecules(&molecules)
}

fn library(reactions: &[&str]) -> ReactionLibrary {
    reactions
        .iter()
        .map(|r| Reaction::parse(r).unwrap())
        .collect()
}

fn keys(route: &Route) -> Vec<String> {
    route.reactions().iter().map(|r| r.key()).collect()
}

/// Paracetamol from phenol: nitration, reduction, acetylation.
const PARACETAMOL: &[&str] = &[
    "Oc1ccccc1.O=N(=O)O>>Oc1ccc(cc1)N(=O)=O.O",
    "Oc1ccc(cc1)N(=O)=O>[Pd]>Oc1ccc(N)cc1",
    "Oc1ccc(N)cc1.CC(=O)OC(C)=O>>CC(=O)Nc1ccc(O)cc1.CC(=O)O",
];

#[test]
fn a_molecule_of_the_stock_needs_no_reaction() {
    let found = routes(
        &smiles::molecule("CCO").unwrap(),
        &library(PARACETAMOL),
        &stock(&["OCC"]),
        RouteOptions::default(),
    );
    assert_eq!(found, [Route::InStock(smiles::molecule("CCO").unwrap())]);
}

#[test]
fn a_route_of_three_steps_is_found_in_a_library() {
    let found = routes(
        &smiles::molecule("CC(=O)Nc1ccc(O)cc1").unwrap(),
        &library(PARACETAMOL),
        &stock(&["Oc1ccccc1", "O=N(=O)O", "CC(=O)OC(C)=O"]),
        RouteOptions::default(),
    );
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].depth(), 3);
    let expected: Vec<String> = library(PARACETAMOL)
        .reactions()
        .iter()
        .map(Reaction::key)
        .collect();
    assert_eq!(keys(&found[0]), expected);
    assert_eq!(found[0].starting_molecules().len(), 3);
}

#[test]
fn a_route_stops_at_the_first_molecule_of_the_stock() {
    let found = routes(
        &smiles::molecule("CC(=O)Nc1ccc(O)cc1").unwrap(),
        &library(PARACETAMOL),
        &stock(&["Oc1ccc(N)cc1", "CC(=O)OC(C)=O", "Oc1ccccc1"]),
        RouteOptions::default(),
    );
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].depth(), 1);
}

#[test]
fn no_route_is_found_if_a_reactant_cannot_be_made() {
    let found = routes(
        &smiles::molecule("CC(=O)Nc1ccc(O)cc1").unwrap(),
        &library(PARACETAMOL),
        &stock(&["Oc1ccccc1", "O=N(=O)O"]),
        RouteOptions::default(),
    );
    assert!(found.is_empty());
}

#[test]
fn the_depth_limit_excludes_a_longer_route() {
    let options = RouteOptions {
        max_depth: 2,
        ..RouteOptions::default()
    };
    let found = routes(
        &smiles::molecule("CC(=O)Nc1ccc(O)cc1").unwrap(),
        &library(PARACETAMOL),
        &stock(&["Oc1ccccc1", "O=N(=O)O", "CC(=O)OC(C)=O"]),
        options,
    );
    assert!(found.is_empty());
}

#[test]
fn a_route_does_not_make_a_molecule_from_itself() {
    let cycle = library(&["CC=O>>CCO", "CCO>>CC=O"]);
    let found = routes(
        &smiles::molecule("CCO").unwrap(),
        &cycle,
        &stock(&["C"]),
        RouteOptions::default(),
    );
    assert!(found.is_empty());
}

#[test]
fn shorter_routes_come_first() {
    let two_ways = library(&["CCBr.O>>CCO", "C=C.Br>>CCBr", "CC=O>>CCO"]);
    let found = routes(
        &smiles::molecule("CCO").unwrap(),
        &two_ways,
        &stock(&["C=C", "Br", "O", "CC=O"]),
        RouteOptions::default(),
    );
    assert_eq!(found.iter().map(Route::depth).collect::<Vec<_>>(), [1, 2]);
    assert_eq!(keys(&found[0]), ["CC=O>>CCO"]);
}

fn retro() -> TransformSet {
    let forward = [
        // Amide from an acid and an amine.
        "[C:1](=[O:2])[OH].[NX3;!$(NC=O):3]>>[C:1](=[O:2])[N:3]",
        // Ester from an acid and an alcohol.
        "[C:1](=[O:2])[OH].[OH][CX4:3]>>[C:1](=[O:2])O[C:3]",
    ]
    .map(|smarts| Transform::parse(smarts).unwrap());
    TransformSet::forward(&forward).unwrap()
}

#[test]
fn a_route_of_two_steps_is_found_with_transforms() {
    // An amide whose acid part is also an ester.
    let found = routes(
        &smiles::molecule("CCOC(=O)CCC(=O)NC").unwrap(),
        &retro(),
        &stock(&["OC(=O)CCC(=O)O", "CCO", "CN"]),
        RouteOptions::default(),
    );
    assert!(!found.is_empty());
    assert!(found.iter().all(|route| route.depth() == 2));
    let first = keys(&found[0]);
    assert_eq!(first.len(), 2);
    let target = smiles::write_canonical(&smiles::molecule("CCOC(=O)CCC(=O)NC").unwrap());
    assert!(first[1].ends_with(&format!(">>{target}")), "{first:?}");
}

#[test]
fn a_library_and_transforms_are_used_together() {
    let known = library(&["C=C.O>>CCO"]);
    let found = routes(
        &smiles::molecule("CC(=O)OCC").unwrap(),
        &(&known, &retro()),
        &stock(&["CC(=O)O", "C=C", "O"]),
        RouteOptions::default(),
    );
    assert_eq!(found.len(), 1);
    assert_eq!(keys(&found[0]), ["C=C.O>>CCO", "CC(=O)O.CCO>>CCOC(C)=O"]);
}

#[test]
fn a_route_is_written_as_a_tree() {
    let found = routes(
        &smiles::molecule("CC(=O)OCC").unwrap(),
        &retro(),
        &stock(&["CC(=O)O", "CCO"]),
        RouteOptions::default(),
    );
    assert_eq!(
        found[0].to_string(),
        "CCOC(C)=O  (made by CC(=O)O.CCO>>CCOC(C)=O)\n  CC(=O)O  (in stock)\n  CCO  (in stock)\n"
    );
}

#[test]
fn a_retrosynthetic_transform_has_one_reactant_template() {
    let forward = Transform::parse("[C:1](=[O:2])[OH].[N:3]>>[C:1](=[O:2])[N:3]").unwrap();
    assert_eq!(
        TransformSet::retro([forward]).unwrap_err(),
        TransformSetError::NotOneReactant {
            position: 0,
            reactants: 2
        }
    );
}

#[test]
fn a_small_molecule_is_in_a_stock_with_small_molecules() {
    let target = smiles::molecule("CC(=O)Nc1ccc(O)cc1").unwrap();
    let source = library(PARACETAMOL);
    let without = stock(&["Oc1ccccc1"]);
    let found = routes(&target, &source, &without, RouteOptions::default());
    assert!(found.is_empty());
    // Nitric acid has 4 heavy atoms and acetic anhydride has 7.
    let with = without.with_small_molecules(7);
    let found = routes(&target, &source, &with, RouteOptions::default());
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].depth(), 3);
}

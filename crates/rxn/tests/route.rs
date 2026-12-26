//! The search for a synthesis route, with a library of known reactions
//! and with transforms.

use std::cell::RefCell;

use mm_core::CheckedMolecule;
use mm_parse::smiles;
use mm_rxn::{
    Cost, Reaction, ReactionLibrary, Route, RouteOptions, RouteStep, StepCost, StepSource, Stock,
    Transform, TransformSet, TransformSetError, routes, routes_with_cost,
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

/// Two ways to make ethyl acetate: one step from the acid, and two steps
/// from the acid chloride through the anhydride.
const ESTER: &[&str] = &[
    "CC(=O)O.OCC>>CC(=O)OCC",
    "CC(=O)Cl.CC(=O)O>>CC(=O)OC(C)=O",
    "CC(=O)OC(C)=O.OCC>>CC(=O)OCC.CC(=O)O",
];

/// A cost model that gives the step with the reaction key `expensive` the
/// cost 5, the step with the key `forbidden` no cost, and each other step
/// the cost 1.
struct Costs {
    expensive: String,
    forbidden: String,
}

impl StepCost for Costs {
    fn cost(&self, step: &RouteStep) -> Option<Cost> {
        let key = step.reaction.key();
        if key == self.forbidden {
            None
        } else if key == self.expensive {
            Cost::of_step(5.0)
        } else {
            Some(Cost::ONE)
        }
    }
}

fn key_of(reaction: &str) -> String {
    Reaction::parse(reaction).unwrap().key()
}

#[test]
fn the_routes_are_in_order_of_cost() {
    let target = smiles::molecule("CC(=O)OCC").unwrap();
    let source = library(ESTER);
    let available = stock(&["CC(=O)O", "OCC", "CC(=O)Cl"]);
    let unit = routes(&target, &source, &available, RouteOptions::default());
    assert_eq!(unit.iter().map(Route::depth).collect::<Vec<_>>(), [1, 2]);
    assert_eq!(unit[0].cost(), Cost::ONE);
    assert_eq!(unit[1].cost().value(), 2.0);

    let costs = Costs {
        expensive: key_of(ESTER[0]),
        forbidden: String::new(),
    };
    let found = routes_with_cost(
        &target,
        &source,
        &costs,
        &available,
        RouteOptions::default(),
    );
    assert_eq!(found.iter().map(Route::depth).collect::<Vec<_>>(), [2, 1]);
    assert_eq!(found[1].cost().value(), 5.0);
}

#[test]
fn a_step_that_is_not_feasible_is_not_used() {
    let target = smiles::molecule("CC(=O)OCC").unwrap();
    let costs = Costs {
        expensive: String::new(),
        forbidden: key_of(ESTER[0]),
    };
    let found = routes_with_cost(
        &target,
        &library(ESTER),
        &costs,
        &stock(&["CC(=O)O", "OCC", "CC(=O)Cl"]),
        RouteOptions::default(),
    );
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].depth(), 2);
}

#[test]
fn a_step_cost_is_at_least_one() {
    assert_eq!(Cost::of_step(0.5), None);
    assert_eq!(Cost::of_step(f64::NAN), None);
    assert_eq!(Cost::of_step(f64::INFINITY), None);
    assert_eq!(Cost::of_step(1.0), Some(Cost::ONE));
}

#[test]
fn a_cheaper_deeper_route_replaces_an_expensive_shorter_one() {
    let costs = Costs {
        expensive: key_of(ESTER[0]),
        forbidden: String::new(),
    };
    let options = RouteOptions {
        max_routes: 1,
        ..RouteOptions::default()
    };
    let found = routes_with_cost(
        &smiles::molecule("CC(=O)OCC").unwrap(),
        &library(ESTER),
        &costs,
        &stock(&["CC(=O)O", "OCC", "CC(=O)Cl"]),
        options,
    );
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].depth(), 2);
    assert_eq!(found[0].cost().value(), 2.0);
}

/// A step source that records the canonical SMILES of each molecule whose
/// steps the search asks for.
struct Recording {
    library: ReactionLibrary,
    asked: RefCell<Vec<String>>,
}

impl StepSource for Recording {
    fn steps(&self, product: &CheckedMolecule) -> Vec<RouteStep> {
        self.asked
            .borrow_mut()
            .push(smiles::write_canonical(product));
        self.library.steps(product)
    }
}

/// Returns the molecules whose steps a search for ethyl acetate asks for,
/// with at most `max_routes` routes.
fn asked(max_routes: usize) -> Vec<String> {
    let source = Recording {
        library: library(ESTER),
        asked: RefCell::new(Vec::new()),
    };
    let options = RouteOptions {
        max_routes,
        ..RouteOptions::default()
    };
    routes(
        &smiles::molecule("CC(=O)OCC").unwrap(),
        &source,
        &stock(&["CC(=O)O", "OCC", "CC(=O)Cl"]),
        options,
    );
    source.asked.into_inner()
}

#[test]
fn the_search_stops_when_no_deeper_route_can_be_cheaper() {
    // One step from the acid costs 1. With one route wanted, a route of
    // depth 2 costs at least 2, so the search does not expand the
    // anhydride.
    let anhydride = smiles::write_canonical(&smiles::molecule("CC(=O)OC(C)=O").unwrap());
    assert!(!asked(1).contains(&anhydride));
    assert!(asked(2).contains(&anhydride));
}

/// A step source that gives each step of `inner` the label `label`.
struct Labelled<S> {
    inner: S,
    label: &'static str,
}

impl<S: StepSource> StepSource for Labelled<S> {
    fn steps(&self, product: &CheckedMolecule) -> Vec<RouteStep> {
        self.inner
            .steps(product)
            .into_iter()
            .map(|step| RouteStep::labelled(step.reaction, self.label))
            .collect()
    }
}

#[test]
fn the_label_of_a_step_stays_with_the_step_in_the_route() {
    let amide = Transform::parse("[C:1](=[O:2])[NX3:3]>>[C:1](=[O:2])O.[N:3]").unwrap();
    let source = Labelled {
        inner: TransformSet::retro([amide]).unwrap(),
        label: "amide coupling",
    };
    let acid = smiles::molecule("CC(=O)O").unwrap();
    let amine = smiles::molecule("NCC").unwrap();
    let stock = Stock::from_molecules([&acid, &amine]);
    let target = smiles::molecule("CC(=O)NCC").unwrap();
    let found = routes(&target, &source, &stock, RouteOptions::default());
    let labels: Vec<Option<&str>> = found[0].steps().iter().map(|step| step.label()).collect();
    assert_eq!(labels, [Some("amide coupling")]);
    let text = found[0].to_string();
    assert!(
        text.contains("(made by amide coupling: CC(=O)O.CCN>>CCNC(C)=O)"),
        "{text}"
    );
}

#[test]
fn a_salt_in_the_stock_gives_each_of_its_ions() {
    let salt = stock(&["C[N+](C)(C)C.[I-]"]);
    for input in ["C[N+](C)(C)C.[I-]", "C[N+](C)(C)C", "[I-]"] {
        assert!(salt.contains(&smiles::molecule(input).unwrap()), "{input}");
    }
    assert!(!salt.contains(&smiles::molecule("[Br-]").unwrap()));
    // The ions are not counted as molecules of the stock.
    assert_eq!(salt.len(), 1);
}

#[test]
fn a_molecule_with_one_component_gives_only_itself() {
    let mut one = Stock::new();
    let ethanol = smiles::molecule("CCO").unwrap();
    assert!(one.add(&ethanol));
    assert!(!one.add(&ethanol));
    assert!(!one.contains(&smiles::molecule("CC").unwrap()));
    assert_eq!(one.len(), 1);
}

#[test]
fn a_component_of_a_salt_can_also_be_added_as_a_molecule() {
    let mut both = stock(&["Cl.NCC"]);
    assert!(both.add(&smiles::molecule("NCC").unwrap()));
    assert_eq!(both.len(), 2);
}

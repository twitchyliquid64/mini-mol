//! Tests of `PredictedCost` and of the route search that uses it.

use mm_parse::smiles;
use mm_predict::{NAMED_REACTIONS, PredictedCost};
use mm_rxn::{
    Cost, Reaction, RouteOptions, StepCost, Stock, TransformSet, routes, routes_with_cost,
};

fn cost(step: &str) -> Option<Cost> {
    PredictedCost::standard().cost(&Reaction::parse(step).unwrap())
}

#[test]
fn a_step_with_no_competing_site_costs_about_one() {
    let found = cost("CC(=O)O.NCc1ccccc1>>CC(=O)NCc1ccccc1").unwrap();
    assert!(found.value() < 1.01, "{found}");
}

#[test]
fn a_step_at_the_weaker_of_two_sites_costs_more() {
    let favoured = cost("CC(=O)O.NCC(C)N>>CC(=O)NCC(C)N").unwrap();
    let disfavoured = cost("CC(=O)O.NCC(C)N>>CC(=O)NC(C)CN").unwrap();
    assert!(favoured < disfavoured, "{favoured} {disfavoured}");
    assert!(favoured.value() < 1.5, "{favoured}");
}

#[test]
fn a_step_that_needs_a_reagent_gets_the_usual_reagents_of_its_reaction() {
    // The carbonyl reduction needs a hydride donor. The step has no
    // reagent, so the model adds the NaBH4 of the named reaction.
    let found = cost("CC(=O)c1ccccc1>>CC(O)c1ccccc1").unwrap();
    assert!(found.value() < 1.01, "{found}");
}

#[test]
fn a_step_that_no_rule_makes_is_not_feasible() {
    assert_eq!(cost("CCO>>CC=O"), None);
}

#[test]
fn a_route_with_a_competing_site_costs_more_than_one() {
    // The only route acylates the more hindered NH2 of the diamine, where
    // the other NH2 competes. It costs more than a step with no competing
    // site, which `routes` gives the cost 1.
    let retro = NAMED_REACTIONS
        .iter()
        .filter_map(|named| named.retro_transform());
    let transforms = TransformSet::retro(retro).unwrap();
    let target = smiles::molecule("CC(=O)NC(C)CN").unwrap();
    let stock = Stock::from_molecules(&[
        smiles::molecule("CC(=O)O").unwrap(),
        smiles::molecule("NCC(C)N").unwrap(),
    ]);
    let options = RouteOptions::default();
    let by_cost = routes_with_cost(
        &target,
        &transforms,
        &PredictedCost::standard(),
        &stock,
        options,
    );
    assert_eq!(by_cost.len(), 1);
    assert!(by_cost[0].cost().value() > 1.5, "{}", by_cost[0].cost());
    let by_steps = routes(&target, &transforms, &stock, options);
    assert_eq!(by_steps[0].cost(), Cost::ONE);
}

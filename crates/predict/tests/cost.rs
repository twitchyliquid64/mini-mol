//! Tests of `PredictedCost` and of the route search that uses it.

use mm_parse::smiles;
use mm_predict::{NAMED_REACTIONS, PredictedCost, Unpredicted};
use mm_rxn::{
    Cost, Reaction, RouteOptions, RouteStep, StepCost, Stock, TransformSet, routes,
    routes_with_cost,
};

/// Returns the cost of the step `step`, with no label, of the model that
/// finds a step that no named reaction makes not feasible.
fn cost(step: &str) -> Option<Cost> {
    PredictedCost::standard()
        .with_unpredicted(Unpredicted::Infeasible)
        .cost(&RouteStep::new(Reaction::parse(step).unwrap()))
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
fn a_step_that_no_rule_makes_is_not_feasible_if_the_model_says_so() {
    assert_eq!(cost("CCO>>CC=O"), None);
}

#[test]
fn a_step_that_no_rule_makes_costs_a_share_of_one_half_by_default() {
    let step = RouteStep::new(Reaction::parse("CCO>>CC=O").unwrap());
    let found = PredictedCost::standard().cost(&step).unwrap();
    assert!((found.value() - (1.0 + 2f64.ln())).abs() < 1e-12, "{found}");
}

#[test]
fn a_step_with_the_name_of_a_named_reaction_uses_only_that_reaction() {
    let amide = Reaction::parse("CC(=O)O.NCc1ccccc1>>CC(=O)NCc1ccccc1").unwrap();
    let model = PredictedCost::standard();
    let named = RouteStep::labelled(amide.clone(), "amide coupling");
    assert!(model.cost(&named).unwrap().value() < 1.01);
    // The Steglich esterification does not make an amide, so the step is not
    // feasible, and the share of 0.5 for an unknown step does not apply.
    let wrong = RouteStep::labelled(amide.clone(), "Steglich esterification");
    assert_eq!(model.cost(&wrong), None);
    // A label that is not the name of a named reaction is ignored.
    let other = RouteStep::labelled(amide, "my coupling");
    assert_eq!(model.cost(&other), model.cost(&named));
}

#[test]
fn a_transform_that_no_named_reaction_has_still_gives_routes() {
    // No named reaction makes an ether from two alcohols.
    let transforms =
        TransformSet::retro([
            mm_rxn::Transform::parse("[C:1][O:2][C:3]>>[C:1][OH:2].[C:3]O").unwrap(),
        ])
        .unwrap();
    let target = smiles::molecule("CCOC").unwrap();
    let stock = Stock::from_molecules(&[
        smiles::molecule("CCO").unwrap(),
        smiles::molecule("CO").unwrap(),
    ]);
    let found = routes_with_cost(
        &target,
        &transforms,
        &PredictedCost::standard(),
        &stock,
        RouteOptions::default(),
    );
    assert!(!found.is_empty());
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

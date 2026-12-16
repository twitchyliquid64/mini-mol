//! Synthesis routes for JavaScript: [`route`], with the retrosynthetic
//! transforms of the named reactions of `mm-predict`
//! ([`NAMED_REACTIONS`]).

use std::cell::RefCell;
use std::collections::HashMap;
use std::sync::LazyLock;

use mm_core::{CheckedMolecule, Molecule};
use mm_parse::smiles;
use mm_predict::{NAMED_REACTIONS, NamedReaction, PredictedCost};
use mm_rxn::{Reaction, Route, RouteOptions, StepSource, Stock, Transform};

use crate::Json;
use crate::report::{plain_error, smiles_lines};
use mm_draw::Item;

use crate::scheme::{self, Label};

/// The largest number of routes that [`route`] returns.
pub const MAX_ROUTES: usize = 10;

/// The number of routes that the search keeps if the routes must start
/// from a given molecule. Most routes of the search do not, so the search
/// keeps more of them.
const SEARCHED_ROUTES: usize = 60;

/// The cost model of the route search. It reads the forward rules and the
/// reagents of the named reactions one time, and not on each search.
static COST: LazyLock<PredictedCost> = LazyLock::new(PredictedCost::standard);

/// The step source of the named reactions. It records which reaction
/// gives each step, by the canonical reaction SMILES of the step.
struct NamedSteps {
    transforms: Vec<(&'static NamedReaction, Transform)>,
    made_by: RefCell<HashMap<String, &'static NamedReaction>>,
}

impl NamedSteps {
    fn new() -> NamedSteps {
        let transforms = NAMED_REACTIONS
            .iter()
            .filter_map(|named| Some((named, named.retro_transform()?)))
            .collect();
        NamedSteps {
            transforms,
            made_by: RefCell::new(HashMap::new()),
        }
    }

    /// Returns the named reaction that gave `reaction`, if any.
    fn name_of(&self, reaction: &Reaction) -> Option<&'static NamedReaction> {
        self.made_by
            .borrow()
            .get(&reaction.to_canonical_smiles())
            .copied()
    }
}

impl StepSource for NamedSteps {
    fn steps(&self, product: &CheckedMolecule) -> Vec<Reaction> {
        let steps: Vec<(&'static NamedReaction, Reaction)> = self
            .transforms
            .iter()
            .flat_map(|(named, transform)| {
                transform
                    .run(&[product])
                    .expect("each transform has one reactant template")
                    .map(move |outcome| (*named, outcome.into_reaction().reversed()))
            })
            .collect();
        let mut made_by = self.made_by.borrow_mut();
        steps
            .into_iter()
            .map(|(named, reaction)| {
                made_by.insert(reaction.to_canonical_smiles(), named);
                reaction
            })
            .collect()
    }
}

/// Returns the canonical SMILES of a molecule.
fn key(molecule: &CheckedMolecule) -> String {
    smiles::write_canonical(molecule)
}

/// Returns the molecule of each reagent of the [`NAMED_REACTIONS`] that has a
/// SMILES, by the name of the reagent.
fn reagent_molecules() -> HashMap<&'static str, Molecule> {
    NAMED_REACTIONS
        .iter()
        .flat_map(|named| named.reagents)
        .filter_map(|reagent| {
            let smiles = reagent.smiles?;
            let molecule = smiles::parse(smiles)
                .expect("the SMILES of each reagent is valid")
                .into_molecule();
            Some((reagent.name, molecule))
        })
        .collect()
}

/// Returns the report of one route. If `drawn` is given, each reagent
/// that has a molecule in `drawn` is drawn above the arrow. Each other
/// reagent is written as its name.
fn route_json(
    route: &Route,
    steps: &NamedSteps,
    drawn: Option<&HashMap<&'static str, Molecule>>,
) -> Json {
    let label = |reaction: &Reaction| {
        steps.name_of(reaction).map_or(
            Label {
                above: Vec::new(),
                conditions: String::new(),
            },
            |named| Label {
                above: named
                    .reagents
                    .iter()
                    .map(|reagent| {
                        drawn.and_then(|drawn| drawn.get(reagent.name)).map_or_else(
                            || Item::Text(reagent.name.to_owned()),
                            |molecule| Item::molecule(mm_layout::layout(molecule)),
                        )
                    })
                    .collect(),
                conditions: named.conditions.to_owned(),
            },
        )
    };
    let reactions = route.reactions().into_iter().map(|reaction| {
        Json::object([
            (
                "name",
                steps.name_of(reaction).map(|named| named.name).into(),
            ),
            ("reaction", reaction.key().into()),
        ])
    });
    Json::object([
        ("depth", route.depth().into()),
        ("cost", route.cost().value().into()),
        ("reactions", Json::array(reactions)),
        (
            "starting",
            Json::array(route.starting_molecules().into_iter().map(key)),
        ),
        ("schemes", Json::array(scheme::route_svgs(route, &label))),
    ])
}

/// Finds the routes that make the molecule of the SMILES `target` with
/// the [`NAMED_REACTIONS`], and draws each route as reaction schemes.
///
/// The stock of starting materials has the molecules of `stock`, one
/// SMILES on each line, the molecule of `start`, and each molecule with at
/// most `small` heavy atoms. If `start` is not empty, each route must
/// start from it. A route has at most `max_depth` steps between the target
/// and a starting material.
///
/// The return value is a JSON object. If `ok` is `true`, `target` is the
/// canonical SMILES of the target, and `routes` lists at most
/// [`MAX_ROUTES`] routes, with the cheapest first. The cost of a step is
/// `1 − ln(share)` for the share of its product that
/// [`PredictedCost`] predicts. A step that the forward rules do not make
/// is not used. Each route has its `depth`, its `cost`, its `reactions`
/// in the order in which they are done (each with the `name` of the
/// reaction and its reaction SMILES), the canonical
/// SMILES of its `starting` materials, and `schemes`: SVG drawings of the
/// route. The last scheme ends at the target. Each scheme before it makes
/// a reactant of a later scheme.
///
/// The reagents of each step are above its arrow, and the solvent and the
/// temperature are below it. If `draw_reagents` is `false`, each reagent
/// is written as its name. If it is `true`, each reagent with a known
/// structure is drawn as a structure, and the others are written as
/// their names. The drawings are then larger.
///
/// If `ok` is `false`, `part` is `"target"`, `"start"` or `"stock"`, and
/// `error` gives the reason that the SMILES could not be parsed and the
/// position of the error. If `target` has no SMILES, `part` is `"target"`
/// and `error` has only a `message`.
///
/// ```
/// let found = mm_wasm::route("CC(=O)NCc1ccccc1", "CC(=O)O", "NCc1ccccc1", 3, 0, false);
/// assert!(found.to_string().contains(r#""name":"amide coupling""#));
/// ```
pub fn route(
    target: &str,
    start: &str,
    stock: &str,
    max_depth: usize,
    small: usize,
    draw_reagents: bool,
) -> Json {
    let parsed = smiles_lines(target, "target").and_then(|target| {
        let start = smiles_lines(start, "start")?;
        let stock = smiles_lines(stock, "stock")?;
        Ok((target, start, stock))
    });
    let (target, start, stock) = match parsed {
        Ok(parsed) => parsed,
        Err(report) => return report,
    };
    let Some(target) = target.into_iter().next() else {
        return plain_error("", "there is no target molecule".to_owned(), "target");
    };
    let available = Stock::from_molecules(stock.iter().chain(&start)).with_small_molecules(small);
    let steps = NamedSteps::new();
    let drawn = draw_reagents.then(reagent_molecules);
    let options = RouteOptions {
        max_depth,
        max_routes: if start.is_empty() {
            MAX_ROUTES
        } else {
            SEARCHED_ROUTES
        },
    };
    let found = mm_rxn::routes_with_cost(&target, &steps, &*COST, &available, options);
    let starts: Vec<String> = start.iter().map(key).collect();
    let uses_start = |route: &Route| {
        starts.is_empty()
            || route
                .starting_molecules()
                .into_iter()
                .any(|molecule| starts.contains(&key(molecule)))
    };
    let routes = found
        .iter()
        .filter(|route| uses_start(route))
        .take(MAX_ROUTES)
        .map(|route| route_json(route, &steps, drawn.as_ref()));
    Json::object([
        ("ok", true.into()),
        ("target", key(&target).into()),
        ("routes", Json::array(routes)),
    ])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_route_from_a_given_molecule_has_the_names_and_the_schemes_of_its_steps() {
        let report = route(
            "O=C(NCc1ccccc1)c1ccc(-c2ccncc2)cc1",
            "OC(=O)c1ccc(Br)cc1",
            "OB(O)c1ccncc1\nNCc1ccccc1",
            3,
            0,
            false,
        )
        .to_string();
        assert!(report.starts_with(r#"{"ok":true,"#), "{report}");
        assert!(report.contains(r#""name":"Suzuki coupling""#), "{report}");
        assert!(report.contains(r#""name":"amide coupling""#), "{report}");
        assert!(report.contains(r#""depth":2"#), "{report}");
        assert!(report.contains("HATU"), "{report}");
    }

    #[test]
    fn the_reagents_are_names_or_drawings() {
        let target = "CC(=O)NCc1ccccc1";
        let (start, stock) = ("CC(=O)O", "NCc1ccccc1");
        let written = route(target, start, stock, 1, 0, false).to_string();
        let drawn = route(target, start, stock, 1, 0, true).to_string();
        assert!(written.contains(">HATU, DIPEA</tspan>"), "{written}");
        assert!(!drawn.contains("HATU"), "{drawn}");
        // The hexafluorophosphate of HATU has six fluorine labels.
        assert_eq!(drawn.matches(">F</text>").count(), 6, "{drawn}");
        assert!(drawn.contains("DMF"), "{drawn}");
    }

    #[test]
    fn a_route_that_does_not_use_the_given_molecule_is_not_listed() {
        let report = route("CC(=O)NCc1ccccc1", "CCO", "", 2, 8, false).to_string();
        assert!(report.ends_with(r#""routes":[]}"#), "{report}");
    }

    #[test]
    fn a_bad_line_of_the_stock_is_an_error_of_the_stock() {
        let report = route("CCO", "", "CC\nC(", 2, 0, false).to_string();
        assert!(report.contains(r#""part":"stock""#), "{report}");
    }

    #[test]
    fn an_empty_target_is_an_error_of_the_target() {
        let report = route("  \n", "", "CCO", 2, 0, false).to_string();
        assert!(report.starts_with(r#"{"ok":false,"#), "{report}");
        assert!(report.contains(r#""part":"target""#), "{report}");
    }

    #[test]
    fn each_route_has_a_cost_and_the_cheapest_is_first() {
        let report = route(
            "CN(C)Cc1ccc(-c2ccc(OCc3ccccc3)cc2)cc1C(=O)NCc1ccccc1",
            "",
            "",
            3,
            12,
            false,
        )
        .to_string();
        let costs: Vec<f64> = report
            .split(r#""cost":"#)
            .skip(1)
            .map(|rest| {
                let end = rest.find(',').expect("a member follows the cost");
                rest[..end].parse().expect("the cost is a number")
            })
            .collect();
        assert!(costs.len() > 1, "{report}");
        // A step costs at least 1, so a route costs at least its number of steps.
        assert!(costs.iter().all(|&cost| cost >= 1.0), "{costs:?}");
        assert!(costs.windows(2).all(|pair| pair[0] <= pair[1]), "{costs:?}");
    }
}

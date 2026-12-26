//! Synthesis routes for JavaScript: [`route`], with the retrosynthetic
//! transforms of the named reactions of `mm-predict`
//! ([`NAMED_REACTIONS`]).

use std::collections::HashMap;
use std::sync::LazyLock;

use mm_core::{CheckedMolecule, Molecule};
use mm_parse::smiles;
use mm_predict::{NAMED_REACTIONS, NamedReaction, NamedSteps, PredictedCost};
use mm_rxn::{Route, RouteOptions, RouteStep, Stock};

use mm_draw::{Item, StepLabel};

use crate::Json;
use crate::report::{plain_error, smiles_lines};
use crate::scheme;

/// The largest number of routes that [`route`] returns.
pub const MAX_ROUTES: usize = 10;

/// The number of routes that the search keeps if the routes must start
/// from a given molecule. Most routes of the search do not, so the search
/// keeps more of them.
const SEARCHED_ROUTES: usize = 60;

/// The cost model of the route search. It reads the forward rules and the
/// reagents of the named reactions one time, and not on each search.
static COST: LazyLock<PredictedCost> = LazyLock::new(PredictedCost::standard);

/// Returns the canonical SMILES of a molecule.
fn key(molecule: &CheckedMolecule) -> String {
    smiles::write_canonical(molecule)
}

/// Returns the molecule of each reagent of the [`NAMED_REACTIONS`] that a
/// scheme draws as a structure, by the name of the reagent.
fn reagent_molecules() -> HashMap<&'static str, Molecule> {
    NAMED_REACTIONS
        .iter()
        .flat_map(|named| named.reagents)
        .filter_map(|reagent| {
            let smiles = reagent.drawing()?;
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
fn route_json(route: &Route, drawn: Option<&HashMap<&'static str, Molecule>>) -> Json {
    let label = |step: &RouteStep| {
        step.label()
            .and_then(NamedReaction::by_name)
            .map_or_else(StepLabel::default, |named| StepLabel {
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
                below: (!named.conditions.is_empty())
                    .then(|| named.conditions.to_owned())
                    .into_iter()
                    .collect(),
            })
    };
    let reactions = route.steps().into_iter().map(|step| {
        Json::object([
            ("name", step.label().into()),
            ("reaction", step.reaction.key().into()),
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
        ("schemes", Json::array(scheme::route_svgs(route, label))),
    ])
}

/// The input of [`route`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RouteRequest<'a> {
    /// The SMILES of the target molecule.
    pub target: &'a str,
    /// The SMILES of a molecule that each route must start from, or an
    /// empty string for no such molecule. The molecule is in the stock.
    pub start: &'a str,
    /// The SMILES of the other molecules of the stock, one on each line.
    pub stock: &'a str,
    /// The largest number of steps between the target and a starting
    /// material.
    pub max_depth: usize,
    /// The largest number of heavy atoms of a molecule that is in the
    /// stock without a SMILES in `stock`. 0 adds no molecules.
    pub small: usize,
    /// If `true`, each reagent with a known structure is drawn as a
    /// structure, and the others are written as their names. The drawings
    /// are then larger. If `false`, each reagent is written as its name.
    pub draw_reagents: bool,
}

impl<'a> RouteRequest<'a> {
    /// Returns the request for `target` with no starting molecule, an empty
    /// stock, the depth of [`RouteOptions::default`], no small molecules,
    /// and the reagents written as names.
    pub fn new(target: &'a str) -> RouteRequest<'a> {
        RouteRequest {
            target,
            start: "",
            stock: "",
            max_depth: RouteOptions::default().max_depth,
            small: 0,
            draw_reagents: false,
        }
    }
}

/// Finds the routes that make the molecule of the SMILES `target` with
/// the [`NAMED_REACTIONS`], and draws each route as reaction schemes.
///
/// The fields of `request` give the target, the stock of starting
/// materials and the limits of the search ([`RouteRequest`]).
///
/// The return value is a JSON object. If `ok` is `true`, `target` is the
/// canonical SMILES of the target, and `routes` lists at most
/// [`MAX_ROUTES`] routes, with the cheapest first. The cost of a step is
/// `1 − ln(p)` for the probability p of its product that
/// [`PredictedCost`] predicts. A step that the forward rules do not make
/// is not used. Each route has its `depth`, its `cost`, its `reactions`
/// in the order in which they are done (each with the `name` of the
/// reaction and its reaction SMILES), the canonical
/// SMILES of its `starting` materials, and `schemes`: SVG drawings of the
/// route. The last scheme ends at the target. Each scheme before it makes
/// a reactant of a later scheme.
///
/// The reagents of each step are above its arrow, and the solvent and the
/// temperature are below it. [`RouteRequest::draw_reagents`] selects
/// whether a reagent with a known structure is drawn or written as its
/// name.
///
/// If `ok` is `false`, `part` is `"target"`, `"start"` or `"stock"`, and
/// `error` gives the reason that the SMILES could not be parsed and the
/// position of the error. If the target has no SMILES, `part` is
/// `"target"` and `error` has only a `message`.
///
/// ```
/// use mm_wasm::RouteRequest;
///
/// let request = RouteRequest {
///     start: "CC(=O)O",
///     stock: "NCc1ccccc1",
///     ..RouteRequest::new("CC(=O)NCc1ccccc1")
/// };
/// let found = mm_wasm::route(&request);
/// assert!(found.to_string().contains(r#""name":"amide coupling""#));
/// ```
pub fn route(request: &RouteRequest<'_>) -> Json {
    let RouteRequest {
        target,
        start,
        stock,
        max_depth,
        small,
        draw_reagents,
    } = *request;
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
    let drawn = draw_reagents.then(reagent_molecules);
    let options = RouteOptions {
        max_depth,
        max_routes: if start.is_empty() {
            MAX_ROUTES
        } else {
            SEARCHED_ROUTES
        },
    };
    let found = mm_rxn::routes_with_cost(&target, &NamedSteps::new(), &*COST, &available, options);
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
        .map(|route| route_json(route, drawn.as_ref()));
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
        let report = route(&RouteRequest {
            start: "OC(=O)c1ccc(Br)cc1",
            stock: "OB(O)c1ccncc1\nNCc1ccccc1",
            max_depth: 3,
            ..RouteRequest::new("O=C(NCc1ccccc1)c1ccc(-c2ccncc2)cc1")
        })
        .to_string();
        assert!(report.starts_with(r#"{"ok":true,"#), "{report}");
        assert!(report.contains(r#""name":"Suzuki coupling""#), "{report}");
        assert!(report.contains(r#""name":"amide coupling""#), "{report}");
        assert!(report.contains(r#""depth":2"#), "{report}");
        assert!(report.contains("HATU"), "{report}");
    }

    #[test]
    fn the_reagents_are_names_or_drawings() {
        let written = RouteRequest {
            start: "CC(=O)O",
            stock: "NCc1ccccc1",
            max_depth: 1,
            ..RouteRequest::new("CC(=O)NCc1ccccc1")
        };
        let drawn = RouteRequest {
            draw_reagents: true,
            ..written
        };
        let (written, drawn) = (route(&written).to_string(), route(&drawn).to_string());
        assert!(written.contains(">HATU, DIPEA</tspan>"), "{written}");
        assert!(!drawn.contains("HATU"), "{drawn}");
        // The hexafluorophosphate of HATU has six fluorine labels.
        assert_eq!(drawn.matches(">F</text>").count(), 6, "{drawn}");
        assert!(drawn.contains("DMF"), "{drawn}");
    }

    #[test]
    fn a_route_that_does_not_use_the_given_molecule_is_not_listed() {
        let report = route(&RouteRequest {
            start: "CCO",
            max_depth: 2,
            small: 8,
            ..RouteRequest::new("CC(=O)NCc1ccccc1")
        })
        .to_string();
        assert!(report.ends_with(r#""routes":[]}"#), "{report}");
    }

    #[test]
    fn a_wittig_route_uses_a_phosphonium_salt_of_the_stock() {
        let salt = "C[P+](c1ccccc1)(c1ccccc1)c1ccccc1.[Br-]";
        let request = RouteRequest {
            start: "O=C1CCCCC1",
            stock: salt,
            max_depth: 1,
            ..RouteRequest::new("C=C1CCCCC1")
        };
        let report = route(&request).to_string();
        assert!(report.contains(r#""name":"Wittig reaction""#), "{report}");
        let without = RouteRequest {
            stock: "",
            ..request
        };
        let report = route(&without).to_string();
        assert!(report.ends_with(r#""routes":[]}"#), "{report}");
    }

    #[test]
    fn a_bad_line_of_the_stock_is_an_error_of_the_stock() {
        let report = route(&RouteRequest {
            stock: "CC\nC(",
            ..RouteRequest::new("CCO")
        })
        .to_string();
        assert!(report.contains(r#""part":"stock""#), "{report}");
    }

    #[test]
    fn an_empty_target_is_an_error_of_the_target() {
        let report = route(&RouteRequest {
            stock: "CCO",
            ..RouteRequest::new("  \n")
        })
        .to_string();
        assert!(report.starts_with(r#"{"ok":false,"#), "{report}");
        assert!(report.contains(r#""part":"target""#), "{report}");
    }

    #[test]
    fn each_route_has_a_cost_and_the_cheapest_is_first() {
        let report = route(&RouteRequest {
            max_depth: 3,
            small: 12,
            ..RouteRequest::new("CN(C)Cc1ccc(-c2ccc(OCc3ccccc3)cc2)cc1C(=O)NCc1ccccc1")
        })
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

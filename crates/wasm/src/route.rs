//! Synthesis routes for JavaScript: [`route`], with a set of common
//! reactions ([`REACTIONS`]).

use std::cell::RefCell;
use std::collections::HashMap;

use mm_core::Molecule;
use mm_parse::smiles;
use mm_rxn::{Reaction, Route, RouteOptions, StepSource, Stock, Transform};

use crate::Json;
use crate::report::smiles_error;
use mm_draw::Item;

use crate::scheme::{self, Label};

/// A reagent of a [`NamedReaction`]: its name, and its SMILES if it can
/// be drawn.
#[derive(Debug, Clone, Copy)]
pub struct Reagent {
    pub name: &'static str,
    /// The SMILES, or `None` for a reagent that is a large complex or a
    /// material, such as Pd(PPh3)4 or Pd/C. Such a reagent is always
    /// written as its name.
    pub smiles: Option<&'static str>,
}

impl Reagent {
    /// Returns a reagent with a SMILES.
    const fn drawn(name: &'static str, smiles: &'static str) -> Reagent {
        Reagent {
            name,
            smiles: Some(smiles),
        }
    }

    /// Returns a reagent that is always written as its name.
    const fn named(name: &'static str) -> Reagent {
        Reagent { name, smiles: None }
    }
}

/// A common reaction, written as a transform in the retrosynthetic
/// direction, with the usual reagents and conditions.
#[derive(Debug, Clone, Copy)]
pub struct NamedReaction {
    pub name: &'static str,
    /// The reaction SMARTS: the product template, then the reactant
    /// templates.
    pub retro: &'static str,
    /// The reagents, above the arrow.
    pub reagents: &'static [Reagent],
    /// The solvent and the temperature, written below the arrow.
    pub conditions: &'static str,
}

/// The reactions that [`route`] uses.
///
/// Each template is limited to the bonds that the reaction usually makes.
/// For example, an amide coupling does not break a ring bond, and a
/// reductive amination does not break the bond from an amide nitrogen.
pub const REACTIONS: &[NamedReaction] = &[
    NamedReaction {
        name: "amide coupling",
        retro: "[#6:4][C:1](=[O:2])!@[N;H0,H1;!$(N(C=O)C=O):3]>>[#6:4][C:1](=[O:2])O.[N:3]",
        reagents: &[
            Reagent::drawn("HATU", "CN(C)C(=[N+](C)C)On1nnc2cccnc21.F[P-](F)(F)(F)(F)F"),
            Reagent::drawn("DIPEA", "CCN(C(C)C)C(C)C"),
        ],
        conditions: "DMF, rt",
    },
    NamedReaction {
        name: "Steglich esterification",
        retro: "[#6:4][C:1](=[O:2])!@[O:3][#6;!$(C=O):5]>>[#6:4][C:1](=[O:2])O.[O:3][#6:5]",
        reagents: &[
            Reagent::drawn("EDC", "CCN=C=NCCCN(C)C"),
            Reagent::drawn("DMAP", "CN(C)c1ccncc1"),
        ],
        conditions: "CH2Cl2, rt",
    },
    NamedReaction {
        name: "sulfonamide formation",
        retro: "[#6:5][S:1](=[O:2])(=[O:3])!@[N;H0,H1:4]>>[#6:5][S:1](=[O:2])(=[O:3])Cl.[N:4]",
        reagents: &[Reagent::drawn("Et3N", "CCN(CC)CC")],
        conditions: "CH2Cl2, 0 °C",
    },
    NamedReaction {
        name: "Suzuki coupling",
        retro: "[c:1]!@[c:2]>>[c:1]B(O)O.[c:2]Br",
        reagents: &[
            Reagent::named("Pd(PPh3)4"),
            Reagent::drawn("K2CO3", "[K+].[K+].[O-]C([O-])=O"),
        ],
        conditions: "dioxane/H2O, 90 °C",
    },
    NamedReaction {
        name: "Sonogashira coupling",
        retro: "[c:1]!@[C:2]#[C:3]>>[c:1]I.[CH:2]#[C:3]",
        reagents: &[
            Reagent::named("Pd(PPh3)2Cl2"),
            Reagent::drawn("CuI", "[Cu+].[I-]"),
            Reagent::drawn("Et3N", "CCN(CC)CC"),
        ],
        conditions: "THF, rt",
    },
    NamedReaction {
        name: "Buchwald–Hartwig amination",
        retro: "[c:1]!@[N;!H2;!$(N[#6,#16]=[#7,#8,#16]);!$(N=*);!$([N+]):2]>>[c:1]Br.[N:2]",
        reagents: &[
            Reagent::named("Pd2(dba)3"),
            Reagent::drawn(
                "XPhos",
                "CC(C)c1cc(C(C)C)c(-c2ccccc2P(C2CCCCC2)C2CCCCC2)c(C(C)C)c1",
            ),
            Reagent::drawn("NaOtBu", "CC(C)(C)[O-].[Na+]"),
        ],
        conditions: "toluene, 100 °C",
    },
    NamedReaction {
        name: "reductive amination",
        retro: "[N;!$(N[#6,#16]=[#7,#8,#16]);!$(N=*);!$([N+]):1]!@[CX4;H1,H2:2][#6:3]>>[N:1].[C:2](=O)[#6:3]",
        reagents: &[Reagent::drawn(
            "NaBH(OAc)3",
            "CC(=O)O[BH-](OC(C)=O)OC(C)=O.[Na+]",
        )],
        conditions: "DCE, rt",
    },
    NamedReaction {
        name: "Williamson ether synthesis",
        retro: "[c:1][O:2]!@[CH2;!$(C=*):3]>>[c:1][O:2].[C:3]Br",
        reagents: &[Reagent::drawn("K2CO3", "[K+].[K+].[O-]C([O-])=O")],
        conditions: "DMF, 60 °C",
    },
    NamedReaction {
        name: "CuAAC click reaction",
        retro: "[#6:6][n:1]1[cH:2][c:3]([#6:7])[n:4][n:5]1>>[#6:6][N:1]=[N+:5]=[N-:4].[CH:2]#[C:3][#6:7]",
        reagents: &[
            Reagent::drawn("CuSO4", "[Cu+2].[O-]S([O-])(=O)=O"),
            Reagent::drawn(
                "sodium ascorbate",
                "OC[C@H](O)[C@H]1OC(=O)C(O)=C1[O-].[Na+]",
            ),
        ],
        conditions: "tBuOH/H2O, rt",
    },
    NamedReaction {
        name: "ester hydrolysis",
        retro: "[#6:4][C:1](=[O:2])[OH:3]>>[#6:4][C:1](=[O:2])[O:3]C",
        reagents: &[Reagent::drawn("LiOH", "[Li+].[OH-]")],
        conditions: "THF/H2O, rt",
    },
    NamedReaction {
        name: "Boc deprotection",
        retro: "[N;H1,H2;!$(N[#6,#16]=[#7,#8,#16]);!$(Na);!$(N=*);!$([N+]):1]>>[N:1]C(=O)OC(C)(C)C",
        reagents: &[Reagent::drawn("TFA", "OC(=O)C(F)(F)F")],
        conditions: "CH2Cl2, rt",
    },
    NamedReaction {
        name: "carbonyl reduction",
        retro: "[#6:3][CX4;H1,H2;!$(C[!#6;!#1;!$([OH])]):1][OH:2]>>[#6:3][C:1]=[O:2]",
        reagents: &[Reagent::drawn("NaBH4", "[BH4-].[Na+]")],
        conditions: "MeOH, 0 °C",
    },
    NamedReaction {
        name: "nitro reduction",
        retro: "[c:1][NH2:2]>>[c:1][N+:2](=O)[O-]",
        reagents: &[Reagent::drawn("H2", "[H][H]"), Reagent::named("Pd/C")],
        conditions: "EtOH, rt",
    },
];

/// The largest number of routes that [`route`] returns.
pub const MAX_ROUTES: usize = 10;

/// The number of routes that the search keeps if the routes must start
/// from a given molecule. Most routes of the search do not, so the search
/// keeps more of them.
const SEARCHED_ROUTES: usize = 60;

/// The step source of the named reactions. It records which reaction
/// gives each step, by the canonical reaction SMILES of the step.
struct NamedSteps {
    transforms: Vec<(&'static NamedReaction, Transform)>,
    made_by: RefCell<HashMap<String, &'static NamedReaction>>,
}

impl NamedSteps {
    fn new() -> NamedSteps {
        let transforms = REACTIONS
            .iter()
            .map(|named| {
                let transform = Transform::parse(named.retro)
                    .expect("each named reaction is a valid transform");
                (named, transform)
            })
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
    fn steps(&self, product: &Molecule) -> Vec<Reaction> {
        let steps: Vec<(&'static NamedReaction, Reaction)> = self
            .transforms
            .iter()
            .flat_map(|(named, transform)| {
                transform
                    .run(&[product])
                    .expect("each transform has one reactant template and the counts are known")
                    .map(move |outcome| (*named, outcome.reversed()))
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

/// Parses each line of `input` that is not empty as SMILES. Text after
/// the SMILES on a line, such as a name, is ignored.
fn molecules(input: &str, part: &'static str) -> Result<Vec<Molecule>, Json> {
    input
        .lines()
        .filter_map(|line| line.split_whitespace().next())
        .map(|text| {
            smiles::parse(text)
                .map(smiles::Smiles::into_molecule)
                .map_err(|e| {
                    let mut report = smiles_error(text, &e);
                    report.push("in", part);
                    report
                })
        })
        .collect()
}

/// Returns the canonical SMILES of a molecule from SMILES.
fn key(molecule: &Molecule) -> String {
    smiles::write_canonical(molecule).expect("SMILES states or infers every hydrogen count")
}

/// Returns the molecule of each reagent of the [`REACTIONS`] that has a
/// SMILES, by the name of the reagent.
fn reagent_molecules() -> HashMap<&'static str, Molecule> {
    REACTIONS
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
        ("reactions", Json::array(reactions)),
        (
            "starting",
            Json::array(route.starting_molecules().into_iter().map(key)),
        ),
        ("schemes", Json::array(scheme::route_svgs(route, &label))),
    ])
}

/// Finds the routes that make the molecule of the SMILES `target` with
/// the [`REACTIONS`], and draws each route as reaction schemes.
///
/// The stock of starting materials has the molecules of `stock`, one
/// SMILES on each line, the molecule of `start`, and each molecule with at
/// most `small` heavy atoms. If `start` is not empty, each route must
/// start from it. A route has at most `max_depth` steps between the target
/// and a starting material.
///
/// The return value is a JSON object. If `ok` is `true`, `target` is the
/// canonical SMILES of the target, and `routes` lists at most
/// [`MAX_ROUTES`] routes, with the shortest first. Each route has its
/// `depth`, its `reactions` in the order in which they are done (each with
/// the `name` of the reaction and its reaction SMILES), the canonical
/// SMILES of its `starting` materials, and `schemes`: SVG drawings of the
/// route. The last scheme ends at the target. Each scheme before it makes
/// a reactant of a later scheme.
///
/// The reagents of each step are above its arrow, and the solvent and the
/// temperature are below it. If `draw_reagents` is `false`, each reagent
/// is written as its name. If it is `true`, each reagent that has a
/// [`Reagent::smiles`] is drawn as a structure, and the others are
/// written as their names. The drawings are then larger.
///
/// If `ok` is `false`, `in` is `"target"`, `"start"` or `"stock"`, and
/// `error` gives the reason that the SMILES could not be parsed and the
/// position of the error.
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
    let parsed = molecules(target, "target").and_then(|target| {
        let start = molecules(start, "start")?;
        let stock = molecules(stock, "stock")?;
        Ok((target, start, stock))
    });
    let (target, start, stock) = match parsed {
        Ok(parsed) => parsed,
        Err(report) => return report,
    };
    let Some(target) = target.into_iter().next() else {
        return Json::object([
            ("ok", false.into()),
            ("input", "".into()),
            (
                "error",
                Json::object([("message", "there is no target molecule".into())]),
            ),
            ("in", "target".into()),
        ]);
    };
    let available = Stock::from_molecules(stock.iter().chain(&start))
        .expect("SMILES states or infers every hydrogen count")
        .with_small_molecules(small);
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
    let found = mm_rxn::routes(&target, &steps, &available, options)
        .expect("SMILES states or infers every hydrogen count");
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

    /// Returns the canonical reactants of each step that `name` gives for
    /// the molecule of `product`.
    fn disconnect(name: &str, product: &str) -> Vec<String> {
        let named = REACTIONS.iter().find(|named| named.name == name).unwrap();
        let transform = Transform::parse(named.retro).unwrap();
        let product = smiles::parse(product).unwrap().into_molecule();
        transform
            .run(&[&product])
            .unwrap()
            .map(|outcome| {
                let mut keys: Vec<String> = outcome
                    .products()
                    .iter()
                    .map(|species| key(species.molecule()))
                    .collect();
                keys.sort();
                keys.join(".")
            })
            .collect()
    }

    #[test]
    fn each_named_reaction_gives_the_usual_reactants() {
        let cases = [
            ("amide coupling", "CC(=O)NCc1ccccc1", "CC(=O)O.NCc1ccccc1"),
            ("Steglich esterification", "CC(=O)OCC", "CC(=O)O.CCO"),
            (
                "sulfonamide formation",
                "Cc1ccc(S(=O)(=O)NC)cc1",
                "CN.Cc1ccc(S(=O)(=O)Cl)cc1",
            ),
            (
                "Suzuki coupling",
                "c1ccc(-c2ccncc2)cc1",
                "Brc1ccccc1.OB(O)c1ccncc1",
            ),
            ("Sonogashira coupling", "C(#Cc1ccccc1)C", "C#CC.Ic1ccccc1"),
            (
                "Buchwald–Hartwig amination",
                "c1ccc(N2CCOCC2)cc1",
                "Brc1ccccc1.C1COCCN1",
            ),
            ("reductive amination", "CN(C)Cc1ccccc1", "CNC.O=Cc1ccccc1"),
            (
                "Williamson ether synthesis",
                "c1ccccc1OCC",
                "CCBr.Oc1ccccc1",
            ),
            (
                "CuAAC click reaction",
                "Cn1cc(-c2ccccc2)nn1",
                "C#Cc1ccccc1.CN=[N+]=[N-]",
            ),
            ("ester hydrolysis", "CC(=O)O", "COC(C)=O"),
            ("Boc deprotection", "NCc1ccccc1", "CC(C)(C)OC(=O)NCc1ccccc1"),
            ("carbonyl reduction", "CC(O)c1ccccc1", "CC(=O)c1ccccc1"),
            ("nitro reduction", "Nc1ccccc1", "O=[N+]([O-])c1ccccc1"),
        ];
        assert_eq!(cases.len(), REACTIONS.len());
        for (name, product, reactants) in cases {
            let expected: Vec<String> = reactants
                .split('.')
                .map(|part| key(&smiles::parse(part).unwrap().into_molecule()))
                .collect();
            let mut expected = expected;
            expected.sort();
            let found = disconnect(name, product);
            assert!(
                found.contains(&expected.join(".")),
                "{name} on {product}: {found:?}"
            );
        }
    }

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
    fn each_reagent_with_a_smiles_is_a_molecule() {
        let molecules = reagent_molecules();
        let with_smiles = REACTIONS
            .iter()
            .flat_map(|named| named.reagents)
            .filter(|reagent| reagent.smiles.is_some());
        for reagent in with_smiles {
            assert!(molecules.contains_key(reagent.name), "{}", reagent.name);
        }
    }

    #[test]
    fn a_route_that_does_not_use_the_given_molecule_is_not_listed() {
        let report = route("CC(=O)NCc1ccccc1", "CCO", "", 2, 8, false).to_string();
        assert!(report.ends_with(r#""routes":[]}"#), "{report}");
    }

    #[test]
    fn a_bad_line_of_the_stock_is_an_error_of_the_stock() {
        let report = route("CCO", "", "CC\nC(", 2, 0, false).to_string();
        assert!(report.contains(r#""in":"stock""#), "{report}");
    }
}

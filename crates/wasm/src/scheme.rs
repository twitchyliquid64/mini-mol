//! Drawings of reactions and synthesis routes as reaction schemes.

use mm_draw::{Highlight, Item, Scheme, SchemeStyle, Step, SvgStyle};
use mm_layout::Layout;
use mm_rxn::{Reaction, ReactionCentre, Route, Species};

/// Returns the style of a scheme on the page: no background, so that the
/// page background is visible behind it, and rows of at most `max_width`.
pub(crate) fn style(max_width: Option<f64>) -> SchemeStyle {
    SchemeStyle {
        molecule: SvgStyle {
            background: None,
            ..SvgStyle::default()
        },
        max_width,
        ..SchemeStyle::default()
    }
}

/// Returns the atoms and bonds of `species` that are in the reaction
/// centre.
fn highlight(species: &Species, centre: &ReactionCentre) -> Highlight {
    let atoms = centre
        .atoms()
        .iter()
        .filter_map(|&map| species.atom_with(map))
        .collect();
    let bonds = centre
        .bonds()
        .iter()
        .filter_map(|&((first, second), _)| {
            let (a, b) = (species.atom_with(first)?, species.atom_with(second)?);
            species.molecule().bond_between(a, b).map(|bond| bond.id())
        })
        .collect();
    Highlight { atoms, bonds }
}

/// Returns the atoms of `species` that have an atom map in `reference`,
/// each with the position of the atom of `reference` that has the same
/// atom map.
fn targets(
    species: &Species,
    reference: &Species,
    drawn: &Layout<'_>,
) -> Vec<(mm_core::AtomId, mm_layout::Point)> {
    species
        .molecule()
        .atoms()
        .filter_map(|atom| {
            let map = species.map(atom.id())?;
            let other = reference.atom_with(map)?;
            Some((atom.id(), drawn.position(other)))
        })
        .collect()
}

/// Returns the item for an agent: its name if it is a named reagent, or
/// else its drawing.
fn agent(species: &Species) -> Item<'_> {
    let molecule = species.molecule();
    mm_react::reagent(molecule)
        .ok()
        .and_then(|found| found.known())
        .map_or_else(
            || Item::molecule(mm_layout::layout(molecule)),
            |known| Item::Text(known.name().to_owned()),
        )
}

/// Draws `reaction` as a scheme of one step. The agents are above the
/// arrow. Each product has the orientation of the reactant with which it
/// shares the most atom maps. The atoms and bonds of the reaction centre
/// are highlighted on both sides.
pub(crate) fn reaction_svg(reaction: &Reaction) -> String {
    let centre = reaction.centre();
    let reactants: Vec<(&Species, Layout<'_>)> = reaction
        .reactants()
        .iter()
        .map(|species| (species, mm_layout::layout(species.molecule())))
        .collect();
    let products = reaction.products().iter().map(|product| {
        let own = mm_layout::layout(product.molecule());
        let best = reactants
            .iter()
            .map(|(reactant, drawn)| targets(product, reactant, drawn))
            .max_by_key(Vec::len)
            .unwrap_or_default();
        Item::Molecule {
            layout: own.aligned_to(best),
            highlight: highlight(product, &centre),
        }
    });
    let products: Vec<Item<'_>> = products.collect();
    let start = reactants
        .iter()
        .map(|(species, drawn)| Item::Molecule {
            layout: drawn.clone(),
            highlight: highlight(species, &centre),
        })
        .collect();
    let scheme = Scheme {
        start,
        steps: vec![Step {
            above: reaction.agents().iter().map(agent).collect(),
            below: Vec::new(),
            to: products,
        }],
    };
    mm_draw::scheme_svg_with(&scheme, &style(None))
}

/// The text of the arrow of one step of a route.
pub(crate) struct Label {
    /// The reagents, written above the arrow.
    pub reagents: String,
    /// The conditions, written below the arrow.
    pub conditions: String,
}

/// A part of a route drawn as a chain of steps: the item it starts from,
/// the steps, and the schemes of the reactants that the route makes in
/// other branches.
struct Chain<'a> {
    start: Item<'a>,
    steps: Vec<Step<'a>>,
    branches: Vec<Scheme<'a>>,
}

/// Returns the chain of `route`, with its product drawn at the positions
/// of `drawn`. `label` gives the text of the arrow of a reaction.
///
/// The main chain follows the reactant with the deepest route, and of
/// those the reactant with the most atoms. Each other reactant is drawn
/// above the arrow. If the route makes that reactant, its route is a
/// separate branch.
///
/// Each reactant is drawn in the orientation of the product. The route
/// search makes the molecule of a route from the molecule of the reactant
/// of the step, so the two have the same atoms in the same order.
fn chain<'a>(
    route: &'a Route,
    drawn: Layout<'a>,
    label: &impl Fn(&Reaction) -> Label,
) -> Chain<'a> {
    let Route::Made { by, from, .. } = route else {
        return Chain {
            start: Item::molecule(drawn),
            steps: Vec::new(),
            branches: Vec::new(),
        };
    };
    let centre = by.centre();
    let product = by
        .products()
        .iter()
        .find(|species| drawn.coordinates().fits(species.molecule()));
    let mut reactants: Vec<(&'a Route, Layout<'a>)> = by
        .reactants()
        .iter()
        .zip(from)
        .map(|(species, sub)| {
            let own = mm_layout::layout(sub.product());
            let aligned = match product {
                Some(product) => own.aligned_to(targets(species, product, &drawn)),
                None => own,
            };
            (sub, aligned)
        })
        .collect();
    let main = reactants
        .iter()
        .enumerate()
        .max_by_key(|(index, (sub, _))| {
            (sub.depth(), sub.product().len(), std::cmp::Reverse(*index))
        })
        .map(|(index, _)| index)
        .expect("the route search uses only steps with a reactant");
    let (main_route, main_drawn) = reactants.remove(main);
    let Chain {
        start,
        mut steps,
        branches: main_branches,
    } = chain(main_route, main_drawn, label);
    let mut branches = Vec::new();
    let mut above = Vec::new();
    for (sub, other) in reactants {
        if matches!(sub, Route::Made { .. }) {
            let branch = chain(sub, other.clone(), label);
            branches.extend(branch.branches);
            branches.push(Scheme {
                start: vec![branch.start],
                steps: branch.steps,
            });
        }
        above.push(Item::molecule(other));
    }
    branches.extend(main_branches);
    let Label {
        reagents,
        conditions,
    } = label(by);
    let highlight = product.map_or_else(Highlight::default, |product| highlight(product, &centre));
    steps.push(Step {
        above: above
            .into_iter()
            .chain((!reagents.is_empty()).then_some(Item::Text(reagents)))
            .collect(),
        below: (!conditions.is_empty())
            .then_some(conditions)
            .into_iter()
            .collect(),
        to: vec![Item::Molecule {
            layout: drawn,
            highlight,
        }],
    });
    Chain {
        start,
        steps,
        branches,
    }
}

/// Draws `route` as reaction schemes: first one scheme for each branch
/// that makes a reactant, then the scheme of the main chain, which ends at
/// the target. `label` gives the text of the arrow of a reaction.
pub(crate) fn route_svgs(route: &Route, label: &impl Fn(&Reaction) -> Label) -> Vec<String> {
    let Chain {
        start,
        steps,
        branches,
    } = chain(route, mm_layout::layout(route.product()), label);
    let style = style(Some(900.0));
    branches
        .iter()
        .chain([&Scheme {
            start: vec![start],
            steps,
        }])
        .map(|scheme| mm_draw::scheme_svg_with(scheme, &style))
        .collect()
}

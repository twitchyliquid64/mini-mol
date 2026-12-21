//! The schemes of reactions and synthesis routes of `mm-rxn`. The
//! `reactions` feature adds this module.

use mm_layout::Layout;
use mm_rxn::{Coefficient, Reaction, ReactionCentre, Route, RouteStep, Species};

use crate::{Highlight, Item, Scheme, Step};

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
    mm_react::reagent(molecule).known().map_or_else(
        || Item::molecule(mm_layout::layout(molecule)),
        |known| Item::Text(known.name().to_owned()),
    )
}

/// Returns the text of the coefficient of `species`, or `None` for the
/// coefficient 1, which a scheme does not write.
fn coefficient(species: &Species) -> Option<String> {
    let coefficient = species.coefficient();
    (coefficient != Coefficient::ONE).then(|| coefficient.to_string())
}

/// Returns the scheme of `reaction`: one step. A species with a
/// coefficient of more than 1 has the coefficient before it. The agents
/// are above the arrow. A named reagent ([`mm_react::reagent`]) is written as its name,
/// and each other agent is drawn. Each product has the orientation of the
/// reactant with which it shares the most atom maps. The atoms and bonds
/// of the reaction centre are highlighted on both sides.
///
/// ```
/// use mm_draw::{SchemeStyle, reaction_scheme, scheme_svg_with};
///
/// let reaction = mm_rxn::Reaction::parse("[CH3:1][OH:2]>>[CH3:1][Br:3]").unwrap();
/// let svg = scheme_svg_with(&reaction_scheme(&reaction), &SchemeStyle::default());
/// assert!(svg.contains(">Br</text>"));
///
/// // The coefficients of the oxygen and of the water are written.
/// let methane = mm_rxn::Reaction::parse("C.O=O>>O=C=O.O").unwrap();
/// let balanced = methane.balanced().unwrap();
/// let svg = scheme_svg_with(&reaction_scheme(&balanced), &SchemeStyle::default());
/// assert_eq!(svg.matches("<tspan>2</tspan>").count(), 2);
/// ```
pub fn reaction_scheme(reaction: &Reaction) -> Scheme<'_> {
    reaction_scheme_with_states(reaction, &[], &[])
}

/// Returns the scheme of `reaction`, as [`reaction_scheme`] does, with
/// the symbol of a state after each species that has one.
///
/// `reactants` and `products` give the text after each reactant and each
/// product, in the order of the reaction, such as `(aq)`. `None`, or no
/// entry, gives no text.
///
/// ```
/// use mm_draw::{SchemeStyle, reaction_scheme_with_states, scheme_svg_with};
///
/// let reaction = mm_rxn::Reaction::parse("[Ag+].[Cl-]>>[Ag+].[Cl-]").unwrap();
/// let scheme = reaction_scheme_with_states(&reaction, &[Some("(aq)"), Some("(aq)")], &[Some("(s)")]);
/// let svg = scheme_svg_with(&scheme, &SchemeStyle::default());
/// assert_eq!(svg.matches("(aq)").count(), 2);
/// assert_eq!(svg.matches("(s)").count(), 1);
/// ```
pub fn reaction_scheme_with_states<'a>(
    reaction: &'a Reaction,
    reactants: &[Option<&str>],
    products: &[Option<&str>],
) -> Scheme<'a> {
    let text = |states: &[Option<&str>], index: usize| {
        states.get(index).copied().flatten().map(str::to_owned)
    };
    let centre = reaction.centre();
    let drawn: Vec<(&Species, Layout<'_>)> = reaction
        .reactants()
        .iter()
        .map(|species| (species, mm_layout::layout(species.molecule())))
        .collect();
    let to: Vec<Item<'_>> = reaction
        .products()
        .iter()
        .enumerate()
        .map(|(index, product)| {
            let own = mm_layout::layout(product.molecule());
            let best = drawn
                .iter()
                .map(|(reactant, drawn)| targets(product, reactant, drawn))
                .max_by_key(Vec::len)
                .unwrap_or_default();
            Item::Molecule {
                layout: own.aligned_to(best),
                highlight: highlight(product, &centre),
                before: coefficient(product),
                after: text(products, index),
            }
        })
        .collect();
    let start = drawn
        .iter()
        .enumerate()
        .map(|(index, (species, drawn))| Item::Molecule {
            layout: drawn.clone(),
            highlight: highlight(species, &centre),
            before: coefficient(species),
            after: text(reactants, index),
        })
        .collect();
    Scheme {
        start,
        steps: vec![Step {
            above: reaction.agents().iter().map(agent).collect(),
            below: Vec::new(),
            to,
        }],
    }
}

/// The items around the arrow of one step of a route, other than the
/// reactants that the scheme draws.
#[derive(Debug, Clone, Default)]
pub struct StepLabel<'a> {
    /// The reagents, above the arrow, as names or as drawings.
    pub above: Vec<Item<'a>>,
    /// The conditions, such as the solvent and the temperature. Each
    /// string is one line below the arrow.
    pub below: Vec<String>,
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
/// of `drawn`. `label` gives the reagents and conditions of a reaction.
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
    label: &impl Fn(&RouteStep) -> StepLabel<'a>,
) -> Chain<'a> {
    let Route::Made { by, from, .. } = route else {
        return Chain {
            start: Item::molecule(drawn),
            steps: Vec::new(),
            branches: Vec::new(),
        };
    };
    let reaction = &by.reaction;
    let centre = reaction.centre();
    let product = reaction
        .products()
        .iter()
        .find(|species| drawn.coordinates().fits(species.molecule()));
    let mut reactants: Vec<(&'a Route, Layout<'a>)> = reaction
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
    let StepLabel {
        above: reagents,
        below,
    } = label(by);
    let highlight = product.map_or_else(Highlight::default, |product| highlight(product, &centre));
    steps.push(Step {
        above: above.into_iter().chain(reagents).collect(),
        below,
        to: vec![Item::Molecule {
            layout: drawn,
            highlight,
            before: None,
            after: None,
        }],
    });
    Chain {
        start,
        steps,
        branches,
    }
}

/// Returns the schemes of `route`: first one scheme for each branch that
/// makes a reactant, then the scheme of the main chain, which ends at the
/// target. `label` gives the reagents and the conditions of each step, for
/// example from the label of the step.
///
/// The main chain follows the reactant with the deepest route, and of
/// those the reactant with the most atoms. Each other reactant is drawn
/// above the arrow. If the route makes that reactant, its route is a
/// separate branch. Each reactant has the orientation of the product.
///
/// # Panics
///
/// Panics if a step of `route` has a reaction with no reactants. The route
/// search of `mm-predict` makes only steps with a reactant.
pub fn route_schemes<'a>(
    route: &'a Route,
    label: impl Fn(&RouteStep) -> StepLabel<'a>,
) -> Vec<Scheme<'a>> {
    let Chain {
        start,
        steps,
        branches,
    } = chain(route, mm_layout::layout(route.product()), &label);
    branches
        .into_iter()
        .chain([Scheme {
            start: vec![start],
            steps,
        }])
        .collect()
}

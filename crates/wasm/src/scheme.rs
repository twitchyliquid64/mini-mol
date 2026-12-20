//! Drawings of reactions and synthesis routes as reaction schemes in SVG.

use mm_draw::{SchemeStyle, StepLabel, SvgStyle};
use mm_rxn::{Reaction, Route, RouteStep};

/// Returns the style of a scheme on the page: no background, so that the
/// page background is visible behind it, and rows of at most `max_width`.
fn style(max_width: Option<f64>) -> SchemeStyle {
    SchemeStyle {
        molecule: SvgStyle {
            background: None,
            ..SvgStyle::default()
        },
        max_width,
        ..SchemeStyle::default()
    }
}

/// Draws `reaction` as a scheme of one step ([`mm_draw::reaction_scheme`]).
pub(crate) fn reaction_svg(reaction: &Reaction) -> String {
    mm_draw::scheme_svg_with(&mm_draw::reaction_scheme(reaction), &style(None))
}

/// Draws `reaction` as a scheme of one step, with the text of
/// `reactants` and `products` after each reactant and each product
/// ([`mm_draw::reaction_scheme_with_states`]).
pub(crate) fn reaction_svg_with_states(
    reaction: &Reaction,
    reactants: &[Option<&str>],
    products: &[Option<&str>],
) -> String {
    let scheme = mm_draw::reaction_scheme_with_states(reaction, reactants, products);
    mm_draw::scheme_svg_with(&scheme, &style(None))
}

/// Draws `route` as reaction schemes ([`mm_draw::route_schemes`]), in rows
/// of at most 900 units. `label` gives the reagents and the conditions of
/// a step.
pub(crate) fn route_svgs<'a>(
    route: &'a Route,
    label: impl Fn(&RouteStep) -> StepLabel<'a>,
) -> Vec<String> {
    let style = style(Some(900.0));
    mm_draw::route_schemes(route, label)
        .iter()
        .map(|scheme| mm_draw::scheme_svg_with(scheme, &style))
        .collect()
}

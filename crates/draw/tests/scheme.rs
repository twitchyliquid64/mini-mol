//! Checks the parts of a drawn reaction scheme: plus signs, arrows, the
//! text above and below each arrow, rows and highlights.

use mm_draw::{Highlight, Item, Rgb, Scheme, SchemeStyle, Step, scheme_svg, scheme_svg_with};

fn count(haystack: &str, needle: &str) -> usize {
    haystack.matches(needle).count()
}

#[test]
fn two_reactants_are_joined_by_a_plus_sign_and_one_step_has_one_arrow() {
    let (acid, amine, amide) = (
        mm_parse::smiles::molecule("CC(=O)O").unwrap(),
        mm_parse::smiles::molecule("NCC").unwrap(),
        mm_parse::smiles::molecule("CC(=O)NCC").unwrap(),
    );
    let scheme = Scheme {
        start: vec![
            Item::molecule(mm_layout::layout(&acid)),
            Item::molecule(mm_layout::layout(&amine)),
        ],
        steps: vec![Step {
            to: vec![Item::molecule(mm_layout::layout(&amide))],
            ..Step::default()
        }],
    };
    let image = scheme_svg(&scheme);
    assert_eq!(count(&image, "<svg "), 1);
    assert_eq!(count(&image, "<tspan>+</tspan>"), 1);
    assert_eq!(count(&image, "<polygon points"), 1);
    assert_eq!(count(&image, "<g transform="), 3);
}

#[test]
fn the_digits_of_a_formula_are_subscripts_and_other_digits_are_not() {
    let scheme = Scheme {
        start: vec![Item::Text("A".to_owned())],
        steps: vec![Step {
            above: vec![Item::Text("Pd(PPh3)4".to_owned())],
            below: vec!["K2CO3, 90 °C".to_owned()],
            to: vec![Item::Text("B".to_owned())],
        }],
    };
    let image = scheme_svg(&scheme);
    // The 3 and the 4 of Pd(PPh3)4, and the 2 and the 3 of K2CO3.
    assert_eq!(count(&image, r#"font-size="8.92">"#), 4, "{image}");
    assert!(
        image.contains(r#"<tspan dy="-2.81">, 90 °C</tspan>"#),
        "{image}"
    );
}

#[test]
fn a_scheme_wider_than_the_largest_width_starts_each_row_with_an_arrow() {
    let ethanol = mm_parse::smiles::molecule("CCO").unwrap();
    let step = || Step {
        to: vec![Item::molecule(mm_layout::layout(&ethanol))],
        ..Step::default()
    };
    let scheme = Scheme {
        start: vec![Item::molecule(mm_layout::layout(&ethanol))],
        steps: vec![step(), step(), step()],
    };
    let one_row = scheme_svg(&scheme);
    let narrow = scheme_svg_with(
        &scheme,
        &SchemeStyle {
            max_width: Some(150.0),
            ..SchemeStyle::default()
        },
    );
    // An arrow is the only line with its own stroke width.
    let arrows = |image: &str| {
        image
            .split("<line ")
            .filter(|tag| tag[..tag.find('>').unwrap()].contains("stroke-width"))
            .count()
    };
    assert_eq!(arrows(&one_row), 3);
    assert_eq!(arrows(&narrow), 3);
    // Each step is wider than 150, so each arrow begins a new row.
    let at_left = narrow
        .split("<line ")
        .filter(|tag| tag.starts_with(r#"x1="0" "#))
        .count();
    assert_eq!(at_left, 3, "{narrow}");
}

#[test]
fn a_highlighted_atom_and_bond_have_a_background_of_the_highlight_colour() {
    let ethanol = mm_parse::smiles::molecule("CCO").unwrap();
    let atoms: Vec<_> = ethanol.atoms().map(|atom| atom.id()).collect();
    let bonds: Vec<_> = ethanol.bonds().map(|bond| bond.id()).collect();
    let scheme = Scheme {
        start: vec![Item::Molecule {
            layout: mm_layout::layout(&ethanol),
            highlight: Highlight {
                atoms: vec![atoms[2]],
                bonds: vec![bonds[1]],
            },
            before: None,
            after: None,
        }],
        steps: Vec::new(),
    };
    let style = SchemeStyle {
        highlight: Rgb(1, 2, 3),
        ..SchemeStyle::default()
    };
    let image = scheme_svg_with(&scheme, &style);
    assert!(
        image.contains(r##"<g fill="#010203" stroke="#010203""##),
        "{image}"
    );
    assert_eq!(count(&image, "<circle "), 1);
}

#[test]
fn the_text_before_a_molecule_is_written_and_makes_the_scheme_wider() {
    let water = mm_parse::smiles::molecule("O").unwrap();
    let scheme = |before: Option<&str>| Scheme {
        start: vec![Item::Molecule {
            layout: mm_layout::layout(&water),
            highlight: Highlight::default(),
            before: before.map(str::to_owned),
            after: None,
        }],
        steps: Vec::new(),
    };
    let width = |image: &str| -> f64 {
        let start = image.find("width=\"").unwrap() + 7;
        let end = start + image[start..].find('"').unwrap();
        image[start..end].parse().unwrap()
    };
    let plain = scheme_svg(&scheme(None));
    let doubled = scheme_svg(&scheme(Some("2")));
    assert!(!plain.contains("<tspan>2</tspan>"), "{plain}");
    assert!(doubled.contains("<tspan>2</tspan>"), "{doubled}");
    assert!(width(&doubled) > width(&plain));
}

#[test]
fn the_text_after_a_molecule_is_written_and_makes_the_scheme_wider() {
    let water = mm_parse::smiles::molecule("O").unwrap();
    let scheme = |after: Option<&str>| Scheme {
        start: vec![Item::Molecule {
            layout: mm_layout::layout(&water),
            highlight: Highlight::default(),
            before: None,
            after: after.map(str::to_owned),
        }],
        steps: Vec::new(),
    };
    let width = |image: &str| -> f64 {
        let start = image.find("width=\"").unwrap() + 7;
        let end = start + image[start..].find('"').unwrap();
        image[start..end].parse().unwrap()
    };
    let plain = scheme_svg(&scheme(None));
    let liquid = scheme_svg(&scheme(Some("(l)")));
    assert!(!plain.contains("(l)"), "{plain}");
    assert!(liquid.contains("(l)"), "{liquid}");
    assert!(width(&liquid) > width(&plain));
}

/// Returns the canonical SMILES of each molecule of `items`.
#[cfg(feature = "reactions")]
fn smiles_of(items: &[Item<'_>]) -> Vec<String> {
    items
        .iter()
        .filter_map(|item| match item {
            Item::Molecule { layout, .. } => {
                let molecule = layout.molecule().clone().checked().unwrap();
                Some(mm_parse::smiles::write_canonical(&molecule))
            }
            Item::Text(_) => None,
        })
        .collect()
}

#[cfg(feature = "reactions")]
#[test]
fn a_route_is_drawn_as_a_main_chain_and_a_branch() {
    use mm_draw::{StepLabel, route_schemes};
    use mm_rxn::{Reaction, ReactionLibrary, RouteOptions, Stock, routes};

    // Ethyl acetate from acetaldehyde: one step makes ethanol, one step
    // makes acetic acid, and the esterification joins them.
    let library: ReactionLibrary = ["CC=O>>CCO", "CC=O>>CC(=O)O", "CCO.CC(=O)O>>CCOC(C)=O"]
        .iter()
        .map(|reaction| Reaction::parse(reaction).unwrap())
        .collect();
    let stock = Stock::from_molecules(&[mm_parse::smiles::molecule("CC=O").unwrap()]);
    let target = mm_parse::smiles::molecule("CCOC(C)=O").unwrap();
    let found = routes(&target, &library, &stock, RouteOptions::default());
    let route = found.first().expect("the library makes the ester");
    assert_eq!(route.depth(), 2);

    let schemes = route_schemes(route, |step| StepLabel {
        above: Vec::new(),
        below: vec![step.reaction.key()],
    });
    // Both reactants of the ester have a route of one step. Acetic acid
    // has more atoms, so it is on the main chain, and the route of ethanol
    // is a branch before the main chain.
    let [branch, main] = &schemes[..] else {
        panic!("not two schemes: {}", schemes.len());
    };
    assert_eq!(smiles_of(&branch.start), ["CC=O"]);
    assert_eq!(branch.steps.len(), 1);
    assert_eq!(smiles_of(&branch.steps[0].to), ["CCO"]);
    assert_eq!(branch.steps[0].below, ["CC=O>>CCO"]);

    assert_eq!(smiles_of(&main.start), ["CC=O"]);
    let [first, last] = &main.steps[..] else {
        panic!("not two steps: {}", main.steps.len());
    };
    assert_eq!(smiles_of(&first.to), ["CC(=O)O"]);
    // Ethanol is drawn above the arrow of the esterification.
    assert_eq!(smiles_of(&last.above), ["CCO"]);
    assert_eq!(smiles_of(&last.to), ["CCOC(C)=O"]);
}

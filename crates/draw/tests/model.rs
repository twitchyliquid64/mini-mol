//! Checks the content of a ball-and-stick drawing: one ball for each atom,
//! sticks for each bond, and the nearest parts drawn last.

use mm_core::{AtomMap, Molecule};
use mm_draw::{ModelStyle, Paint, Rgb, model, model_with};
use mm_space::{Angle, Conformer, Direction, Point3, Positions, Rigid};

fn place(points: &[[f64; 3]]) -> Positions {
    Positions::from_points(points.iter().copied().map(Point3::from)).unwrap()
}

fn count(haystack: &str, needle: &str) -> usize {
    haystack.matches(needle).count()
}

/// Returns water with explicit hydrogen atoms, flat in the plane of the
/// page.
fn water() -> (Molecule, Positions) {
    let points = [[0.76, 0.59, 0.0], [0.0, 0.0, 0.0], [-0.76, 0.59, 0.0]];
    (
        mm_parse::smiles::molecule("[H]O[H]")
            .unwrap()
            .into_molecule(),
        place(&points),
    )
}

/// Returns the two carbons of ethene, with implicit hydrogens, on the x
/// axis.
fn ethene() -> (Molecule, Positions) {
    (
        mm_parse::smiles::molecule("C=C").unwrap().into_molecule(),
        place(&[[-0.67, 0.0, 0.0], [0.67, 0.0, 0.0]]),
    )
}

#[test]
fn a_ball_for_each_atom_and_a_stick_in_two_halves_for_each_bond() {
    let (water, positions) = water();
    let image = model(Conformer::new(&water, &positions).unwrap());
    assert!(image.starts_with("<svg xmlns=\"http://www.w3.org/2000/svg\""));
    assert!(image.trim_end().ends_with("</svg>"));
    assert_eq!(count(&image, "<circle"), 3);
    // Each half of each bond is a dark line under a lighter line.
    assert_eq!(count(&image, "<line"), 2 * 2 * 2);
    // There is one gradient for each ball colour.
    assert_eq!(count(&image, "<radialGradient"), 2);
    assert!(image.contains("url(#mm-ball-f02020)") && image.contains("url(#mm-ball-f4f4f4)"));
    assert!(image.contains(r##"fill="#ffffff""##));
    assert!(!image.contains("NaN"));
}

#[test]
fn hydrogens_can_be_left_out_and_the_background_too() {
    let (water, positions) = water();
    let style = ModelStyle {
        hydrogens: false,
        background: None,
        ..ModelStyle::default()
    };
    let image = model_with(Conformer::new(&water, &positions).unwrap(), &style);
    assert_eq!((count(&image, "<circle"), count(&image, "<line")), (1, 0));
    assert!(!image.contains("<rect"));
}

#[test]
fn a_double_bond_is_two_sticks_and_a_triple_three() {
    let (ethene, positions) = ethene();
    let image = model(Conformer::new(&ethene, &positions).unwrap());
    assert_eq!(count(&image, "<line"), 2 * 2 * 2);
    // The two sticks are side by side, across the line of sight. One is
    // above the bond axis and one is below it, at the same distance.
    let heights: Vec<f64> = image
        .split("y1=\"")
        .skip(1)
        .map(|rest| rest[..rest.find('"').unwrap()].parse().unwrap())
        .collect();
    let (low, high) = heights
        .iter()
        .fold((f64::MAX, f64::MIN), |(low, high), &y| {
            (low.min(y), high.max(y))
        });
    assert!(high > 1.0 && (low + high).abs() < 1e-9, "{heights:?}");

    let ethyne = mm_parse::smiles::molecule("C#C").unwrap();
    let image = model(Conformer::new(&ethyne, &positions).unwrap());
    assert_eq!(count(&image, "<line"), 3 * 2 * 2);
}

#[test]
fn nearer_atoms_are_drawn_after_farther_atoms() {
    // First a fluorine in front of a chlorine, then behind it.
    let salt = mm_parse::smiles::molecule("FCl").unwrap();
    let centres = |image: &str| -> Vec<String> {
        image
            .split("<circle")
            .skip(1)
            .map(|rest| rest[rest.find("url(").unwrap()..rest.find(')').unwrap()].to_owned())
            .collect()
    };
    let front = place(&[[0.0, 0.0, 1.0], [0.3, 0.0, -1.0]]);
    let image = model(Conformer::new(&salt, &front).unwrap());
    assert_eq!(
        centres(&image),
        ["url(#mm-ball-1fd01f", "url(#mm-ball-90e050"]
    );

    let turn = Rigid::rotation(Direction::Y, Angle::STRAIGHT);
    let behind = front.moved(&turn).unwrap();
    let image = model(Conformer::new(&salt, &behind).unwrap());
    assert_eq!(
        centres(&image),
        ["url(#mm-ball-90e050", "url(#mm-ball-1fd01f"]
    );

    // A bond that points at the viewer gives a stick of zero length on
    // the page. The drawing must still be valid.
    let end_on = place(&[[0.0, 0.0, 1.0], [0.0, 0.0, -1.0]]);
    let image = model(Conformer::new(&salt, &end_on).unwrap());
    assert!(!image.contains("NaN") && count(&image, "<circle") == 2);
}

#[test]
fn atoms_at_full_size_hide_their_bonds() {
    let (water, positions) = water();
    let style = ModelStyle {
        ball: 1.0,
        ..ModelStyle::default()
    };
    let image = model_with(Conformer::new(&water, &positions).unwrap(), &style);
    assert_eq!((count(&image, "<circle"), count(&image, "<line")), (3, 0));

    let no_sticks = ModelStyle {
        stick: 0.0,
        ..ModelStyle::default()
    };
    let image = model_with(Conformer::new(&water, &positions).unwrap(), &no_sticks);
    assert_eq!(count(&image, "<line"), 0);
}

#[test]
fn atoms_take_the_colours_they_are_given() {
    let (water, positions) = water();
    let charges = [0.4, -0.8, 0.0];
    let colours: AtomMap<Rgb> = charges.iter().map(|&q| Rgb::of_charge(q, 0.8)).collect();
    assert_eq!(colours.values()[1].css(), "#d71e1e");
    assert_eq!(colours.values()[2], Rgb::WHITE);
    let style = ModelStyle {
        paint: Paint::Each(colours),
        ..ModelStyle::default()
    };
    let image = model_with(Conformer::new(&water, &positions).unwrap(), &style);
    assert_eq!(count(&image, "<radialGradient"), 3);
    assert!(image.contains("url(#mm-ball-d71e1e)") && image.contains("url(#mm-ball-ffffff)"));
}

#[test]
fn charge_colours_are_blue_or_red_by_sign_and_clamped_at_full() {
    let blue = Rgb::of_charge(1.0, 0.5);
    assert_eq!(blue, Rgb::of_charge(0.5, 0.5));
    assert_eq!(blue.css(), "#1e46d7");
    let half = Rgb::of_charge(-0.25, 0.5);
    assert_eq!(half, Rgb::WHITE.towards(Rgb(0xd7, 0x1e, 0x1e), 0.5));
    assert_eq!(Rgb::of_charge(f64::NAN, 0.5), Rgb(0x80, 0x80, 0x80));
    assert_eq!(Rgb::BLACK.towards(Rgb::WHITE, 2.0), Rgb::WHITE);
}

#[test]
fn an_empty_molecule_draws_as_an_empty_svg() {
    let nothing = mm_core::MoleculeBuilder::new()
        .build(mm_core::Hydrogens::AsStated)
        .unwrap();
    let positions = place(&[]);
    let image = model(Conformer::new(&nothing, &positions).unwrap());
    assert!(image.starts_with("<svg") && count(&image, "<circle") == 0);
    assert!(!image.contains("<defs>"));
}

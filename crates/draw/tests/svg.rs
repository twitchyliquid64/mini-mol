//! What an SVG drawing holds: a line per bond line, a label per labelled
//! atom.

use mm_draw::{Style, svg, svg_with};
use mm_layout::layout;

fn draw(smiles: &str) -> String {
    let mol = mm_parse::smiles::parse(smiles).unwrap().into_molecule();
    svg(&layout(&mol))
}

fn count(haystack: &str, needle: &str) -> usize {
    haystack.matches(needle).count()
}

/// The text of every `<text>` element, in order.
fn texts(svg: &str) -> Vec<String> {
    svg.split("<text")
        .skip(1)
        .map(|t| t[t.find('>').unwrap() + 1..t.find("</text>").unwrap()].to_owned())
        .collect()
}

#[test]
fn a_drawing_is_one_svg_document() {
    let image = draw("CCO");
    assert!(image.starts_with("<svg xmlns=\"http://www.w3.org/2000/svg\""));
    assert!(image.trim_end().ends_with("</svg>"));
    assert_eq!(count(&image, "<svg"), 1);
}

#[test]
fn carbons_are_unlabelled_and_others_are_not() {
    // Ethanol: two carbons with no label, then OH.
    assert_eq!(texts(&draw("CCO")), ["O", "H"]);
    assert_eq!(texts(&draw("CCCC")), Vec::<String>::new());
    // Methane alone gets a label, with its hydrogens.
    assert_eq!(texts(&draw("C")), ["C", "H", "4"]);
}

#[test]
fn a_line_per_bond_line() {
    // Benzene: six bonds, three of them double.
    assert_eq!(count(&draw("c1ccccc1"), "<line"), 9);
    // But-2-yne: a triple and two singles.
    assert_eq!(count(&draw("CC#CC"), "<line"), 5);
}

#[test]
fn charges_and_isotopes_are_written() {
    assert_eq!(texts(&draw("[NH4+]")), ["N", "H", "4", "+"]);
    assert_eq!(texts(&draw("[O-2]")), ["O", "2\u{2212}"]);
    let heavy = texts(&draw("[13CH4]"));
    assert!(heavy.contains(&"13".to_owned()) && heavy.contains(&"C".to_owned()));
}

#[test]
fn bonds_stop_short_of_labels() {
    // Water with explicit hydrogens, H-O-H: the bonds must stop before the O.
    let mol = mm_parse::smiles::parse("[H]O[H]").unwrap().into_molecule();
    let layout = layout(&mol);
    let image = svg(&layout);
    let oxygen = layout.position(mol.atoms().nth(1).unwrap().id());
    let at = (
        oxygen.x * Style::default().bond_length,
        -oxygen.y * Style::default().bond_length,
    );
    for line in image.split("<line").skip(1) {
        let number = |name: &str| -> f64 {
            let start = line.find(&format!("{name}=\"")).unwrap() + name.len() + 2;
            line[start..start + line[start..].find('"').unwrap()]
                .parse()
                .unwrap()
        };
        for (x, y) in [(number("x1"), number("y1")), (number("x2"), number("y2"))] {
            assert!((x - at.0).hypot(y - at.1) > 4.0, "a bond reaches the O");
        }
    }
}

#[test]
fn colour_can_be_turned_off() {
    let mol = mm_parse::smiles::parse("CCO").unwrap().into_molecule();
    let style = Style {
        colour: false,
        background: None,
        ..Style::default()
    };
    let image = svg_with(&layout(&mol), &style);
    assert!(!image.contains("#cc2222"));
    assert!(!image.contains("<rect"));
}

#[test]
fn the_picture_holds_everything_drawn() {
    let image = draw("CC(=O)Nc1ccc(O)cc1");
    let view: Vec<f64> = {
        let start = image.find("viewBox=\"").unwrap() + 9;
        image[start..start + image[start..].find('"').unwrap()]
            .split(' ')
            .map(|n| n.parse().unwrap())
            .collect()
    };
    let (left, top, right, bottom) = (view[0], view[1], view[0] + view[2], view[1] + view[3]);
    for attr in [" x=\"", " x1=\"", " x2=\""] {
        for piece in image.split(attr).skip(1) {
            let x: f64 = piece[..piece.find('"').unwrap()].parse().unwrap();
            assert!(left <= x && x <= right);
        }
    }
    for attr in [" y=\"", " y1=\"", " y2=\""] {
        for piece in image.split(attr).skip(1) {
            let y: f64 = piece[..piece.find('"').unwrap()].parse().unwrap();
            assert!(top <= y && y <= bottom);
        }
    }
}

#[test]
fn nothing_draws_as_an_empty_picture() {
    let mol = mm_core::MoleculeBuilder::new()
        .build(mm_core::Hydrogens::AsStated)
        .unwrap();
    let image = svg(&layout(&mol));
    assert!(image.starts_with("<svg") && !image.contains("<line") && !image.contains("<text"));
}

#[test]
fn a_centre_is_drawn_with_one_wedge() {
    // F[C@](Cl)(Br)I laid out by hand, then mirrored. The same bond gets
    // the wedge both times: solid in one drawing and hashed in the other.
    let mol = mm_parse::smiles::parse("F[C@](Cl)(Br)I")
        .unwrap()
        .into_molecule();
    let angles = [270.0f64, 0.0, 0.0, 90.0, 180.0];
    let at = |index: usize, mirror: f64| match index {
        1 => mm_layout::Point::default(),
        i => {
            let p = mm_layout::Point::unit(angles[i].to_radians());
            mm_layout::Point::new(p.x * mirror, p.y)
        }
    };
    let drawn = |mirror: f64| {
        let layout = mm_layout::Layout::new(&mol, |atom| at(atom.id().index(), mirror));
        svg(&layout)
    };
    let (one, other) = (drawn(1.0), drawn(-1.0));
    let (solid, hashed) = if count(&one, "<polygon") == 1 {
        (one, other)
    } else {
        (other, one)
    };
    assert_eq!(count(&solid, "<polygon"), 1);
    assert_eq!(count(&hashed, "<polygon"), 0);
    // Four bonds: three lines and a solid wedge, or three lines and rungs.
    assert_eq!(count(&solid, "<line"), 3);
    assert!(count(&hashed, "<line") >= 3 + 3);
}

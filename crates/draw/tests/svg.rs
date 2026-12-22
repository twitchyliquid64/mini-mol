//! Checks the content of an SVG drawing: one line for each bond line and
//! one label for each atom that has a label.

use mm_draw::{SvgStyle, svg, svg_with};
use mm_layout::{Point, layout};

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

/// Returns the value of attribute `name` in the start tag `tag`.
fn attribute(tag: &str, name: &str) -> f64 {
    let start = tag.find(&format!(" {name}=\"")).unwrap() + name.len() + 3;
    tag[start..start + tag[start..].find('"').unwrap()]
        .parse()
        .unwrap()
}

/// Every `<text>` element as its text and its position, in order.
fn placed_texts(svg: &str) -> Vec<(String, Point)> {
    svg.split("<text")
        .skip(1)
        .zip(texts(svg))
        .map(|(tag, text)| (text, Point::new(attribute(tag, "x"), attribute(tag, "y"))))
        .collect()
}

/// Every `<line>` element as its two ends.
fn lines(svg: &str) -> Vec<(Point, Point)> {
    svg.split("<line")
        .skip(1)
        .map(|tag| {
            (
                Point::new(attribute(tag, "x1"), attribute(tag, "y1")),
                Point::new(attribute(tag, "x2"), attribute(tag, "y2")),
            )
        })
        .collect()
}

fn midpoint((a, b): (Point, Point)) -> Point {
    Point::new((a.x + b.x) / 2.0, (a.y + b.y) / 2.0)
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
fn a_wildcard_is_a_star_or_an_r_with_its_label() {
    assert_eq!(texts(&draw("*CC")), ["*"]);
    assert_eq!(texts(&draw("[1*]CC")), ["R1"]);
    assert_eq!(texts(&draw("[12*]c1ccccc1[2*]")), ["R12", "R2"]);
    // A charge and a hydrogen count are written as for each other atom.
    assert_eq!(texts(&draw("[1*H2+]C")), ["R1", "H", "2", "+"]);
}

#[test]
fn bonds_stop_short_of_labels() {
    // Water with explicit hydrogens, H-O-H: the bonds must stop before the O.
    let mol = mm_parse::smiles::parse("[H]O[H]").unwrap().into_molecule();
    let layout = layout(&mol);
    let image = svg(&layout);
    let oxygen = layout.position(mol.atoms().nth(1).unwrap().id());
    let at = (
        oxygen.x * SvgStyle::default().bond_length,
        -oxygen.y * SvgStyle::default().bond_length,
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
    let style = SvgStyle {
        colour: false,
        background: None,
        ..SvgStyle::default()
    };
    let image = svg_with(&layout(&mol), &style);
    assert!(!image.contains("#cc2222"));
    assert!(!image.contains("<rect"));
}

#[test]
fn every_coordinate_is_inside_the_view_box() {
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
fn an_empty_molecule_draws_as_an_empty_svg() {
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

#[test]
fn a_carbon_with_a_charge_or_an_isotope_has_a_label() {
    // The methyl carbon has no label. The charged carbon has one.
    assert_eq!(texts(&draw("C[CH2+]")), ["C", "+", "2", "H"]);
    assert_eq!(texts(&draw("C[CH2-]")), ["C", "\u{2212}", "2", "H"]);
    // The labelled carbon of ethanol-2-¹³C has a label, and the other
    // carbon has none.
    let labelled = texts(&draw("[13CH3]CO"));
    assert_eq!(labelled.iter().filter(|t| *t == "C").count(), 1);
    assert!(labelled.contains(&"13".to_owned()));
}

#[test]
fn each_ion_of_a_salt_has_its_own_label() {
    let image = draw("[Na+].[Cl-]");
    assert_eq!(texts(&image), ["Na", "+", "Cl", "\u{2212}"]);
    assert_eq!(count(&image, "<line"), 0);
}

#[test]
fn an_isotope_is_between_left_hydrogens_and_the_symbol() {
    // H₂¹⁸O reads from left to right: H, 2, 18, O.
    let placed = placed_texts(&draw("[18OH2]"));
    let x = |text: &str| placed.iter().find(|(t, _)| t == text).unwrap().1.x;
    assert!(x("H") < x("2") && x("2") < x("18") && x("18") < x("O"));
}

#[test]
fn hydrogens_with_bonds_either_side_go_above_or_below_the_symbol() {
    // The nitrogen of pyrrolidine has a bond on each side. Its H is one
    // line above or below the N, centred on the same atom.
    let placed = placed_texts(&draw("C1CCNC1"));
    assert_eq!(placed.len(), 2);
    let (n, h) = (placed[0].1, placed[1].1);
    assert_eq!(placed[0].0, "N");
    assert_eq!(placed[1].0, "H");
    let font_size = SvgStyle::default().font_size;
    assert!(((h.y - n.y).abs() - font_size).abs() < 0.01);
    assert!((h.x - n.x).abs() < font_size / 2.0);
}

#[test]
fn the_second_line_of_a_ring_double_bond_is_inside_the_ring() {
    // Cyclohexene has seven lines. The second line of the double bond is
    // the shortest line.
    let mut found = lines(&draw("C1=CCCCC1"));
    assert_eq!(found.len(), 7);
    let length = |(a, b): &(Point, Point)| a.distance(*b);
    found.sort_by(|p, q| length(p).total_cmp(&length(q)));
    let (second, ring) = found.split_first().unwrap();
    // Each atom is at the end of two ring bonds, so the mean of the ends
    // is the centre of the ring.
    let ends = ring.iter().flat_map(|&(a, b)| [a, b]);
    let sum = ends.fold(Point::default(), |s, p| Point::new(s.x + p.x, s.y + p.y));
    let centre = Point::new(sum.x / 12.0, sum.y / 12.0);
    let inner = midpoint(*second).distance(centre);
    assert!(
        ring.iter()
            .all(|&line| midpoint(line).distance(centre) > inner)
    );
}

#[test]
fn the_two_lines_of_a_terminal_double_bond_straddle_it() {
    // In acetone, the two single bonds end at the central carbon. The two
    // lines of the C=O are offset by equal distances on each side of it.
    let found = lines(&draw("CC(C)=O"));
    assert_eq!(found.len(), 4);
    let ends: Vec<Point> = found.iter().flat_map(|&(a, b)| [a, b]).collect();
    let carbon = *ends
        .iter()
        .find(|p| ends.iter().filter(|q| q.distance(**p) < 0.01).count() == 2)
        .unwrap();
    let double: Vec<(Point, Point)> = found
        .into_iter()
        .filter(|(a, b)| a.distance(carbon) > 0.01 && b.distance(carbon) > 0.01)
        .collect();
    assert_eq!(double.len(), 2);
    let near = |(a, b): (Point, Point)| {
        if a.distance(carbon) < b.distance(carbon) {
            a
        } else {
            b
        }
    };
    let between = midpoint((near(double[0]), near(double[1])));
    assert!(between.distance(carbon) < 0.01);
    assert!(near(double[0]).distance(carbon) > 1.0);
}

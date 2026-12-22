//! Checks the content of a text drawing: braille characters for the bonds
//! and ordinary characters for the labels.

use mm_draw::{TextStyle, text, text_with};
use mm_layout::layout;

fn draw(smiles: &str) -> String {
    let mol = mm_parse::smiles::parse(smiles).unwrap().into_molecule();
    text(&layout(&mol))
}

fn draw_with(smiles: &str, style: &TextStyle) -> String {
    let mol = mm_parse::smiles::parse(smiles).unwrap().into_molecule();
    text_with(&layout(&mol), style)
}

fn is_braille(c: char) -> bool {
    ('\u{2800}'..='\u{28ff}').contains(&c)
}

#[test]
fn bonds_are_braille_and_carbons_are_unlabelled() {
    let hexane = draw("CCCCCC");
    assert!(hexane.chars().any(is_braille));
    assert!(
        hexane
            .chars()
            .all(|c| is_braille(c) || c == ' ' || c == '\n')
    );
}

#[test]
fn labels_are_written_with_small_figures() {
    assert_eq!(draw("[NH4+]"), "NH₄⁺\n");
    assert_eq!(draw("[O-2]"), "O²⁻\n");
    assert_eq!(draw("[13CH4]"), "¹³CH₄\n");
    assert_eq!(draw("O"), "H₂O\n");
    // Ethanol's hydroxyl can be written as OH or HO, by the side it is on.
    let ethanol = draw("CCO");
    assert!(ethanol.contains("OH") || ethanol.contains("HO"));
}

#[test]
fn hydrogens_with_bonds_either_side_go_on_a_line_of_their_own() {
    // The nitrogen of pyrrolidine has a bond on each side. Its H goes
    // above or below it, in the same column.
    let drawing = draw("C1CCNC1");
    let lines: Vec<Vec<char>> = drawing.lines().map(|l| l.chars().collect()).collect();
    let find = |c: char| {
        lines
            .iter()
            .enumerate()
            .find_map(|(row, line)| Some((row, line.iter().position(|&x| x == c)?)))
            .unwrap()
    };
    let (n, h) = (find('N'), find('H'));
    assert_eq!(n.1, h.1);
    assert_eq!(n.0.abs_diff(h.0), 1);
}

#[test]
fn a_drawing_is_trimmed_to_what_is_drawn() {
    let drawing = draw("CC(=O)Nc1ccc(O)cc1");
    let lines: Vec<&str> = drawing.lines().collect();
    assert!(drawing.ends_with('\n'));
    assert!(lines.iter().all(|line| !line.ends_with(' ')));
    assert!(lines.iter().any(|line| !line.starts_with(' ')));
    assert!(!lines[0].trim().is_empty() && !lines[lines.len() - 1].trim().is_empty());
}

#[test]
fn a_drawing_is_shrunk_to_fit_its_columns() {
    let decane = "CCCCCCCCCC";
    let width = |drawing: &str| drawing.lines().map(|l| l.chars().count()).max().unwrap();
    let free = draw(decane);
    let style = TextStyle {
        columns: Some(40),
        ..TextStyle::default()
    };
    let fitted = draw_with(decane, &style);
    assert!(width(&free) > 40);
    assert!(width(&fitted) <= 40);
    // A width larger than the drawing changes nothing.
    let roomy = TextStyle {
        columns: Some(500),
        ..TextStyle::default()
    };
    assert_eq!(draw_with(decane, &roomy), free);
}

#[test]
fn colour_is_only_on_request() {
    assert!(!draw("CCO").contains('\u{1b}'));
    let style = TextStyle {
        colour: true,
        ..TextStyle::default()
    };
    let coloured = draw_with("CCO", &style);
    // Oxygen is red, and a reset code follows it.
    assert!(coloured.contains("\u{1b}[91m"));
    assert!(coloured.contains("\u{1b}[0m"));
    // A molecule with only carbons gets no colour codes.
    assert!(!draw_with("CCCC", &style).contains('\u{1b}'));
}

#[test]
fn wedges_are_drawn_solid_or_dotted() {
    // The two alanines differ only in the direction of the wedge to the
    // methyl or the nitrogen. Thus only the drawing of that bond differs.
    let (l, d) = (draw("N[C@@H](C)C(=O)O"), draw("N[C@H](C)C(=O)O"));
    assert_ne!(l, d);
}

#[test]
fn an_empty_molecule_draws_as_empty_text() {
    let mol = mm_core::MoleculeBuilder::new()
        .build(mm_core::Hydrogens::AsStated)
        .unwrap();
    assert_eq!(text(&layout(&mol)), "");
}

#[test]
fn a_carbon_with_a_charge_or_an_isotope_has_a_label() {
    // The hydrogens are on the side away from the bond. The charge follows
    // the symbol and the hydrogens, and the isotope comes before the
    // symbol.
    let cation = draw("C[CH2+]");
    assert!(
        cation.contains("H₂C⁺") || cation.contains("CH₂⁺"),
        "{cation}"
    );
    let anion = draw("C[CH2-]");
    assert!(anion.contains("H₂C⁻") || anion.contains("CH₂⁻"), "{anion}");
    let labelled = draw("CC[13CH3]");
    assert!(
        labelled.contains("H₃¹³C") || labelled.contains("¹³CH₃"),
        "{labelled}"
    );
    assert_eq!(labelled.matches('C').count(), 1);
}

#[test]
fn a_wildcard_is_a_star_or_an_r_with_its_label() {
    assert_eq!(draw("*"), "*\n");
    assert_eq!(draw("[1*]"), "R1\n");
    let labelled = draw("[1*]CC[2*]");
    assert!(
        labelled.contains("R1") && labelled.contains("R2"),
        "{labelled}"
    );
}

#[test]
fn each_ion_of_a_salt_has_its_own_label() {
    let salt = draw("[Na+].[Cl-]");
    assert!(salt.contains("Na⁺") && salt.contains("Cl⁻"), "{salt}");
    assert!(!salt.chars().any(is_braille));
}

#[test]
fn an_isotope_is_between_left_hydrogens_and_the_symbol() {
    assert_eq!(draw("[18OH2]"), "H₂¹⁸O\n");
}

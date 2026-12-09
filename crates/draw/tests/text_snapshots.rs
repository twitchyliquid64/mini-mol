//! Compares the text drawings of some molecules with the drawings in
//! `data/text.txt`. A change to a drawing fails the test until a person
//! checks and accepts it.
//!
//! If the change is intended, check the new drawings and save them with
//!
//! ```text
//! MM_BLESS=1 cargo test -p mm-draw --test text_snapshots
//! ```

use std::fmt::Write as _;
use std::path::PathBuf;

use mm_draw::{TextStyle, text_with};

/// The molecules to draw, each with its maximum number of columns.
/// Together they include a ring, labels on every side, double and triple
/// bonds, a charge, both wedge styles, a cage and a drawing that is
/// shrunk to fit.
const DRAWN: &[(&str, &str, usize)] = &[
    ("benzene", "c1ccccc1", 80),
    ("paracetamol", "CC(=O)Nc1ccc(O)cc1", 80),
    ("acetonitrile", "CC#N", 80),
    ("glycine zwitterion", "[NH3+]CC(=O)[O-]", 80),
    ("pyrrolidine", "C1CCNC1", 80),
    ("L-alanine", "N[C@@H](C)C(=O)O", 80),
    ("D-alanine", "N[C@H](C)C(=O)O", 80),
    ("caffeine", "Cn1cnc2c1c(=O)n(C)c(=O)n2C", 80),
    ("norbornane", "C1CC2CCC1C2", 80),
    ("decane, shrunk", "CCCCCCCCCC", 40),
];

fn snapshot_path() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data/text.txt")
}

/// Returns every drawing, each below a line with its name and SMILES.
fn drawings() -> String {
    let mut out = String::new();
    for &(name, smiles, columns) in DRAWN {
        let mol = mm_parse::smiles::parse(smiles).unwrap().into_molecule();
        let style = TextStyle {
            columns: Some(columns),
            ..TextStyle::default()
        };
        let drawing = text_with(&mm_layout::layout(&mol), &style);
        let _ = writeln!(out, "## {name}: {smiles}\n{drawing}");
    }
    out
}

#[test]
fn drawings_in_text_are_as_they_were() {
    let now = drawings();
    if std::env::var_os("MM_BLESS").is_some() {
        std::fs::write(snapshot_path(), now).expect("the drawings can be written");
        return;
    }
    let kept = std::fs::read_to_string(snapshot_path())
        .expect("no drawings kept: run with MM_BLESS=1 to write them");
    // Compare each drawing separately, so that a failure shows which changed.
    let split = |text: &str| -> Vec<String> {
        text.split("## ")
            .skip(1)
            .map(|drawing| format!("## {drawing}"))
            .collect()
    };
    let (kept, now) = (split(&kept), split(&now));
    assert_eq!(kept.len(), now.len(), "a different number of drawings");
    for (kept, now) in kept.iter().zip(&now) {
        assert!(
            kept == now,
            "a drawing has changed; if it is meant, MM_BLESS=1 keeps it.\nwas:\n{kept}\nnow:\n{now}"
        );
    }
}

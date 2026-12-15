//! Compares the similarity functions with the values that RDKit gives, from
//! `data/similarity_rdkit.tsv`. `data/similarity_rdkit.py` makes the file.
//!
//! The test reads the bit fingerprints from FPS hex text, so it also tests
//! the FPS reader and writer.

use mm_similarity::{BitFingerprint, CountFingerprint, Measure, Tversky};

const TABLE: &str = include_str!("data/similarity_rdkit.tsv");

/// The largest difference that is accepted between a value of RDKit and a
/// value of mm-similarity.
const TOLERANCE: f64 = 1e-12;

fn rows() -> impl Iterator<Item = Vec<&'static str>> {
    TABLE
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| line.split('\t').collect())
}

fn counts(text: &str, size: Option<u32>) -> CountFingerprint {
    let entries = text.split_whitespace().map(|item| {
        let (code, count) = item.split_once(':').unwrap();
        (code.parse().unwrap(), count.parse().unwrap())
    });
    match size {
        None => CountFingerprint::sparse(entries),
        Some(size) => CountFingerprint::folded(size, entries).unwrap(),
    }
}

/// Returns the three measures and the three values of RDKit of a row.
fn expected(fields: &[&str]) -> [(Measure, f64); 3] {
    let weights = Tversky::new(fields[4].parse().unwrap(), fields[5].parse().unwrap()).unwrap();
    [
        (Measure::Tanimoto, fields[6].parse().unwrap()),
        (Measure::Dice, fields[7].parse().unwrap()),
        (Measure::Tversky(weights), fields[8].parse().unwrap()),
    ]
}

#[test]
fn bit_similarities_agree_with_rdkit() {
    let mut checked = 0;
    for fields in rows().filter(|fields| fields[0] == "bits") {
        let size = fields[1].parse().unwrap();
        let a = BitFingerprint::from_fps_hex(fields[2], size).unwrap();
        let b = BitFingerprint::from_fps_hex(fields[3], size).unwrap();
        assert_eq!(a.to_fps_hex(), fields[2]);
        for (measure, value) in expected(&fields) {
            let found = measure.bits(&a, &b).unwrap();
            assert!(
                (found - value).abs() <= TOLERANCE,
                "{measure:?} of size {size}: {found}, RDKit {value}"
            );
        }
        checked += 1;
    }
    assert_eq!(checked, 200);
}

#[test]
fn count_similarities_agree_with_rdkit() {
    let mut checked = 0;
    for fields in rows().filter(|fields| fields[0] == "counts") {
        let size = (fields[1] != "sparse").then(|| fields[1].parse().unwrap());
        let a = counts(fields[2], size);
        let b = counts(fields[3], size);
        for (measure, value) in expected(&fields) {
            let found = measure.counts(&a, &b).unwrap();
            assert!(
                (found - value).abs() <= TOLERANCE,
                "{measure:?} of size {size:?}: {found}, RDKit {value}"
            );
        }
        checked += 1;
    }
    assert_eq!(checked, 200);
}

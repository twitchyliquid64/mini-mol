//! Compares the bulk operations with those of RDKit on the ECFP4
//! fingerprints of 300 molecules, from `data/bulk_rdkit_fps.tsv` and
//! `data/bulk_rdkit.tsv`. `data/bulk_rdkit.py` makes the files.

use mm_similarity::{BitFingerprint, Library, Measure, Reordering, butina};

const FINGERPRINTS: &str = include_str!("data/bulk_rdkit_fps.tsv");
const RESULTS: &str = include_str!("data/bulk_rdkit.tsv");

fn library() -> Library {
    let fingerprints: Vec<BitFingerprint> = FINGERPRINTS
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| {
            let (_, hex) = line.split_once('\t').unwrap();
            BitFingerprint::from_fps_hex(hex, 2048).unwrap()
        })
        .collect();
    assert_eq!(fingerprints.len(), 300);
    Library::from_fingerprints(2048, &fingerprints).unwrap()
}

/// Returns the results of one operation: the fields after the name.
fn results(operation: &str) -> impl Iterator<Item = Vec<&'static str>> {
    RESULTS
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| line.split('\t').collect::<Vec<_>>())
        .filter(move |fields| fields[0] == operation)
        .map(|fields| fields[1..].to_vec())
}

#[test]
fn the_best_10_agree_with_rdkit() {
    let library = library();
    let rows: Vec<_> = results("best").collect();
    assert_eq!(rows.len(), 20);
    rows.iter().for_each(|fields| {
        let query: usize = fields[0].parse().unwrap();
        let expected: Vec<(usize, f64)> = fields[1]
            .split(' ')
            .map(|item| {
                let (index, similarity) = item.split_once(':').unwrap();
                (index.parse().unwrap(), similarity.parse().unwrap())
            })
            .collect();
        let found: Vec<(usize, f64)> = library
            .best(&library.get(query).unwrap(), 10, Measure::Tanimoto)
            .unwrap()
            .iter()
            .map(|hit| (hit.index, hit.similarity))
            .collect();
        assert_eq!(found, expected, "query {query}");
    });
}

#[test]
fn the_butina_clusters_agree_with_rdkit() {
    let distances = library().distances(Measure::Tanimoto);
    let rows: Vec<_> = results("butina").collect();
    assert_eq!(rows.len(), 6);
    rows.iter().for_each(|fields| {
        let threshold: f64 = fields[0].parse().unwrap();
        let reordering = match fields[1] {
            "0" => Reordering::Never,
            _ => Reordering::AfterEachCluster,
        };
        let found = butina(&distances, threshold, reordering)
            .iter()
            .map(|cluster| {
                cluster
                    .items()
                    .map(|item| item.to_string())
                    .collect::<Vec<_>>()
                    .join(",")
            })
            .collect::<Vec<_>>()
            .join(" ");
        assert_eq!(found, fields[2], "threshold {threshold}, {reordering:?}");
    });
}

#[test]
fn the_max_min_picks_agree_with_rdkit() {
    let library = library();
    let rows: Vec<_> = results("maxmin").collect();
    assert_eq!(rows.len(), 2);
    rows.iter().for_each(|fields| {
        let first: usize = fields[0].parse().unwrap();
        let expected: Vec<usize> = fields[1].split(',').map(|i| i.parse().unwrap()).collect();
        let found = library.max_min(30, &[first], Measure::Tanimoto).unwrap();
        assert_eq!(found, expected, "first pick {first}");
    });
}

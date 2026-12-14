//! `ring_closures` on intramolecular ring closures from the literature, in
//! `data/closures_literature.tsv`. Each row gives a nucleophile and an
//! electrophile, the class of the closure by Baldwin's rules, and whether
//! `ring_closures` lists the pair.

use mm_parse::smiles;
use mm_react::{Reactant, reactive_sites, ring_closures};

const DATA: &str = include_str!("data/closures_literature.tsv");

/// The rows whose electrophile `reactive_sites` does not list, so that
/// `ring_closures` cannot list the closure. Each has the reason. The test
/// fails if one of these closures is found, so that the entry is removed
/// when `reactive_sites` changes.
const MISSING: &[(&str, &str)] = &[
    (
        "methyl 4-hydroxy-2-methylenebutanoate, lactone",
        "the score of the carbon of a conjugated ester is below the lowest listed score",
    ),
    (
        "alpha'-hydroxy ynone",
        "the far carbon of an ynone with a substituent is not a conjugate acceptor",
    ),
    (
        "methyl 6-hydroxyhex-2-ynoate",
        "the far carbon of an ynoate is not a conjugate acceptor",
    ),
    (
        "2'-hydroxyaryl ynone",
        "the far carbon of an ynone with a substituent is not a conjugate acceptor",
    ),
    (
        "Thorpe-Ziegler, adiponitrile",
        "the score of the carbon of an alkyl nitrile is below the lowest listed score",
    ),
];

/// One row of the data file.
struct Row<'a> {
    name: &'a str,
    smiles: &'a str,
    nucleophile: usize,
    electrophile: usize,
    /// The name of the closure, for example `5-exo-tet`.
    class: String,
    favoured: bool,
    listed: bool,
}

fn yes(field: &str) -> bool {
    match field {
        "yes" => true,
        "no" => false,
        other => panic!("not yes or no: {other}"),
    }
}

fn rows() -> impl Iterator<Item = Row<'static>> {
    DATA.lines()
        .filter(|line| !line.starts_with('#'))
        .skip(1)
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            assert_eq!(fields.len(), 10, "{line}");
            Row {
                name: fields[0],
                smiles: fields[1],
                nucleophile: fields[2].parse().unwrap(),
                electrophile: fields[3].parse().unwrap(),
                class: format!("{}-{}", fields[4], fields[5]),
                favoured: yes(fields[6]),
                listed: yes(fields[7]),
            }
        })
}

#[test]
fn each_literature_closure_is_listed_with_its_class() {
    let wrong: Vec<String> = rows()
        .filter_map(|row| {
            let mol = smiles::parse(row.smiles)
                .unwrap_or_else(|e| panic!("{}: {e}", row.name))
                .into_molecule();
            let reactant = Reactant::new(&mol).unwrap();
            let found = ring_closures(&reactant, &reactive_sites(&reactant))
                .into_iter()
                .find(|c| {
                    c.nucleophile.index() == row.nucleophile
                        && c.electrophile.index() == row.electrophile
                })
                .map(|c| (c.to_string(), c.favoured));
            let missing = MISSING.iter().any(|(name, _)| *name == row.name);
            let expected = (row.listed && !missing).then(|| (row.class.clone(), row.favoured));
            (found != expected).then(|| format!("{}: {found:?}, not {expected:?}", row.name))
        })
        .collect();
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

#[test]
fn each_missing_closure_is_a_row_that_must_be_listed() {
    for (name, _) in MISSING {
        assert!(rows().any(|row| row.name == *name && row.listed), "{name}");
    }
}

#[test]
fn the_data_has_closures_of_each_kind() {
    let count = |listed: bool| rows().filter(|row| row.listed == listed).count();
    assert!(count(true) >= 40);
    assert!(count(false) >= 8);
}

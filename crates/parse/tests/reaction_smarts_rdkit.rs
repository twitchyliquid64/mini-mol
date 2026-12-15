//! Compares the templates that `smarts::parse_reaction` reads with the
//! templates that RDKit reads, from `data/reaction_smarts_rdkit.tsv`.
//! `data/reaction_smarts_rdkit.py` makes the file.

use mm_query::Query;

const TABLE: &str = include_str!("data/reaction_smarts_rdkit.tsv");

/// The reactions that mm-parse reads differently from RDKit: the SMARTS,
/// the result of mm-parse in the format of the table, and the reason.
const DIFFERENCES: &[(&str, &str, &str)] = &[
    (
        "()>>C",
        "error",
        "An empty component is an error here. RDKit makes an empty template.",
    ),
    (
        "C..C>>C",
        "error",
        "An empty component is an error here. RDKit makes an empty template.",
    ),
    (
        ".C>>C",
        "error",
        "An empty component is an error here. RDKit makes an empty template.",
    ),
    (
        "C.>>C",
        "error",
        "A '.' with no component after it is an error here. RDKit ignores it.",
    ),
    (
        "C>>C.",
        "error",
        "A '.' with no component after it is an error here. RDKit ignores it.",
    ),
    (
        "C>(O.O)>C",
        "0\t0,0\t0",
        "The agents use the same parser as the reactants and the products, so \
         they can have component groups. RDKit rejects a group in the agents.",
    ),
];

/// Formats one part of a reaction as the table does.
fn part(templates: &[Query]) -> String {
    if templates.is_empty() {
        return "-".to_owned();
    }
    templates
        .iter()
        .map(|t| {
            t.atoms()
                .map(|a| t.atom_class(a).unwrap_or(0).to_string())
                .collect::<Vec<_>>()
                .join(",")
        })
        .collect::<Vec<_>>()
        .join(" ")
}

/// Formats the result of mm-parse for `smarts` as the table does.
fn read(smarts: &str) -> String {
    mm_parse::smarts::parse_reaction(smarts).map_or_else(
        |_| "error".to_owned(),
        |r| {
            [r.reactants(), r.agents(), r.products()]
                .map(part)
                .join("\t")
        },
    )
}

#[test]
fn templates_agree_with_rdkit() {
    let rows: Vec<(&str, &str)> = TABLE
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| line.split_once('\t').expect("a SMARTS and a result"))
        .collect();
    let differences: Vec<(&str, String)> = rows
        .iter()
        .map(|&(smarts, expected)| (smarts, expected, read(smarts)))
        .filter(|(_, expected, found)| expected != found)
        .map(|(smarts, _, found)| (smarts, found))
        .collect();
    let listed: Vec<(&str, String)> = DIFFERENCES
        .iter()
        .map(|&(smarts, found, _)| (smarts, found.to_owned()))
        .collect();
    assert_eq!(differences, listed);
}

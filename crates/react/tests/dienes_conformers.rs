//! Compares the s-cis class of `dienes` with the class that 3D conformers
//! from RDKit and MMFF94 give (`tests/data/dienes_conformers.tsv`, made by
//! `tests/data/dienes_conformers.py`).

use mm_parse::smiles;
use mm_react::{Reactant, SCis, dienes};

const DATA: &str = include_str!("data/dienes_conformers.tsv");

/// Each molecule where the dienes differ from the conformers: its name, the
/// dienes of mini-mol, and the reason. The energies are MMFF94 energies in
/// kcal/mol, from the fourth field of the data file. The window of the data
/// file is 5 kcal/mol.
///
/// The differences have four causes.
///
/// - The diene is open-chain or in a large ring, and mini-mol gives
///   `Reachable`, but the conformers never take the s-trans side. The
///   diene is twisted s-cis. Both values allow a Diels–Alder reaction.
/// - The diene is open-chain or in a large ring, and mini-mol gives
///   `Reachable`, but steric strain puts every s-cis structure above the
///   window. A rule on the graph does not see this strain.
/// - The ring of 8 atoms of 1,2-dimethylenecyclooctane lets the diene turn
///   past 90 degrees.
/// - The aromaticity model.
///
/// `tests/data/conformers_xtb.tsv` checks some of these energies with
/// GFN2-xTB. It agrees with MMFF94 on each class except for
/// hexachlorobutadiene.
const DIFFERENCES: &[(&str, &str, &str)] = &[
    (
        "beta-carotene",
        "1-2-3-4:R 10-12-13-14:R 13-14-15-16:R 15-16-18-19:R 18-19-20-21:R \
         20-21-23-24:R 23-24-25-26:R 3-4-5-7:R 5-7-8-9:R 8-9-10-12:R",
        "The diene of each ring and the chain is twisted s-cis at 69 degrees. \
         The methyl groups of the ring stop the s-trans form: no conformer has \
         |phi| >= 90. The conformers give `Locked`.",
    ),
    (
        "retinol",
        "1-2-3-4:R 3-4-5-7:R 5-7-8-9:R 8-9-10-12:R",
        "The reason is the same as for beta-carotene.",
    ),
    (
        "beta-ionone",
        "1-2-3-4:R",
        "The reason is the same as for beta-carotene.",
    ),
    (
        "(E,E)-3,4-dimethyl-2,4-hexadiene",
        "1-2-4-6:R",
        "The diene is twisted s-cis at 63 degrees. In the s-trans form, each \
         methyl group on C3 or C4 meets the methyl group on the other carbon \
         of its double bond. No conformer has |phi| >= 90.",
    ),
    (
        "vitamin d3",
        "12-13-14-15:R 14-15-21-22:L",
        "The diene C5=C6-C7=C8 is s-trans in every conformer. The s-cis form \
         brings ring A against ring C, and is 8.2 above the lowest conformer.",
    ),
    (
        "vitamin D3",
        "12-13-14-15:R 14-15-21-22:L",
        "The reason is the same as for vitamin d3. The SMILES has no stated \
         stereo, and the stereoisomer of the conformers gives 5.5.",
    ),
    (
        "2,3-di-tert-butyl-1,3-butadiene",
        "0-1-6-7:R",
        "The two tert-butyl groups meet in the s-cis form. The lowest \
         conformer is twisted at 93 degrees, and the s-cis form is 11.1 above \
         it. The compound does not react as a Diels-Alder diene.",
    ),
    (
        "hexachlorobutadiene",
        "1-3-5-7:R",
        "The chlorines on C1 and C4 meet in the s-cis form, and the \
         chlorines on C2 and C3 meet those on C4 and C1 in the planar s-trans \
         form. The lowest conformer is twisted at 83 degrees, and the s-cis \
         form is 6.7 above it. GFN2-xTB gives only 0.2 for the s-cis form \
         (tests/data/conformers_xtb.tsv), so this difference is not certain.",
    ),
    (
        "(Z,Z)-1,3-cyclodecadiene",
        "5-6-7-8:R",
        "The ring of 10 atoms lets the single bond turn, but in the s-cis \
         form the ring carbons on C1 and C4 meet, as the methyl groups of \
         (Z,Z)-2,4-hexadiene do. The s-cis form is 6.5 above the lowest \
         conformer.",
    ),
    (
        "(E,Z)-1,3-cyclodecadiene",
        "5-6-7-8:R",
        "The ring of 10 atoms is strained in the s-cis form of this diene. The \
         s-cis form is 10.2 above the lowest conformer.",
    ),
    (
        "(E,E)-1,3-cyclodecadiene",
        "5-6-7-8:R",
        "The ring of 10 atoms is strained in the s-cis form of this diene. The \
         s-cis form is 7.6 above the lowest conformer.",
    ),
    (
        "(Z,Z)-1,3-cyclododecadiene",
        "7-8-9-10:R",
        "The reason is the same as for (Z,Z)-1,3-cyclodecadiene. The s-cis \
         form is 8.9 above the lowest conformer.",
    ),
    (
        "(Z,Z)-1,3-cyclotetradecadiene",
        "9-10-11-12:R",
        "The reason is the same as for (Z,Z)-1,3-cyclodecadiene. The s-cis \
         form is 11.5 above the lowest conformer.",
    ),
    (
        "1,2-dimethylenecyclooctane",
        "0-1-8-9:L",
        "The ring of 8 atoms lets the exocyclic diene turn to 113 degrees, 1.0 \
         above the lowest conformer at 43 degrees. The conformers give \
         `Reachable`. Both values allow a Diels-Alder reaction.",
    ),
    (
        "heme b",
        "",
        "Hückel's rule in mini-mol makes each pyrrole ring of a porphyrin \
         aromatic, so the C=C bond 29-31 is not an alkene. See \
         ALKENE_DIFFERENCES in tests/alkenes_rdkit.rs.",
    ),
];

/// Returns the dienes of `input` in the format of the data file.
fn mine(input: &str) -> String {
    let mol = smiles::parse(input)
        .unwrap_or_else(|e| panic!("{input}: {e}"))
        .into_molecule();
    let mut items: Vec<String> = dienes(&Reactant::new(&mol).unwrap())
        .iter()
        .map(|diene| {
            let [a, b, c, d] = diene.atoms.map(|atom| atom.index());
            let [a, b, c, d] = if b < c { [a, b, c, d] } else { [d, c, b, a] };
            let code = match diene.s_cis {
                SCis::Locked => 'L',
                SCis::Reachable => 'R',
                SCis::Impossible => 'I',
            };
            format!("{a}-{b}-{c}-{d}:{code}")
        })
        .collect();
    items.sort();
    items.join(" ")
}

#[test]
fn s_cis_agrees_with_conformers() {
    let found: Vec<(&str, &str, String, &str)> = DATA
        .lines()
        .filter(|line| !line.starts_with('#'))
        .filter_map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            let (name, input, theirs) = (fields[0], fields[1], fields[2]);
            let ours = mine(input);
            (ours != theirs).then_some((name, input, ours, theirs))
        })
        .collect();
    let unexpected: Vec<String> = found
        .iter()
        .filter(|(name, _, ours, _)| {
            !DIFFERENCES
                .iter()
                .any(|&(n, m, _)| (n, m) == (*name, ours.as_str()))
        })
        .map(|(name, input, ours, theirs)| {
            format!("{name}\t{input}\tmm-react [{ours}]\tconformers [{theirs}]")
        })
        .collect();
    let stale: Vec<&str> = DIFFERENCES
        .iter()
        .filter(|&&(n, m, _)| {
            !found
                .iter()
                .any(|(name, _, ours, _)| (n, m) == (*name, ours.as_str()))
        })
        .map(|&(n, _, _)| n)
        .collect();
    assert!(
        unexpected.is_empty() && stale.is_empty(),
        "{} unexpected differences:\n{}\nstale entries: {stale:?}",
        unexpected.len(),
        unexpected.join("\n")
    );
}
